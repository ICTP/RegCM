"""
regcmor: RegCM ifcordex output -> CORDEX CMOR files.

    regcmor run.yaml   (or python -m regcmor run.yaml) [--set dataset.version_realization=v1-r2]
                               [--variables tas,pr] [--workers 4]
                               [--dry-run] [--check-cv]
"""

import argparse
import concurrent.futures as cf
import logging
import multiprocessing
import os
import sys

from . import cv as cvmod
from . import writer
from .config import ConfigError, load_config
from .recipes import read_catalog
from .regcm import find_files

LOGGER = logging.getLogger('regcmor')


def _job(workdir, config, catalog, job):
    logging.basicConfig(level=logging.INFO, force=True,
                        format='%(asctime)s %(levelname)s %(message)s')
    try:
        return writer.run_job(workdir, config, catalog, job)
    except Exception as exc:  # noqa: BLE001 - reported by the parent
        for fname in writer.remove_partial(config['output']['directory'],
                                           job['names'], job['freq']):
            LOGGER.warning('removed the partial file %s', fname)
        # CMOR exceptions do not pickle back to the parent
        raise RuntimeError(f'{type(exc).__name__}: {exc}') from None


def _describe(job):
    names = ' '.join(job['names'])
    span = f" {job['start']}-{job['end']}" if job['start'] else ''
    return f"{job['freq']}{span} {names} ({len(job['paths'])} files)"


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog='regcmor', description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('config', help='YAML configuration file')
    parser.add_argument('--set', action='append', default=[],
                        metavar='KEY=VALUE',
                        help='override a configuration entry')
    parser.add_argument('--variables',
                        help='comma separated subset of the variables')
    parser.add_argument('--workers', type=int, default=1,
                        help='parallel CMOR jobs (default 1)')
    parser.add_argument('--dry-run', action='store_true',
                        help='list the jobs and exit')
    parser.add_argument('--check-cv', action='store_true',
                        help='compare the esgvoc CV with the tables and '
                             'check the dataset attributes, then exit')
    parser.add_argument('-v', '--verbose', action='store_true')
    args = parser.parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format='%(asctime)s %(levelname)s %(message)s')
    try:
        config = load_config(args.config, args.set)
    except (ConfigError, OSError) as exc:
        LOGGER.error('%s', exc)
        return 2
    if args.variables:
        wanted = set(args.variables.split(','))
        if 'all' in config['variables']:
            config['variables'] = {'all': config['variables']['all']}
            config['_only'] = wanted
        else:
            config['variables'] = {k: v for k, v in
                                   config['variables'].items()
                                   if k in wanted}
    if args.check_cv:
        prefix = cvmod.table_prefix(config['project'])
        official = os.path.join(config['tables'], f'{prefix}_CV.json')
        generated = cvmod.generate_cv(config['project'], official)
        for line in cvmod.diff_cv(generated, official):
            print(line)
        errors = cvmod.check_dataset(config['project'], config['dataset'])
        for line in errors:
            print('ERROR', line)
        return 1 if errors else 0
    files = find_files(config['input']['directory'],
                       config['input']['prefix'])
    if not files:
        LOGGER.error('No RegCM files %s_<STREAM>.<date>.nc in %s',
                     config['input']['prefix'],
                     config['input']['directory'])
        return 1
    catalog = read_catalog(files)
    for info in catalog.values():
        LOGGER.info('stream %s: %d variables, every %g h', info.stream,
                    len(info.stats), info.step * 24.0)
    jobs, skipped = writer.plan_jobs(config, files, catalog)
    for job in jobs:
        LOGGER.info('job: %s: %s', _describe(job), job['how'])
    explicit = {(n, f) for n, f, e in writer.requested(config) if e}
    for name, freq, why in skipped:
        log = LOGGER.warning if (name, freq) in explicit else LOGGER.debug
        log('not made: %s %s: %s', name, freq, why)
    made = {(n, j['freq']) for j in jobs for n in j['names']}
    LOGGER.info('%d jobs for %d variable/frequency pairs, %d pairs not '
                'available', len(jobs), len(made), len(skipped))
    if args.dry_run:
        return 0
    workdir = writer.prepare(config)
    failed = 0
    context = multiprocessing.get_context('spawn')
    with cf.ProcessPoolExecutor(max_workers=max(1, args.workers),
                                mp_context=context) as pool:
        futures = {pool.submit(_job, workdir, config, catalog, job): job
                   for job in jobs}
        for future in cf.as_completed(futures):
            job = futures[future]
            try:
                paths = future.result()
            except Exception as exc:  # noqa: BLE001 - one job, go on
                failed += 1
                LOGGER.error('%s failed: %s', _describe(job), exc)
                continue
            for path in paths:
                LOGGER.info('written %s', os.path.basename(path))
    if failed:
        LOGGER.error('%d of %d jobs failed', failed, len(jobs))
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
