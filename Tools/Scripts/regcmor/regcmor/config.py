"""
Run configuration: one YAML file per simulation.

The file describes the dataset (the CORDEX global attributes that are not
in the model output), where the RegCM files are, where the CMOR output goes
and which variables at which frequencies are wanted. Command line options
can override single entries with ``--set section.key=value``.

Example (see examples/MED-12_ERA5.yaml)::

    project: cordex-cmip6
    tables: /path/to/cordex-cmip6-cmor-tables/Tables
    input:
      directory: /path/to/regcm/output
      prefix: MED-12
    output:
      directory: /path/to/CORDEX
    dataset:
      domain_id: MED-12
      institution_id: ICTP
      source_id: RegCM5-0
      driving_source_id: ERA5
      driving_experiment_id: evaluation
      driving_variant_label: r1i1p1f1
      version_realization: v1-r1
      contact: someone@example.org
    variables:
      tas: [1hr, day, mon]
      orog: [fx]
"""

import copy
import os

import yaml

DEFAULTS = {
    'project': 'cordex-cmip6',
    'tables': None,
    'input': {
        'directory': '.',
        'prefix': None,
        'clm_surface': None,
        'years': None,
    },
    'output': {
        'directory': 'CORDEX',
        'workdir': None,
        'logfile': None,
        'deflate': 1,
        'quantize': True,
        'repack': True,
        'allow_unbranded': False,
    },
    'dataset': {
        'activity_id': 'DD',
        'version_realization': 'v1-r1',
        'driving_variant_label': 'r1i1p1f1',
        'tracking_prefix': 'hdl:21.14103',
        'comment': '',
        'references': 'https://github.com/ICTP/RegCM',
    },
    'variables': {},
}

REQUIRED_DATASET = (
    'domain_id',
    'institution_id',
    'source_id',
    'driving_source_id',
    'driving_experiment_id',
    'driving_variant_label',
    'version_realization',
    'contact',
)

FREQUENCIES = ('1hr', '3hr', '6hr', 'day', 'mon', 'fx')


class ConfigError(ValueError):
    pass


def _merge(base, new):
    for key, value in new.items():
        if isinstance(value, dict) and isinstance(base.get(key), dict):
            _merge(base[key], value)
        else:
            base[key] = value
    return base


def _parse_override(text):
    """``a.b.c=value`` -> (['a', 'b', 'c'], value parsed as YAML)."""
    if '=' not in text:
        raise ConfigError(f'Override {text!r} is not of the form key=value')
    key, value = text.split('=', 1)
    return key.strip().split('.'), yaml.safe_load(value)


def load_config(path, overrides=()):
    """Read the YAML file, apply the defaults and the overrides, check."""
    with open(path) as f:
        user = yaml.safe_load(f) or {}
    if not isinstance(user, dict):
        raise ConfigError(f'{path}: the top level must be a mapping')
    config = _merge(copy.deepcopy(DEFAULTS), user)
    for text in overrides:
        keys, value = _parse_override(text)
        node = config
        for key in keys[:-1]:
            node = node.setdefault(key, {})
        node[keys[-1]] = value
    config['_path'] = os.path.abspath(path)
    check_config(config)
    return config


def check_config(config):
    dataset = config['dataset']
    missing = [k for k in REQUIRED_DATASET if not dataset.get(k)]
    if missing:
        raise ConfigError(
            'Missing dataset entries: ' + ', '.join(missing))
    if not config['input'].get('prefix'):
        config['input']['prefix'] = dataset['domain_id']
    years = config['input'].get('years')
    if years is not None:
        if isinstance(years, int):
            years = [years, years]
        if (not isinstance(years, (list, tuple)) or len(years) != 2
                or years[0] > years[1]):
            raise ConfigError('input.years: [first, last] or one year')
        config['input']['years'] = [int(years[0]), int(years[1])]
    variables = config['variables']
    if variables != 'all' and (not isinstance(variables, dict)
                               or not variables):
        raise ConfigError('No variables requested')
    if variables == 'all':
        variables = config['variables'] = {'all': list(FREQUENCIES)}
    for name, freqs in variables.items():
        if isinstance(freqs, str):
            freqs = [freqs]
            variables[name] = freqs
        bad = [f for f in freqs if f not in FREQUENCIES]
        if bad:
            raise ConfigError(
                f'Variable {name}: unknown frequencies {bad}, '
                f'valid are {list(FREQUENCIES)}')
    if not config.get('tables'):
        raise ConfigError(
            'tables: the directory with the CORDEX-CMIP6_<table>.json '
            'CMOR tables (cordex-cmip6-cmor-tables/Tables) is required')
    if not os.path.isfile(os.path.join(
            config['tables'], 'CORDEX-CMIP6_coordinate.json')):
        raise ConfigError(
            f"tables: no CORDEX-CMIP6_coordinate.json in {config['tables']}")
