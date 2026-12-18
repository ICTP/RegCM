"""
Controlled vocabulary for CMOR, generated from esgvoc.

CMOR reads the vocabulary from a CV JSON file. The enumerated sections
(activities, domains, institutions, models, driving models and experiments,
source types, frequencies) are generated here from the esgvoc database of
the project, which is the vocabulary the ESGF publication and the WCRP
compliance checker use. The structural sections that CMOR needs in its own
syntax (required attributes, DRS templates, the POSIX regular expressions
of tracking_id, driving_variant_label and version_realization, the license
and the Conventions) are taken from the CV file of the official CMOR tables
of the project.

The dataset entries of the configuration are checked against esgvoc before
any data is read.
"""

import json
import logging
import os
import warnings

LOGGER = logging.getLogger(__name__)

# Sections generated from esgvoc
GENERATED = (
    'activity_id',
    'domain_id',
    'institution_id',
    'driving_source_id',
    'source_id',
    'source_type',
    'frequency',
    'driving_experiment_id',
)


def table_prefix(project):
    """cordex-cmip6 -> CORDEX-CMIP6 (prefix of the CMOR table files)."""
    return project.upper()


def _esgvoc():
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        import esgvoc.api as ev
    return ev


def _drs(term, official_keys=()):
    """
    DRS name of a term. Some esgvoc terms carry their lower case id as DRS
    name (e.g. a few domains): the spelling of the official tables is used
    for those.
    """
    name = term.drs_name
    if name == term.id:
        for key in official_keys:
            if key.lower() == name.lower():
                return key
    return name


def _terms(ev, project, collection, official_keys=()):
    return {_drs(t, official_keys): t for t in
            ev.get_all_terms_in_collection(project, collection)}


def _organisation_drs(ev, project, ids, fallback=None):
    """esgvoc organisation ids (lower case) -> their DRS names."""
    names = []
    for oid in ids:
        term = None
        for getter, args in (
                (ev.get_term_in_collection, (project, 'institution_id', oid)),
                (ev.get_term_in_universe, (oid,))):
            try:
                term = getter(*args)
            except Exception:  # noqa: BLE001 - not found in this source
                term = None
            if term is not None:
                break
        names.append(term.drs_name if term is not None else oid.upper())
    return names or (fallback or [])


def generate_cv(project, official_cv):
    """
    Return the CMOR CV dictionary: the official CV file of the tables with
    the enumerated sections replaced by the esgvoc terms of ``project``.
    """
    with open(official_cv) as f:
        base = json.load(f)
    cv = base['CV']
    ev = _esgvoc()

    def text(term, *fields):
        for field in fields:
            value = getattr(term, field, None)
            if value:
                return value
        return term.drs_name

    gen = {}
    gen['activity_id'] = {
        k: text(t, 'long_name', 'description')
        for k, t in _terms(ev, project, 'activity_id').items()}
    gen['domain_id'] = {
        k: {'domain': text(t, 'description'), 'domain_id': k}
        for k, t in _terms(ev, project, 'domain_id',
                           cv.get('domain_id', {})).items()}
    gen['institution_id'] = {
        k: text(t, 'institution', 'description')
        for k, t in _terms(ev, project, 'institution_id').items()}
    official_driving = cv.get('driving_source_id', {})
    driving = {}
    for k, t in _terms(ev, project, 'driving_source_id').items():
        old = official_driving.get(k, {})
        driving[k] = {
            'driving_institution_id': _organisation_drs(
                ev, project, getattr(t, 'organisation_id', []) or [],
                old.get('driving_institution_id')),
            'driving_source_id': k,
            'driving_source': text(t, 'driving_source', 'label_extended'),
        }
        experiments = getattr(t, 'driving_experiment_id', None)
        if experiments:
            driving[k]['driving_experiment_id'] = list(experiments)
    gen['driving_source_id'] = driving
    source = {}
    for k, t in _terms(ev, project, 'source_id').items():
        extended = text(t, 'label_extended', 'label')
        year = getattr(t, 'release_year', None)
        license_url = cv.get('license', [''])[0]
        source[k] = {
            'activity_participation': [
                a.upper() for a in t.activity_participation],
            'cohort': list(t.cohort),
            # esgvoc misses some institutions of a few models: union
            'institution_id': sorted(set(_organisation_drs(
                ev, project, t.organisation_id)) | set(
                cv.get('source_id', {}).get(k, {}).get(
                    'institution_id', []))),
            'label': t.label,
            'license': license_url,
            'source_id': k,
            'source_type': cv.get('source_id', {}).get(
                k, {}).get('source_type', 'ARCM'),
            'source': ([f'{extended} ({year})', extended] if year
                       else [extended]),
        }
    gen['source_id'] = source
    gen['source_type'] = {
        k: text(t, 'description')
        for k, t in _terms(ev, project, 'source_type').items()}
    gen['frequency'] = {
        k: text(t, 'description')
        for k, t in _terms(ev, project, 'frequency').items()}
    gen['driving_experiment_id'] = {
        k: {'driving_experiment_id': k,
            'driving_experiment': text(t, 'experiment', 'description')}
        for k, t in _terms(ev, project, 'driving_experiment_id').items()}
    for key in GENERATED:
        if not gen.get(key):
            LOGGER.warning(
                'esgvoc has no terms for %s: kept the official CV', key)
            continue
        # Entries of the tables that esgvoc does not (yet) have are kept
        kept = sorted(set(cv.get(key, {})) - set(gen[key]))
        if kept:
            LOGGER.info('%s: kept from the tables, not in esgvoc: %s',
                        key, ', '.join(kept))
        merged = dict(gen[key])
        for k in kept:
            merged[k] = cv[key][k]
        cv[key] = merged
    return base


def diff_cv(generated, official_cv):
    """Lines describing the differences with the official CV file."""
    with open(official_cv) as f:
        official = json.load(f)['CV']
    lines = []
    for key in GENERATED:
        new = generated['CV'].get(key, {})
        old = official.get(key, {})
        only_new = sorted(set(new) - set(old))
        only_old = sorted(set(old) - set(new))
        changed = sorted(k for k in set(new) & set(old) if new[k] != old[k])
        if only_new:
            lines.append(f'{key}: only in esgvoc: {", ".join(only_new)}')
        if only_old:
            lines.append(f'{key}: only in the tables: {", ".join(only_old)}')
        if changed:
            lines.append(f'{key}: {len(changed)} entries differ, e.g. '
                         f'{changed[0]}: {old[changed[0]]!r} -> '
                         f'{new[changed[0]]!r}')
    return lines


def check_dataset(project, dataset):
    """
    Check the configured dataset attributes against esgvoc. Returns a list
    of error messages (empty if all is valid).
    """
    ev = _esgvoc()
    errors = []

    def lookup(collection, value):
        try:
            terms = _terms(ev, project, collection, [value])
        except Exception as exc:  # noqa: BLE001
            errors.append(f'esgvoc: cannot read {collection}: {exc}')
            return None
        if value not in terms:
            errors.append(f'{collection} {value!r} is not in the '
                          f'{project} vocabulary')
            return None
        return terms[value]

    lookup('domain_id', dataset['domain_id'])
    lookup('institution_id', dataset['institution_id'])
    lookup('activity_id', dataset['activity_id'])
    source = lookup('source_id', dataset['source_id'])
    if source is not None:
        institutions = _organisation_drs(ev, project, source.organisation_id)
        if dataset['institution_id'] not in institutions:
            errors.append(
                f"source_id {dataset['source_id']} belongs to "
                f"{institutions}, not to {dataset['institution_id']}")
    driving = lookup('driving_source_id', dataset['driving_source_id'])
    experiment = lookup('driving_experiment_id',
                        dataset['driving_experiment_id'])
    if driving is not None and experiment is not None:
        allowed = getattr(driving, 'driving_experiment_id', None)
        if allowed and experiment.id not in allowed:
            errors.append(
                f"driving source {dataset['driving_source_id']} is not "
                f"registered for {dataset['driving_experiment_id']}")
    return errors


def known_variables(project):
    """
    The (table, variable) pairs of the known branded variables of the
    project in esgvoc, from their compound names (e.g. 'day.tas'). None if
    esgvoc has no such collection for the project.
    """
    ev = _esgvoc()
    try:
        terms = ev.get_all_terms_in_collection(project,
                                               'known_branded_variable')
    except Exception:  # noqa: BLE001 - no such collection
        return None
    pairs = set()
    for t in terms:
        names = getattr(t, 'compound_name', None) or []
        for name in names if isinstance(names, list) else [names]:
            table, _, variable = str(name).partition('.')
            if variable:
                pairs.add((table, variable))
    return pairs or None


def driving_institution(project, cv, driving_source_id):
    entry = cv['CV']['driving_source_id'].get(driving_source_id, {})
    names = entry.get('driving_institution_id', [])
    return names[0] if names else ''


def write_cv(cv, path):
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(cv, f, indent=1)
    os.replace(tmp, path)
