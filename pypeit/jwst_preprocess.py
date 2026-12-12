"""
Preprocess JWST data through the JWST pipeline (Stage 1 and Stage 2) before the
PypeIt reduction; used by ``pypeit_preprocess_jwst``.

The ``jwst`` and ``crds`` packages (the ``jwst`` optional dependencies) are
imported by the functions that use them, not at the top of this module: the
CRDS environment variables must be set before they are imported.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
import contextlib
import json
import os
from pathlib import Path
import re

from pypeit import log
from pypeit import PypeItError

# Default JWST CRDS server
JWST_CRDS_SERVER = 'https://jwst-crds.stsci.edu'

# CRDS server URL that makes CRDS use only the local cache (CRDS does not
# contact servers whose URL includes "serverless")
CRDS_SERVERLESS = 'https://jwst-serverless-mode.stsci.edu'

# Spec2Pipeline steps that write the intermediate products needed by PypeIt,
# with the step parameter that saves each product and its file suffix.  These
# parameters are always set to True (the _cal.fits and _rate.fits files are
# saved by the pipelines themselves).
PYPEIT_SPEC2_PRODUCTS = {
    'assign_wcs': ('save_results', '_assign_wcs.fits'),
    'flat_field': ('save_interpolated_flat', '_interpolatedflat.fits'),
}


def default_det1_params():
    """
    Return the default parameters that PypeIt passes to the steps of the JWST
    Detector1Pipeline (Stage 1).

    Returns
    -------
    :obj:`dict`
        Default step parameters for the Detector1Pipeline, in the format of the
        JWST pipeline.
    """
    return {
        'clean_flicker_noise': {
            'skip': False,
            'fit_method': 'fft',
            'n_sigma': 2,
            'mask_science_regions': False,
            'background_method': None,
        },
    }


def default_spec2_params(source_type='EXTENDED'):
    """
    Return the default parameters that PypeIt passes to the steps of the JWST
    Spec2Pipeline (Stage 2).

    Parameters
    ----------
    source_type : :obj:`str`, optional
        Source type for the srctype step.  Must be ``'POINT'`` or
        ``'EXTENDED'``.

    Returns
    -------
    :obj:`dict`
        Default step parameters for the Spec2Pipeline, in the format of the
        JWST pipeline.
    """
    return {
        # Saves the _assign_wcs.fits file used by PypeIt (see
        # PYPEIT_SPEC2_PRODUCTS)
        'assign_wcs': {'save_results': True},
        'extract_2d': {'save_results': True},
        'bkg_subtract': {'skip': True},
        'imprint_subtract': {'save_results': True},
        'master_background_mos': {'skip': True},
        'srctype': {'source_type': source_type},
        'resample_spec': {'skip': True},
        'extract_1d': {'skip': True},
        # Saves the _interpolatedflat.fits file used by PypeIt (see
        # PYPEIT_SPEC2_PRODUCTS)
        'flat_field': {'save_interpolated_flat': True},
        # Forces the barshadow step to always run. Default is to apply
        # barshadow only for extended sources, which means the slit
        # won't be flat.
        'barshadow': {'source_type': 'EXTENDED'},
        # The 1/f noise is removed by clean_flicker_noise in stage 1, so
        # the same step must be skipped in stage 2 (it replaced the nsclean
        # step in jwst 3.0, and the CRDS parameters can turn it on).
        'clean_flicker_noise': {'skip': True},
    }


def filter_jwst_files(
    file_list, program=None, observation=None, visit=None, visit_group=None,
    parallel_seq=None, activity=None, exposure=None
):
    """
    Filter a list of JWST files by fields in the JWST file naming convention:
    ``jw<ppppp><ooo><vvv>_<gg><s><aa>_<eeeee>_<detector>_<prodType>.fits``.

    Files that do not follow the convention are excluded.

    Parameters
    ----------
    file_list : :obj:`list`
        List of `Path`_ objects for the JWST files.
    program : :obj:`list`, optional
        List of program ID numbers (e.g., ``['01234', '01235']``).  Matched
        against the 5-digit program field in the filename.
    observation : :obj:`list`, optional
        List of observation numbers (e.g., ``['003', '004']``).  Matched
        against the 3-digit observation field in the filename.
    visit : :obj:`list`, optional
        List of visit numbers (e.g., ``['001', '002']``).  Matched against the
        3-digit visit field in the filename.
    visit_group : :obj:`list`, optional
        List of visit group numbers (e.g., ``['01', '02']``).  Matched against
        the 2-digit visit group field in the filename.
    parallel_seq : :obj:`list`, optional
        List of parallel sequence IDs (e.g., ``['1', '2']``).  1 means prime,
        2-5 are parallel sequences.  Matched against the 1-digit sequence field
        in the filename.
    activity : :obj:`list`, optional
        List of activity numbers in base-36 (e.g., ``['01', 'a1']``).  Matched
        case-insensitively against the 2-character activity field in the
        filename.
    exposure : :obj:`list`, optional
        List of exposure numbers (e.g., ``['00001', '00002']``).  Matched
        against the 5-digit exposure field in the filename.

    Returns
    -------
    :obj:`list`
        Filtered list of `Path`_ objects.
    """
    # Match the JWST naming pattern:
    #   jw<ppppp><ooo><vvv>_<gg><s><aa>_<eeeee>_<detector>_<prodType>.fits
    pattern = re.compile(
        r'^jw(\d{5})(\d{3})(\d{3})_(\d{2})(\d)([0-9a-z]{2})_(\d{5})_', flags=re.IGNORECASE
    )
    # Zero-pad / normalize the filter values
    pid_set = None if program is None else {p.zfill(5) for p in program}
    obs_set = None if observation is None else {o.zfill(3) for o in observation}
    vis_set = None if visit is None else {v.zfill(3) for v in visit}
    vg_set = None if visit_group is None else {g.zfill(2) for g in visit_group}
    pseq_set = None if parallel_seq is None else set(parallel_seq)
    act_set = None if activity is None else {a.lower().zfill(2) for a in activity}
    exp_set = None if exposure is None else {e.zfill(5) for e in exposure}
    filtered = []
    for f in file_list:
        match = pattern.match(f.name)
        if match is None:
            # Skip files that don't match the JWST naming convention (they
            # can't be filtered)
            continue
        prog, obs, vis, vg, pseq, act, exp = match.groups()
        if pid_set is not None and prog not in pid_set:
            continue
        if obs_set is not None and obs not in obs_set:
            continue
        if vis_set is not None and vis not in vis_set:
            continue
        if vg_set is not None and vg not in vg_set:
            continue
        if pseq_set is not None and pseq not in pseq_set:
            continue
        if act_set is not None and act.lower() not in act_set:
            continue
        if exp_set is not None and exp not in exp_set:
            continue
        filtered.append(f)
    return filtered


def _deep_merge(base, override):
    """
    Recursively merge ``override`` into ``base``.  Values in ``override`` take
    precedence.

    Parameters
    ----------
    base : :obj:`dict`
        Base dictionary with default values.
    override : :obj:`dict`
        Dictionary with user-provided overrides.

    Returns
    -------
    :obj:`dict`
        Merged dictionary.
    """
    merged = base.copy()
    for key, value in override.items():
        if key in merged and isinstance(merged[key], dict) and isinstance(value, dict):
            merged[key] = _deep_merge(merged[key], value)
        else:
            merged[key] = value
    return merged


def _require_pypeit_products(params):
    """
    Make sure that the Spec2Pipeline saves the intermediate products needed by
    PypeIt.

    The parameters that save these products (see ``PYPEIT_SPEC2_PRODUCTS``)
    are set to True, also if they are missing or False in ``params`` (e.g., in
    a user configuration file), with a warning in the latter case.  A warning
    is also issued if a step that writes one of these products is skipped.

    Parameters
    ----------
    params : :obj:`dict`
        Spec2Pipeline step parameters.  Modified in place.

    Returns
    -------
    :obj:`dict`
        The modified parameters.
    """
    for step, (flag, suffix) in PYPEIT_SPEC2_PRODUCTS.items():
        step_params = params.setdefault(step, {})
        if step_params.get(flag, True) is not True:
            log.warning(
                f'The {suffix} files are needed by PypeIt: setting '
                f'{step}.{flag} = True (it was {step_params[flag]}).'
            )
        step_params[flag] = True
        if step_params.get('skip', False):
            log.warning(
                f'The {step} step is skipped, so the {suffix} files needed by '
                'PypeIt will not be produced.'
            )
    return params


def save_default_params(output_dir, source_type='EXTENDED'):
    """
    Write the default Detector1Pipeline and Spec2Pipeline step parameters (see
    :func:`default_det1_params` and :func:`default_spec2_params`) to the
    ``det1_config.json`` and ``spec2_config.json`` files, which can be edited
    and passed back to :func:`preprocess`.

    Parameters
    ----------
    output_dir : :obj:`str`, `Path`_
        Directory for the files, created if it does not exist.
    source_type : :obj:`str`, optional
        Source type for the srctype step; see :func:`default_spec2_params`.
    """
    _output_dir = Path(output_dir).resolve()
    _output_dir.mkdir(parents=True, exist_ok=True)
    for name, params, ofile in [
        ('Detector1Pipeline', default_det1_params(), _output_dir / 'det1_config.json'),
        (
            'Spec2Pipeline', default_spec2_params(source_type=source_type),
            _output_dir / 'spec2_config.json'
        )
    ]:
        ofile.write_text(json.dumps(params, indent=4))
        log.info(f'Saved default {name} parameters to {ofile}')
    log.info('Edit these files and pass them back via --det1_config and --spec2_config.')


def _pipeline_params(name, defaults, config_file, ofile):
    """
    Merge the default step parameters of a JWST pipeline with those in a user
    configuration file, and save the result.

    Parameters
    ----------
    name : :obj:`str`
        Name of the pipeline, used in the log.
    defaults : :obj:`dict`
        Default step parameters.
    config_file : :obj:`str`, `Path`_
        JSON file with the user step parameters, which override the defaults.
        If None, the defaults are used.
    ofile : `Path`_
        JSON file in which the parameters are saved.

    Returns
    -------
    :obj:`dict`
        The step parameters.
    """
    params = defaults
    if config_file is not None:
        _config_file = Path(config_file)
        if not _config_file.exists():
            raise PypeItError(f'{name} config file {_config_file} not found.')
        params = _deep_merge(params, json.loads(_config_file.read_text()))
        log.info(f'Merged user {name} parameters from {_config_file}.')
    if name == 'Spec2Pipeline':
        # The products needed by PypeIt are always saved
        params = _require_pypeit_products(params)
    log.info(f'{name} parameters: {params}')
    # Save the parameters used for this run
    ofile.write_text(json.dumps(params, indent=4))
    log.info(f'Saved {name} parameters to {ofile}')
    return params


def crds_environment(crds_path=None, crds_context=None, offline=False):
    """
    Return the CRDS environment variables to set for a run.

    Parameters
    ----------
    crds_path : :obj:`str`, optional
        Path to the CRDS cache directory (``CRDS_PATH``).  If None, the
        variable is not set.
    crds_context : :obj:`str`, optional
        CRDS context (``CRDS_CONTEXT``).  If None, the variable is not set.
    offline : :obj:`bool`, optional
        If True, CRDS only uses the local cache, which is not modified.
        Otherwise, the CRDS server is :data:`JWST_CRDS_SERVER`, unless the
        ``CRDS_SERVER_URL`` environment variable is set.

    Returns
    -------
    :obj:`dict`
        The environment variables to set, and their values.
    """
    env = {}
    if crds_path is not None:
        env['CRDS_PATH'] = crds_path
    if crds_context is not None:
        env['CRDS_CONTEXT'] = crds_context
    if offline:
        env['CRDS_SERVER_URL'] = CRDS_SERVERLESS
        env['CRDS_READONLY_CACHE'] = '1'
    elif 'CRDS_SERVER_URL' not in os.environ:
        # Without CRDS_SERVER_URL, recent versions of CRDS only use the local
        # cache
        env['CRDS_SERVER_URL'] = JWST_CRDS_SERVER
    return env


@contextlib.contextmanager
def set_environment(variables):
    """
    Set environment variables within the context manager, and restore their
    previous values (or unset them) on exit.

    Parameters
    ----------
    variables : :obj:`dict`
        The environment variables to set, and their values.
    """
    previous = {key: os.environ.get(key) for key in variables}
    os.environ.update(variables)
    try:
        yield
    finally:
        for key, value in previous.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


def resolve_crds_context(offline):
    """
    Configure CRDS and return the CRDS context it uses, given the current CRDS
    environment variables.

    Parameters
    ----------
    offline : :obj:`bool`
        If True, CRDS only uses the local cache, and the function checks that
        the cache contains the context.

    Returns
    -------
    :obj:`str`
        The name of the CRDS context (e.g., ``jwst_1584.pmap``).

    Raises
    ------
    RuntimeError
        Raised if CRDS cannot be configured or, if ``offline`` is True, if the
        context is not in the local cache.
    """
    # Imported here, after the CRDS environment variables are set
    from crds.core import config, heavy_client
    try:
        context = heavy_client.get_processing_mode('jwst')[1]
    except SystemExit as e:
        # CRDS logs an error and exits if it cannot load its configuration
        raise RuntimeError(
            'CRDS could not load its configuration (see the CRDS error '
            'above)'
        ) from e
    except Exception as e:
        raise RuntimeError(f'CRDS could not be configured: {e}') from e
    if offline and not Path(config.locate_mapping(context)).is_file():
        raise RuntimeError(f'CRDS context {context} not found in the local CRDS cache')
    return context


def _check_crds(crds_env, crds_context, offline):
    """
    Check the CRDS setup of a run, and report it in the log.

    Parameters
    ----------
    crds_env : :obj:`dict`
        The CRDS environment variables set for the run; see
        :func:`crds_environment`.
    crds_context : :obj:`str`
        The CRDS context requested for the run, or None.
    offline : :obj:`bool`
        Whether CRDS only uses the local cache.

    Raises
    ------
    PypeItError
        Raised if the CRDS cache is not set or CRDS cannot be configured.
    """
    if 'CRDS_PATH' not in os.environ:
        raise PypeItError(
            'CRDS_PATH environment variable is not set and --crds_path was not '
            'provided. Please set one of them.'
        )
    log.info(f"CRDS cache: {os.environ['CRDS_PATH']}")
    if offline:
        log.info('CRDS server: none; only the local CRDS cache is used (read-only)')
    else:
        log.info(
            f"CRDS server: {os.environ['CRDS_SERVER_URL']}"
            + (
                ' (default)' if 'CRDS_SERVER_URL' in crds_env
                else ' (from the CRDS_SERVER_URL environment variable)'
            )
        )
    try:
        context = resolve_crds_context(offline)
    except RuntimeError as e:
        if offline:
            raise PypeItError(
                f'{e}.  With --crds_offline, the local CRDS cache '
                f"({os.environ['CRDS_PATH']}) must contain the CRDS "
                'configuration and the files of the CRDS context used; check '
                '--crds_path and --crds_context, or run without --crds_offline '
                'to download the missing files.'
            ) from e
        raise PypeItError(
            f"{e}.  Check that the CRDS server ({os.environ['CRDS_SERVER_URL']}) "
            'is reachable, or use --crds_offline with a local CRDS cache that '
            'contains all the needed files.'
        ) from e
    if crds_context is not None:
        source = '--crds_context'
    elif 'CRDS_CONTEXT' in os.environ:
        source = 'the CRDS_CONTEXT environment variable'
    elif offline:
        source = 'the local CRDS cache'
    else:
        source = 'the CRDS default, i.e., the context matching the installed JWST pipeline'
    log.info(f'CRDS context: {context} (from {source})')


def preprocess(
    raw_dir, output_dir='jwst_output', crds_path=None, crds_context=None, crds_offline=False,
    filters=None, list_only=False, source_type='EXTENDED', det1_config=None,
    spec2_config=None, overwrite_stage1=False, overwrite_stage2=False
):
    """
    Run the JWST Detector1Pipeline (Stage 1) and Spec2Pipeline (Stage 2) on the
    uncalibrated JWST files of a directory, to produce the files reduced by
    PypeIt.

    The CRDS environment variables (see :func:`crds_environment`) are set only
    for the duration of the run.

    Parameters
    ----------
    raw_dir : :obj:`str`, `Path`_
        Directory with the uncalibrated JWST files (``*_uncal.fits``).
    output_dir : :obj:`str`, `Path`_, optional
        Directory for the JWST pipeline output files, created if it does not
        exist.
    crds_path : :obj:`str`, optional
        Path to the CRDS cache directory; see :func:`crds_environment`.  If
        None, the ``CRDS_PATH`` environment variable must be set.
    crds_context : :obj:`str`, optional
        CRDS context; see :func:`crds_environment`.
    crds_offline : :obj:`bool`, optional
        Use only the local CRDS cache; see :func:`crds_environment`.
    filters : :obj:`dict`, optional
        Keyword arguments of :func:`filter_jwst_files` used to select the files
        to process.  If None, all the files are processed.
    list_only : :obj:`bool`, optional
        Only list the files that would be processed.
    source_type : :obj:`str`, optional
        Source type for the srctype step; see :func:`default_spec2_params`.
    det1_config : :obj:`str`, `Path`_, optional
        JSON file with Detector1Pipeline step parameters, which override the
        defaults (see :func:`default_det1_params`).
    spec2_config : :obj:`str`, `Path`_, optional
        JSON file with Spec2Pipeline step parameters, which override the
        defaults (see :func:`default_spec2_params`), except that the products
        needed by PypeIt are always saved.
    overwrite_stage1 : :obj:`bool`, optional
        Run Stage 1 also for the files that already have a ``_rate.fits`` file
        in the output directory.
    overwrite_stage2 : :obj:`bool`, optional
        Run Stage 2 also for the files that already have a ``_cal.fits`` file
        in the output directory.
    """
    crds_env = crds_environment(
        crds_path=crds_path, crds_context=crds_context, offline=crds_offline
    )
    with set_environment(crds_env):
        _check_crds(crds_env, crds_context, crds_offline)

        # Import the JWST pipeline after setting up CRDS
        from jwst.pipeline import Detector1Pipeline
        from jwst.pipeline import Spec2Pipeline

        _raw_dir = Path(raw_dir).resolve()
        if not _raw_dir.exists():
            raise PypeItError(
                f'Raw directory {_raw_dir} does not exist. Please download the '
                'raw data first.'
            )
        _output_dir = Path(output_dir).resolve()
        _output_dir.mkdir(parents=True, exist_ok=True)

        # The uncalibrated files to process
        uncal_list = sorted(_raw_dir.glob('*_uncal.fits'))
        if len(uncal_list) == 0:
            raise PypeItError(f'No uncalibrated files (*_uncal.fits) found in {_raw_dir}.')
        if filters is not None:
            uncal_list = filter_jwst_files(uncal_list, **filters)
            if len(uncal_list) == 0:
                raise PypeItError('No uncalibrated files match the specified filters.')
        log.info(f'Found {len(uncal_list)} uncalibrated files to process.')
        if list_only:
            log.info('Files to be processed:')
            for f in uncal_list:
                log.info(f'  {f.name}')
            return

        # Stage 1: Detector1Pipeline on each uncalibrated file
        det1_params = _pipeline_params(
            'Detector1Pipeline', default_det1_params(), det1_config,
            _output_dir / 'det1_config.json'
        )
        for uncal_file in uncal_list:
            rate_file = _output_dir / uncal_file.name.replace('_uncal.fits', '_rate.fits')
            if rate_file.exists() and not overwrite_stage1:
                log.info(
                    f'Stage 1 output {rate_file} already exists. Skipping stage 1 '
                    'processing.'
                )
                continue
            log.info(f'Running Detector1Pipeline on {uncal_file}')
            Detector1Pipeline.call(
                str(uncal_file), save_results=True, output_dir=str(_output_dir), steps=det1_params
            )

        # Stage 2: Spec2Pipeline on each rate file
        spec2_params = _pipeline_params(
            'Spec2Pipeline', default_spec2_params(source_type=source_type), spec2_config,
            _output_dir / 'spec2_config.json'
        )
        rate_list = sorted(_output_dir.glob('*_rate.fits'))
        if len(rate_list) == 0:
            raise PypeItError(f'No rate files (*_rate.fits) found in {_output_dir}.')
        if filters is not None:
            rate_list = filter_jwst_files(rate_list, **filters)
            if len(rate_list) == 0:
                raise PypeItError('No rate files match the specified filters.')
        log.info(f'Found {len(rate_list)} rate files for Stage 2 processing.')
        for rate_file in rate_list:
            # The cal file is the last Stage 2 product used by PypeIt, so stage
            # 2 is skipped only if it completed for this file
            cal_file = _output_dir / rate_file.name.replace('_rate.fits', '_cal.fits')
            if cal_file.exists() and not overwrite_stage2:
                log.info(
                    f'Stage 2 output {cal_file} already exists. Skipping stage 2 '
                    'processing.'
                )
                continue
            log.info(f'Running Spec2Pipeline on {rate_file}')
            Spec2Pipeline.call(
                rate_file, save_results=True, output_dir=str(_output_dir), steps=spec2_params,
                input_dir=str(_raw_dir)
            )
