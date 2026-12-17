"""
Record the software environment PypeIt runs in.

Two levels of detail are recorded, so that a reduction can be matched to the
software that produced it:

- **The explicit dependencies** (:func:`explicit_dependencies`): the Python
  version, the platform, PypeIt's version, and the installed version of each
  dependency declared in PypeIt's ``pyproject.toml``.  Every script logs them
  once, when it starts, as a single line (:func:`dependencies_line`) that
  begins with :data:`DEPENDENCIES_MARKER` and ends with the dependencies as
  JSON.
- **The full environment** (:func:`full_environment`): every package installed
  in the Python environment, with its version, plus the source and commit of
  any editable or direct-from-git install.  A script that writes a log file
  writes it next to that file, as ``<log file stem>.env.json``
  (:func:`environment_file`); it never goes in the log.

The declared dependencies are read from PypeIt's installed metadata, which is
generated from ``pyproject.toml``, because a regular install doesn't include
``pyproject.toml`` itself.  The formats are documented in
:ref:`environment-recording`, so that other tools, such as the ``PypeIt-test``
harness, can rely on them.
"""
import datetime
from importlib import metadata
import json
from pathlib import Path
import platform
import sys

from packaging.requirements import Requirement
from packaging.utils import canonicalize_name

import pypeit

DEPENDENCIES_MARKER = 'PYPEIT_DEPENDENCIES v1'
"""
The start of the log line with the explicit dependencies.  The version number
changes only if the format of the JSON that follows changes in a way that
breaks a reader.
"""


def _installed_version(name):
    """
    Return the installed version of a distribution, or None if it isn't
    installed.
    """
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return None


def _requirement_groups(requirement, groups):
    """
    Return the optional groups that declare a requirement.

    Parameters
    ----------
    requirement : :class:`packaging.requirements.Requirement`
        The requirement.
    groups : list of str
        PypeIt's optional groups (its ``Provides-Extra`` metadata).

    Returns
    -------
    list of str or None
        The sorted groups whose marker the requirement satisfies; an empty list
        for a core requirement that applies to this platform; None for a
        requirement that applies neither to this platform nor to any group.
    """
    if requirement.marker is None:
        return []
    if requirement.marker.evaluate({'extra': ''}):
        return []
    matched = sorted(g for g in groups if requirement.marker.evaluate({'extra': g}))
    return None if len(matched) == 0 else matched


def explicit_dependencies():
    """
    Return the explicit dependencies: the Python version, the platform,
    PypeIt's version, and the installed version of each declared dependency.

    Returns
    -------
    dict
        ``python``, ``platform`` and ``pypeit`` (strings); ``dependencies``,
        which maps each core dependency to its installed version, or None if it
        isn't installed; and ``optional``, which maps each installed dependency
        of the optional groups to its ``version`` and the sorted ``groups``
        that declare it.  A package that is both a core and an optional
        dependency is listed only as a core one.
    """
    dist = metadata.distribution('pypeit')
    groups = dist.metadata.get_all('Provides-Extra')
    groups = [] if groups is None else groups
    requires = [] if dist.requires is None else dist.requires
    core = {}
    optional = {}
    for text in requires:
        requirement = Requirement(text)
        matched = _requirement_groups(requirement, groups)
        if matched is None:
            continue
        if len(matched) == 0:
            core[requirement.name] = _installed_version(requirement.name)
            continue
        entry = optional.setdefault(requirement.name, {'version': None, 'groups': []})
        entry['groups'] = sorted(set(entry['groups']) | set(matched))
    core_names = {canonicalize_name(name) for name in core}
    installed = {}
    for name, entry in optional.items():
        if canonicalize_name(name) in core_names:
            continue
        version = _installed_version(name)
        if version is not None:
            installed[name] = {'version': version, 'groups': entry['groups']}
    return {
        'python': platform.python_version(), 'platform': platform.platform(),
        'pypeit': pypeit.__version__, 'dependencies': core,
        'optional': dict(sorted(installed.items(), key=lambda item: item[0].lower()))
    }


def dependencies_line(dependencies=None):
    """
    Return the log line with the explicit dependencies.

    Parameters
    ----------
    dependencies : dict, optional
        The dependencies, as returned by :func:`explicit_dependencies`;
        collected if None.

    Returns
    -------
    str
        :data:`DEPENDENCIES_MARKER`, a space, and the dependencies as JSON on
        one line.
    """
    dependencies = explicit_dependencies() if dependencies is None else dependencies
    return f'{DEPENDENCIES_MARKER} {json.dumps(dependencies)}'


def parse_dependencies_line(line):
    """
    Read the explicit dependencies from a log line.

    The marker may be preceded by anything, e.g. the logger's level and
    location.

    Parameters
    ----------
    line : str
        The line.

    Returns
    -------
    dict or None
        The dependencies, or None if the line doesn't hold them.
    """
    start = line.find(DEPENDENCIES_MARKER)
    if start < 0:
        return None
    try:
        return json.loads(line[start + len(DEPENDENCIES_MARKER):])
    except json.JSONDecodeError:
        return None


def _package(dist):
    """
    Describe one installed distribution, for :func:`full_environment`.
    """
    package = {'name': dist.metadata['Name'], 'version': dist.version}
    text = dist.read_text('direct_url.json')
    if text is None:
        return package
    try:
        direct = json.loads(text)
    except json.JSONDecodeError:
        return package
    package['url'] = direct.get('url')
    if 'vcs_info' in direct:
        package['vcs'] = direct['vcs_info'].get('vcs')
        package['commit'] = direct['vcs_info'].get('commit_id')
    if direct.get('dir_info', {}).get('editable', False) is True:
        package['editable'] = True
    return package


def full_environment():
    """
    Return the full software environment.

    Returns
    -------
    dict
        ``format`` (1), ``created`` (an ISO time, UTC), ``python``,
        ``platform``, ``executable`` (:data:`sys.executable`), ``pypeit``,
        ``dependencies`` and ``optional`` (as in
        :func:`explicit_dependencies`), and ``packages``: every installed
        distribution, sorted by name, each with its ``name`` and ``version``
        and, for an install from a URL or a local directory, its ``url``, its
        ``vcs`` and ``commit`` for an install from version control, and
        ``editable`` (True) for an editable install.  A distribution found more
        than once on the path is listed once, as Python imports it.
    """
    explicit = explicit_dependencies()
    packages = {}
    for dist in metadata.distributions():
        name = dist.metadata['Name']
        if name is None:
            continue
        packages.setdefault(canonicalize_name(name), _package(dist))
    return {
        'format': 1, 'created': datetime.datetime.now(datetime.UTC).isoformat(),
        'python': explicit['python'], 'platform': explicit['platform'],
        'executable': sys.executable, 'pypeit': explicit['pypeit'],
        'dependencies': explicit['dependencies'], 'optional': explicit['optional'],
        'packages': [packages[key] for key in sorted(packages)]
    }


def environment_file(log_file):
    """
    Return the name of the environment file written with a log file.

    Parameters
    ----------
    log_file : str or :class:`pathlib.Path`
        The log file.

    Returns
    -------
    :class:`pathlib.Path`
        ``<log file stem>.env.json``, in the log file's directory.
    """
    log_file = Path(log_file)
    return log_file.with_name(f'{log_file.stem}.env.json')


def write_environment_file(path, environment=None):
    """
    Write the full environment to a JSON file.

    Parameters
    ----------
    path : str or :class:`pathlib.Path`
        The file; it is overwritten if it exists.
    environment : dict, optional
        The environment, as returned by :func:`full_environment`; collected if
        None.
    """
    environment = full_environment() if environment is None else environment
    Path(path).write_text(json.dumps(environment, indent=2) + '\n')
