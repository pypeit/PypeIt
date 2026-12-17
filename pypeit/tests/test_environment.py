"""
Tests of the recording of the software environment (:mod:`pypeit.pkg.environment`).
"""
from importlib import metadata
import json
import sys

import pypeit
from pypeit import log
from pypeit.pkg import environment
from pypeit.scripts import scriptbase
from pypeit.scripts import version


class FakeMetadata:
    """
    The parts of a distribution's metadata that the module reads.
    """

    def __init__(self, name, extras=None):
        self.name = name
        self.extras = extras

    def __getitem__(self, key):
        return self.name if key == 'Name' else None

    def get_all(self, key):
        return self.extras if key == 'Provides-Extra' else None


class FakeDistribution:
    """
    A stand-in for :class:`importlib.metadata.Distribution`.
    """

    def __init__(self, name, version='1.0', requires=None, extras=None, direct_url=None):
        self.metadata = FakeMetadata(name, extras=extras)
        self.version = version
        self.requires = requires
        self.direct_url = direct_url

    def read_text(self, filename):
        if filename != 'direct_url.json' or self.direct_url is None:
            return None
        return json.dumps(self.direct_url)


def _fake_pypeit(monkeypatch, requires, extras, installed):
    """
    Make PypeIt's metadata declare ``requires``, with optional groups ``extras``, and
    make only the packages in ``installed`` (name to version) appear installed.
    """
    dist = FakeDistribution('pypeit', requires=requires, extras=extras)
    monkeypatch.setattr(metadata, 'distribution', lambda name: dist)

    def fake_version(name):
        if name not in installed:
            raise metadata.PackageNotFoundError(name)
        return installed[name]

    monkeypatch.setattr(metadata, 'version', fake_version)


def test_explicit_dependencies_installed():
    deps = environment.explicit_dependencies()
    assert deps['pypeit'] == pypeit.__version__, 'the PypeIt version should be recorded'
    assert deps['python'] == '.'.join(str(v) for v in sys.version_info[:3]), (
        'the Python version should be recorded'
    )
    assert len(deps['dependencies']) == 19, 'every core dependency should be listed'
    assert deps['dependencies']['numpy'] == metadata.version('numpy'), (
        'each core dependency should have its installed version'
    )
    for name, entry in deps['optional'].items():
        assert len(entry['groups']) > 0 and entry['version'] is not None, (
            f'{name}: an optional dependency should be listed with its groups only if installed'
        )


def test_explicit_dependencies_groups(monkeypatch):
    requires = [
        'numpy>=2', 'missingcore', 'specutils>=2.0; extra == "specutils"',
        'specutils; extra == "dev"', 'pytest; extra == "test"', 'notinstalled; extra == "dev"',
        'numpy; extra == "dev"', 'winonly; sys_platform == "nonexistent"'
    ]
    _fake_pypeit(
        monkeypatch, requires, ['specutils', 'test', 'dev'],
        {'numpy': '2.4.1', 'specutils': '2.5.0', 'pytest': '9.1.1', 'winonly': '1.0'}
    )
    deps = environment.explicit_dependencies()
    assert deps['dependencies'] == {'numpy': '2.4.1', 'missingcore': None}, (
        'every core dependency should be listed, with None if it is not installed; one for '
        'another platform should be left out'
    )
    assert deps['optional'] == {
        'pytest': {'version': '9.1.1', 'groups': ['test']},
        'specutils': {'version': '2.5.0', 'groups': ['dev', 'specutils']}
    }, (
        'installed optional dependencies should be listed once, with every group that '
        'declares them; core dependencies and uninstalled ones should not'
    )


def test_dependencies_line_round_trip():
    deps = environment.explicit_dependencies()
    line = environment.dependencies_line(deps)
    assert line.startswith(environment.DEPENDENCIES_MARKER + ' {'), (
        'the line should start with the marker, followed by the JSON'
    )
    assert '\n' not in line, 'the dependencies should be logged on one line'
    logged = f'[INFO]    :: scriptbase.py 270 record_environment() - {line}'
    assert environment.parse_dependencies_line(logged) == deps, (
        'the dependencies should be read back from a logged line'
    )
    assert environment.parse_dependencies_line('[INFO] - something else') is None, (
        'a line without the marker should give None'
    )
    bad = environment.DEPENDENCIES_MARKER + ' {bad'
    assert environment.parse_dependencies_line(bad) is None, (
        'a line with unreadable JSON should give None'
    )


def test_full_environment(monkeypatch):
    dists = [
        FakeDistribution('Zeta', '2.0'),
        FakeDistribution('alpha', '1.0', direct_url={
            'url': 'https://github.com/x/alpha.git',
            'vcs_info': {'vcs': 'git', 'commit_id': 'abc123'}
        }),
        FakeDistribution('local-pkg', '0.1', direct_url={
            'url': 'file:///src/local-pkg', 'dir_info': {'editable': True}
        }),
        FakeDistribution('Zeta', '1.0'),
    ]
    monkeypatch.setattr(metadata, 'distributions', lambda: iter(dists))
    env = environment.full_environment()
    assert env['format'] == 1 and env['executable'] == sys.executable, (
        'the file format and the Python executable should be recorded'
    )
    assert env['packages'] == [
        {'name': 'alpha', 'version': '1.0', 'url': 'https://github.com/x/alpha.git',
         'vcs': 'git', 'commit': 'abc123'},
        {'name': 'local-pkg', 'version': '0.1', 'url': 'file:///src/local-pkg',
         'editable': True},
        {'name': 'Zeta', 'version': '2.0'},
    ], (
        'every distribution should be listed once, sorted by name, with the source of a git '
        'or editable install'
    )


def test_write_environment_file(tmp_path):
    assert environment.environment_file(tmp_path / 'run.log') == tmp_path / 'run.env.json', (
        'the environment file should be named after the log file'
    )
    path = tmp_path / 'env.json'
    environment.write_environment_file(path)
    env = json.loads(path.read_text())
    names = {p['name'].lower() for p in env['packages']}
    assert 'numpy' in names and 'astropy' in names, 'the installed packages should be listed'
    assert env['pypeit'] == pypeit.__version__, 'the PypeIt version should be recorded'


def test_init_log_records_the_environment(tmp_path):
    log_file = tmp_path / 'script.log'
    args = scriptbase.ScriptBase.get_parser().parse_args(['--log_file', str(log_file)])
    try:
        scriptbase.ScriptBase.init_log(args)
        log.close_file()
    finally:
        log.init()
    lines = [line for line in log_file.read_text().splitlines()
             if environment.DEPENDENCIES_MARKER in line]
    assert len(lines) == 1, 'the dependencies should be logged once'
    assert environment.parse_dependencies_line(lines[0])['pypeit'] == pypeit.__version__, (
        'the logged line should hold the dependencies'
    )
    env_file = tmp_path / 'script.env.json'
    assert env_file.is_file(), 'the environment file should be written next to the log file'
    assert len(json.loads(env_file.read_text())['packages']) > 0, (
        'the environment file should list the installed packages'
    )


def test_init_log_without_a_log_file(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    args = scriptbase.ScriptBase.get_parser().parse_args([])
    try:
        scriptbase.ScriptBase.init_log(args)
    finally:
        log.init()
    assert list(tmp_path.iterdir()) == [], 'without a log file, no environment file is written'


def test_recording_never_stops_a_script(tmp_path, monkeypatch):
    def fail():
        raise RuntimeError('broken metadata')

    monkeypatch.setattr(environment, 'full_environment', fail)
    log_file = tmp_path / 'script.log'
    try:
        log.init(log_file=log_file)
        scriptbase.ScriptBase.record_environment(log_file)
        log.close_file()
    finally:
        log.init()
    text = log_file.read_text()
    assert 'Could not write the environment file' in text and 'broken metadata' in text, (
        'a failure to record the environment should be logged as a warning'
    )
    assert environment.DEPENDENCIES_MARKER in text, (
        'the dependencies should still be logged'
    )

    monkeypatch.setattr(environment, 'explicit_dependencies', fail)
    try:
        scriptbase.ScriptBase.record_environment(None)
    finally:
        log.init()


def test_version_options(tmp_path, capsys):
    env_file = tmp_path / 'env.json'
    args = version.Version.parse_args(['--dependencies', '--environment', str(env_file)])
    version.Version.main(args)
    out = capsys.readouterr().out
    assert pypeit.__version__ in out, 'the version should be printed'
    assert '"dependencies"' in out, '--dependencies should print the dependencies'
    assert env_file.is_file(), '--environment should write the environment file'
