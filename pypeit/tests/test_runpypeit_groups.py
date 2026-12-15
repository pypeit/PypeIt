"""Calibration-group selection in run_pypeit."""

import shutil

import numpy as np
import pytest

from pypeit import PypeItError, dataPaths
from pypeit import calibrations
from pypeit import outputfiles
from pypeit import pypeit
from pypeit import qaWriter
from pypeit.scripts.run_pypeit import RunPypeIt
from pypeit.metadata import PypeItMetaData
from pypeit.spectrographs.util import load_spectrograph
from pypeit.tests import tstutils


@pytest.mark.parametrize('calib_only', [True, False])
@pytest.mark.parametrize('option', ['--calib_groups', '-g'])
@pytest.mark.parametrize(
    'selection,expected',
    [(None, None), ('20', [20]), ('8:11', [8, 9, 10]), ('10,8:10,9,13', [8, 9, 10, 13])]
)
def test_calib_groups_execution(monkeypatch, calib_only, option, selection, expected):
    arguments = ['test.pypeit']
    if calib_only:
        arguments.append('-c')
    if selection is not None:
        arguments.extend([option, selection])
    args = RunPypeIt.parse_args(arguments)
    assert args.calib_groups == selection, 'Argument parsing should retain the raw selection.'

    runner = object.__new__(pypeit.PypeIt)
    calls = []
    constructor_arguments = {}

    def record_constructor(pypeit_file, **kwargs):
        constructor_arguments.update(kwargs)
        return runner

    monkeypatch.setattr(pypeit.PypeIt, 'calib_all', lambda self: calls.append('calib'))
    monkeypatch.setattr(pypeit.PypeIt, 'reduce_all', lambda self: calls.append('reduce'))
    monkeypatch.setattr(pypeit.PypeIt, 'build_qa', lambda self: calls.append('qa'))
    monkeypatch.setattr(pypeit, 'PypeIt', record_constructor)
    monkeypatch.setattr(RunPypeIt, 'init_log', lambda args: None)
    monkeypatch.setattr(qaWriter, 'flush', lambda: None)

    assert RunPypeIt.main(args) == 0, 'Both reduction modes should complete successfully.'
    assert constructor_arguments['calib_groups'] == expected, \
        'Execution should expand the selection before constructing the pipeline.'
    assert calls == ['calib' if calib_only else 'reduce', 'qa'], \
        'Execution should run the requested reduction mode and build QA.'


def test_calib_groups_rejects_hyphenated_option():
    with pytest.raises(SystemExit):
        RunPypeIt.parse_args(['test.pypeit', '--calib-groups', '20'])


@pytest.mark.parametrize(
    'selection', ['', '8-10', '10:8', '8:8', '8:', ':10', '8,,10', '-1', 'None', 'all']
)
def test_calib_groups_execution_rejects_invalid(monkeypatch, selection):
    args = RunPypeIt.parse_args(['test.pypeit', '--calib_groups', selection])
    monkeypatch.setattr(
        pypeit, 'PypeIt',
        lambda *args, **kwargs: pytest.fail('Invalid selections must fail before pipeline creation.')
    )
    with pytest.raises(PypeItError, match='calibration group'):
        RunPypeIt.main(args)


def test_select_calib_groups():
    available = [0, 8, 9, 10, 13]
    assert pypeit.PypeIt.select_calib_groups(available, None) == available, \
        'Omitting the selection should retain all available groups.'
    assert pypeit.PypeIt.select_calib_groups(available, [10, 8, 9]) == [8, 9, 10], \
        'Selected groups should follow the metadata order.'
    with pytest.raises(PypeItError, match='11.*Available groups'):
        pypeit.PypeIt.select_calib_groups(available, [8, 11])


def test_selected_groups_used_by_both_reduction_modes(monkeypatch, tmp_path):
    runner = object.__new__(pypeit.PypeIt)
    runner.calib_groups = [8, 9, 10]
    runner.fitstbl = tstutils.dummy_fitstbl(notype=True)
    runner.fitstbl['calib'] = np.array(
        ['0,8,9,10'] * 4 + ['0', '8', '9', '10', '0', '0'], dtype=object
    )
    runner.fitstbl.finalize_usr_build(None, 'A')
    runner.spectrograph = load_spectrograph('shane_kast_blue')
    runner.par = runner.spectrograph.default_pypeit_par()
    runner.par['rdx']['detnum'] = 1
    runner.calibrations_path = tmp_path
    runner.run_state = None
    runner.show = False
    runner.overwrite = False
    runner.reuse_calibs = True
    monkeypatch.setattr(pypeit.qaWriter, 'flush', lambda: None)

    calibration_calls = []

    def record_calibration(spectrograph, fitstbl, par, det, calib_ID, calib_path, **kwargs):
        calibration_calls.append((calib_ID, det))

    monkeypatch.setattr(pypeit.pypeit_steps, 'calib_one', record_calibration)
    runner.calib_all()
    assert calibration_calls == [(8, 1), (9, 1), (10, 1)], \
        'Calibration-only runs should process only selected groups on the requested detector.'

    reduction_calls = []

    def record_reduction(spectrograph, par, fitstbl, calib_ID, calib_path, **kwargs):
        reduction_calls.append(
            (calib_ID, kwargs['reduce_standard'], kwargs.get('standard_groups'))
        )

    monkeypatch.setattr(pypeit, 'reduce_calibID', record_reduction)
    runner.reduce_all()
    assert reduction_calls == [
        (8, True, None), (9, True, None), (10, True, None),
        (8, False, [8, 9, 10]), (9, False, [8, 9, 10]), (10, False, [8, 9, 10])
    ], 'Full reductions should run selected standards first and scope science trace selection.'


@pytest.fixture
def kast_group_metadata(tmp_path):
    files = [
        dataPaths.tests.get_file_path(name)
        for name in ['b1.fits.gz', 'b11.fits.gz', 'b21.fits.gz', 'b24.fits.gz', 'b27.fits.gz']
    ]
    # A second science exposure lets preflight encounter an incomplete group.
    science8 = tmp_path / 'science8.fits.gz'
    shutil.copyfile(files[-1], science8)
    spec = load_spectrograph('shane_kast_blue')
    metadata = PypeItMetaData(spec, spec.default_pypeit_par(), files=files + [science8])
    groups = {
        'b1.fits.gz': '9', 'b11.fits.gz': '8,9', 'b21.fits.gz': '8,9',
        'b24.fits.gz': '8', 'b27.fits.gz': '9', 'science8.fits.gz': '8'
    }
    metadata['calib'] = np.array([groups[name] for name in metadata['filename']], dtype=object)
    metadata.finalize_usr_build(None, 'A')
    return metadata


@pytest.mark.remote_data
def test_standard_trace_stays_within_selected_groups(kast_group_metadata):
    fitstbl = kast_group_metadata
    standards = fitstbl.find_frames('standard', index=True)
    assert len(standards) == 1, 'The real Kast headers should identify one standard.'
    assert np.array_equal(fitstbl.standard_frames_in_groups(), standards), \
        'Without selection all standards should remain eligible.'
    assert fitstbl.standard_frames_in_groups(calib_groups=[9]).size == 0, \
        'Science-only group 9 should not use the group 8 standard.'
    assert np.array_equal(
        fitstbl.standard_frames_in_groups(calib_groups=[8, 9]), standards
    ), 'Selecting the standard group should retain its trace candidate.'
    assert fitstbl.standard_frames_in_groups(calib_groups=[]).size == 0, \
        'An empty group selection should return no standard frames.'
    assert np.array_equal(
        fitstbl.standard_frames_in_groups(calib_groups=[8, 8]), standards
    ), 'Repeated group IDs should not duplicate standard frame indices.'
    assert pypeit.PypeIt.select_calib_groups(fitstbl.calib_groups, [9]) == [9], \
        'Selection should accept integer calibration IDs from real metadata.'
    shared = fitstbl.find_frames('pixelflat')
    assert np.all(fitstbl.find_calib_group(8)[shared] & fitstbl.find_calib_group(9)[shared]), \
        'Shared flats should remain available to both calibration groups.'
    par = {'reduce': {'findobj': {'std_spec1d': None, 'use_std_trace': True}}}
    assert outputfiles.get_std_outfile(
        fitstbl, par, fitstbl.standard_frames_in_groups(calib_groups=[9])
    ) is None, 'A science-only selection should proceed without a standard trace.'


@pytest.mark.remote_data
def test_preflight_checks_only_selected_groups(kast_group_metadata):
    fitstbl = kast_group_metadata
    par = {'scienceframe': {'process': {
        key: False
        for key in ('use_biasimage', 'use_darkimage', 'use_pixelflat', 'use_illumflat')
    }}}
    assert calibrations.check_for_calibs(par, fitstbl, calib_groups=[9]), \
        'The complete selected group should pass despite an incomplete unselected group.'
    with pytest.raises(PypeItError, match='No frames of type=arc'):
        calibrations.check_for_calibs(par, fitstbl)


def test_explicit_standard_trace_with_selected_groups(tmp_path):
    standard = tmp_path / 'standard.fits'
    standard.touch()
    par = {'reduce': {'findobj': {'std_spec1d': str(standard), 'use_std_trace': True}}}
    assert outputfiles.get_std_outfile(None, par, []) == str(standard), \
        'An explicit standard spectrum should remain usable without selected standards.'
