"""Calibration-group selection in run_pypeit."""

from unittest.mock import MagicMock, Mock

import numpy as np
import pytest

from pypeit import PypeItError
from pypeit import calibrations
from pypeit import outputfiles
from pypeit import pypeit
from pypeit.scripts.run_pypeit import RunPypeIt


@pytest.mark.parametrize(
    'selection,expected',
    [('20', [20]), ('8-10', [8, 9, 10]), ('10,8-9,9,13', [8, 9, 10, 13])]
)
def test_calib_groups_argument(selection, expected):
    args = RunPypeIt.parse_args(['test.pypeit', '-c', '--calib_groups', selection])
    assert args.calib_groups == expected, \
        'IDs and inclusive ranges should expand into sorted unique group IDs.'


def test_calib_groups_argument_alias():
    args = RunPypeIt.parse_args(['test.pypeit', '--calib-groups', '20'])
    assert args.calib_groups == [20], \
        'The hyphenated option should select the requested group.'


@pytest.mark.parametrize('selection', ['', '8-', '10-8', '8:10', '8,,10', '-1'])
def test_calib_groups_argument_rejects_invalid(selection):
    with pytest.raises(SystemExit):
        RunPypeIt.parse_args(['test.pypeit', '--calib_groups', selection])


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
    runner.fitstbl = Mock()
    runner.fitstbl.find_calib_group.return_value = [True]
    runner.spectrograph = Mock()
    runner.spectrograph.select_detectors.return_value = [2]
    runner.par = {'rdx': {'detnum': 2, 'slitspatnum': None}}
    runner.calibrations_path = tmp_path
    runner.run_state = Mock()
    runner.show = False
    runner.overwrite = False
    runner.reuse_calibs = True
    runner.print_end_time = Mock()
    monkeypatch.setattr(pypeit.qaWriter, 'flush', Mock())

    calib_one = Mock()
    monkeypatch.setattr(pypeit.pypeit_steps, 'calib_one', calib_one)
    runner.calib_all()
    assert [call.args[4] for call in calib_one.call_args_list] == [8, 9, 10], \
        'Calibration-only runs should process only selected groups.'

    runner.par = Mock()
    reduce_calibID = Mock()
    monkeypatch.setattr(pypeit, 'reduce_calibID', reduce_calibID)
    runner.reduce_all()
    assert [call.args[3] for call in reduce_calibID.call_args_list] == [
        8, 9, 10, 8, 9, 10
    ], \
        'Full reductions should process selected standards before selected science.'
    assert all(
        call.kwargs['standard_groups'] == [8, 9, 10]
        for call in reduce_calibID.call_args_list[3:]
    ), \
        'Science passes should restrict standard traces to selected groups.'


def test_standard_trace_stays_within_selected_groups():
    fitstbl = MagicMock()
    fitstbl.__len__.return_value = 2
    fitstbl.find_frames.return_value = np.array([True, False])
    fitstbl.find_calib_group.side_effect = lambda group: np.array(
        [group == 0, group == 20]
    )

    assert pypeit.standard_frames_in_groups(fitstbl).tolist() == [0], \
        'Without selection all standards should remain eligible.'
    assert pypeit.standard_frames_in_groups(fitstbl, calib_groups=[20]).tolist() == [], \
        'Unselected groups should not supply a standard trace.'
    assert pypeit.standard_frames_in_groups(fitstbl, calib_groups=[0, 20]).tolist() == [0], \
        'Standards in selected groups should remain eligible.'
    par = {'reduce': {'findobj': {'std_spec1d': None, 'use_std_trace': True}}}
    assert outputfiles.get_std_outfile(
        fitstbl, par, pypeit.standard_frames_in_groups(fitstbl, calib_groups=[20])
    ) is None, \
        'A selection without standards should allow reduction without a standard trace.'


def test_preflight_checks_only_selected_groups():
    fitstbl = MagicMock()
    fitstbl.__len__.return_value = 2
    fitstbl.calib_groups = [8, 9]
    fitstbl.find_calib_group.side_effect = lambda group: np.array([group == 8, group == 9])
    fitstbl.find_frames.side_effect = lambda frame_type, calib_ID=None, index=False: (
        np.array([True, True]) if calib_ID is None else
        np.array([0]) if calib_ID == 8 else np.array([], dtype=int)
    )
    process = {
        key: False
        for key in ('use_biasimage', 'use_darkimage', 'use_pixelflat', 'use_illumflat')
    }
    par = {'scienceframe': {'process': process}}

    assert calibrations.check_for_calibs(par, fitstbl, calib_groups=[8]), \
        'Unselected incomplete groups should not fail preflight checks.'
    with pytest.raises(PypeItError, match='No frames of type=arc'):
        calibrations.check_for_calibs(par, fitstbl)


def test_explicit_standard_trace_with_selected_groups(tmp_path):
    standard = tmp_path / 'standard.fits'
    standard.touch()
    par = {'reduce': {'findobj': {'std_spec1d': str(standard), 'use_std_trace': True}}}
    assert outputfiles.get_std_outfile(Mock(), par, []) == str(standard), \
        'An explicit standard spectrum should remain usable without selected standards.'
