"""
Module to run tests on PypeItPar classes
"""
import os

from IPython import embed

import pytest
from configobj import ConfigObj

from pypeit import PypeItError
from pypeit.par import pypeitpar
from pypeit.par import parset
from pypeit.par import util
from pypeit.core import fitting
from pypeit.spectrographs.util import load_spectrograph


def test_detnum_mixed_tuple():
    """Test parsing of detnum with mixed int and tuple values."""

    # Mixed int and tuple
    cfg = ConfigObj(['[rdx]', 'detnum = 1,(2,6)'])
    result = util.recursive_dict_evaluate(dict(cfg))
    assert result['rdx']['detnum'] == [1, (2, 6)]

    # Single tuple
    cfg = ConfigObj(['[rdx]', 'detnum = (2,6)'])
    result = util.recursive_dict_evaluate(dict(cfg))
    assert result['rdx']['detnum'] == [(2, 6)]

    # Plain list of ints
    cfg = ConfigObj(['[rdx]', 'detnum = 1,2,3'])
    result = util.recursive_dict_evaluate(dict(cfg))
    assert result['rdx']['detnum'] == [1, 2, 3]

    # Multiple tuples (DEIMOS style)
    cfg = ConfigObj(['[rdx]', 'detnum = (1,5),(2,6),(3,7),(4,8)'])
    result = util.recursive_dict_evaluate(dict(cfg))
    assert result['rdx']['detnum'] == [(1, 5), (2, 6), (3, 7), (4, 8)]

    # Single tuple GMOS style
    cfg = ConfigObj(['[rdx]', 'detnum = (1,2,3)'])
    result = util.recursive_dict_evaluate(dict(cfg))
    assert result['rdx']['detnum'] == [(1, 2, 3)]

    # Int followed by multiple tuples
    cfg = ConfigObj(['[rdx]', 'detnum = 1,(2,6),(3,7)'])
    result = util.recursive_dict_evaluate(dict(cfg))
    assert result['rdx']['detnum'] == [1, (2, 6), (3, 7)]


def test_framegroup():
    pypeitpar.FrameGroupPar()

def test_framegroup_types():
    t = pypeitpar.FrameGroupPar.valid_frame_types()
    assert 'bias' in t, 'Expected to find \'bias\' in list of valid frame types'

def test_processimages():
    pypeitpar.ProcessImagesPar()

def test_flatfield():
    pypeitpar.FlatFieldPar()

def test_flexure():
    pypeitpar.FlexurePar()

def test_coadd1d():
    pypeitpar.Coadd1DPar()

def test_coadd2d():
    pypeitpar.Coadd2DPar()

def test_cube():
    pypeitpar.CubePar()

def test_fluxcalibrate():
    pypeitpar.FluxCalibratePar()

def test_sensfunc():
    pypeitpar.SensFuncPar()

def test_sensfuncuvis():
    pypeitpar.SensfuncUVISPar()

def test_telluric():
    pypeitpar.TelluricPar()

# TODO: Valid spectrographs are not longer read by pypeit.pypeitpar; it causes
# a circular import.
#def test_spectrographs():
#    s = pypeitpar.ReduxPar.valid_spectrographs()
#    assert 'keck_lris_blue' in s, 'Expected to find keck_lris_blue as a spectrograph!'

def test_redux():
    pypeitpar.ReduxPar()

def test_ncpu_default_and_override():
    par = pypeitpar.ReduxPar()
    assert par['ncpu'] == 1, 'ncpu must default to 1 (fully serial)'
    par = pypeitpar.ReduxPar.from_dict({'spectrograph': 'shane_kast_blue', 'ncpu': 4})
    assert par['ncpu'] == 4, 'ncpu must be set by the configuration'
    par = pypeitpar.ReduxPar(ncpu=0)
    assert par['ncpu'] == 1, 'ncpu < 1 must be reset to 1'

def test_ncpu_assignment_revalidates():
    # Item assignment bypasses the validation done at instantiation, so the
    # run_pypeit --ncpu override re-runs validate(); check it resets a bad value
    par = pypeitpar.ReduxPar()
    par['ncpu'] = -2
    par.validate()
    assert par['ncpu'] == 1, 'validate() must reset ncpu < 1 to 1'

def test_fit2d_chunk():
    par = pypeitpar.ReduxPar()
    assert par['fit2d_chunk'] == fitting.DEFAULT_POLYFIT2D_CHUNK, 'Wrong default 2D fit chunk size'
    par = pypeitpar.ReduxPar.from_dict({'spectrograph': 'shane_kast_blue', 'fit2d_chunk': 1000})
    assert par['fit2d_chunk'] == 1000, 'fit2d_chunk must be set by the configuration'
    with pytest.raises(ValueError):
        pypeitpar.ReduxPar(fit2d_chunk=0)

def test_wavelengthsolution():
    pypeitpar.WavelengthSolutionPar()

def test_edgetrace():
    pypeitpar.EdgeTracePar()

def test_wavetilts():
    pypeitpar.WaveTiltsPar()

def test_reduce():
    pypeitpar.ReducePar()

def test_findobj():
    pypeitpar.FindObjPar()

def test_skip_objfind():
    assert not pypeitpar.FindObjPar()['skip_objfind'], 'Objects must be found by default'
    # Object finding can only be skipped if extraction is skipped
    par = pypeitpar.ReducePar.from_dict({'findobj': {'skip_objfind': True},
                                         'extraction': {'skip_extraction': True}})
    assert par['findobj']['skip_objfind']
    with pytest.raises(PypeItError):
        pypeitpar.ReducePar.from_dict({'findobj': {'skip_objfind': True}})
    # User configuration merged with the spectrograph defaults
    cfg = ['[reduce]', '    [[findobj]]', '        skip_objfind = True']
    for name, allowed in [('keck_kcwi', True), ('shane_kast_blue', False)]:
        spec_cfg = load_spectrograph(name).default_pypeit_par().to_config()
        if allowed:
            par = pypeitpar.PypeItPar.from_cfg_lines(cfg_lines=spec_cfg, merge_with=(cfg,))
            assert par['reduce']['findobj']['skip_objfind']
        else:
            with pytest.raises(PypeItError):
                pypeitpar.PypeItPar.from_cfg_lines(cfg_lines=spec_cfg, merge_with=(cfg,))

def test_skysub():
    pypeitpar.SkySubPar()

def test_extraction():
    pypeitpar.ExtractionPar()

def test_calibrations():
    pypeitpar.CalibrationsPar()

def test_pypeit():
    pypeitpar.PypeItPar()

def test_fromcfgfile():
    pypeitpar.PypeItPar.from_cfg_file()

def test_writecfg():
    default_file = 'default.cfg'
    if os.path.isfile(default_file):
        os.remove(default_file)
    pypeitpar.PypeItPar.from_cfg_file().to_config(cfg_file=default_file)
    assert os.path.isfile(default_file), 'No file written!'
    os.remove(default_file)

def test_readcfg():
    default_file = 'default.cfg'
    if not os.path.isfile(default_file):
        pypeitpar.PypeItPar.from_cfg_file().to_config(cfg_file=default_file)
    pypeitpar.PypeItPar.from_cfg_file('default.cfg')
    os.remove(default_file)

def print_diff_header(name1, name2):
    print("----------------------------------------------------------------")
    print(f"Comparing {name1} to {name2}")
    print("----------------------------------------------------------------")

def diff_pars(par1, name1, par2, name2):
    """Print human readable diff output when comparing pars"""
    
    printed_header = False
    result = True
    first_par_keys = set(par1.keys())
    second_par_keys = set(par2.keys())
    missing_from_second = first_par_keys - second_par_keys
    if len(missing_from_second) > 0:
        if not printed_header:
            print_diff_header(name1, name2)
            printed_header=True
        print(f"{name1} keys missing from {name2}: {','.join(missing_from_second)}")
        result=False

    missing_from_first = second_par_keys - first_par_keys
    if len(missing_from_first) > 0:
        if not printed_header:
            print_diff_header(name1, name2)
            printed_header=True
        print(f"{name2} keys missing from {name1}: {','.join(missing_from_second)}")
        result=False

    for key in first_par_keys & second_par_keys:
        first_value = par1[key]
        second_value = par2[key]
        if isinstance(first_value, parset.ParSet) and isinstance(second_value, parset.ParSet):
            if not diff_pars(first_value, f"{name1}->{key}", second_value, f"{name2}->{key}"):
                result=False
        else:
            if not first_value == second_value:
                result = False
                if not printed_header:
                    print_diff_header(name1, name2)
                    printed_header=True
                else:
                    print("\n")
                print(f"{name1}->{key} differs from {name2}->{key}")
                print(f"{name1}->{key} is type {type(first_value)}, value {first_value}")
                print(f"{name2}->{key} is type {type(second_value)}, value {second_value}")
    
    return result

def test_readwritecfg():
    # Test writing and re-reading a file results in the same
    # values
    default_file = 'default.cfg'
    if os.path.isfile(default_file):
        os.remove(default_file)
    default_par = pypeitpar.PypeItPar()
    default_par.to_config(cfg_file=default_file)
    assert os.path.isfile(default_file), 'No file written!'
    read_par = pypeitpar.PypeItPar.from_cfg_file(default_file)

    # Comparison that produces nice output when they differ
    assert diff_pars(default_par, "Default", read_par, "Read")
    os.remove(default_file) 

def test_mergecfg():
    # Create a file with the defaults
    user_file = 'user_adjust.cfg'
    if os.path.isfile(user_file):
        os.remove(user_file)
    p = pypeitpar.PypeItPar.from_cfg_file()

    # Make some modifications
    p['rdx']['spectrograph'] = 'keck_lris_blue'
    p['calibrations']['biasframe']['useframe'] = 'overscan'

    # Write the modified config
    p.to_config(cfg_file=user_file)
    assert os.path.isfile(user_file), 'User file was not written!'

    # Read it in as a config to merge with the defaults
    p = pypeitpar.PypeItPar.from_cfg_file(merge_with=(user_file))

    # Check the values are correctly read in
    assert p['rdx']['spectrograph'] == 'keck_lris_blue', 'Test spectrograph is incorrect!'
    assert p['calibrations']['biasframe']['useframe'] == 'overscan', \
                'Test biasframe:useframe is incorrect!'

    # Clean-up
    os.remove(user_file)

def test_sync():
    p = pypeitpar.PypeItPar()
    proc = pypeitpar.ProcessImagesPar()
    proc['combine'] = 'median'
#    proc['cr_sigrej'] = 20.5
    p.sync_processing(proc)
    assert p['scienceframe']['process']['combine'] == 'median'
    assert p['calibrations']['biasframe']['process']['combine'] == 'median'
    # Sigma rejection of cosmic rays for arc frames is already turned
    # off by default
#    assert p['calibrations']['arcframe']['process']['cr_sigrej'] < 0
#    assert p['calibrations']['traceframe']['process']['cr_sigrej'] == 20.5

def test_telescope():
    pypeitpar.TelescopePar()

def test_fail_badpar():
    p = load_spectrograph('gemini_gnirs_echelle').default_pypeit_par()

    # Faults because there's no junk parameter
    cfg_lines = ['[calibrations]', '[[biasframe]]', '[[[process]]]', 'junk = True']
    with pytest.raises(ValueError):
        _p = pypeitpar.PypeItPar.from_cfg_lines(cfg_lines=p.to_config(), 
                                                merge_with=cfg_lines) # Once as list
    
def test_fail_badlevel():
    p = load_spectrograph('gemini_gnirs_echelle').default_pypeit_par()

    # Faults because process isn't at the right level (i.e., there's no
    # process parameter for CalibrationsPar)
    cfg_lines = ['[calibrations]', '[[biasframe]]', '[[process]]', 'cr_reject = True']
    with pytest.raises(ValueError):
        _p = pypeitpar.PypeItPar.from_cfg_lines(cfg_lines=p.to_config(), 
                                                merge_with=(cfg_lines,))  #Once as tuple


def test_lists():
    # Initialise the parset
    p = load_spectrograph('keck_kcwi').default_pypeit_par()

    # Test with a single element list
    p['calibrations']['alignment']['locations'] = [0.5]
    _p = pypeitpar.PypeItPar.from_cfg_lines(cfg_lines=p.to_config())  # Once as tuple
    assert(isinstance(_p['calibrations']['alignment']['locations'], list))
    assert(len(_p['calibrations']['alignment']['locations']) == 1)
    assert (_p['calibrations']['alignment']['locations'][0] == 0.5)

    # Test with a multi-element list
    p['calibrations']['alignment']['locations'] = [0.0, 1.0]
    _p = pypeitpar.PypeItPar.from_cfg_lines(cfg_lines=p.to_config())  # Once as tuple
    assert(isinstance(_p['calibrations']['alignment']['locations'], list))
    assert(len(_p['calibrations']['alignment']['locations']) == 2)
    assert (_p['calibrations']['alignment']['locations'][0] == 0.0)
    assert (_p['calibrations']['alignment']['locations'][1] == 1.0)

    # Test something that should fail
    with pytest.raises(TypeError):
        p['calibrations']['alignment']['locations'] = 0.0
        _p = pypeitpar.PypeItPar.from_cfg_lines(cfg_lines=p.to_config())  # Once as tuple




def test_spat_flexure_frame_types():
    # The spatial flexure cannot be determined for frames that are processed
    # without the slit edges
    for frametype in pypeitpar.FrameGroupPar.no_spatial_flexure_frame_types():
        with pytest.raises(ValueError):
            pypeitpar.FrameGroupPar(frametype=frametype,
                                    process=pypeitpar.ProcessImagesPar(spat_flexure_method='detector'))
        # The default (skip) is fine
        pypeitpar.FrameGroupPar(frametype=frametype)
    # Frames processed with the slit edges are fine
    for frametype in ['science', 'standard', 'arc', 'tilt', 'pixelflat', 'illumflat', 'align',
                      'scattlight']:
        pypeitpar.FrameGroupPar(frametype=frametype,
                                process=pypeitpar.ProcessImagesPar(spat_flexure_method='edge'))


def test_spat_flexure_correct_deprecated():
    # The old spat_flexure_correct parameter raises a helpful error
    with pytest.raises(ValueError, match='spat_flexure_method'):
        pypeitpar.ProcessImagesPar.from_dict({'spat_flexure_correct': True})


def test_spat_flexure_polyord():
    # A negative polynomial order is not allowed, even without overscan subtraction
    with pytest.raises(ValueError):
        pypeitpar.ProcessImagesPar(use_overscan=False, spat_flexure_polyord=-1)
    pypeitpar.ProcessImagesPar(use_overscan=False, spat_flexure_polyord=1)


def test_spat_flexure_minfrac():
    # The minimum fraction of matched slit-edge pixels must be between 0 and 1
    assert pypeitpar.ProcessImagesPar()['spat_flexure_minfrac'] == 0.
    for value in [-0.1, 1.5]:
        with pytest.raises(ValueError):
            pypeitpar.ProcessImagesPar(use_overscan=False, spat_flexure_minfrac=value)
    pypeitpar.ProcessImagesPar(use_overscan=False, spat_flexure_minfrac=0)


def test_sensfunc_extraction():
    # The sensitivity functions are made from the boxcar extraction for the
    # SlicerIFU spectrographs
    from pypeit.spectrographs.util import available_spectrographs, load_spectrograph
    specs = [load_spectrograph(name) for name in available_spectrographs]
    slicers = [spec for spec in specs if spec.pypeline == 'SlicerIFU']
    assert len(slicers) >= 4, 'expected at least KCWI, KCRM, GNIRS and MAAT'
    for spec in slicers:
        assert spec.default_pypeit_par()['sensfunc']['extr'] == 'BOX', \
            f'{spec.name} should use the boxcar extraction for its sensitivity function'
    # The parent spectrographs of the IFUs must not change
    for name in ['gtc_osiris_plus', 'gemini_gnirs_echelle']:
        assert load_spectrograph(name).default_pypeit_par()['sensfunc']['extr'] == 'OPT', \
            f'{name} should use the optimal extraction for its sensitivity function'


def test_edge_spat_flexure_frames():
    # The slit edges are refined by default for the SlicerIFU spectrographs
    # only, and the frames with an edge-based spatial flexure method are found
    from pypeit.spectrographs.util import load_spectrograph
    for spec in ['keck_kcwi', 'keck_kcrm']:
        par = load_spectrograph(spec).default_pypeit_par()
        assert par['calibrations']['slitedges']['refine_edges']
        # The calibration frames use the edge method, and the science frames
        # (whose slit edges are faint) the detector method, which is only
        # applied if enough of the traced slit-edge pixels are matched
        assert sorted(par.edge_spat_flexure_frames()) \
                    == ['arcframe', 'illumflatframe', 'pixelflatframe', 'tiltframe']
        assert par['scienceframe']['process']['spat_flexure_method'] == 'detector'
        assert par['scienceframe']['process']['spat_flexure_polyord'] is None
        assert par['scienceframe']['process']['spat_flexure_minfrac'] == 0.25
    par = load_spectrograph('keck_deimos').default_pypeit_par()
    assert not par['calibrations']['slitedges']['refine_edges']
    assert par.edge_spat_flexure_frames() == []
    par['scienceframe']['process']['spat_flexure_method'] = 'slit'
    assert par.edge_spat_flexure_frames() == [], 'The slit method is not edge-based'
    par['scienceframe']['process']['spat_flexure_method'] = 'leftedge'
    par['calibrations']['arcframe']['process']['spat_flexure_method'] = 'edge'
    assert sorted(par.edge_spat_flexure_frames()) == ['arcframe', 'scienceframe']
