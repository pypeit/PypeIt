"""
Module to test spectrograph read functions
"""
import copy
import os
import pathlib

import numpy as np
import pytest
import astropy.io.fits
import astropy.table

from pypeit import dataPaths
from pypeit import PypeItError
from pypeit import spectrographs
from pypeit.spectrographs.util import load_spectrograph
from pypeit import pypeitsetup
from pypeit.tests import tstutils
from pypeit.tests.tstutils import data_output_path

from IPython import embed


@pytest.mark.remote_data
def test_shanekastblue():
    s = spectrographs.shane_kast.ShaneKastBlueSpectrograph()
    example_file = dataPaths.tests.get_file_path('b1.fits.gz')
    assert os.path.isfile(example_file), 'Could not find example file for Shane Kast blue read.'
    det=1
    _, data, hdu, exptime, rawdatasec_img, oscansec_img = s.get_rawimage(example_file, det)
    bpm = s.bpm(example_file, det)
    assert data.shape == (350, 2112)
    assert bpm.shape == (2048,350)


@pytest.mark.remote_data
def test_select_detectors_pypeit_file():
    # Generate a PypeIt file
    tstutils.install_shane_kast_blue_raw_data()
    pypeItFile = tstutils.make_shane_kast_blue_pypeitfile()
    pypeit_file = data_output_path('test.pypeit')
    pypeItFile.write(pypeit_file)

    # Perform the setup
    setup = pypeitsetup.PypeItSetup.from_pypeit_file(pypeit_file)
    par, spectrograph, fitstbl = setup.run()

    assert spectrograph.select_detectors(subset=par['rdx']['detnum']) == [1], \
            'Incorrect detectors selected.'

    # Clean-up
    os.remove(pypeit_file)


def test_select_detectors_mosaic():

    spec = load_spectrograph('gemini_gmos_north_ham')

    # Invalid detector
    with pytest.raises(PypeItError):
        spec.select_detectors(subset=4)
    # Invalid mosaic
    with pytest.raises(PypeItError):
        spec.select_detectors(subset=(2,3))

    # Valid
    assert spec.select_detectors() == [1,2,3], 'Bad detector selection'
    # Valid
    assert spec.select_detectors(subset=[3,(1,2,3)]) == [3,(1,2,3)], 'Bad mix detector/mosaic selection'

    # String input that is *not* slitspatnum
    spec = load_spectrograph('keck_deimos') 
    assert spec.select_detectors(subset='3') == [3]
    assert spec.select_detectors(subset="3,(1,5)") == [3,(1,5)], 'Bad string of mix detector/mosaic selection'
    assert spec.select_detectors(subset="[3,(1,5)]") == [3,(1,5)], 'Bad string of mix detector/mosaic selection'

def test_list_detectors_deimos():
    deimos = load_spectrograph('keck_deimos')
    dets = deimos.list_detectors()
    assert dets.ndim == 2, 'DEIMOS has a 2D array of detectors'
    assert dets.size == 8, 'DEIMOS has 8 detectors'
    mosaics = deimos.list_detectors(mosaic=True)
    assert mosaics.ndim == 1, 'Mosaics are listed as 1D arrays'
    assert mosaics.size == 4, 'DEIMOS has 4 predefined mosaics'


def test_list_detectors_mosfire():
    mosfire = load_spectrograph('keck_mosfire')
    dets = mosfire.list_detectors()
    assert dets.ndim == 1, 'MOSFIRE has a 1D array of detectors'
    assert dets.size == 1, 'MOSFIRE has 1 detector'
    with pytest.raises(PypeItError):
        mosaics = mosfire.list_detectors(mosaic=True)


def test_list_detectors_mods():
    mods = load_spectrograph('lbt_mods1r')
    dets = mods.list_detectors()
    assert dets.ndim == 1, 'MODS1R has a 1D array of detectors'
    assert dets.size == 1, 'MODS1R has 1 detector'
    with pytest.raises(PypeItError):
        mosaics = mods.list_detectors(mosaic=True)


def test_list_detectors_hires():
    hires = load_spectrograph('keck_hires')
    dets = hires.list_detectors()
    assert dets.ndim == 1, 'HIRES has a 1D array of detectors'
    assert dets.size == 3, 'HIRES has 3 detectors'
    mosaics = hires.list_detectors(mosaic=True)
    assert mosaics.ndim == 1, 'Mosaics are listed as 1D arrays'
    assert mosaics.size == 1, 'HIRES has 1 predefined mosaic'


def test_configs():

    spec = load_spectrograph('keck_deimos')
    cfg1 = dict(amp='"SINGLE:B"',
                binning='1,1',
                decker='LongMirr',
                dispangle=8099.98291016,
                dispname='830G',
                filter1='OG550')
    cfg2 = dict(amp='"SINGLE:B"',
                binning='1,1',
                decker='LongMirr',
                dispangle=8399.93554688,
                dispname='830G',
                filter1='OG550')

    assert spec.same_configuration([cfg1,cfg1]), 'Configurations should be the same'
    assert not spec.same_configuration([cfg1,cfg2]), 'Configurations should be different'

    cfg3 = copy.deepcopy(cfg1)
    cfg3['dispangle'] *= (1.+spec.meta['dispangle']['rtol']/2)

    assert spec.same_configuration([cfg1,cfg3]), \
        'Configurations should be the same within tolerance'

    cfg3 = copy.deepcopy(cfg1)
    cfg3['dispangle'] *= (1.+2*spec.meta['dispangle']['rtol'])

    assert not spec.same_configuration([cfg1,cfg3]), \
        'Configurations should not be the same within tolerance'


def test_atmext():
    
    spec = load_spectrograph('keck_deimos')
    atmext = spec.get_atmospheric_extinction('closest')
    assert atmext.file == 'mkoextinct.dat', 'Found wrong extinction file'

    spec = load_spectrograph('shane_kast_blue')
    atmext = spec.get_atmospheric_extinction('closest')
    assert atmext.file == 'mthamextinct.dat', 'Found wrong extinction file'

    # Override the file
    atmext = spec.get_atmospheric_extinction('mkoextinct.dat')
    assert atmext.file == 'mkoextinct.dat', 'Used wrong extinction file'

@pytest.mark.remote_data
def test_load_spectrograph():

    # Basic test
    spec = load_spectrograph('shane_kast_blue')
    assert isinstance(spec, spectrographs.spectrograph.Spectrograph), 'Not a Spectrograph class'

    # Load using existing class
    spec2 = load_spectrograph(spec)
    assert isinstance(spec2, spectrographs.spectrograph.Spectrograph), 'Not a Spectrograph class'

    # Load using a single processed data file
    raw_file = dataPaths.tests.get_file_path('spec1d_b28.fits', to_pkg='symlink')
    spec3 = load_spectrograph(raw_file)
    assert isinstance(spec3, spectrographs.spectrograph.Spectrograph), 'Not a Spectrograph class'
    assert spec3.name == 'shane_kast_blue'
    assert spec3.allowed_extensions == ['.fits', '.fits.gz'], 'Found wrong extensions'

    # None in --> None out
    spec4 = load_spectrograph(None)
    assert spec4 is None

    # Test the allowed extensions for an oddball spectrograph
    spec5 = load_spectrograph('soar_goodman_red')
    assert spec5.allowed_extensions == [".fits.fz"], 'Found wrong extensions'

    # Call as it from a post-processing script
    spec6 = load_spectrograph('soar_goodman_red', pypeit_fits=True)
    assert spec6.allowed_extensions == [".fits"], 'Postproc scripts only allow .fits'

    # Call using instance and from a post-processing script
    spec7 = load_spectrograph(spec5, pypeit_fits=True)
    assert spec7.allowed_extensions == [".fits"], 'Postproc scripts only allow .fits'

    # Call using a single processed data file, and from a post-processing script
    spec8 = load_spectrograph(raw_file, pypeit_fits=True)
    assert spec8.allowed_extensions == [".fits"], 'Postproc scripts only allow .fits'


@pytest.fixture
def fitstbl():

    # Get the files
    file_names = [
        'b1.fits.gz',    # arc
        'b11.fits.gz',   # trace
        'b21.fits.gz',   # bias
        'b24.fits.gz',   # standard
        'b27.fits.gz'    # science
    ]
    files = [dataPaths.tests.get_file_path(f, to_pkg='symlink') for f in file_names]

    setupc = pypeitsetup.PypeItSetup(files, spectrograph_name='shane_kast_blue')
    setupc.build_fitstbl(files)
    setupc.fitstbl.finalize_usr_build(None, 'A')
    return setupc.fitstbl

@pytest.mark.remote_data
def test_config_specific_par(fitstbl):
    # Grab a science file for configuration specific parameters
    indx = fitstbl.find_frames('science', index=True)[0]
    sci_file = fitstbl.frame_paths(indx)
 
    # Load the parameters based on the (raw) science file
    spectrograph = load_spectrograph('shane_kast_blue')
    par = spectrograph.config_specific_par(sci_file)

    # Load the parameters based on the fitstbl object
    _ = spectrograph.config_specific_par(fitstbl.get_row_for_filename(sci_file))
    
    # Check the value of configuration-dependent `reid_arxiv`
    assert par['calibrations']['wavelengths']['reid_arxiv'] == 'shane_kast_blue_600.fits'

    # Change the ``dispname`` value in the fitstbl, and make sure the par changed
    ft2 = fitstbl.get_row_for_filename(sci_file)
    ft2['dispname'] = '452/3306'
    par = spectrograph.config_specific_par(ft2)
    assert par['calibrations']['wavelengths']['reid_arxiv'] == 'shane_kast_blue_452.fits'

def test_apf_levy_final_config_frametypes():
    """
    Test the final_config_frametypes method for APF Levy spectrograph.
    
    The method should change 'pixelflat,trace' frames to 'pixelflat' when:
    - There are 'trace' frames (narrowflat) in the table
    - AND the setup decker is '3.0'
    """
    # Load the spectrograph
    spec = load_spectrograph('apf_levy')

    # Test case 1: decker is '3.0' with both narrowflat and wideflat frames
    # Should change wideflat to pixelflat
    table1 = astropy.table.Table()
    table1['frametype'] = ['pixelflat,trace', 'trace', 'science', 'arc']
    table1['filename'] = ['file1.fits', 'file2.fits', 'file3.fits', 'file4.fits']
    setup1 = {'decker': '3.0', 'binning': '1,1'}

    spec.final_config_frametypes(setup1, table1)

    # Check that wideflat frames were changed to pixelflat
    assert table1['frametype'][0] == 'pixelflat', \
        "Wideflat frame should be changed to pixelflat when decker is 3.0 and narrowflat exists"

    # Test case 2: decker is '8.0'
    # Should NOT change wideflat frames even if narrowflat exists
    table2 = astropy.table.Table()
    table2['frametype'] = ['pixelflat,trace', 'trace', 'science']
    table2['filename'] = ['file1.fits', 'file2.fits', 'file3.fits']
    setup2 = {'decker': '8.0', 'binning': '1,1'}

    spec.final_config_frametypes(setup2, table2)

    # Check that wideflat frames were NOT changed
    assert table2['frametype'][0] == 'pixelflat,trace', \
        "Wideflat frame should NOT be changed when decker is not 3.0"
    assert table2['frametype'][1] == 'trace', \
        "Narrowflat frame should remain unchanged"


def test_keck_lris_blue_orig_rawimage(tmp_path):
    """
    `get_rawimage` must return the data and the detector parameters of the
    requested detector.  Until this test was added, it attached the parameters
    of the other detector (`get_detector_par(det-1)`).
    """
    # Minimal raw frame in the original format: 4 amplifiers, with detector 1
    # read by amplifiers 1-2 and detector 2 by amplifiers 3-4
    nrows, namps, prepix, postpix = 16, 4, 12, 80
    ncols = namps * (prepix + 1024 + postpix)
    raw = np.zeros((nrows, ncols), dtype=np.float32)
    # Set each data column to the number of the amplifier that reads it
    datastart = namps * prepix
    for iamp in range(namps):
        raw[:, datastart + iamp*1024:datastart + (iamp+1)*1024] = iamp + 1
    hdr = astropy.io.fits.Header()
    hdr['NUMAMPS'] = namps
    hdr['PREPIX'] = prepix
    hdr['POSTPIX'] = postpix
    hdr['BINNING'] = '1,1'
    hdr['ELAPTIME'] = 100.
    raw_file = tmp_path / 'lris_blue_orig.fits'
    astropy.io.fits.PrimaryHDU(data=raw, header=hdr).writeto(raw_file)

    spec = load_spectrograph('keck_lris_blue_orig')
    gains = []
    for det in [1, 2]:
        detpar, image, hdul, exptime, rawdatasec_img, oscansec_img \
                = spec.get_rawimage(str(raw_file), det)
        expected = spec.get_detector_par(det, hdu=hdul)
        hdul.close()

        # Detector parameters
        assert detpar.det == det, f'det = {det} returned the parameters of detector {detpar.det}'
        assert detpar.name == f'DET{det:02d}'
        assert np.array_equal(detpar.gain, expected.gain)
        assert np.array_equal(detpar.ronoise, expected.ronoise)
        gains += [detpar.gain]

        # Data: amplifiers 1-2 (det 1) or 3-4 (det 2), numbered 1-2
        assert exptime == 100.
        assert np.array_equal(np.unique(rawdatasec_img), [0, 1, 2])
        assert np.array_equal(np.unique(oscansec_img), [0, 1, 2])
        for amp in [1, 2]:
            assert np.sum(rawdatasec_img == amp) == nrows * 1024
            assert np.all(image[rawdatasec_img == amp] == amp + 2*(det-1))

    # The two detectors have different gains
    assert not np.array_equal(gains[0], gains[1])


def test_ifu_get_datacube_bins_wavelength_axis_first():
    """`get_datacube_bins()` must return its three bin-edge arrays in
    `(spec_bins, ybins, xbins)` order -- i.e. wavelength first -- for every
    `SlicerIFU` spectrograph that implements it.

    `pypeit.core.datacube.subpixellate()` always treats `bins[0]` as the
    wavelength axis (see `outshape = (bins[0].size-1, ...)`), regardless of
    what `get_datacube_bins()` actually returns; the per-pixel voxel
    coordinates it bins against are independently, always ordered
    `(wave_pix, dec_pix, ra_pix)`. `keck_kcwi.py`'s `get_datacube_bins()` was
    updated to this order when `datacube.py`'s cube-axis convention was
    reworked, but `gemini_gnirs.py`'s `GNIRSIFUSpectrograph` and
    `gtc_osiris.py`'s `GTCMAATSpectrograph` were not (a TODO to that effect
    was left in `keck_kcwi.py` but never actioned).
    `num_wave` and `slitlength` are chosen distinct from every spectrograph's
    (fixed) number of IFU slices, so a bin-order swap is guaranteed to be
    caught by a bin-count mismatch rather than accidentally matching.
    """
    num_wave = 1234
    slitlength = 50
    minmax = np.array([[-25.0, 25.0]])

    for spec_name, num_slices in [
        ('keck_kcwi', 24), ('keck_kcrm', 24), ('gemini_gnirs_ifu', 21), ('gtc_maat', 23)
    ]:
        spectrograph = load_spectrograph(spec_name)
        spec_bins, ybins, xbins = spectrograph.get_datacube_bins(slitlength, minmax, num_wave)
        assert spec_bins.size - 1 == num_wave, \
            f"{spec_name}: get_datacube_bins()[0] should be the {num_wave} wavelength bins, " \
            f"not the {spec_bins.size - 1} slice bins"
        assert ybins.size - 1 == slitlength, \
            f"{spec_name}: get_datacube_bins()[1] should be the {slitlength} along-slit bins"
        assert xbins.size - 1 == num_slices, \
            f"{spec_name}: get_datacube_bins()[2] should be the {num_slices} slice bins, " \
            f"not the {xbins.size - 1} wavelength bins"


def test_jwst_nirspec_slit_platescale_fallback(tmp_path):
    from pypeit.spectrographs import jwst_nirspec
    spec = load_spectrograph('jwst_nirspec')

    # Minimal "cal" file with one slit but no ASDF extension (i.e., no GWCS)
    sci = astropy.io.fits.ImageHDU(data=np.zeros((5, 5), dtype=np.float32), name='SCI')
    sci.header['SLTNAME'] = 'S200A1'
    cal_file = tmp_path / 'jw00000000000_00000_00001_nrs1_cal.fits'
    astropy.io.fits.HDUList([astropy.io.fits.PrimaryHDU(), sci]).writeto(cal_file)

    # GWCS cannot be read: fall back to the nominal platescale
    assert spec.get_slit_platescale([cal_file], 'S200A1') is None, \
        'The platescale should be None (nominal) if the GWCS cannot be read.'
    with pytest.raises(PypeItError, match='not found'):
        jwst_nirspec.slit_platescale_from_gwcs(cal_file, 'S200A2')

    # The nominal platescale is the along-slit one
    assert spec.get_detector_par(1).platescale == 0.105, \
        'The nominal NIRSpec platescale should be the along-slit value, 0.105 arcsec/pixel.'


def test_jwst_nirspec_dithoff_meta():
    spec = load_spectrograph('jwst_nirspec')
    hdr = astropy.io.fits.Header()
    hdr['FILENAME'] = 'jw01967012001_03102_00001_nrs1_assign_wcs.fits'
    hdr['YOFFSET'] = 0.919
    # Raw files: the dither offset is -YOFFSET
    assert spec.compound_meta([hdr], 'dithoff') == -0.919, \
        'For the raw files, the dither offset should be -YOFFSET.'
    # PypeIt output files: the (slit-specific) DITHOFF card is used
    hdr['DITHOFF'] = -1.0405
    assert spec.compound_meta([hdr], 'dithoff') == -1.0405, \
        'For the PypeIt output files, the slit-specific DITHOFF card should be used.'
    # Not a science frame
    hdr['FILENAME'] = 'jw01967012001_03102_00001_nrs1_cal.fits'
    assert spec.compound_meta([hdr], 'dithoff') == 0, \
        'Frames that are not science frames should have a dither offset of 0.'


def test_jwst_nirspec_check_import_requirements(monkeypatch):
    from pypeit.spectrographs import jwst_nirspec
    spec = load_spectrograph('jwst_nirspec')
    # stdatamodels is an optional dependency that the test environments do not
    # necessarily install, so both cases are simulated
    # stdatamodels installed: no error
    with monkeypatch.context() as m:
        m.setattr(jwst_nirspec, 'datamodels', object())
        spec.check_import_requirements()
    # stdatamodels missing: error
    with monkeypatch.context() as m:
        m.setattr(jwst_nirspec, 'datamodels', None)
        with pytest.raises(PypeItError, match=r'pypeit\[jwst_reduce\]'):
            spec.check_import_requirements()
    # The other spectrographs require nothing
    load_spectrograph('keck_deimos').check_import_requirements()


def test_jwst_nirspec_slit_has_source():
    from pypeit.spectrographs.jwst_nirspec import slit_has_source
    hdr = astropy.io.fits.Header
    # Fixed slits: only the targeted slit includes the source
    pri = hdr({'EXP_TYPE': 'NRS_FIXEDSLIT', 'FXD_SLIT': 'S200A2'})
    assert slit_has_source(pri, hdr({'SLTNAME': 'S200A2'})), \
        'The fixed slit targeted by the observation should include a source.'
    assert not slit_has_source(pri, hdr({'SLTNAME': 'S200A1'})), \
        'The other fixed slits should not include a source.'
    # MSA: background slitlets do not include a source
    pri = hdr({'EXP_TYPE': 'NRS_MSASPEC'})
    assert slit_has_source(
        pri, hdr({'SLTNAME': '289', 'SRCALIAS': '20013731', 'SRCRA': 53.06, 'SRCDEC': -27.89})
    ), \
        'An MSA slitlet with a planned source should include a source.'
    assert not slit_has_source(
        pri, hdr({'SLTNAME': '254', 'SRCALIAS': 'BKG254', 'SRCRA': 0.0, 'SRCDEC': 0.0})
    ), \
        'An MSA background slitlet should not include a source.'
