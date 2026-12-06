"""
Tests for the VLT/FORS2 MXU slit-mask design read from the raw-frame headers.
"""
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy import units
import numpy as np
import pytest

from pypeit import dataPaths
from pypeit import PypeItError
from pypeit.spectrographs.util import load_spectrograph

# Primary header (no data) of a VLT/FORS2 MXU science frame (mask 922212,
# CHIP2) from the PypeIt development suite.
HEADER_FILE = 'vlt_fors2_mxu_science_header.fits'


@pytest.fixture
def header_file():
    return dataPaths.tests.get_file_path(HEADER_FILE)


def _write_modified_header(header_file, path, set_cards=None, remove_cards=None):
    hdr = fits.getheader(header_file)
    if set_cards is not None:
        for key, value in set_cards.items():
            hdr[key] = value
    if remove_cards is not None:
        for key in remove_cards:
            del hdr[key]
    ofile = path / 'modified_header.fits'
    fits.PrimaryHDU(header=hdr).writeto(ofile, overwrite=True)
    return ofile


def test_slitmask_slits(header_file):
    spec = load_spectrograph('vlt_fors2')
    slitmask = spec.get_slitmask(header_file)

    assert slitmask.nslits == 26, 'The mask has 26 apertures'
    assert np.array_equal(slitmask.slitid, np.arange(101, 127)), \
        'Slit IDs should be the aperture numbers 101-126'
    assert np.array_equal(slitmask.slitid[slitmask.alignment_slit], np.arange(101, 107)), \
        'Apertures 101-106 are the reference slits (refslit)'
    assert np.sum(slitmask.science_slit) == 20, 'There should be 20 science slits'

    hdr = fits.getheader(header_file)
    length = np.array([hdr[f'HIERARCH ESO INS MOS{n} LEN'] for n in slitmask.slitid])
    assert np.allclose(slitmask.onsky[:,2], length), 'onsky length should be LEN in arcsec'
    # Corners are in mm in the focal plane, with x = -YPOS
    ypos = np.array([hdr[f'HIERARCH ESO INS MOS{n} YPOS'] for n in slitmask.slitid])
    assert np.allclose(slitmask.center[:,0], -ypos), 'Slit center x should be -YPOS'
    assert np.allclose(slitmask.length, length * spec.focal_plane_scale / 1e3), \
        'Slit length in the focal plane should be LEN converted to mm'


def test_slitmask_objects(header_file):
    spec = load_spectrograph('vlt_fors2')
    slitmask = spec.get_slitmask(header_file)

    assert slitmask.objects.shape == (20, 9), 'There should be one object per science slit'
    assert np.array_equal(slitmask.objects[:,0].astype(int), np.arange(107, 127)), \
        'Objects should be assigned to the science slits only'
    names = list(slitmask.objects[:,4])
    assert names[0] == '922212_107_1524', 'Object name should be <maskid>_<slit>_<target>'
    assert '922212_125_Rid467' in names, 'Object name should include the header target name'
    length = slitmask.onsky[slitmask.science_slit,2]
    assert np.allclose(slitmask.objects[:,7].astype(float), length/2.) \
            and np.allclose(slitmask.objects[:,8].astype(float), length/2.), \
        'Objects should be placed at the slit centers'
    assert np.allclose(slitmask.objects[:,2].astype(float),
                       slitmask.onsky[slitmask.science_slit,0]), \
        'Object RA should be the slit-center RA'


def test_slitmask_orientation(header_file):
    spec = load_spectrograph('vlt_fors2')
    slitmask = spec.get_slitmask(header_file)
    hdr = fits.getheader(header_file)

    # The derived orientation should match the mask PA recorded in science
    # frames ...
    expected = (hdr['HIERARCH ESO INS MASK POSANG'] - 90.) % 360.
    assert np.absolute((slitmask.posx_pa - expected + 180.) % 360. - 180.) < 0.1, \
        'posx_pa should equal INS MASK POSANG - 90 deg'
    # ... and the WCS: the PA of increasing raw row (PypeIt spatial pixel)
    wcs_pa = np.degrees(np.arctan2(hdr['CD1_2'], hdr['CD2_2'])) % 360.
    assert np.absolute((slitmask.posx_pa - wcs_pa + 180.) % 360. - 180.) < 0.5, \
        'posx_pa should match the PA of increasing spatial pixel from the WCS'

    # Round trip: rotating and scaling the focal-plane positions by posx_pa and
    # the nominal focal-plane scale should recover the slit coordinates.  The
    # tolerance allows for the ~0.3% difference between the nominal scale and
    # that implied by the header coordinates, which amounts to <1 arcsec
    # across the field.
    scale = 1e3 / spec.focal_plane_scale
    dx = (slitmask.center[:,0] - np.mean(slitmask.center[:,0])) * scale
    dy = (slitmask.center[:,1] - np.mean(slitmask.center[:,1])) * scale
    pa_spat = np.radians(slitmask.posx_pa)
    pa_disp = np.radians(slitmask.posx_pa - 90.)
    east = dx * np.sin(pa_spat) + dy * np.sin(pa_disp)
    north = dx * np.cos(pa_spat) + dy * np.cos(pa_disp)
    ref = SkyCoord(slitmask.mask_radec[0]*units.deg, slitmask.mask_radec[1]*units.deg)
    predicted = SkyCoord(lon=east*units.arcsec, lat=north*units.arcsec,
                         frame=ref.skyoffset_frame()).icrs
    observed = SkyCoord(slitmask.onsky[:,0]*units.deg, slitmask.onsky[:,1]*units.deg)
    assert np.all(predicted.separation(observed).arcsec < 1.), \
        'The focal-plane positions should map onto the slit coordinates to within 1 arcsec'


def test_slitmask_calibration_frame(header_file, tmp_path):
    # Daytime calibrations have a null mask PA; the orientation must not
    # depend on it.
    spec = load_spectrograph('vlt_fors2')
    posx_pa = spec.get_slitmask(header_file).posx_pa
    ofile = _write_modified_header(
        header_file, tmp_path, set_cards={'HIERARCH ESO INS MASK POSANG': 9999.}
    )
    assert np.isclose(spec.get_slitmask(ofile).posx_pa, posx_pa), \
        'posx_pa should not depend on INS MASK POSANG'


def test_slitmask_fallbacks(header_file, tmp_path):
    spec = load_spectrograph('vlt_fors2')

    # Without target names, alignment slits are identified by their length and
    # the object names do not include a target name
    ofile = _write_modified_header(
        header_file, tmp_path,
        remove_cards=[f'HIERARCH ESO INS TARG{n} NAME' for n in range(101, 127)]
    )
    slitmask = spec.get_slitmask(ofile)
    assert np.array_equal(slitmask.slitid[slitmask.alignment_slit], np.arange(101, 107)), \
        'Without target names, apertures with LEN <= 1 arcsec should be alignment slits'
    assert slitmask.objects[0,4] == '922212_107', \
        'Without target names, the object name should be <maskid>_<slit>'

    # Non-rectangular slits are skipped
    ofile = _write_modified_header(
        header_file, tmp_path, set_cards={'HIERARCH ESO INS MOS110 SHAPE': 'CURVED'}
    )
    slitmask = spec.get_slitmask(ofile)
    assert slitmask.nslits == 25 and 110 not in slitmask.slitid, \
        'Slits that are not STRAIGHT should be excluded'


def test_slitmask_not_mxu(header_file, tmp_path):
    spec = load_spectrograph('vlt_fors2')
    ofile = _write_modified_header(
        header_file, tmp_path, set_cards={'HIERARCH ESO INS MODE': 'LSS'}
    )
    with pytest.raises(PypeItError):
        spec.get_slitmask(ofile)


def test_maskdef_slitedges(header_file, tmp_path):
    # get_maskdef_slitedges needs the image dimensions, so attach a blank
    # image with the raw-frame dimensions (1034 x 2048; 2x2 binning) to the
    # stored header.
    hdr = fits.getheader(header_file)
    rawfile = tmp_path / 'blank_raw.fits'
    fits.PrimaryHDU(data=np.zeros((1034, 2048), dtype=np.uint16), header=hdr).writeto(rawfile)

    spec = load_spectrograph('vlt_fors2')
    left, right, sortindx, slitmask = spec.get_maskdef_slitedges(
        filename=[str(rawfile)], det=1, binning='2,2'
    )

    # Slits expected on CHIP2, ordered by spatial position
    on_det = left[sortindx] != -1
    expected_ids = [120, 121, 109, 122, 123, 108, 107, 111, 126]
    assert np.array_equal(slitmask.slitid[sortindx][on_det], expected_ids), \
        'The nine slits seen on CHIP2 should be predicted, in spatial order'
    assert np.all(left[slitmask.alignment_slit] == -1), \
        'Alignment slits should not be expected on the detector'
    on = left != -1
    assert np.all(right[on] > left[on]), \
        'Right edges should lie at larger spatial pixels than left edges'

    # Slit centers (spatial pixel at the central spectral row) traced in the
    # flat field of the development-suite data set for this mask
    traced = np.array([336., 396., 446., 522., 560., 665., 718., 850., 998.])
    predicted = ((left + right) / 2.)[sortindx][on_det]
    assert np.all(np.absolute(predicted - traced) < 3.), \
        'Predicted slit centers should match the traced slits to within a few pixels'
    # Slit lengths: LEN at 0.126 x 2 arcsec per binned pixel
    assert np.allclose(right[on] - left[on], slitmask.onsky[on,2] / 0.252, rtol=0.01), \
        'Predicted slit lengths should be LEN converted to binned pixels'
