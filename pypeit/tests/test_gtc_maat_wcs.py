"""
Tests of the orientation of the WCS of GTC/MAAT frames.
"""
from astropy.coordinates import SkyCoord
from astropy.io import fits
import numpy as np
import pytest

from pypeit.spectrographs.util import load_spectrograph

# Header cards of MAAT science frames: RA, DEC, DATE-OBS, EXPTIME, IPA, ROTANG,
# CAT-RA, CAT-DEC
FRAMES = {
    # The telescope follows a position angle on the sky
    '0006773529': ('07:16:39.633', '38:19:22.730', '2026-12-04T02:53:17.011', 1200.,
                   127.215000000001, 79.5419444444444, '07:16:34.530', '38:21:08.092'),
    '0006773491': ('00:34:55.363', '-09:19:32.218', '2026-12-03T22:39:36.010', 1200.,
                   210., -2.275, '00:35:01.880', '-09:18:17.611'),
    '0006773500': ('00:34:54.932', '-09:17:09.837', '2026-12-03T23:46:22.011', 1200.,
                   282., 56.3763888888889, '00:35:01.880', '-09:18:17.611'),
    # The rotator is held at a fixed angle, so IPA is not an angle on the sky
    '0006652112': ('21:51:14.825', '28:53:35.906', '2026-10-28T22:26:17.011', 100.,
                   100., 100., '21:51:11.047', '28:51:50.021'),
    '0006656501': ('21:51:01.863', '28:51:20.761', '2026-10-29T20:21:52.011', 100.,
                   150., 150., '21:51:11.047', '28:51:50.021')
}


class MockSlits:
    """
    Slits of a fixed length, as needed by the ``get_wcs`` method.
    """
    @staticmethod
    def get_slitlengths(median=False):
        """
        Return the length of each slit (pixels).
        """
        return np.full(23, 40.)


def _header(frame):
    """
    Build the header of one of the frames.
    """
    hdr = fits.Header()
    keys = ['RA', 'DEC', 'DATE-OBS', 'EXPTIME', 'IPA', 'ROTANG', 'CAT-RA', 'CAT-DEC']
    for key, value in zip(keys, FRAMES[frame]):
        hdr[key] = value
    hdr['CCDSUM'] = '1 2'
    hdr['EQUINOX'] = 2000.
    return hdr


def _pixel_vector(wcs, dx, dy):
    """
    Length (arcsec) and position angle (degrees, North through East) of a step
    in the spatial pixel coordinates of a WCS.
    """
    ra, dec, _ = wcs.wcs_pix2world([10., 10. + dx], [20., 20. + dy], [0., 0.], 0)
    coord = SkyCoord(ra, dec, unit='deg')
    return coord[0].separation(coord[1]).arcsec, coord[0].position_angle(coord[1]).deg


def _angle_diff(ang1, ang2):
    """
    Difference between two angles in degrees, in the range [-180, 180).
    """
    return (ang1 - ang2 + 180.) % 360. - 180.


def test_position_angle_tracked():
    spec = load_spectrograph('gtc_maat')
    for frame, expected in [
        ('0006773529', 1.87), ('0006773491', 84.655), ('0006773500', 156.655)
    ]:
        posang = spec.sky_position_angle(_header(frame))
        assert posang == pytest.approx(expected, abs=1e-8), \
            f'{frame}: the position angle should be IPA - 127.215 + 1.87 deg'


def test_position_angle_fixed_rotator():
    # IPA is a copy of ROTANG in these frames.  The second one was taken east
    # of the meridian, the first one west of it.
    spec = load_spectrograph('gtc_maat')
    for frame, parangle in [('0006652112', 83.9), ('0006656501', -95.8)]:
        hdr = _header(frame)
        expected = hdr['ROTANG'] + parangle + 180. - 127.215 + 1.87
        posang = spec.sky_position_angle(hdr)
        assert _angle_diff(posang, expected) == pytest.approx(0., abs=0.2), \
            f'{frame}: the position angle should be given by the rotator and parallactic angles'


def test_field_center():
    # The targets are in the MAAT field, within a few arcsec of its center,
    # whatever the rotator angle.  The pointing is 2 arcmin away.
    spec = load_spectrograph('gtc_maat')
    for frame in FRAMES:
        hdr = _header(frame)
        pointing = SkyCoord(f"{hdr['RA']} {hdr['DEC']}", unit=('hourangle', 'deg'))
        target = SkyCoord(f"{hdr['CAT-RA']} {hdr['CAT-DEC']}", unit=('hourangle', 'deg'))
        center = spec.field_center(hdr, spec.sky_position_angle(hdr))
        assert center.separation(pointing).arcsec == pytest.approx(121.6, abs=0.1), \
            f'{frame}: MAAT is 121.6 arcsec from the pointing of the telescope'
        assert center.separation(target).arcsec < 9., \
            f'{frame}: the target should be in the MAAT field'


def test_no_position_angle_cards():
    # e.g., simulated data
    hdr = _header('0006773491')
    del hdr['IPA']
    del hdr['ROTANG']
    spec = load_spectrograph('gtc_maat')
    assert spec.sky_position_angle(hdr) == 0., \
        'The position angle should be 0 if the header does not record it'
    pointing = SkyCoord(f"{hdr['RA']} {hdr['DEC']}", unit=('hourangle', 'deg'))
    assert spec.field_center(hdr, 0.).separation(pointing).arcsec < 0.01, \
        'The center of the field should be the RA and Dec of the header'


def test_wcs_orientation():
    spec = load_spectrograph('gtc_maat')
    for frame, posang in [('0006773529', 1.87), ('0006773491', 84.655), ('0006773500', 156.655)]:
        hdr = _header(frame)
        wcs = spec.get_wcs(hdr, MockSlits(), 0.125, 4000., 1.)
        # The middle of the central slice (slices are counted from 0)
        ra, dec, _ = wcs.wcs_pix2world([11.], [20.], [0.], 0)
        center = spec.field_center(hdr, spec.sky_position_angle(hdr))
        assert center.separation(SkyCoord(ra[0], dec[0], unit='deg')).arcsec < 1e-3, \
            f'{frame}: the center of the field should be in the middle of the central slice'
        # Along the slices
        step, angle = _pixel_vector(wcs, 0., 1.)
        assert step == pytest.approx(0.25, abs=1e-4), 'Wrong pixel scale along the slices'
        assert _angle_diff(angle, posang) == pytest.approx(0., abs=0.1), \
            f'{frame}: the slices should be along the position angle of the field'
        # Across the slices; e.g., West if North is along the slices
        step, angle = _pixel_vector(wcs, 1., 0.)
        assert step == pytest.approx(0.316, abs=1e-4), 'Wrong pixel scale across the slices'
        assert _angle_diff(angle, posang - 90.) == pytest.approx(0., abs=0.1), \
            f'{frame}: the slice number should increase 90 deg clockwise from the slices'
