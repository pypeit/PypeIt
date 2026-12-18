"""
Module to run tests on core/meta.py
"""
import numpy as np
import pytest

from astropy import units
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, TETE
from astropy.io import fits
from astropy.time import Time

from pypeit.core import meta
from pypeit.spectrographs.util import load_spectrograph

# TODO -- We could use *many* more tests on core/meta.py

def test_meta():
    # Constructr the simple dicg
    d = meta.get_meta_data_model()
    assert 'mjd' in d.keys(), 'MJD not in keys'
    assert isinstance(d, dict)




# Location (GTC) and time used to test the parallactic angle
TEST_LON, TEST_LAT, TEST_ELEV = -17.8919, 28.7566, 2267.0
TEST_TIME = Time('2026-10-28T21:15:03.011')


def _radec_from_altaz(alt, az, obstime=TEST_TIME):
    """ICRS RA, Dec (deg) of the position with the given altitude and azimuth (deg)."""
    location = EarthLocation.from_geodetic(TEST_LON*units.deg, TEST_LAT*units.deg,
                                           TEST_ELEV*units.m)
    coord = SkyCoord(alt=alt*units.deg, az=az*units.deg,
                     frame=AltAz(obstime=obstime, location=location)).icrs
    return coord.ra.deg, coord.dec.deg


def test_parallactic_angle_convention():
    # The zenith is due North of a target on the meridian, south of the zenith ...
    q = meta.parallactic_angle(*_radec_from_altaz(60., 180.), TEST_TIME,
                               TEST_LON, TEST_LAT, TEST_ELEV)
    assert abs(np.rad2deg(q)) < 0.5
    # ... and due South of a target on the meridian, north of the zenith
    q = meta.parallactic_angle(*_radec_from_altaz(60., 0.), TEST_TIME,
                               TEST_LON, TEST_LAT, TEST_ELEV)
    assert abs(abs(np.rad2deg(q)) - 180.) < 0.5
    # The zenith is to the East of a target in the West, and vice versa
    q = meta.parallactic_angle(*_radec_from_altaz(45., 270.), TEST_TIME,
                               TEST_LON, TEST_LAT, TEST_ELEV)
    assert 0 < q < np.pi
    q = meta.parallactic_angle(*_radec_from_altaz(45., 90.), TEST_TIME,
                               TEST_LON, TEST_LAT, TEST_ELEV)
    assert -np.pi < q < 0


def test_parallactic_angle_formula():
    # Compare with tan(q) = sin(H) / (tan(phi) cos(dec) - sin(dec) cos(H)),
    # evaluated with the apparent coordinates of date.  The two differ only by
    # the precession of the pole since J2000 (~0.1 deg in the 2020s).
    location = EarthLocation.from_geodetic(TEST_LON*units.deg, TEST_LAT*units.deg,
                                           TEST_ELEV*units.m)
    ra, dec = 327.8133, 10.0
    times = TEST_TIME + np.linspace(-5., 5., 11)*units.hour
    app = SkyCoord(ra*units.deg, dec*units.deg).transform_to(
        TETE(obstime=times, location=location))
    ha = (times.sidereal_time('apparent', longitude=location.lon) - app.ra).rad
    phi = location.lat.rad
    q_formula = np.arctan2(np.sin(ha), np.tan(phi)*np.cos(app.dec.rad)
                           - np.sin(app.dec.rad)*np.cos(ha))
    q = np.array([meta.parallactic_angle(ra, dec, t, TEST_LON, TEST_LAT, TEST_ELEV)
                  for t in times])
    # Wrap the difference to [-pi, pi)
    dq = np.angle(np.exp(1j*(q - q_formula)))
    assert np.all(np.absolute(np.rad2deg(dq)) < 0.2)


def test_parallactic_angle_midpoint():
    ra, dec = 327.8133, 28.8346
    exptime = 600.
    q = meta.parallactic_angle(ra, dec, TEST_TIME, TEST_LON, TEST_LAT, TEST_ELEV,
                               exptime=exptime)
    q_mid = meta.parallactic_angle(ra, dec, TEST_TIME + exptime/2*units.s,
                                   TEST_LON, TEST_LAT, TEST_ELEV)
    assert q == pytest.approx(q_mid, abs=1e-12)
    # An MJD and an ISOT string give the same result
    q_mjd = meta.parallactic_angle(ra, dec, TEST_TIME.mjd, TEST_LON, TEST_LAT, TEST_ELEV,
                                   exptime=exptime)
    q_str = meta.parallactic_angle(ra, dec, TEST_TIME.isot, TEST_LON, TEST_LAT, TEST_ELEV,
                                   exptime=exptime)
    assert q_mjd == pytest.approx(q, abs=1e-8)
    assert q_str == pytest.approx(q, abs=1e-12)


def test_gtc_maat_parangle():
    # Header cards from a GTC/MAAT frame (0006652087, 2026-10-28)
    hdr = fits.Header()
    hdr['RA'] = '21:51:15.193'
    hdr['DEC'] = '28:50:04.634'
    hdr['DATE-OBS'] = '2026-10-28T21:15:03.011'
    hdr['MJD-OBS'] = 61341.8858732278
    hdr['EXPTIME'] = 100.
    rotang, ipa = -141.718611111111, 127.215000000001
    spec = load_spectrograph('gtc_maat')
    q = spec.get_meta_value([hdr], 'parangle')
    # The parallactic angle is computed from DATE-OBS, at the exposure midpoint
    assert q == pytest.approx(spec.compute_parangle([hdr], obstime=Time(hdr['DATE-OBS'])),
                              abs=1e-12)
    # GTC rotator angles, recorded at the start of the exposure, follow
    # ROTANG = IPA - parangle - 180 deg (to within 0.16 deg for 134 MAAT
    # science frames taken in December 2026)
    ra, dec = meta.convert_radec(hdr['RA'], hdr['DEC'])
    q_start = meta.parallactic_angle(ra, dec, hdr['DATE-OBS'], spec.telescope['longitude'],
                                     spec.telescope['latitude'], spec.telescope['elevation'])
    assert np.rad2deg(q_start) == pytest.approx(ipa - rotang - 180., abs=0.1)
    # By default, compute_parangle starts the exposure at MJD-OBS
    assert spec.compute_parangle([hdr]) == pytest.approx(
        meta.parallactic_angle(ra, dec, hdr['MJD-OBS'], spec.telescope['longitude'],
                               spec.telescope['latitude'], spec.telescope['elevation'],
                               exptime=hdr['EXPTIME']), abs=1e-12)


def test_gtc_parangle_card_ignored():
    # Header cards from a GTC/MAAT frame (0006652087, 2026-10-28)
    hdr = fits.Header()
    hdr['RA'] = '21:51:15.193'
    hdr['DEC'] = '28:50:04.634'
    hdr['DATE-OBS'] = '2026-10-28T21:15:03.011'
    hdr['MJD-OBS'] = 61341.8858732278
    hdr['EXPTIME'] = 100.
    q = load_spectrograph('gtc_maat').get_meta_value([hdr], 'parangle')
    # The raw headers have no PARANGLE card; it is only found in spec2d
    # headers, where it was written by PypeIt (as 0 by older versions).  Both
    # OSIRIS+ and MAAT always compute the angle.
    hdr['PARANGLE'] = 0.
    for name in ['gtc_maat', 'gtc_osiris_plus']:
        spec = load_spectrograph(name)
        assert spec.get_meta_value([hdr], 'parangle') == pytest.approx(q, abs=1e-12), \
            f'{name} should compute the parallactic angle, not read the PARANGLE card'
    # spec2d files are written by PypeIt, and usually their cards are read back.
    # Their RA and Dec are in degrees.
    hdr['RA'], hdr['DEC'] = meta.convert_radec(hdr['RA'], hdr['DEC'])
    hdr['PIPELINE'] = 'PYPEIT'
    for name in ['gtc_maat', 'gtc_osiris_plus']:
        spec = load_spectrograph(name)
        assert spec.get_meta_value([hdr], 'parangle') == pytest.approx(q, abs=1e-12), \
            f'{name} should not read the PARANGLE card of a spec2d file'


def test_gtc_maat_spec2d_header():
    # Header cards from a GTC/MAAT frame (0006773500, 2026-12-03)
    hdr = fits.Header()
    hdr['RA'] = 8.728883333333333
    hdr['DEC'] = -9.286065833333334
    hdr['DATE-OBS'] = '2026-12-03T23:46:22.011'
    hdr['EXPTIME'] = 1200.
    # The spec2d files have the airmass at the start of the exposure, and the
    # slit width of the version of PypeIt that wrote them
    hdr['AIRMASS'] = 1.7733
    hdr['SLITWID'] = 0.305 / 3600.
    hdr['PIPELINE'] = 'PYPEIT'
    spec = load_spectrograph('gtc_maat')
    assert spec.get_meta_value([hdr], 'airmass') == pytest.approx(1.8655, abs=1e-3), \
        'The airmass should be computed at the midpoint of the exposure'
    assert spec.get_meta_value(hdr, 'slitwid')*3600. == pytest.approx(0.313, abs=1e-6), \
        'The width of the slices should not be read from the spec2d file'


def test_gtc_maat_airmass():
    # Header cards from a GTC/MAAT frame (0006652087, 2026-10-28)
    hdr = fits.Header()
    hdr['RA'] = '21:51:15.193'
    hdr['DEC'] = '28:50:04.634'
    hdr['DATE-OBS'] = '2026-10-28T21:15:03.011'
    hdr['MJD-OBS'] = 61341.8858732278
    hdr['EXPTIME'] = 100.
    hdr['AIRMASS'] = 1.0116837099122
    spec = load_spectrograph('gtc_maat')
    ra, dec = meta.convert_radec(hdr['RA'], hdr['DEC'])
    loc = (spec.telescope['longitude'], spec.telescope['latitude'],
           spec.telescope['elevation'])
    # The airmass is computed from DATE-OBS, at the exposure midpoint
    airmass = spec.get_meta_value([hdr], 'airmass')
    assert airmass == pytest.approx(
        meta.airmass(ra, dec, hdr['DATE-OBS'], *loc, exptime=hdr['EXPTIME']), abs=1e-12)
    assert airmass == pytest.approx(spec.compute_airmass([hdr], obstime=hdr['DATE-OBS']),
                                    abs=1e-12)
    # The AIRMASS card is the value at the start of the exposure
    assert meta.airmass(ra, dec, hdr['DATE-OBS'], *loc) == pytest.approx(hdr['AIRMASS'],
                                                                         abs=0.01)
    # If the pointing is below the horizon (e.g. calibrations taken with the
    # telescope parked), the AIRMASS card is used
    hdr['DEC'] = '-80:00:00'
    assert spec.get_meta_value([hdr], 'airmass') == hdr['AIRMASS']
