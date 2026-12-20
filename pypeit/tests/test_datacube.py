"""
Module to run tests on datacube generation
"""

from types import SimpleNamespace

from astropy.table import Table
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from astropy.io import fits
import astropy.units as u
from astropy.coordinates import SkyCoord
from IPython import embed
import numpy as np
import pytest

from pypeit import log
from pypeit import PypeItError
from pypeit import utils
from pypeit import slittrace
from pypeit import alignframe
from pypeit import sensfunc
from pypeit import spec2dobj
from pypeit.core import datacube
from pypeit.core import flux_calib
from pypeit.core.flexure import calculate_image_phase
from pypeit.coadd3d import arc_line_range, CoAdd3D, DataCube, SlicerIFUCoAdd3D
from pypeit.scripts.coadd_datacube import CoAddDataCube
from pypeit.spectrographs.util import load_spectrograph


def make_test_datacube(whitelight_range=None):
    """
    Construct a small DataCube object for datamodel tests.
    """
    wave = np.linspace(5000.0, 5018.0, 10)
    flux = np.ones((wave.size, 4, 5), dtype=float)
    sig = np.ones_like(flux)
    bpm = np.zeros(flux.shape, dtype=np.uint8)
    blaze_wave = np.array([wave[0], wave[-1]])
    blaze_spec = np.ones(2, dtype=float)
    return DataCube(
        flux, sig, bpm, wave, 'keck_kcrm', blaze_wave, blaze_spec,
        whitelight_range=whitelight_range, fluxed=False
    )


def make_test_cube_wcs():
    """
    Construct a simple 3D WCS for DataCube I/O tests.
    """
    wcs = WCS(naxis=3)
    wcs.wcs.crpix = [1.0, 1.0, 1.0]
    wcs.wcs.cdelt = [-1.0e-4, 1.0e-4, 2.0]
    wcs.wcs.crval = [150.0, 2.0, 5000.0]
    wcs.wcs.cunit = ['deg', 'deg', 'Angstrom']
    wcs.wcs.ctype = ['RA---TAN', 'DEC--TAN', 'WAVE']
    return wcs


def test_datacube_whitelight_range_datamodel(tmp_path):
    wl_range = np.array([5004.0, 5012.0])
    cube = make_test_datacube(whitelight_range=wl_range)

    assert np.allclose(cube.resolve_whitelight_range([None, None]), wl_range), \
        'resolve_whitelight_range([None, None]) should fall back to the stored default range'
    assert np.allclose(cube.resolve_whitelight_range([5006.0, None]), [5006.0, 5012.0]), \
        'a user-supplied lower bound should override the default, keeping the default upper bound'
    assert np.allclose(cube.resolve_whitelight_range([None, 5010.0]), [5004.0, 5010.0]), \
        'a user-supplied upper bound should override the default, keeping the default lower bound'
    assert np.allclose(cube.resolve_whitelight_range([5002.0, 5016.0]), [5002.0, 5016.0]), \
        'fully user-supplied bounds should be returned unchanged'

    ofile = tmp_path / 'spec3d_test.fits'
    cube.to_file(str(ofile), hdr=make_test_cube_wcs().to_header(), overwrite=True)
    read_cube = DataCube.from_file(str(ofile))
    assert np.allclose(read_cube.whitelight_range, wl_range), \
        'whitelight_range did not survive a FITS write/read round trip'
    assert np.allclose(read_cube.resolve_whitelight_range([None, None]), wl_range), \
        'resolve_whitelight_range should still recover the stored default after a round trip'

    int_range_cube = make_test_datacube(whitelight_range=[5004, 5012])
    assert np.issubdtype(int_range_cube.whitelight_range.dtype, np.floating), \
        'whitelight_range should be cast to float even when given as integers'
    assert np.allclose(int_range_cube.whitelight_range, wl_range), \
        'integer whitelight_range input should be preserved numerically'

    # Old cubes do not have the new datamodel field.  They should still load,
    # and extraction should fall back to the full saved cube wavelength range.
    old_cube = make_test_datacube(whitelight_range=None)
    old_file = tmp_path / 'spec3d_old.fits'
    old_cube.to_file(str(old_file), hdr=make_test_cube_wcs().to_header(), overwrite=True)
    with fits.open(old_file, mode='update') as hdu:
        for ext in hdu[1:]:
            ext.header['DMODVER'] = '1.2.0'

    read_old_cube = DataCube.from_file(str(old_file))
    assert read_old_cube.whitelight_range is None, \
        'a pre-1.3.0 cube on disk should load with whitelight_range unset, not a stale/garbage value'
    assert np.allclose(
        read_old_cube.resolve_whitelight_range([None, None]),
        [read_old_cube.wave.min(), read_old_cube.wave.max()]
    ), 'a cube with no stored whitelight_range should fall back to the full saved wavelength range'

photutils_required = pytest.mark.skipif(
    datacube.DAOStarFinder is None, reason='photutils not installed'
)


def make_point_source_image(ra, dec, dspat, wcs,
                            n_pix=100, fwhm_arcsec=None):
    """
    Create a 100x100 pixel image of a point source modelled as a 2D Gaussian.

    Parameters
    ----------
    ra : float
        Right ascension of the point source in degrees.
    dec : float
        Declination of the point source in degrees.
    dspat : float
        Spatial pixel size in arcseconds.
    wcs : astropy.wcs.WCS
        Astropy WCS object describing the coordinate system.
        Only the spatial axes are used.
    n_pix : int, optional
        Number of pixels along each axis of the output image. Default is 100.
    fwhm_arcsec : float, optional
        The FWHM of the PSF in arcseconds. Default is None.

    Returns
    -------
    image : ndarray, shape (100, 100)
        Normalised 2D Gaussian image. Peak value is 1.0.
    x_cen : float
        Sub-pixel x (column) position of the source in the image.
    y_cen : float
        Sub-pixel y (row) position of the source in the image.
    """
    # Default PSF FWHM: 6 pixels
    _fwhm_arcsec = 6 * dspat if fwhm_arcsec is None else fwhm_arcsec

    # Convert FWHM to sigma in pixels
    fwhm_pix = _fwhm_arcsec / dspat
    sigma_pix = fwhm_pix / (2.0 * np.sqrt(2.0 * np.log(2.0)))

    # Get the source position in output image pixel coords
    src_pix = wcs.wcs_world2pix(ra, dec, 0)
    x_cen_out, y_cen_out = src_pix[0], src_pix[1]

    # Evaluate 2D Gaussian on the pixel grid
    x = np.arange(n_pix, dtype=np.float64)  # column indices
    y = np.arange(n_pix, dtype=np.float64)  # row indices
    xx, yy = np.meshgrid(x, y)  # shape (100, 100)

    image = np.exp(
        -((xx - x_cen_out) ** 2 + (yy - y_cen_out) ** 2) / (2.0 * sigma_pix ** 2)
    )

    return image

def test_align_phase():
    numiter = 5  # This is the same number of iterations used in the coadd3d run_align() method
    ref_idx = 0
    _dspat = 0.2*u.arcsec  # Spatial pixel scale
    fwhm = 4*_dspat
    ra1, dec1 = 130.0*u.deg, 35.0*u.deg  # Pick two random numbers
    cosdec = np.cos(dec1.to(u.radian).value)
    offs_ra, offs_dec = 1.0*u.arcsec, -1.5*u.arcsec
    # Compute second coordinates using pre-defined offset
    ra2, dec2 = ra1 + offs_ra, dec1 + offs_dec
    # Build a simple TAN-projected WCS
    n_pix = 100
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [n_pix//2, n_pix//2]
    wcs.wcs.cdelt = [-_dspat.to(u.deg).value, _dspat.to(u.deg).value]
    wcs.wcs.crval = [ra1.to(u.deg).value, dec1.to(u.deg).value]  # RA, Dec in degrees
    wcs.wcs.ctype = ['RA---TAN', 'DEC--TAN']

    # Define two coordinates
    coord1 = SkyCoord(ra=ra1, dec=dec1, frame='icrs')
    coord2 = SkyCoord(ra=ra2, dec=dec2, frame='icrs')

    # Calculate and check the separation
    dra, ddec = coord1.spherical_offsets_to(coord2)
    assert np.isclose(dra.to(u.arcsec).value, offs_ra.to(u.arcsec).value*cosdec, atol=0.001), \
        'test setup error: injected RA separation (with cos(dec) factor) does not match ' \
        'the requested offset'
    assert np.isclose(ddec.to(u.arcsec).value, offs_dec.to(u.arcsec).value, atol=0.001), \
        'test setup error: injected Dec separation does not match the requested offset'

    # Loop through iterations to find the offsets using the PHASE method
    # Set up the offsets arrays that will be computed by the spatial alignment methods
    ra_offsets, dec_offsets = np.zeros(2) * u.deg, np.zeros(2) * u.deg
    for ii in range(numiter):
        # Generate two images wih the current RA, Dec and offsets
        img1 = make_point_source_image(ra1-ra_offsets[0], dec1-dec_offsets[0], _dspat.value, wcs,
                                       fwhm_arcsec=fwhm.value, n_pix=n_pix)
        img2 = make_point_source_image(ra2-ra_offsets[1], dec2-dec_offsets[1], _dspat.value, wcs,
                                       fwhm_arcsec=fwhm.value, n_pix=n_pix)
        wl_imgs = [img1, img2]
        # Select the reference image (i.e. the one that doesn't shift)
        ref_img = wl_imgs[ref_idx].copy()
        # Compute the offsets between all images
        for ff in range(len(wl_imgs)):
            dec_shift, ra_shift = calculate_image_phase(
                ref_img.copy(), wl_imgs[ff], maskval=0.0
            )
            # Convert pixel shift to degrees shift
            ra_shift *= -_dspat.to(u.deg)/cosdec
            dec_shift *= _dspat.to(u.deg)
            # Update the offsets for the next iteration
            ra_offsets[ff] -= ra_shift.to(u.deg)
            dec_offsets[ff] -= dec_shift.to(u.deg)

    # Check that the offsets agree to within 1/3 of a pixel
    atol = _dspat.to(u.arcsec).value/3
    assert np.isclose(ra_offsets[0].to(u.arcsec).value, 0.0, atol=atol), \
        'phase method: the reference image should recover a zero RA offset relative to itself'
    assert np.isclose(dec_offsets[0].to(u.arcsec).value, 0.0, atol=atol), \
        'phase method: the reference image should recover a zero Dec offset relative to itself'
    assert np.isclose(ra_offsets[1].to(u.arcsec).value, offs_ra.to(u.arcsec).value, atol=atol), \
        'phase method: recovered RA offset does not match the injected offset'
    assert np.isclose(dec_offsets[1].to(u.arcsec).value, offs_dec.to(u.arcsec).value, atol=atol), \
        'phase method: recovered Dec offset does not match the injected offset'


def test_align_cc():
    numiter = 5  # This is the same number of iterations used in the coadd3d run_align() method
    ref_idx = 0
    _dspat = 0.2 * u.arcsec  # Spatial pixel scale
    fwhm = 4 * _dspat
    ra1, dec1 = 130.0 * u.deg, 35.0 * u.deg  # Pick two random numbers
    cosdec = np.cos(dec1.to(u.radian).value)
    offs_ra, offs_dec = 1.0 * u.arcsec, -1.5 * u.arcsec
    # Compute second coordinates using pre-defined offset
    ra2, dec2 = ra1 + offs_ra, dec1 + offs_dec
    # Build a simple TAN-projected WCS
    n_pix = 100
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [n_pix // 2, n_pix // 2]
    wcs.wcs.cdelt = [-_dspat.to(u.deg).value, _dspat.to(u.deg).value]
    wcs.wcs.crval = [ra1.to(u.deg).value, dec1.to(u.deg).value]  # RA, Dec in degrees
    wcs.wcs.ctype = ['RA---TAN', 'DEC--TAN']

    # Define two coordinates
    coord1 = SkyCoord(ra=ra1, dec=dec1, frame='icrs')
    coord2 = SkyCoord(ra=ra2, dec=dec2, frame='icrs')

    # Calculate and check the separation
    dra, ddec = coord1.spherical_offsets_to(coord2)
    assert np.isclose(dra.to(u.arcsec).value, offs_ra.to(u.arcsec).value * cosdec, atol=0.001), \
        'test setup error: injected RA separation (with cos(dec) factor) does not match ' \
        'the requested offset'
    assert np.isclose(ddec.to(u.arcsec).value, offs_dec.to(u.arcsec).value, atol=0.001), \
        'test setup error: injected Dec separation does not match the requested offset'

    # Loop through iterations to find the offsets using the CC method
    # Set up the offsets arrays that will be computed by the spatial alignment methods
    ra_offsets, dec_offsets = np.zeros(2) * u.deg, np.zeros(2) * u.deg
    for ii in range(numiter):
        # Generate two images wih the current RA, Dec and offsets
        img1 = make_point_source_image(ra1-ra_offsets[0], dec1-dec_offsets[0], _dspat.value, wcs,
                                       fwhm_arcsec=fwhm.value, n_pix=n_pix)
        img2 = make_point_source_image(ra2-ra_offsets[1], dec2-dec_offsets[1], _dspat.value, wcs,
                                       fwhm_arcsec=fwhm.value, n_pix=n_pix)
        wl_imgs = [img1, img2]
        # Select the reference image (i.e. the one that doesn't shift)
        ref_img = wl_imgs[ref_idx].copy()
        # Compute the offsets between all images
        for ff in range(len(wl_imgs)):
            dec_shift, ra_shift = calculate_image_phase(
                ref_img.copy(), wl_imgs[ff], maskval=0.0, force_cc=True
            )
            # Convert pixel shift to degrees shift
            ra_shift *= -_dspat.to(u.deg)/cosdec
            dec_shift *= _dspat.to(u.deg)
            # Update the offsets for the next iteration
            ra_offsets[ff] -= ra_shift.to(u.deg)
            dec_offsets[ff] -= dec_shift.to(u.deg)

    # Check that the offsets agree to within 1/3 of a pixel
    atol = _dspat.to(u.arcsec).value/3
    assert np.isclose(ra_offsets[0].to(u.arcsec).value, 0.0, atol=atol), \
        'cc method: the reference image should recover a zero RA offset relative to itself'
    assert np.isclose(dec_offsets[0].to(u.arcsec).value, 0.0, atol=atol), \
        'cc method: the reference image should recover a zero Dec offset relative to itself'
    assert np.isclose(ra_offsets[1].to(u.arcsec).value, offs_ra.to(u.arcsec).value, atol=atol), \
        'cc method: recovered RA offset does not match the injected offset'
    assert np.isclose(dec_offsets[1].to(u.arcsec).value, offs_dec.to(u.arcsec).value, atol=atol), \
        'cc method: recovered Dec offset does not match the injected offset'


@photutils_required
def test_align_fit():
    numiter = 5  # This is the same number of iterations used in the coadd3d run_align() method
    ref_idx = 0
    _dspat = 0.2 * u.arcsec  # Spatial pixel scale
    fwhm = 4 * _dspat
    ra1, dec1 = 130.0 * u.deg, 35.0 * u.deg  # Pick two random numbers
    cosdec = np.cos(dec1.to(u.radian).value)
    offs_ra, offs_dec = 1.0 * u.arcsec, -1.5 * u.arcsec
    # Compute second coordinates using pre-defined offset
    ra2, dec2 = ra1 + offs_ra, dec1 + offs_dec
    # Build a simple TAN-projected WCS
    n_pix = 100
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [n_pix // 2, n_pix // 2]
    wcs.wcs.cdelt = [-_dspat.to(u.deg).value, _dspat.to(u.deg).value]
    wcs.wcs.crval = [ra1.to(u.deg).value, dec1.to(u.deg).value]  # RA, Dec in degrees
    wcs.wcs.ctype = ['RA---TAN', 'DEC--TAN']

    # Define two coordinates
    coord1 = SkyCoord(ra=ra1, dec=dec1, frame='icrs')
    coord2 = SkyCoord(ra=ra2, dec=dec2, frame='icrs')

    # Calculate and check the separation
    dra, ddec = coord1.spherical_offsets_to(coord2)
    assert np.isclose(dra.to(u.arcsec).value, offs_ra.to(u.arcsec).value * cosdec, atol=0.001), \
        'test setup error: injected RA separation (with cos(dec) factor) does not match ' \
        'the requested offset'
    assert np.isclose(ddec.to(u.arcsec).value, offs_dec.to(u.arcsec).value, atol=0.001), \
        'test setup error: injected Dec separation does not match the requested offset'

    # Loop through iterations to find the offsets using the FIT method
    # Set up the offsets arrays that will be computed by the spatial alignment methods
    ra_offsets, dec_offsets = np.zeros(2) * u.deg, np.zeros(2) * u.deg
    for ii in range(numiter):
        # Generate two images wih the current RA, Dec and offsets
        img1 = make_point_source_image(ra1-ra_offsets[0], dec1-dec_offsets[0], _dspat.value, wcs,
                                       fwhm_arcsec=fwhm.value, n_pix=n_pix)
        img2 = make_point_source_image(ra2-ra_offsets[1], dec2-dec_offsets[1], _dspat.value, wcs,
                                       fwhm_arcsec=fwhm.value, n_pix=n_pix)
        wl_imgs = [img1, img2]
        numfiles = len(wl_imgs)
        # Compute the offsets between all images
        ra_pix_star = np.zeros(len(wl_imgs))
        dec_pix_star = np.zeros(len(wl_imgs))
        for ff in range(numfiles):
            popt, pcov, model, init_obj_position, flux_opt, sigma_opt = \
                datacube.fitGaussian2D(
                    wl_imgs[ff],
                    # ivar=utils.inverse(np.square(sig_imgs[ff])),
                    # gpm=np.logical_not(bpm_imgs[ff]),
                    fwhm=fwhm.value/_dspat.value, norm=False
            )
            gaussian_position = popt[1], popt[2]
            ra_pix_star[ff], dec_pix_star[ff] = gaussian_position
        ra_shifts = -(ra_pix_star[ref_idx] - ra_pix_star) * _dspat / cosdec
        dec_shifts = (dec_pix_star[ref_idx] - dec_pix_star) * _dspat
        ra_offsets = [ra_offsets[ff] - ra_shifts[ff] for ff in range(numfiles)]
        dec_offsets = [dec_offsets[ff] - dec_shifts[ff] for ff in range(numfiles)]

    # Check that the offsets agree to within 1/3 of a pixel
    atol = _dspat.to(u.arcsec).value/3
    assert np.isclose(ra_offsets[0].to(u.arcsec).value, 0.0, atol=atol), \
        'fit method: the reference image should recover a zero RA offset relative to itself'
    assert np.isclose(dec_offsets[0].to(u.arcsec).value, 0.0, atol=atol), \
        'fit method: the reference image should recover a zero Dec offset relative to itself'
    assert np.isclose(ra_offsets[1].to(u.arcsec).value, offs_ra.to(u.arcsec).value, atol=atol), \
        'fit method: recovered RA offset does not match the injected offset'
    assert np.isclose(dec_offsets[1].to(u.arcsec).value, offs_dec.to(u.arcsec).value, atol=atol), \
        'fit method: recovered Dec offset does not match the injected offset'


@photutils_required
def test_fitgaussian2d_ginga_xy_convention():
    """`fitGaussian2D` must return (x, y) = (column, row), matching Ginga/DS9.

    Uses a non-square image with two point sources of unequal brightness at
    positions with different row and column indices, so a transpose or a
    row/column swap cannot accidentally produce the right answer.
    """
    ny, nx = 20, 28
    bright_row, bright_col, bright_amp = 14, 7, 1.0
    faint_row, faint_col, faint_amp = 5, 21, 0.4
    sigma_pix = 1.3
    fwhm_pix = sigma_pix * 2.0 * np.sqrt(2.0 * np.log(2.0))

    yimg, ximg = np.mgrid[0:ny, 0:nx]
    image = (
        bright_amp * np.exp(-0.5 * (((ximg - bright_col) / sigma_pix) ** 2
                                     + ((yimg - bright_row) / sigma_pix) ** 2))
        + faint_amp * np.exp(-0.5 * (((ximg - faint_col) / sigma_pix) ** 2
                                      + ((yimg - faint_row) / sigma_pix) ** 2))
    )

    # Auto-detection (DAOStarFinder, n_brightest=1) must lock onto the bright source.
    popt, *_ = datacube.fitGaussian2D(image, fwhm=fwhm_pix, mask_edge=2, norm=False)
    assert np.isclose(popt[1], bright_col, atol=0.2), 'x (column) does not match the bright source'
    assert np.isclose(popt[2], bright_row, atol=0.2), 'y (row) does not match the bright source'

    # A manually-supplied (x, y) position must override auto-detection and lock
    # onto the source at that position, even though it is fainter.
    popt_manual, *_ = datacube.fitGaussian2D(
        image, init_obj_position=(faint_col, faint_row), fwhm=fwhm_pix, mask_edge=2, norm=False)
    assert np.isclose(popt_manual[1], faint_col, atol=0.2), \
        'manual_position did not lock the fit onto the faint source in x (column)'
    assert np.isclose(popt_manual[2], faint_row, atol=0.2), \
        'manual_position did not lock the fit onto the faint source in y (row)'


def test_gaussian2d_integrated_flux():
    """The ``intflux`` parameter of `gaussian2D` must be the integrated flux,
    including for an asymmetric and rotated Gaussian."""
    yy, xx = np.mgrid[-30:30:0.05, -30:30:0.05]
    model = datacube.gaussian2D((xx, yy), 250.0, 0.3, -0.2, 1.7, 0.8, 0.6, 0.0)
    assert np.isclose(np.sum(model) * 0.05**2, 250.0, rtol=1e-6), \
        'gaussian2D is not normalised to its integrated flux'


def _undersampled_star(x0, y0, sigma, flux, shape, noise, seed):
    """Image of a pixel-integrated, circular Gaussian star plus Gaussian noise."""
    from scipy.special import erf
    ny, nx = shape
    xedge, yedge = np.arange(nx + 1) - 0.5, np.arange(ny + 1) - 0.5
    fx = np.diff(0.5 * (1 + erf((xedge - x0) / np.sqrt(2) / sigma)))
    fy = np.diff(0.5 * (1 + erf((yedge - y0) / np.sqrt(2) / sigma)))
    return flux * np.outer(fy, fx) + np.random.default_rng(seed).normal(0, noise, shape)


@photutils_required
@pytest.mark.parametrize('fwhm', [0.81, 1.1])
def test_fitgaussian2d_undersampled_star(fwhm):
    """An undersampled star (most of its flux in two pixels, as for the KCWI
    GD50 datacube) must be fit at its position, with its integrated flux,
    without normalising the image.  The input FWHM of 0.81 pixels (the
    1.1 arcsec of the dev-suite extraction) is smaller than the FWHM of the
    star, so the DAOStarFinder position can be wrong by more than a pixel."""
    for seed in range(4):
        image = _undersampled_star(10.5, 7.1, 0.45, 700.0, (17, 24), 1.0, seed)
        popt, pcov, *_ = datacube.fitGaussian2D(image, fwhm=fwhm, norm=False)
        assert np.all(np.isfinite(pcov)), 'the 2D Gaussian fit of an undersampled star failed'
        assert np.isclose(popt[1], 10.5, atol=0.05) and np.isclose(popt[2], 7.1, atol=0.05), \
            'wrong position of an undersampled star'
        assert np.isclose(popt[0], 700.0, rtol=0.03), 'wrong integrated flux of an undersampled star'
        # The (pixel-integrated) width is sqrt(0.45**2 + 1/12) = 0.54 pixels
        assert np.allclose(popt[3:5], 0.54, atol=0.05), 'wrong width of an undersampled star'


@photutils_required
@pytest.mark.parametrize('x0, y0', [(9.70, 6.76), (9.83, 7.29), (10.25, 6.78)])
def test_fitgaussian2d_undersampled_star_positions(x0, y0):
    """Undersampled stars at positions where the DAOStarFinder position (with
    an input FWHM of 0.81 pixels) is more than 1.5 pixels from the star."""
    image = _undersampled_star(x0, y0, 0.45, 700.0, (17, 24), 1.0, 1)
    popt, pcov, *_ = datacube.fitGaussian2D(image, fwhm=0.81, norm=False)
    assert np.all(np.isfinite(pcov)), 'the 2D Gaussian fit of an undersampled star failed'
    assert np.isclose(popt[1], x0, atol=0.05) and np.isclose(popt[2], y0, atol=0.05), \
        'wrong position of an undersampled star'
    assert np.isclose(popt[0], 700.0, rtol=0.03), 'wrong integrated flux of an undersampled star'


@photutils_required
def test_fitgaussian2d_circular_fit(monkeypatch):
    """If the elliptical 2D Gaussian fit fails, the circular fit is adopted."""
    image = _undersampled_star(10.5, 7.1, 0.45, 700.0, (17, 24), 1.0, 0)
    curve_fit = datacube.opt.curve_fit

    def circular_only(func, xdata, ydata, p0=None, **kwargs):
        if len(p0) == 7:
            raise RuntimeError('Optimal parameters not found')
        return curve_fit(func, xdata, ydata, p0=p0, **kwargs)

    monkeypatch.setattr(datacube.opt, 'curve_fit', circular_only)
    popt, pcov, *_ = datacube.fitGaussian2D(image, fwhm=1.1, norm=False)
    assert np.isclose(popt[1], 10.5, atol=0.05) and np.isclose(popt[2], 7.1, atol=0.05), \
        'wrong position of the circular fit'
    assert np.isclose(popt[3], popt[4]) and popt[5] == 0, 'the circular fit was not adopted'
    assert np.isclose(popt[0], 700.0, rtol=0.03), 'wrong integrated flux of the circular fit'
    assert np.all(np.isfinite(np.delete(np.delete(pcov, 5, axis=0), 5, axis=1))), \
        'the covariance of the circular fit should be finite'
    assert np.all(np.isinf(pcov[5])), 'the orientation of the circular fit is undetermined'


@photutils_required
def test_fitgaussian2d_failed_fit(monkeypatch):
    """If the 2D Gaussian fit fails, the initial position and a symmetric
    Gaussian with the input FWHM are adopted (rather than raising an error)."""
    image = _undersampled_star(10.5, 7.1, 0.45, 700.0, (17, 24), 1.0, 0)

    def failed_fit(*args, **kwargs):
        raise RuntimeError('Optimal parameters not found')

    monkeypatch.setattr(datacube.opt, 'curve_fit', failed_fit)
    popt, pcov, model, init_pos, flux_opt, sigma_opt = datacube.fitGaussian2D(
        image, init_obj_position=(10.4, 7.0), fwhm=1.1, norm=False)
    assert np.allclose(popt[1:3], (10.4, 7.0)), 'the initial position was not adopted'
    fwhm2sigma = 1.0 / (2 * np.sqrt(2 * np.log(2)))
    assert np.allclose(popt[3:5], 1.1 * fwhm2sigma), 'the input FWHM was not adopted'
    assert np.all(np.isinf(pcov)), 'the covariance of a failed fit should be infinite'
    assert flux_opt > 0 and np.isfinite(sigma_opt), 'the optimal extraction failed'


@photutils_required
def test_extract_point_source_manual_position_selects_correct_source():
    """`extract_point_source` must extract the source at `manual_position`,
    not always the brightest source in the field.
    """
    nwave, ny, nx = 6, 20, 28
    bright_row, bright_col, bright_amp = 14, 7, 1.0
    faint_row, faint_col, faint_amp = 5, 21, 0.4
    sigma_pix = 1.3

    yimg, ximg = np.mgrid[0:ny, 0:nx]
    image2d = (
        bright_amp * np.exp(-0.5 * (((ximg - bright_col) / sigma_pix) ** 2
                                     + ((yimg - bright_row) / sigma_pix) ** 2))
        + faint_amp * np.exp(-0.5 * (((ximg - faint_col) / sigma_pix) ** 2
                                      + ((yimg - faint_row) / sigma_pix) ** 2))
    )
    flxcube = np.broadcast_to(image2d, (nwave, ny, nx)).copy()
    # The synthetic image is noise-free, so use a large (but finite) ivar to
    # give DAOStarFinder's internal S/N image (image * sqrt(ivar)) a healthy
    # signal well above its default 5-sigma detection threshold.
    ivarcube = np.full((nwave, ny, nx), 1.0e8)
    bpmcube = np.zeros((nwave, ny, nx), dtype=bool)
    wave = np.linspace(5000.0, 5010.0, nwave)

    dspat_arcsec = 0.3
    dspat_deg = dspat_arcsec / 3600.0
    wcscube = WCS(naxis=3)
    wcscube.wcs.crpix = [1.0, 1.0, 1.0]
    wcscube.wcs.crval = [150.0, 10.0, wave[0]]
    wcscube.wcs.cdelt = [-dspat_deg, dspat_deg, 2.0]
    wcscube.wcs.cunit = [u.deg, u.deg, u.Angstrom]
    wcscube.wcs.ctype = ['RA---TAN', 'DEC--TAN', 'WAVE']

    extract_kwargs = dict(
        exptime=1.0, fluxed=False, subpixel=5, boxcar_radius=1.0, fwhm=0.9,
        opt_prof_method='fit_gauss', spectrograph='keck_kcrm', show_qa=False
    )

    sobjs_auto, *_ = datacube.extract_point_source(
        wave, flxcube, ivarcube, bpmcube, wcscube, manual_position=None, **extract_kwargs)
    sobjs_bright, *_ = datacube.extract_point_source(
        wave, flxcube, ivarcube, bpmcube, wcscube,
        manual_position=(bright_col, bright_row), **extract_kwargs)
    sobjs_faint, *_ = datacube.extract_point_source(
        wave, flxcube, ivarcube, bpmcube, wcscube,
        manual_position=(faint_col, faint_row), **extract_kwargs)

    flux_auto = np.median(sobjs_auto[0].BOX_COUNTS)
    flux_bright = np.median(sobjs_bright[0].BOX_COUNTS)
    flux_faint = np.median(sobjs_faint[0].BOX_COUNTS)

    # With no manual position, auto-detection should lock onto the brighter source.
    assert np.isclose(flux_auto, flux_bright, rtol=0.05), \
        'auto-detection did not recover the same flux as the known bright source'
    # A manual position at the fainter source must override auto-detection and
    # recover roughly the expected (amplitude) flux ratio, not the bright flux.
    assert 0.2 * flux_bright < flux_faint < 0.6 * flux_bright, \
        'manual_position at the faint source did not recover the expected flux ratio'


@photutils_required
def test_extract_point_source_ra_dec_matches_extraction_position():
    """`extract_point_source` must set the returned SpecObj's RA/DEC to the
    sky position of the source actually used for extraction (the manual
    position, or the auto Gaussian-fit peak), not the cube's WCS reference
    point (CRVAL).
    """
    nwave, ny, nx = 6, 20, 28
    bright_row, bright_col, bright_amp = 14, 7, 1.0
    faint_row, faint_col, faint_amp = 5, 21, 0.4
    sigma_pix = 1.3

    yimg, ximg = np.mgrid[0:ny, 0:nx]
    image2d = (
        bright_amp * np.exp(-0.5 * (((ximg - bright_col) / sigma_pix) ** 2
                                     + ((yimg - bright_row) / sigma_pix) ** 2))
        + faint_amp * np.exp(-0.5 * (((ximg - faint_col) / sigma_pix) ** 2
                                      + ((yimg - faint_row) / sigma_pix) ** 2))
    )
    flxcube = np.broadcast_to(image2d, (nwave, ny, nx)).copy()
    ivarcube = np.full((nwave, ny, nx), 1.0e8)
    bpmcube = np.zeros((nwave, ny, nx), dtype=bool)
    wave = np.linspace(5000.0, 5010.0, nwave)

    dspat_arcsec = 0.3
    dspat_deg = dspat_arcsec / 3600.0
    wcscube = WCS(naxis=3)
    wcscube.wcs.crpix = [1.0, 1.0, 1.0]
    wcscube.wcs.crval = [150.0, 10.0, wave[0]]
    wcscube.wcs.cdelt = [-dspat_deg, dspat_deg, 2.0]
    wcscube.wcs.cunit = [u.deg, u.deg, u.Angstrom]
    wcscube.wcs.ctype = ['RA---TAN', 'DEC--TAN', 'WAVE']

    extract_kwargs = dict(
        exptime=1.0, fluxed=False, subpixel=5, boxcar_radius=1.0, fwhm=0.9,
        opt_prof_method='fit_gauss', spectrograph='keck_kcrm', show_qa=False
    )

    # CRVAL is nowhere near either source, so if RA/DEC ever regressed back to
    # CRVAL, the assertions below (tied to the actual source positions) would
    # fail by far more than the tolerance used here.
    crval_coord = wcscube.celestial.pixel_to_world(0, 0)
    assert crval_coord.separation(wcscube.celestial.pixel_to_world(bright_col, bright_row)) \
        > 1 * u.arcsec, \
        'test setup error: CRVAL must be far from the bright source, otherwise this test ' \
        'cannot distinguish correct (fitted-position) RA/DEC from the old CRVAL-based bug'

    sobjs_auto, *_ = datacube.extract_point_source(
        wave, flxcube, ivarcube, bpmcube, wcscube, manual_position=None, **extract_kwargs)
    sobjs_manual, *_ = datacube.extract_point_source(
        wave, flxcube, ivarcube, bpmcube, wcscube,
        manual_position=(faint_col, faint_row), **extract_kwargs)

    expected_auto = wcscube.celestial.pixel_to_world(bright_col, bright_row)
    expected_manual = wcscube.celestial.pixel_to_world(faint_col, faint_row)

    auto_coord = SkyCoord(ra=sobjs_auto[0].RA * u.deg, dec=sobjs_auto[0].DEC * u.deg)
    manual_coord = SkyCoord(ra=sobjs_manual[0].RA * u.deg, dec=sobjs_manual[0].DEC * u.deg)

    assert auto_coord.separation(expected_auto) < 0.01 * u.arcsec, \
        'auto-detected SpecObj RA/DEC does not match the fitted source position'
    assert manual_coord.separation(expected_manual) < 0.01 * u.arcsec, \
        'manually-positioned SpecObj RA/DEC does not match the manual_position coordinate'


@photutils_required
def test_extract_point_source_pc_matrix_wcs():
    """`extract_point_source` must read the spaxel size and wavelength step
    from the full linear transformation of the cube WCS, not just CDELT.
    Native-sampling cubes are written from the CD matrix built by
    `Spectrograph.get_wcs`, which astropy stores as PCi_j with CDELTi=1.
    Reading CDELT alone gives 1 degree spaxels and 1 m wavelength pixels, so
    the star is not detected and the extracted counts are wrong by ~1e18.
    """
    nwave, ny, nx = 6, 30, 24
    star_x, star_y, sigma_pix = 11.3, 15.6, 1.5
    # Non-square spaxels, as for a slicer IFU (slice width x pixel scale)
    dspat_x, dspat_y = 0.305, 0.25  # arcsec
    dwave = 1.3                     # Angstrom

    yimg, ximg = np.mgrid[0:ny, 0:nx]
    image2d = 50.0 * np.exp(-0.5 * ((ximg - star_x) ** 2 + (yimg - star_y) ** 2) / sigma_pix ** 2)
    flxcube = np.broadcast_to(image2d, (nwave, ny, nx)).copy()
    ivarcube = np.full((nwave, ny, nx), 1.0e4)
    bpmcube = np.zeros((nwave, ny, nx), dtype=bool)
    wave = 5000.0 + dwave * np.arange(nwave)
    # The cube is in counts/s/Ang/arcsec^2, so the counts per spectral pixel
    # (with exptime=1) are the summed flux times the voxel size.
    expected_counts = image2d.sum() * dwave * dspat_x * dspat_y

    # CDELT form, as written by generate_WCS for combined cubes
    cdelt_wcs = WCS(naxis=3)
    cdelt_wcs.wcs.crpix = [1.0, 1.0, 1.0]
    cdelt_wcs.wcs.crval = [150.0, 10.0, wave[0]]
    cdelt_wcs.wcs.cdelt = [-dspat_x / 3600.0, dspat_y / 3600.0, dwave]
    cdelt_wcs.wcs.cunit = [u.deg, u.deg, u.Angstrom]
    cdelt_wcs.wcs.ctype = ['RA---TAN', 'DEC--TAN', 'WAVE']

    # Rotated CD matrix, as built by Spectrograph.get_wcs for native cubes,
    # then passed through a FITS header as it is when the cube is read back.
    rot = np.radians(20.0)
    cdelt1, cdelt2 = -dspat_x / 3600.0, dspat_y / 3600.0
    cd_wcs = WCS(naxis=3)
    cd_wcs.wcs.crpix = [1.0, 1.0, 1.0]
    cd_wcs.wcs.crval = [150.0, 10.0, wave[0]]
    cd_wcs.wcs.cd = np.array([
        [cdelt1 * np.cos(rot), abs(cdelt2) * np.sign(cdelt1) * np.sin(rot), 0.0],
        [-abs(cdelt1) * np.sign(cdelt2) * np.sin(rot), cdelt2 * np.cos(rot), 0.0],
        [0.0, 0.0, dwave]
    ])
    cd_wcs.wcs.cunit = [u.deg, u.deg, u.Angstrom]
    cd_wcs.wcs.ctype = ['RA---TAN', 'DEC--TAN', 'WAVE']
    pc_wcs = WCS(cd_wcs.to_header())
    assert np.allclose(pc_wcs.wcs.cdelt, 1.0), \
        'test setup error: the header round trip should leave CDELT=1 with the scale in PC'

    extract_kwargs = dict(
        exptime=1.0, fluxed=False, subpixel=5, boxcar_radius=2.0, fwhm=0.9,
        opt_prof_method='fit_gauss', spectrograph='keck_kcrm', show_qa=False
    )
    for label, wcscube in [('CDELT', cdelt_wcs), ('PC matrix', pc_wcs)]:
        sobjs, *_ = datacube.extract_point_source(
            wave, flxcube, ivarcube, bpmcube, wcscube, manual_position=None, **extract_kwargs)
        assert np.isclose(sobjs[0].BOX_R_PIX, 2.0 / np.sqrt(dspat_x * dspat_y)), \
            f'{label} WCS: boxcar radius in pixels implies the wrong spaxel size'
        assert np.allclose(sobjs[0].BOX_COUNTS, expected_counts, rtol=1e-3), \
            f'{label} WCS: boxcar counts do not match the injected counts'
        assert np.allclose(sobjs[0].OPT_COUNTS, expected_counts, rtol=1e-3), \
            f'{label} WCS: optimal counts do not match the injected counts'


# ---------------------------------------------------------------------------
# The cube-axis-order rewrite bundled four separate WCS axis-order/sign
# changes into one commit. Each test below isolates one of them (RA/Dec
# offset sign, voxedges axis order, the sky-right crpix/cdelt convention, and
# the world2pix axis reversal in `subpixellate`), so a future regression in
# any one of them is caught without needing a full cube build.
# ---------------------------------------------------------------------------

def test_wcs_bounds_subtracts_offsets():
    """`wcs_bounds` must SUBTRACT ra_offsets/dec_offsets from the pixel
    coordinates, matching the current sign convention (previously `+=`, now
    `-=`).  Uses a nonzero, asymmetric offset so an
    accidental sign flip back to addition is guaranteed to produce a
    different (and thus detectable) result.
    """
    raImg = np.array([[150.0, 150.001], [150.0005, 150.0008]])
    decImg = np.array([[10.0, 10.002], [10.0011, 10.0006]])
    waveImg = np.array([[5000.0, 5001.0], [5002.0, 5003.0]])
    slitid_img_gpm = np.ones_like(raImg, dtype=int)

    ra_offset, dec_offset = 5.0e-4, -3.0e-4  # deg; deliberately asymmetric and nonzero

    ra_min, ra_max, dec_min, dec_max, wave_min, wave_max = datacube.wcs_bounds(
        raImg, decImg, waveImg, slitid_img_gpm, ra_offsets=ra_offset, dec_offsets=dec_offset
    )

    assert np.isclose(ra_min, raImg.min() - ra_offset), \
        'wcs_bounds should subtract ra_offsets from the minimum RA, not add it'
    assert np.isclose(ra_max, raImg.max() - ra_offset), \
        'wcs_bounds should subtract ra_offsets from the maximum RA, not add it'
    assert np.isclose(dec_min, decImg.min() - dec_offset), \
        'wcs_bounds should subtract dec_offsets from the minimum Dec, not add it'
    assert np.isclose(dec_max, decImg.max() - dec_offset), \
        'wcs_bounds should subtract dec_offsets from the maximum Dec, not add it'
    # Wavelength bounds are unaffected by RA/Dec offsets.
    assert np.isclose(wave_min, waveImg.min()), \
        'wave_min should be unaffected by ra_offsets/dec_offsets'
    assert np.isclose(wave_max, waveImg.max()), \
        'wave_max should be unaffected by ra_offsets/dec_offsets'


@pytest.mark.parametrize('limit', [
    'ra_min', 'ra_max', 'dec_min', 'dec_max', 'wave_min', 'wave_max'
])
def test_wcs_bounds_single_limit(limit):
    """Each limit set by the user must be used, also if it is the only one.
    The other limits are set by the data, of all frames.
    """
    raImg = [np.array([[150.0, 150.4]]), np.array([[150.2, 150.6]])]
    decImg = [np.array([[10.0, 10.4]]), np.array([[10.2, 10.6]])]
    waveImg = [np.array([[4000.0, 5000.0]]), np.array([[4500.0, 5500.0]])]
    gpm = [np.ones((1, 2), dtype=int)]*2
    names = ['ra_min', 'ra_max', 'dec_min', 'dec_max', 'wave_min', 'wave_max']
    expected = dict(zip(names, [150.0, 150.6, 10.0, 10.6, 4000.0, 5500.0]))

    bounds = datacube.wcs_bounds(raImg, decImg, waveImg, gpm)
    assert np.allclose(bounds, list(expected.values()), rtol=0, atol=1e-9), \
        'without user limits, the bounds should be those of the data'

    # One limit inside the range of the data, and one outside
    middle = {'ra': 150.3, 'dec': 10.3, 'wave': 4800.0}[limit.split('_')[0]]
    beyond = expected[limit] + (expected[limit] - middle)
    for value in [middle, beyond]:
        bounds = datacube.wcs_bounds(raImg, decImg, waveImg, gpm, **{limit: value})
        assert np.allclose(bounds, list({**expected, limit: value}.values()), rtol=0, atol=1e-9), \
            f'{limit}={value} should be used, and the other bounds should be those of the data'


def test_wcs_bounds_without_data():
    """Limits that exclude all of the data must give a clear error."""
    img = np.array([[4000.0, 5000.0]])
    gpm = np.ones((1, 2), dtype=int)
    with pytest.raises(PypeItError, match='minimum wavelength'):
        datacube.wcs_bounds(img, img, img, gpm, wave_min=6000.0)


@pytest.mark.parametrize('limits', [
    {}, {'wave_min': 3000.0}, {'wave_max': 9700.0}, {'wave_min': 3000.0, 'wave_max': 9700.0}
])
def test_create_wcs_white_light_range(limits):
    """The single wavelength bin of a white light image must include all of the
    data, whatever the wavelength limits of the datacube.

    The center of this bin used to be at the end of the wavelength range, so
    the blue half of the range (or all of it) was not in the image.
    """
    wave = np.linspace(4000.0, 6000.0, 201)[:, None] * np.ones((1, 3))
    ra = 150.0 + 1e-3 * np.arange(3) * np.ones_like(wave)
    dec = 10.0 + 1e-5 * np.arange(201)[:, None] * np.ones_like(wave)
    cubewcs, voxedges, _ = datacube.create_wcs(
        ra, dec, wave, np.ones(wave.shape, dtype=int), 1e-4, 2000.0, collapse=True, **limits
    )
    assert voxedges[0].size == 2, 'a white light image should have one wavelength bin'
    coord = np.column_stack([ra.ravel(), dec.ravel(), 1e-10 * wave.ravel()])
    pix = cubewcs.wcs_world2pix(coord, 0)[:, 2]
    assert np.all((pix > voxedges[0][0] - 1e-6) & (pix < voxedges[0][1] + 1e-6)), \
        'all wavelengths should be in the single bin of the white light image'


def test_create_wcs_voxedges_axis_order():
    """`create_wcs` must return `voxedges` ordered `(spec_bins, ybins,
    xbins)`, i.e. (wavelength, Dec, RA), matching the cube's
    `(nwave, ndec, nra)` numpy array axis order.  Uses deliberately different
    bin counts along each axis so a silent axis swap cannot hide behind
    equal-length arrays.
    """
    dspat = 1.0e-4  # deg/pixel
    dwave = 1.0     # Angstrom/pixel

    # create_wcs() rounds the pixel-count calculation UP (np.ceil) rather
    # than truncating, so a 6.5-pixel span below rounds up to 7 bins, not 6.
    dec_min, dec_max = 10.0, 10.0 + 6.5 * dspat          # -> numdec = 7
    cosdec = np.cos(np.radians(0.5 * (dec_min + dec_max)))
    ra_min = 150.0
    ra_max = ra_min + 10.5 * dspat / cosdec              # -> numra = 11
    wave_min, wave_max = 5000.0, 5000.0 + 4.05 * dwave   # -> numwav = 5

    # With all six bounds specified explicitly, wcs_bounds() never touches the
    # image arrays, so trivial placeholders are sufficient here.
    dummy = np.zeros((2, 2))
    dummy_gpm = np.ones((2, 2), dtype=int)

    _, voxedges, _ = datacube.create_wcs(
        dummy, dummy, dummy, dummy_gpm, dspat, dwave,
        ra_min=ra_min, ra_max=ra_max, dec_min=dec_min, dec_max=dec_max,
        wave_min=wave_min, wave_max=wave_max
    )
    spec_bins, ybins, xbins = voxedges

    assert spec_bins.size - 1 == 5, \
        'voxedges[0] (spec_bins) should have 5 wavelength bins; got the wrong axis or count'
    assert ybins.size - 1 == 7, \
        'voxedges[1] (ybins/Dec) should have 7 Dec bins; got the wrong axis or count'
    assert xbins.size - 1 == 11, \
        'voxedges[2] (xbins/RA) should have 11 RA bins; got the wrong axis or count'


def test_create_wcs_reference_image_pc_matrix(tmp_path):
    """`create_wcs` must take the spaxel size of a `reference` image from the
    full linear transformation of its WCS, not just CDELT.  The white light
    images of native-sampling cubes store the scale in PCi_j with CDELTi=1,
    which previously gave 1 degree spaxels.  The CDELT-form result, including
    the sign of each axis, must be unchanged.
    """
    ref_dspat = 0.3 / 3600.0  # deg/pixel of the reference image
    ny, nx = 12, 9

    cdelt_wcs = WCS(naxis=2)
    cdelt_wcs.wcs.crpix = [nx, 0.0]
    cdelt_wcs.wcs.crval = [150.0, 10.0]
    cdelt_wcs.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    cdelt_wcs.wcs.cdelt = [-ref_dspat, ref_dspat]

    cd_wcs = WCS(naxis=2)
    cd_wcs.wcs.crpix = [nx, 0.0]
    cd_wcs.wcs.crval = [150.0, 10.0]
    cd_wcs.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    cd_wcs.wcs.cd = np.diag([-ref_dspat, ref_dspat])

    ref_files = {}
    for label, refwcs in [('CDELT', cdelt_wcs), ('PC matrix', cd_wcs)]:
        ref_files[label] = tmp_path / f"reference_{label.replace(' ', '_')}.fits"
        fits.PrimaryHDU(np.ones((ny, nx)), header=refwcs.to_header()).writeto(ref_files[label])
    assert fits.getheader(ref_files['PC matrix'])['CDELT1'] == 1.0, \
        'test setup error: the CD-matrix reference should be written with CDELT=1'

    # With all six bounds specified explicitly, wcs_bounds() never touches the
    # image arrays, so trivial placeholders are sufficient here.
    dummy = np.zeros((2, 2))
    dummy_gpm = np.ones((2, 2), dtype=int)
    for label, ref_file in ref_files.items():
        # Request a different spaxel size, so the reference must override it
        cubewcs, _, reference_image = datacube.create_wcs(
            dummy, dummy, dummy, dummy_gpm, 2 * ref_dspat, 1.0,
            ra_min=150.0, ra_max=150.001, dec_min=10.0, dec_max=10.001,
            wave_min=5000.0, wave_max=5010.0, reference=str(ref_file), collapse=True
        )
        assert np.allclose(cubewcs.wcs.cdelt[:2], [-ref_dspat, ref_dspat], rtol=1e-10, atol=0), \
            f'{label} reference image: create_wcs did not adopt the reference spaxel size and sign'
        assert reference_image.shape == (ny, nx), \
            f'{label} reference image: wrong reference image returned'


def test_generate_wcs_sky_right_convention():
    """`generate_WCS` must produce a WCS where RA decreases as the pixel-x
    index increases, so that displaying the cube with `imshow` (origin at the
    bottom-left) is "sky-right": RA increasing to the left, i.e. East left,
    North up.
    """
    dspat = 1.0e-4  # deg/pixel
    numra = 10
    crval = [150.0, 10.0, 5000.0]
    cdelt = [-dspat, dspat, 1.0]
    w = datacube.generate_WCS(crval, cdelt, numra)

    pix = np.array([[0, 0, 0], [3, 0, 0], [9, 0, 0]], dtype=float)
    world = w.wcs_pix2world(pix, 0)
    ra = world[:, 0]

    assert np.all(np.diff(ra) < 0), \
        'RA should strictly decrease as the pixel-x index increases (sky-right convention)'


def test_subpixellate_world2pix_axis_reversal():
    """The `output_wcs.wcs_world2pix(...)[:, :, ::-1]` step inside
    `subpixellate()` must reorder world2pix's natural `(ra_pix, dec_pix,
    wave_pix)` output into `(wave_pix, dec_pix, ra_pix)`, matching the cube's
    `(nwave, ndec, nra)` numpy axis order used for histogramming.  Chooses
    `ira != iwave` so a missed or partial reversal is guaranteed to be caught.
    """
    numra = 10
    w = datacube.generate_WCS([150.0, 10.0, 5000.0], [-1.0e-4, 1.0e-4, 1.0], numra)

    iwave, idec, ira = 2, 3, 7  # target voxel index, in (wave, dec, ra) order

    # WCS/FITS pixel order is (ra, dec, wave); get the world coordinates for
    # this target pixel (0-indexed, matching subpixellate()'s use of origin=0).
    world = w.wcs_pix2world(np.array([[ira, idec, iwave]], dtype=float), 0)

    # Reproduce the exact expression used inside subpixellate():
    #   output_wcs.wcs_world2pix(...).reshape(numpix, num_subpixels, 3)[:, :, ::-1]
    # with numpix = num_subpixels = 1, since this test targets the reversal
    # itself, not the subpixel-averaging machinery around it.
    vox_coord = w.wcs_world2pix(world, 0).reshape(1, 1, 3)[:, :, ::-1]

    assert np.allclose(vox_coord[0, 0], [iwave, idec, ira], atol=1e-6), \
        'the [:, :, ::-1] reversal should reorder world2pix output from ' \
        '(ra_pix, dec_pix, wave_pix) to (wave_pix, dec_pix, ra_pix), matching ' \
        "the cube's (nwave, ndec, nra) numpy axis order"


# ---------------------------------------------------------------------------
# Full synthetic-cube tests through subpixellate()/generate_cube_subpixel(),
# still cheap (no real calibrations): a single synthetic exposure, and
# combining a second exposure with a known RA/Dec registration offset. The
# tests below share the same synthetic 3-slit detector geometry, built once
# by `_make_synthetic_three_slit_detector`.
# ---------------------------------------------------------------------------

def _make_synthetic_three_slit_detector():
    """
    Build the minimal synthetic 3-slit IFU detector geometry (`SlitTraceSet`,
    tilts, `AlignmentSplines`) and a two-point-source science image shared by
    the `subpixellate`/`generate_cube_subpixel` tests below.

    Returns
    -------
    slits : :class:`~pypeit.slittrace.SlitTraceSet`
    tilts : `numpy.ndarray`_
    astrom_trans : :class:`~pypeit.alignframe.AlignmentSplines`
    sciImg, ivarImg, wghtImg, waveImg : `numpy.ndarray`_
        Synthetic (nspec, nspat) detector-frame images.
    wave0, dwv : float
        Wavelength zeropoint and step used to build `waveImg`, needed by
        callers to build a matching per-exposure WCS.
    bright, faint : dict
        `{'row': ..., 'col': ..., 'amp': ...}` for the two injected point
        sources, in different slits and at different spectral rows so no
        flip/rotation of the field of view maps one onto the other.
    """
    nspec, nspat = 40, 40
    slit_cols = [(3, 11), (16, 24), (29, 37)]  # (left, right) detector columns
    spat_ids = [101, 102, 103]

    # A small rigid drift of the slit edges with row (a mild "tilt") is used
    # instead of perfectly straight/vertical edges: with perfectly straight
    # edges, the along-slit spatial offset returned by AlignmentSplines is
    # exactly degenerate between rows (identical for every row at a given
    # column), which produces duplicate x-values when subpixellate()
    # linearly interpolates RA/Dec over that spatial offset, and the
    # resulting divide-by-zero (NaN) crashes the fast_histogram C extension.
    # The drift amplitude is kept tiny (a fraction of a pixel over the full
    # spectral range) so it breaks the exact degeneracy without coupling the
    # wavelength (row) and Dec (along-slit) axes enough to shift the
    # wavelength-collapsed white-light peak by more than a fraction of a
    # cube pixel.
    row_drift = np.linspace(-0.05, 0.05, nspec)[:, None]
    left_init = np.tile([c[0] for c in slit_cols], (nspec, 1)).astype(float) + row_drift
    right_init = np.tile([c[1] for c in slit_cols], (nspec, 1)).astype(float) + row_drift
    slits = slittrace.SlitTraceSet(
        left_init, right_init, 'SlicerIFU', nspat=nspat, spat_id=np.array(spat_ids)
    )

    # Tilts are essentially a pure function of row, with a tiny (~0.1-row)
    # linear trend added across columns. Without it, every column in a given
    # row shares an identical tilt value, so the per-slit wavelength spline
    # `subpixellate` builds (mapping tilt -> wavelength) is queried at many
    # duplicate x-values, producing a 0/0 divide warning from `interp1d`
    # (harmless here since the corresponding y-values are duplicated too, but
    # avoided for a cleaner test).
    row_idx, col_idx = np.mgrid[0:nspec, 0:nspat]
    tilts = (row_idx + 0.1 * col_idx / nspat) / (nspec - 1)

    # Straight slits -> AlignmentSplines just needs the (constant) left/right
    # traces and the row-only tilts above.
    traces = np.stack([left_init, right_init], axis=1)  # (nspec, 2, nslit)
    astrom_trans = alignframe.AlignmentSplines(traces, np.array([0.0, 1.0]), tilts)

    # Inject two point sources of unequal brightness, in different slits AND
    # at different spectral rows, so no flip/rotation of the field of view
    # maps one onto the other.
    bright = dict(row=8, col=7, amp=1.0)    # slit 0 (cols 3-11)
    faint = dict(row=32, col=33, amp=0.4)   # slit 2 (cols 29-37)
    sigma_pix = 1.2

    yy, xx = np.mgrid[0:nspec, 0:nspat]
    sciImg = np.zeros((nspec, nspat))
    for src in (bright, faint):
        sciImg += src['amp'] * np.exp(
            -0.5 * (((xx - src['col']) / sigma_pix) ** 2 + ((yy - src['row']) / sigma_pix) ** 2)
        )
    ivarImg = np.full((nspec, nspat), 1.0e8)
    wghtImg = np.ones((nspec, nspat))
    # Derived from the actual tilts (rather than the raw row index), so it
    # stays exactly consistent with the tilt -> wavelength relationship
    # `subpixellate` assumes, matching the WCS's wavelength axis.
    wave0, dwv = 5000.0, 2.0
    waveImg = wave0 + dwv * tilts * (nspec - 1)

    return slits, tilts, astrom_trans, sciImg, ivarImg, wghtImg, waveImg, wave0, dwv, bright, faint


# Along-slit (Dec-like) and cross-slit/slice (RA-like) spatial scales used by
# _make_synthetic_frame_wcs, exposed at module level so tests that need to
# reason about a specific whole-slice shift (e.g. modeling a dither of
# exactly one slice width) can reference the same value rather than
# duplicating the magic number.
SYNTH_ALONGSLIT_SCALE_DEG = 0.5 / 3600.0
SYNTH_SLICE_SCALE_DEG = 0.5 / 3600.0


def _make_synthetic_frame_wcs(ra0, dec0, wave0, dwv):
    """
    Construct the simple per-exposure "instrument" WCS (slit index, along-slit
    pixel, spectral row) -> (RA, Dec, wavelength) used by the tests below,
    with no rotation (diagonal CD matrix) for simplicity.
    """
    frame_wcs = WCS(naxis=3)
    frame_wcs.wcs.crval = [ra0, dec0, wave0]
    frame_wcs.wcs.crpix = [1.0, 1.0, 1.0]
    frame_wcs.wcs.cd = np.array([[-SYNTH_SLICE_SCALE_DEG, 0.0, 0.0],
                                 [0.0, SYNTH_ALONGSLIT_SCALE_DEG, 0.0],
                                 [0.0, 0.0, dwv]])
    frame_wcs.wcs.cunit = [u.deg, u.deg, u.Angstrom]
    frame_wcs.wcs.ctype = ['RA---TAN', 'DEC--TAN', 'WAVE']
    return frame_wcs


def _build_synthetic_single_exposure_cube():
    """
    Build a single-exposure synthetic datacube from
    `_make_synthetic_three_slit_detector`/`_make_synthetic_frame_wcs`, using
    the cheapest possible setup (nearest-grid-point sampling, no DAR), shared
    by the position-recovery test and the orientation test below.

    Returns
    -------
    cube_wcs : `astropy.wcs.WCS`_
    flxcube : `numpy.ndarray`_
        Shape (nwave, ndec, nra).
    raimg, decimg : `numpy.ndarray`_
        The detector-frame ground-truth RA/Dec images (the same oracle
        `subpixellate` itself uses internally), for looking up the true sky
        position of the injected `bright`/`faint` pixels.
    bright, faint : dict
        `{'row': ..., 'col': ..., 'amp': ...}` for the two injected point
        sources (see `_make_synthetic_three_slit_detector`'s docstring).
    dspat_cube : float
        The output cube's spatial pixel scale (deg/pixel).
    """
    # ---- Detector geometry: 3 narrow, straight slits on a small detector,
    # with two injected point sources of unequal brightness (see the helper's
    # docstring for why the slit-edge drift and tilt column-trend are there).
    slits, tilts, astrom_trans, sciImg, ivarImg, wghtImg, waveImg, wave0, dwv, bright, faint = \
        _make_synthetic_three_slit_detector()

    # Derive the on-slit mask directly from slit_img() (rather than the
    # nominal (lo, hi) column ranges used inside the helper above), so it
    # exactly matches the strict-inequality on-slit region that
    # get_radec_image() populates -- slit_img() excludes the boundary
    # columns themselves.
    slitid_img_gpm = slits.slit_img(pad=0)
    slitid_img_gpm[slitid_img_gpm < 0] = 0

    # ---- A simple per-exposure "instrument" WCS: (slit index, along-slit
    # pixel, spectral row) -> (RA, Dec, wavelength), with no rotation ----
    frame_wcs = _make_synthetic_frame_wcs(150.0, 10.0, wave0, dwv)

    # ---- Ground truth: the true RA/Dec of each injected pixel, from the
    # same per-exposure WCS/astrometric-transform/tilts the cube is built
    # from -- this is the identical calculation `subpixellate` uses
    # internally, so it is a faithful oracle, not a re-derivation. ----
    raimg, decimg, _ = slits.get_radec_image(frame_wcs, astrom_trans, tilts)

    # ---- Build the output cube WCS/bins directly from the data (single
    # frame, no offsets). ----
    dspat_cube = 0.15 / 3600.0  # deg/pixel; finer than the slice spacing above

    # Pad the explicit bounds so a source sitting at the extreme edge of the
    # RA/Dec range stays safely inside the pixel grid.
    onslit = slitid_img_gpm > 0
    ra_pad = 3 * dspat_cube / np.cos(np.radians(np.mean(decimg[onslit])))
    dec_pad = 3 * dspat_cube
    cube_wcs, voxedges, _ = datacube.create_wcs(
        raimg, decimg, waveImg, slitid_img_gpm, dspat_cube, dwv,
        ra_min=raimg[onslit].min() - ra_pad, ra_max=raimg[onslit].max() + ra_pad,
        dec_min=decimg[onslit].min() - dec_pad, dec_max=decimg[onslit].max() + dec_pad,
    )

    # ---- Build the cube (nearest-grid-point: no subpixel sampling needed
    # for whole-pixel positional checks; no DAR). ----
    flxcube, sigcube, bpmcube, normcube, wave = datacube.generate_cube_subpixel(
        cube_wcs, voxedges, sciImg, ivarImg, waveImg, slitid_img_gpm, wghtImg,
        frame_wcs, tilts, slits, astrom_trans, all_dar=None, ra_offset=0.0, dec_offset=0.0,
        spec_subpixel=1, spat_subpixel=1, slice_subpixel=1, skip_subpix_weights=True,
        correct_dar=False
    )

    return cube_wcs, flxcube, raimg, decimg, bright, faint, dspat_cube



def _shift_slit_pixels(img, slits, spat_flexure):
    """
    Shift the pixels of each slit of an image by the spatial flexure of the
    slit, which must be an integer number of pixels, the same for both edges.
    Pixels that are not on a shifted slit keep their values.
    """
    shift = spat_flexure[:, 0].astype(int)
    slitidx_img = slits.slit_img(
        pad=0, initial=True, spat_flexure=spat_flexure, use_spatial=False
    )
    shifted = img.copy()
    for slit_idx in range(slits.nslits):
        spec, spat = np.where(slitidx_img == slit_idx)
        shifted[spec, spat] = img[spec, spat - shift[slit_idx]]
    return shifted


def test_generate_cube_subpixel_slit_dependent_flexure():
    """A different spatial flexure for each slit (including a negative shift)
    must reproduce the datacube built without flexure: the flux at the slice
    edges is conserved, and the RA/Dec of each pixel is unchanged."""
    slits, tilts, astrom_trans, sciImg, ivarImg, wghtImg, waveImg, wave0, dwv, bright, faint = \
        _make_synthetic_three_slit_detector()
    frame_wcs = _make_synthetic_frame_wcs(150.0, 10.0, wave0, dwv)
    subpix = dict(spec_subpixel=2, spat_subpixel=3, slice_subpixel=1, skip_subpix_weights=True,
                  correct_dar=False)

    # Reference cube, without any spatial flexure
    gpm = slits.slit_img(pad=0)
    gpm[gpm < 0] = 0
    raimg, decimg, _ = slits.get_radec_image(frame_wcs, astrom_trans, tilts)
    onslit = gpm > 0
    dspat_cube = 0.15 / 3600.0
    pad = 3 * dspat_cube
    cube_wcs, voxedges, _ = datacube.create_wcs(
        raimg, decimg, waveImg, gpm, dspat_cube, dwv,
        ra_min=raimg[onslit].min() - pad/np.cos(np.radians(10.0)),
        ra_max=raimg[onslit].max() + pad/np.cos(np.radians(10.0)),
        dec_min=decimg[onslit].min() - pad, dec_max=decimg[onslit].max() + pad)
    flx_ref = datacube.generate_cube_subpixel(
        cube_wcs, voxedges, sciImg, ivarImg, waveImg, gpm, wghtImg, frame_wcs, tilts, slits,
        astrom_trans, None, 0.0, 0.0, **subpix)[0]

    # Each slit is shifted by a different (integer) number of pixels.  The
    # frame is constructed by shifting the pixels of each slit of the reference
    # images, which is exact for integer shifts.
    spat_flexure = np.array([[2., 2.], [-1., -1.], [1., 1.]])
    remap = lambda img: _shift_slit_pixels(img, slits, spat_flexure)
    gpm_flex = slits.slit_img(pad=0, spat_flexure=spat_flexure)
    gpm_flex[gpm_flex < 0] = 0
    tilts_flex = remap(tilts)
    traces = np.stack(slits.select_edges(initial=True)[:2], axis=1)
    astrom_flex = alignframe.AlignmentSplines(
        SlicerIFUCoAdd3D.shift_alignment_traces(traces, [0.0, 1.0], spat_flexure),
        np.array([0.0, 1.0]), tilts_flex)
    # The RA/Dec of each pixel is the same as that of the corresponding
    # pixel in the reference frame
    raimg_flex, decimg_flex, _ = slits.get_radec_image(frame_wcs, astrom_flex, tilts_flex,
                                                       initial=True, spat_flexure=spat_flexure)
    onslit_flex = gpm_flex > 0
    assert np.allclose(raimg_flex[onslit_flex], remap(raimg)[onslit_flex], rtol=0, atol=1e-9)
    assert np.allclose(decimg_flex[onslit_flex], remap(decimg)[onslit_flex], rtol=0, atol=1e-9)
    # The datacube is the same, including the flux at the slice edges
    flx_flex = datacube.generate_cube_subpixel(
        cube_wcs, voxedges, remap(sciImg), remap(ivarImg), remap(waveImg), gpm_flex,
        remap(wghtImg), frame_wcs, tilts_flex, slits, astrom_flex, None, 0.0, 0.0,
        spat_flexure=spat_flexure, initial=True, **subpix)[0]
    assert np.isclose(np.sum(flx_flex), np.sum(flx_ref), rtol=1e-6), 'Flux is not conserved'
    assert np.allclose(flx_flex, flx_ref, rtol=1e-6, atol=1e-10 * np.max(flx_ref)), \
        'Datacube built with slit-dependent spatial flexure does not match the reference'
    # The test is sensitive to the flexure of each slit: assigning the
    # flexure to the wrong slits gives a different datacube (or an error)
    wrong = spat_flexure[::-1]
    try:
        flx_wrong = datacube.generate_cube_subpixel(
            cube_wcs, voxedges, remap(sciImg), remap(ivarImg), remap(waveImg), gpm_flex,
            remap(wghtImg), frame_wcs, tilts_flex, slits, astrom_flex, None, 0.0, 0.0,
            spat_flexure=wrong, initial=True, **subpix)[0]
    except PypeItError:
        pass
    else:
        assert not np.allclose(flx_wrong, flx_ref, rtol=1e-6, atol=1e-10 * np.max(flx_ref)), \
            'Test is not sensitive to the spatial flexure of each slit'


def test_generate_cube_subpixel_recovers_injected_source_position():
    """End-to-end synthetic-cube test of `subpixellate`/`generate_cube_subpixel`.

    Injects two point sources of unequal brightness at asymmetric
    detector-frame positions -- different slit *and* different spectral row,
    so no flip/rotation of the field of view maps one onto the other -- builds
    the corresponding datacube, and confirms the brightest cube voxel lands at
    the sky position (per the cube's own WCS) that independently matches the
    true RA/Dec of the injected pixel, as computed by
    `SlitTraceSet.get_radec_image` using the exact same per-exposure
    WCS/astrometric-transform/tilts the cube is built from.  The fainter
    source, in a different slit, is checked the same way, to guard against an
    axis mapping that happens to work only for the brighter source.

    Uses the cheapest possible synthetic setup: 3 straight, untilted slits, no
    DAR correction, and no subpixel sampling (nearest-grid-point), since this
    test targets whole-pixel positional correctness, not sub-pixel accuracy.
    """
    cube_wcs, flxcube, raimg, decimg, bright, faint, dspat_cube = \
        _build_synthetic_single_exposure_cube()
    ra_bright, dec_bright = raimg[bright['row'], bright['col']], decimg[bright['row'], bright['col']]
    ra_faint, dec_faint = raimg[faint['row'], faint['col']], decimg[faint['row'], faint['col']]

    whitelight = flxcube.sum(axis=0)
    cube_celestial = cube_wcs.celestial

    # The brightest voxel overall must be the bright source, at its true sky position.
    iy_max, ix_max = np.unravel_index(np.argmax(whitelight), whitelight.shape)
    ra_cube_bright, dec_cube_bright = cube_celestial.wcs_pix2world(
        np.array([ix_max]), np.array([iy_max]), 0)
    assert np.isclose(ra_cube_bright[0], ra_bright, atol=dspat_cube), \
        "the cube's brightest voxel RA does not match the injected bright source's true RA"
    assert np.isclose(dec_cube_bright[0], dec_bright, atol=dspat_cube), \
        "the cube's brightest voxel Dec does not match the injected bright source's true Dec"

    # The fainter source, in a different slit and at a different row, must
    # also land at its true sky position, with roughly the expected relative
    # flux -- this guards against an axis mapping that happens to work only
    # for the brighter source.
    ix_faint, iy_faint = cube_celestial.wcs_world2pix(
        np.array([ra_faint]), np.array([dec_faint]), 0)
    ix_faint, iy_faint = int(np.round(ix_faint[0])), int(np.round(iy_faint[0]))
    flux_bright_peak = whitelight[iy_max, ix_max]
    flux_faint_at_expected = whitelight[iy_faint, ix_faint]
    assert 0.15 * flux_bright_peak < flux_faint_at_expected < 0.7 * flux_bright_peak, \
        "flux at the faint source's expected cube position does not match its known " \
        "amplitude relative to the bright source"


class _ShiftedDAR:
    """
    A refraction correction that moves the light by several slices.
    """
    @staticmethod
    def correction(waves):
        return np.full(waves.shape, 2.*SYNTH_SLICE_SCALE_DEG), np.zeros(waves.shape)


def _save_synthetic_native_cube(tmp_path, sciImg, ra_offset, dec_offset):
    """
    Run `SlicerIFUCoAdd3D.save_native` on the synthetic three-slit detector,
    with a rotated WCS, and return the file and the RA/Dec images of the frame.
    """
    slits, tilts, astrom_trans, _, ivarImg, _, waveImg, wave0, dwv, _, _ = \
        _make_synthetic_three_slit_detector()
    slitid = slits.slit_img(pad=0)
    slitid[slitid < 0] = 0
    frame_wcs = _make_synthetic_frame_wcs(150., 10., wave0, dwv)
    ang = np.radians(35.)
    rot = np.array([
        [np.cos(ang), np.sin(ang), 0.], [-np.sin(ang), np.cos(ang), 0.], [0., 0., 1.]
    ])
    frame_wcs.wcs.cd = rot @ frame_wcs.wcs.cd
    raimg, decimg, deltapix = slits.get_radec_image(frame_wcs, astrom_trans, tilts)

    coadd = SimpleNamespace(
        spec2d=['spec2d_test.fits'], numfiles=1, scidir=tmp_path,
        cubepar={
            'output_filename': 'test.fits', 'wave_min': None, 'whitelight_range': [None, None],
            'save_whitelight': False
        },
        spectrograph=load_spectrograph('gtc_maat'), specname='gtc_maat', method='subpixel',
        all_header=[fits.Header()], all_sci=[sciImg], all_ivar=[ivarImg], all_wave=[waveImg],
        all_slitid=[slitid], all_wcs=[frame_wcs], all_tilts=[tilts], all_slits=[slits],
        all_align=[astrom_trans], all_dar=[_ShiftedDAR()], all_deltapix=[deltapix],
        all_spat_flexure=[None], initial_slits=False, ra_offsets=[ra_offset],
        dec_offsets=[dec_offset], _specscale=[dwv],
        mnmx_wv=np.array([[[waveImg.min(), waveImg.max()]]*3]), spec_subpixel=3, spat_subpixel=3,
        slice_subpixel=3, skip_subpix_weights=False, correct_dar=True, fluxcal=False,
        blaze_wave=None, blaze_spec=None, overwrite=True
    )
    SlicerIFUCoAdd3D.save_native(coadd)
    return tmp_path / 'test_native.fits', raimg, decimg


def test_save_native_one_slice_per_column(tmp_path):
    # Every pixel of a slice has the same flux, which is different in each slice
    slits = _make_synthetic_three_slit_detector()[0]
    sciImg = np.zeros((slits.nspec, slits.nspat))
    for i, spat_id in enumerate(slits.spat_id):
        sciImg[slits.slit_img(pad=0) == spat_id] = i + 1.
    # The alignment offset is much larger than the field
    ofile = _save_synthetic_native_cube(tmp_path, sciImg, 100./3600., -50./3600.)[0]
    with fits.open(ofile) as hdu:
        flux, bpm = hdu['FLUX'].data, hdu['BPM'].data
    for i in range(slits.nslits):
        good = bpm[:,:,i] == 0
        assert np.mean(good) > 0.5, f'Slice {i} is missing from the native datacube'
        assert np.allclose(flux[:,:,i][good], i + 1., rtol=0., atol=1e-5), \
            f'Column {i} of the native datacube should only contain the light of slice {i}'
    assert np.all(bpm[:,:,slits.nslits:] != 0), 'There should only be one column for each slice'


def test_save_native_wcs(tmp_path):
    # The WCS of the native datacube should give the position of each source,
    # including the alignment offset.  The offsets are subtracted.
    sciImg, bright, faint = [
        _make_synthetic_three_slit_detector()[i] for i in [3, 9, 10]
    ]
    for ra_offset, dec_offset in [(0., 0.), (100./3600., -50./3600.)]:
        ofile, raimg, decimg = _save_synthetic_native_cube(
            tmp_path, sciImg, ra_offset, dec_offset
        )
        with fits.open(ofile) as hdu:
            flux, bpm = hdu['FLUX'].data, hdu['BPM'].data
            wcs = WCS(hdu['FLUX'].header)
        image = np.sum(flux*(bpm == 0), axis=0)
        scales = proj_plane_pixel_scales(wcs.celestial)*3600.
        assert np.allclose(scales, 0.5, rtol=1e-6), \
            'The pixel scales of the native datacube should be those of the instrument'
        for col, src in [(0, bright), (2, faint)]:
            row = np.argmax(image[:,col])
            measured = wcs.celestial.pixel_to_world(col, row)
            expected = SkyCoord(
                raimg[src['row'],src['col']] - ra_offset,
                decimg[src['row'],src['col']] - dec_offset, unit='deg', frame='fk5'
            )
            assert measured.separation(expected).arcsec < 0.3, \
                'The WCS of the native datacube should give the position of the source, ' \
                'including the alignment offset'


def test_shift_alignment_traces():
    """The alignment traces are shifted by the spatial flexure, linearly
    interpolated between the left and right slit edges."""
    nspec, ntrace, nslits = 10, 3, 2
    traces = np.tile(np.array([10., 15., 20.])[None, :, None], (nspec, 1, nslits))
    locations = [0.0, 0.5, 1.0]
    spat_flexure = np.array([[1.0, 3.0], [-2.0, -2.0]])
    shifted = SlicerIFUCoAdd3D.shift_alignment_traces(traces, locations, spat_flexure)
    assert np.allclose(shifted[:, :, 0] - traces[:, :, 0], [1.0, 2.0, 3.0]), \
        'Alignment traces not shifted by the interpolated left/right edge flexure'
    assert np.allclose(shifted[:, :, 1] - traces[:, :, 1], -2.0), \
        'Alignment traces not shifted by a uniform flexure'
    # No flexure means no shift
    assert SlicerIFUCoAdd3D.shift_alignment_traces(traces, locations, None) is traces
    # Inconsistent shapes raise an error
    with pytest.raises(PypeItError):
        SlicerIFUCoAdd3D.shift_alignment_traces(traces, locations, spat_flexure[:1])
    # The traces are shifted by the flexure relative to that of the alignment frame
    align_spat_flexure = np.array([[0.5, 0.5], [-1.0, 1.0]])
    shifted = SlicerIFUCoAdd3D.shift_alignment_traces(traces, locations, spat_flexure,
                                                      align_spat_flexure=align_spat_flexure)
    assert np.allclose(shifted[:, :, 0] - traces[:, :, 0], [0.5, 1.5, 2.5]), \
        'Alignment traces not shifted by the relative flexure'
    assert np.allclose(shifted[:, :, 1] - traces[:, :, 1], [-1.0, -2.0, -3.0]), \
        'Alignment traces not shifted by the relative flexure'
    # Only the alignment frame has a spatial flexure
    shifted = SlicerIFUCoAdd3D.shift_alignment_traces(traces, locations, None,
                                                      align_spat_flexure=align_spat_flexure)
    assert np.allclose(shifted[:, :, 1] - traces[:, :, 1], [1.0, 0.0, -1.0]), \
        'Alignment traces not shifted by the alignment frame flexure'


def test_generate_cube_subpixel_spatial_flexure():
    """A datacube built from a frame with a known spatial flexure must match the
    datacube built from the same data without flexure, provided the spatial
    flexure is passed to `generate_cube_subpixel` (see `subpixellate`)."""
    slits, tilts, astrom_trans, sciImg, ivarImg, wghtImg, waveImg, wave0, dwv, bright, faint = \
        _make_synthetic_three_slit_detector()
    frame_wcs = _make_synthetic_frame_wcs(150.0, 10.0, wave0, dwv)
    # Common sub-pixel sampling, so that the RA/Dec interpolation is exercised
    subpix = dict(spec_subpixel=2, spat_subpixel=3, slice_subpixel=1, skip_subpix_weights=True,
                  correct_dar=False)

    # Reference cube, without any spatial flexure
    gpm = slits.slit_img(pad=0)
    gpm[gpm < 0] = 0
    raimg, decimg, _ = slits.get_radec_image(frame_wcs, astrom_trans, tilts)
    onslit = gpm > 0
    dspat_cube = 0.15 / 3600.0
    pad = 3 * dspat_cube
    cube_wcs, voxedges, _ = datacube.create_wcs(
        raimg, decimg, waveImg, gpm, dspat_cube, dwv,
        ra_min=raimg[onslit].min() - pad/np.cos(np.radians(10.0)),
        ra_max=raimg[onslit].max() + pad/np.cos(np.radians(10.0)),
        dec_min=decimg[onslit].min() - pad, dec_max=decimg[onslit].max() + pad)
    flx_ref = datacube.generate_cube_subpixel(
        cube_wcs, voxedges, sciImg, ivarImg, waveImg, gpm, wghtImg, frame_wcs, tilts, slits,
        astrom_trans, None, 0.0, 0.0, **subpix)[0]
    assert np.sum(flx_ref) > 0, 'Reference cube is empty'

    # The same frame, shifted spatially by an integer number of pixels.  The
    # slits object is unchanged (as for a spec2d file); the shift is provided as
    # the spatial flexure.
    dx = 2
    spat_flexure = np.full((slits.nslits, 2), float(dx))
    shift = lambda img: np.roll(img, dx, axis=1)
    gpm_flex = slits.slit_img(pad=0, spat_flexure=spat_flexure)
    gpm_flex[gpm_flex < 0] = 0
    assert np.array_equal(gpm_flex, shift(gpm)), 'Slit image not shifted by the spatial flexure'
    # Alignment splines built from the (flexure-shifted) traces of this frame
    traces = np.stack(slits.select_edges(initial=True)[:2], axis=1)
    astrom_flex = alignframe.AlignmentSplines(
        SlicerIFUCoAdd3D.shift_alignment_traces(traces, [0.0, 1.0], spat_flexure),
        np.array([0.0, 1.0]), shift(tilts))
    args = (cube_wcs, voxedges, shift(sciImg), shift(ivarImg), shift(waveImg), gpm_flex,
            shift(wghtImg), frame_wcs, shift(tilts), slits, astrom_flex, None, 0.0, 0.0)
    flx_flex = datacube.generate_cube_subpixel(*args, spat_flexure=spat_flexure, initial=True,
                                               **subpix)[0]
    assert np.allclose(flx_flex, flx_ref, rtol=1e-6, atol=1e-10 * np.max(flx_ref)), \
        'Datacube built with spatial flexure does not match the unshifted datacube'

    # Ignoring the spatial flexure when computing the RA/Dec of each pixel
    # (the previous behavior) assigns RA=Dec=0 to the pixels at the edge of
    # each shifted slit, which either leads to non-finite voxel coordinates
    # (raising an error) or loses/misplaces the flux at the slit edges.
    try:
        flx_noflex = datacube.generate_cube_subpixel(*args, **subpix)[0]
    except PypeItError:
        pass
    else:
        assert not np.allclose(flx_noflex, flx_ref, rtol=1e-6, atol=1e-10 * np.max(flx_ref)), \
            'Test is not sensitive to the spatial flexure'


def test_generate_cube_subpixel_combines_offset_frames_correctly():
    """A known, already-measured RA/Dec registration correction must be
    applied with the correct sign when co-adding two frames.

    Exercises the multi-frame `ra_offset`/`dec_offset` combination path
    inside `subpixellate` (the `+=` -> `-=` sign flip) end-to-end, extending
    the single-frame position-recovery test above.

    Frame 1 and frame 2 share identical detector data (`sciImg` et al.) and
    identical slit/tilt/alignment geometry -- only their per-exposure WCS
    `crval` differ. Note that this is deliberately NOT a physical model of a
    telescope dither: a real dither moves the object to different detector
    pixels (see `test_generate_cube_subpixel_combines_genuine_dither_with_zero_offset`
    below for that scenario, where zero manual offset is needed if the WCS
    is self-consistent). Here, the identical `sciImg` instead models a
    *registration/astrometric discrepancy* between two exposures of the same,
    unmoved field -- e.g. guiding jitter or a timing error not fully
    reflected in the header WCS -- which is exactly what a preceding
    alignment step (`SlicerIFUCoAdd3D.run_align()`) measures and hands off as
    `ra_offset`/`dec_offset` for this function to apply. This test only
    checks that once such a correction is known, `subpixellate` applies it
    with the right sign; it says nothing about whether the WCS construction
    for a genuinely dithered pair of exposures is itself correct.

    The injected shift between the two WCS is deliberately asymmetric
    (different in RA than in Dec), so a residual RA/Dec swap or sign error
    cannot hide behind a symmetric shift. The "true" per-frame offset is
    derived from `SlitTraceSet.get_radec_image()` applied to each frame's own
    WCS -- the same oracle the single-frame test above uses -- rather than
    hand-derived from the WCS's TAN-projection algebra.
    """
    slits, tilts, astrom_trans, sciImg, ivarImg, wghtImg, waveImg, wave0, dwv, bright, faint = \
        _make_synthetic_three_slit_detector()
    slitid_img_gpm = slits.slit_img(pad=0)
    slitid_img_gpm[slitid_img_gpm < 0] = 0

    frame1_wcs = _make_synthetic_frame_wcs(150.0, 10.0, wave0, dwv)
    # An asymmetric (different in RA than in Dec) registration offset
    # between the two frames' own WCS.
    frame2_wcs = _make_synthetic_frame_wcs(
        150.0 + 0.6 / 3600.0, 10.0 - 0.9 / 3600.0, wave0, dwv)

    raimg1, decimg1, _ = slits.get_radec_image(frame1_wcs, astrom_trans, tilts)
    raimg2, decimg2, _ = slits.get_radec_image(frame2_wcs, astrom_trans, tilts)

    ra_bright_1 = raimg1[bright['row'], bright['col']]
    dec_bright_1 = decimg1[bright['row'], bright['col']]
    ra_faint_1 = raimg1[faint['row'], faint['col']]
    dec_faint_1 = decimg1[faint['row'], faint['col']]

    # The true per-frame registration offset of frame 2 relative to frame 1,
    # as measured at the bright source's detector pixel. Since only the WCS
    # crval differs between the two frames (not crpix/cd), this offset is
    # essentially uniform across the small synthetic field -- verified below
    # by checking it also registers the faint source, in a different slit.
    ra_off2 = raimg2[bright['row'], bright['col']] - ra_bright_1
    dec_off2 = decimg2[bright['row'], bright['col']] - dec_bright_1
    assert not np.isclose(ra_off2, 0.0) and not np.isclose(dec_off2, 0.0) \
        and not np.isclose(abs(ra_off2), abs(dec_off2)), \
        'test setup error: the injected per-frame WCS offset should be nonzero and ' \
        'asymmetric between RA and Dec'

    dspat_cube = 0.15 / 3600.0  # deg/pixel

    def build_cube(ra_offsets, dec_offsets):
        # Pad the explicit bounds so a source sitting at the extreme edge of
        # the range stays safely inside the pixel grid.
        ra_min, ra_max, dec_min, dec_max, wave_min, wave_max = datacube.wcs_bounds(
            [raimg1, raimg2], [decimg1, decimg2], [waveImg, waveImg],
            [slitid_img_gpm, slitid_img_gpm], ra_offsets=ra_offsets, dec_offsets=dec_offsets
        )
        ra_pad = 3 * dspat_cube / np.cos(np.radians(0.5 * (dec_min + dec_max)))
        dec_pad = 3 * dspat_cube
        cube_wcs, voxedges, _ = datacube.create_wcs(
            [raimg1, raimg2], [decimg1, decimg2], [waveImg, waveImg],
            [slitid_img_gpm, slitid_img_gpm], dspat_cube, dwv,
            ra_offsets=ra_offsets, dec_offsets=dec_offsets,
            ra_min=ra_min - ra_pad, ra_max=ra_max + ra_pad,
            dec_min=dec_min - dec_pad, dec_max=dec_max + dec_pad,
        )
        flxcube, sigcube, bpmcube, normcube, wave = datacube.generate_cube_subpixel(
            cube_wcs, voxedges, [sciImg, sciImg], [ivarImg, ivarImg], [waveImg, waveImg],
            [slitid_img_gpm, slitid_img_gpm], [wghtImg, wghtImg], [frame1_wcs, frame2_wcs],
            [tilts, tilts], [slits, slits], [astrom_trans, astrom_trans], all_dar=[None, None],
            ra_offset=ra_offsets, dec_offset=dec_offsets, spec_subpixel=1, spat_subpixel=1,
            slice_subpixel=1, skip_subpix_weights=True, correct_dar=False
        )
        # Collapse along wavelength: this test only checks spatial
        # co-registration, so a wavelength-summed (whitelight-like) flux
        # image is all that's needed. Note that flxcube is already
        # normalized by occupancy (normcube), so its peak amplitude does not
        # simply double when two frames coincide -- position, not amplitude,
        # is what the checks below rely on.
        return cube_wcs, flxcube.sum(axis=0)

    def pix_index(cube_wcs, ra, dec):
        ix, iy = cube_wcs.celestial.wcs_world2pix(np.array([ra]), np.array([dec]), 0)
        return int(np.round(iy[0])), int(np.round(ix[0]))

    # ---- Correct sign: the offset should be SUBTRACTED from each frame's
    # RA/Dec (per the `+=` -> `-=` convention), which corrects
    # frame 2's mis-registration and stacks it exactly onto frame 1's true
    # (reference, offset=0) position. ----
    cube_wcs, whitelight = build_cube([0.0, ra_off2], [0.0, dec_off2])
    iy_bright, ix_bright = pix_index(cube_wcs, ra_bright_1, dec_bright_1)
    iy_faint, ix_faint = pix_index(cube_wcs, ra_faint_1, dec_faint_1)

    iy_max, ix_max = np.unravel_index(np.argmax(whitelight), whitelight.shape)
    assert (iy_max, ix_max) == (iy_bright, ix_bright), \
        "with the correct offset sign, the combined cube's brightest voxel should be the " \
        "bright source at frame 1's true (reference) sky position"
    flux_bright_peak = whitelight[iy_bright, ix_bright]
    flux_faint_at_expected = whitelight[iy_faint, ix_faint]
    assert 0.15 * flux_bright_peak < flux_faint_at_expected < 0.7 * flux_bright_peak, \
        "with the correct offset sign, flux at the faint source's expected combined-cube " \
        "position does not match its known amplitude relative to the bright source"

    # If the offset correction had been applied with the wrong sign instead,
    # frame 2's bright source would land here: raw frame-2 position, minus
    # the WRONG (negated) correction, i.e. this_ra_int = raimg2 - (-ra_off2).
    ra_wrong = raimg2[bright['row'], bright['col']] + ra_off2
    dec_wrong = decimg2[bright['row'], bright['col']] + dec_off2
    iy_wrong, ix_wrong = pix_index(cube_wcs, ra_wrong, dec_wrong)
    assert abs(iy_wrong - iy_bright) > 2 or abs(ix_wrong - ix_bright) > 2, \
        'test setup error: the wrong-sign mis-registration should land several cube pixels ' \
        'away from the correct (bright-source) position'
    assert whitelight[iy_wrong, ix_wrong] < 0.3 * flux_bright_peak, \
        'with the correct offset sign, no spurious source-level flux should appear at the ' \
        'position frame 2 would have landed at under the WRONG (negated) offset correction'

    # ---- Sensitivity check: flipping the sign of the applied correction
    # doubles frame 2's mis-registration instead of removing it, so frame 2's
    # bright source should now land at (ra_wrong, dec_wrong) instead of
    # stacking onto frame 1's, producing a distinct, source-level peak there.
    # This proves the checks above are actually sensitive to the offset's
    # sign, rather than passing regardless of it. ----
    cube_wcs_wrong, whitelight_wrong = build_cube([0.0, -ra_off2], [0.0, -dec_off2])
    iy_wrong2, ix_wrong2 = pix_index(cube_wcs_wrong, ra_wrong, dec_wrong)
    assert whitelight_wrong[iy_wrong2, ix_wrong2] > 0.5 * whitelight_wrong.max(), \
        'flipping the sign of the applied offset should produce a source-level flux peak ' \
        "at frame 2's now-doubled mis-registration position, not the correctly-registered one"


def test_generate_cube_subpixel_combines_genuine_dither_with_zero_offset():
    """A genuinely dithered pair of exposures -- the object lands at DIFFERENT
    detector pixels (a different slit entirely) in each frame -- must
    co-register at their shared true sky position using `ra_offset` /
    `dec_offset` = 0, relying only on each frame's own per-exposure WCS being
    self-consistent with where the object actually landed.

    This complements (does not replace) `test_generate_cube_subpixel_combines_offset_frames_correctly`
    above, which holds the detector flux fixed and varies only the WCS to
    test the `ra_offset`/`dec_offset` *correction* mechanism. That is not a
    physical model of a dither: a real telescope move changes where the
    light lands on the detector, and if the astrometric solution is
    accurate, each exposure's own WCS should already recover the correct sky
    position without any manual correction. This test builds that scenario
    instead: the object is injected in slit 0 in frame 1 and slit 1 in frame
    2 (a one-slice dither), and frame 2's WCS `crval` is shifted by exactly
    one slice width (`SYNTH_SLICE_SCALE_DEG`) -- the shift an accurate
    pointing-to-WCS translation would produce for a dither of that size --
    so that `SlitTraceSet.get_radec_image()` recovers the SAME true sky
    position for the object in both frames purely from the different
    (slit, along-slit position) each frame's WCS maps it through.

    A **sensitivity check** then applies that same one-slice shift with the
    WRONG sign (as a per-slicer offset bug, e.g. in `keck_kcwi.py`'s
    `off1`/`off2` values, might produce), and confirms the two frames' flux
    lands at two distinct, separated positions instead of co-registering,
    proving this test would actually catch such a bug.
    """
    slits, tilts, astrom_trans, _, ivarImg, wghtImg, waveImg, wave0, dwv, _, _ = \
        _make_synthetic_three_slit_detector()
    slitid_img_gpm = slits.slit_img(pad=0)
    slitid_img_gpm[slitid_img_gpm < 0] = 0

    # A single point source, injected at the SAME along-slit offset (4 pixels
    # in from the left edge) and the SAME spectral row in slit 0 (frame 1)
    # and slit 1 (frame 2) -- i.e. the object dithered by exactly one slice.
    nspec, nspat = waveImg.shape
    row, sigma_pix = 20, 1.2
    col_slit0, col_slit1 = 7, 20  # 4 pixels in from each slit's left edge (3, 16)

    yy, xx = np.mgrid[0:nspec, 0:nspat]

    def point_source(col):
        return np.exp(-0.5 * (((xx - col) / sigma_pix) ** 2 + ((yy - row) / sigma_pix) ** 2))

    sciImg1 = point_source(col_slit0)
    sciImg2 = point_source(col_slit1)

    frame1_wcs = _make_synthetic_frame_wcs(150.0, 10.0, wave0, dwv)

    def dithered_frame2_wcs(slice_shift_deg):
        return _make_synthetic_frame_wcs(150.0 + slice_shift_deg, 10.0, wave0, dwv)

    dspat_cube = 0.15 / 3600.0  # deg/pixel

    def build_and_check(frame2_wcs, label):
        raimg1, decimg1, _ = slits.get_radec_image(frame1_wcs, astrom_trans, tilts)
        raimg2, decimg2, _ = slits.get_radec_image(frame2_wcs, astrom_trans, tilts)
        ra1, dec1 = raimg1[row, col_slit0], decimg1[row, col_slit0]
        ra2, dec2 = raimg2[row, col_slit1], decimg2[row, col_slit1]

        zero_offsets = [0.0, 0.0]
        ra_min, ra_max, dec_min, dec_max, _, _ = datacube.wcs_bounds(
            [raimg1, raimg2], [decimg1, decimg2], [waveImg, waveImg],
            [slitid_img_gpm, slitid_img_gpm], ra_offsets=zero_offsets, dec_offsets=zero_offsets
        )
        ra_pad = 3 * dspat_cube / np.cos(np.radians(0.5 * (dec_min + dec_max)))
        dec_pad = 3 * dspat_cube
        cube_wcs, voxedges, _ = datacube.create_wcs(
            [raimg1, raimg2], [decimg1, decimg2], [waveImg, waveImg],
            [slitid_img_gpm, slitid_img_gpm], dspat_cube, dwv,
            ra_offsets=zero_offsets, dec_offsets=zero_offsets,
            ra_min=ra_min - ra_pad, ra_max=ra_max + ra_pad,
            dec_min=dec_min - dec_pad, dec_max=dec_max + dec_pad,
        )
        flxcube, sigcube, bpmcube, normcube, wave = datacube.generate_cube_subpixel(
            cube_wcs, voxedges, [sciImg1, sciImg2], [ivarImg, ivarImg], [waveImg, waveImg],
            [slitid_img_gpm, slitid_img_gpm], [wghtImg, wghtImg], [frame1_wcs, frame2_wcs],
            [tilts, tilts], [slits, slits], [astrom_trans, astrom_trans], all_dar=[None, None],
            ra_offset=zero_offsets, dec_offset=zero_offsets, spec_subpixel=1, spat_subpixel=1,
            slice_subpixel=1, skip_subpix_weights=True, correct_dar=False
        )
        whitelight = flxcube.sum(axis=0)
        cube_celestial = cube_wcs.celestial

        def pix_index(ra, dec):
            ix, iy = cube_celestial.wcs_world2pix(np.array([ra]), np.array([dec]), 0)
            return int(np.round(iy[0])), int(np.round(ix[0]))

        return whitelight, pix_index(ra1, dec1), pix_index(ra2, dec2), (ra1, dec1), (ra2, dec2)

    # ---- Correct dither model: frame 2's WCS is shifted by exactly one
    # slice width, matching a real, accurate pointing-to-WCS translation of
    # a one-slice dither. ----
    correct_wcs = dithered_frame2_wcs(SYNTH_SLICE_SCALE_DEG)
    whitelight, pos1, pos2, (ra1, dec1), (ra2, dec2) = build_and_check(correct_wcs, 'correct')

    # Sanity check (verified numerically, not hand-derived from the WCS's
    # TAN-projection algebra): if the dither model above is self-consistent,
    # both frames' own WCS should recover the same true sky position for the
    # object, purely from where it lands on the detector.
    assert np.isclose(ra1, ra2, atol=dspat_cube), \
        f'test setup error: frame 1 and frame 2 should agree on the true RA ({ra1} vs {ra2})'
    assert np.isclose(dec1, dec2, atol=dspat_cube), \
        f'test setup error: frame 1 and frame 2 should agree on the true Dec ({dec1} vs {dec2})'

    assert pos1 == pos2, \
        "with a physically self-consistent dither WCS and zero applied offset, frame 1's and " \
        "frame 2's own computed positions for the (genuinely relocated) object should be the " \
        f"same cube voxel (got {pos1} and {pos2})"
    iy_max, ix_max = np.unravel_index(np.argmax(whitelight), whitelight.shape)
    assert (iy_max, ix_max) == pos1, \
        "the cube's brightest voxel should be the dithered object, at the shared true sky " \
        "position both frames' own WCS agree on"

    # ---- Sensitivity check: a WRONG one-slice shift (wrong sign, as e.g. a
    # per-slicer offset bug might produce) should leave the two frames'
    # flux at two distinct, well-separated positions instead of a single,
    # co-registered peak -- proving this test would catch such a bug. ----
    wrong_wcs = dithered_frame2_wcs(-SYNTH_SLICE_SCALE_DEG)
    whitelight_wrong, pos1_wrong, pos2_wrong, *_ = build_and_check(wrong_wcs, 'wrong')
    assert pos1_wrong != pos2_wrong, \
        'test setup error: a reversed one-slice WCS shift should NOT leave the two frames ' \
        'agreeing on the same position'
    flux_at_pos1 = whitelight_wrong[pos1_wrong]
    flux_at_pos2 = whitelight_wrong[pos2_wrong]
    assert flux_at_pos1 > 0.3 * whitelight_wrong.max() and flux_at_pos2 > 0.3 * whitelight_wrong.max(), \
        'with the wrong per-slicer offset sign, both frames should still show a real, ' \
        'source-level peak, but at two SEPARATE positions rather than co-registering ' \
        f'(flux at frame 1 position = {flux_at_pos1}, at frame 2 position = {flux_at_pos2}, ' \
        f'peak = {whitelight_wrong.max()})'


# ---------------------------------------------------------------------------
# Subpixel weights. Each detector pixel is divided into
# spec_subpixel x spat_subpixel x slice_subpixel subpixels, and several
# subpixels of the same detector pixel can fall in the same voxel. These
# subpixels carry the same noise, so their number must enter the variance,
# but every subpixel must have the same weight in the flux.
# ---------------------------------------------------------------------------

def _build_synthetic_white_noise_cubes():
    """
    Build subpixel (5x5x5) datacubes of pure white noise on the synthetic
    3-slit detector, with and without the subpixel weights.

    The detector pixels have different variances and different weights, and
    the cube spaxel (0.35 arcsec) and wavelength step (1.3 Angstrom) do not
    match the slice width (0.5 arcsec) or the detector dispersion
    (2 Angstrom/pixel), so the number of subpixels of a detector pixel that
    fall in a voxel changes from voxel to voxel.

    Returns
    -------
    cubes : dict
        The output of `generate_cube_subpixel`, (flxcube, sigcube, bpmcube,
        normcube, wave), keyed by the value of `skip_subpix_weights`.
    """
    slits, tilts, astrom_trans, _, _, _, waveImg, wave0, dwv, _, _ = \
        _make_synthetic_three_slit_detector()
    slitid_img_gpm = slits.slit_img(pad=0)
    slitid_img_gpm[slitid_img_gpm < 0] = 0
    frame_wcs = _make_synthetic_frame_wcs(150.0, 10.0, wave0, dwv)
    raimg, decimg, _ = slits.get_radec_image(frame_wcs, astrom_trans, tilts)
    cube_wcs, voxedges, _ = datacube.create_wcs(
        raimg, decimg, waveImg, slitid_img_gpm, 0.35 / 3600.0, 1.3)

    rng = np.random.default_rng(12345)
    sigma = rng.uniform(0.5, 2.0, waveImg.shape)
    sciImg = rng.normal(0.0, sigma)
    ivarImg = 1.0 / sigma**2
    wghtImg = rng.uniform(0.5, 1.5, waveImg.shape)

    cubes = {}
    for skip in [False, True]:
        cubes[skip] = datacube.generate_cube_subpixel(
            cube_wcs, voxedges, sciImg, ivarImg, waveImg, slitid_img_gpm, wghtImg,
            frame_wcs, tilts, slits, astrom_trans, all_dar=None, ra_offset=0.0,
            dec_offset=0.0, spec_subpixel=5, spat_subpixel=5, slice_subpixel=5,
            skip_subpix_weights=skip, correct_dar=False
        )
    return cubes


def test_subpixellate_white_noise_errors():
    """The error cube of the subpixel algorithm must describe the noise in
    each voxel: for a cube of pure white noise, flux/error must have a mean
    of 0 and a standard deviation of 1.

    The weights used by PypeIt versions 1.18.0 to 3.0.1 give a standard
    deviation of ~4.3 for this test.
    """
    flxcube, sigcube, bpmcube, _, _ = _build_synthetic_white_noise_cubes()[False]
    gpm = np.logical_not(bpmcube)
    assert gpm.sum() > 1000, 'too few good voxels for a reliable test'
    resid = flxcube[gpm] / sigcube[gpm]
    assert abs(np.mean(resid)) < 0.2, \
        f'flux/error of a white-noise cube should have a mean of 0, not {np.mean(resid):.3f}'
    assert abs(np.std(resid) - 1) < 0.1, \
        f'flux/error of a white-noise cube should have a standard deviation of 1, ' \
        f'not {np.std(resid):.3f}'


def test_subpixellate_flux_independent_of_subpix_weights():
    """The subpixel weights must only enter the variance: the flux cube must
    be the same whether or not they are calculated, and the error cube must
    be larger with them, because the subpixels of a detector pixel in the
    same voxel carry the same noise.
    """
    cubes = _build_synthetic_white_noise_cubes()
    flx, sig, bpm, _, _ = cubes[False]
    flx_skip, sig_skip, bpm_skip, _, _ = cubes[True]
    assert np.array_equal(bpm, bpm_skip), \
        'the bad-pixel cube should not depend on skip_subpix_weights'
    assert np.allclose(flx, flx_skip, rtol=1e-12, atol=0.0), \
        'the flux cube should not depend on skip_subpix_weights'
    gpm = np.logical_not(bpm)
    assert np.all(sig[gpm] >= sig_skip[gpm] * (1 - 1e-12)), \
        'the error cube should not be smaller with the subpixel weights than without them'
    assert np.median(sig[gpm] / sig_skip[gpm]) > 2, \
        'the subpixel weights should increase the error of most voxels'


# ---------------------------------------------------------------------------
# Loading spec2d frames for a datacube, with a synthetic frame.
# ---------------------------------------------------------------------------

SYNTH_EXPTIME = 100.0
SYNTH_PLATESCALE = 0.15


def _make_synthetic_coadd(instrument, tmp_path, monkeypatch, nlam, airmass, sens=None,
                          output_filename='test_load_data', wave_range=None, dispname='R300B',
                          **cubepar):
    """
    Prepare the construction of a datacube from a synthetic spec2d frame of a
    uniform source, between 3600 and 3678 Angstrom.

    Parameters
    ----------
    instrument : str
        Name of the PypeIt spectrograph.
    tmp_path, monkeypatch
        The pytest fixtures.
    nlam : callable
        Function that returns the observed counts/s/Angstrom per pixel at each
        wavelength.
    airmass : float
        Airmass of the observation.
    sens : :class:`~pypeit.sensfunc.SensFunc`, optional
        Sensitivity function. If None, the frame is not flux calibrated.
    output_filename : str, optional
        Name of the output datacube.
    wave_range : tuple, optional
        The wavelength range of the frame, if it is not 3600-3678 Angstrom.
    dispname : str, optional
        Name of the disperser.
    **cubepar
        Other parameters of the datacube.

    Returns
    -------
    :class:`~pypeit.coadd3d.SlicerIFUCoAdd3D`
    """
    slits, tilts, _, _, _, _, waveimg, _, dwv, _, _ = _make_synthetic_three_slit_detector()
    waveimg = waveimg - 1400.0  # 3600 Angstrom, where the extinction is large
    if wave_range is not None:
        scale = (wave_range[1] - wave_range[0]) / np.ptp(waveimg)
        waveimg = wave_range[0] + (waveimg - np.min(waveimg)) * scale
        dwv *= scale
    shape = waveimg.shape
    hdr = fits.Header(dict(
        PIPELINE='PYPEIT', RA=150.0, DEC=10.0, EXPTIME=SYNTH_EXPTIME, ELAPTIME=SYNTH_EXPTIME,
        AIRMASS=airmass, PARANGLE=0.0, PRESSURE=611.0, HUMIDITY=20.0,
        SLITWID=0.35/3600.0, BINNING='1,1', BNASNAM='Open', RNASNAM='Open',
        PONAME='IFU', IFUNUM=3, EQUINOX=2000.0, DISPNAME=dispname
    ))
    hdr['DATE-OBS'] = '2026-01-15T04:00:00'
    hdr['HIERARCH TEMPERATURE'] = 1.5
    spec2d = SimpleNamespace(
        detector=SimpleNamespace(platescale=SYNTH_PLATESCALE, binning='1,1'), head0=hdr,
        slits=slits, tilts=tilts, waveimg=np.where(slits.slit_img(pad=0) > 0, waveimg, 0.0),
        sciimg=nlam(waveimg) * SYNTH_EXPTIME * dwv, ivarraw=np.ones(shape),
        skymodel=np.zeros(shape), scaleimg=np.ones(shape), calibs={}, sci_spat_flexure=None,
        bpmmask=SimpleNamespace(mask=np.zeros(shape, dtype=int)),
        wavesol=Table({'IDs_Wave_range': [' 3601.000 -  3675.000', ' 3602.000 -  3676.000']})
    )
    monkeypatch.setattr(spec2dobj.Spec2DObj, 'from_file', lambda *args, **kwargs: spec2d)
    monkeypatch.setattr(sensfunc.SensFunc, 'from_file', lambda *args, **kwargs: sens)

    spectrograph = load_spectrograph(instrument)
    par = spectrograph.default_pypeit_par()
    par['reduce']['cube']['output_filename'] = output_filename
    par['reduce']['cube']['combine'] = True
    par['reduce']['cube']['astrometric'] = False
    par['reduce']['cube']['save_native'] = True
    for key, value in cubepar.items():
        par['reduce']['cube'][key] = value
    return SlicerIFUCoAdd3D(
        ['spec2d_test.fits'], par, redux_path=tmp_path, skysub_frame=['none'],
        sensfile=None if sens is None else ['sens_test.fits'], scale_corr=['none'],
        spectrograph=spectrograph
    )


def _load_synthetic_frame(*args, **kwargs):
    """
    Load a synthetic spec2d frame with
    :func:`~pypeit.coadd3d.SlicerIFUCoAdd3D.load_data`.

    Parameters
    ----------
    *args, **kwargs
        Passed directly to :func:`_make_synthetic_coadd`.

    Returns
    -------
    coadd : :class:`~pypeit.coadd3d.SlicerIFUCoAdd3D`
    flux : `numpy.ndarray`_
        The calibrated values of the good pixels, per pixel instead of per
        square arcsecond.
    """
    coadd = _make_synthetic_coadd(*args, **kwargs)
    coadd.load_data()
    good = coadd.all_slitid[0] > 0
    assert good.sum() > 500, 'too few good pixels for a reliable test'
    # Area of a pixel (square arcsec)
    area = np.abs(np.linalg.det(coadd.all_wcs[0].wcs.cd[:2,:2])) * 3600.0**2
    return coadd, coadd.all_sci[0][good] * area


@pytest.mark.parametrize('instrument', [
    'keck_kcwi', 'keck_kcrm', 'gemini_gnirs_ifu', 'gtc_maat'
])
def test_load_data_all_slicers(tmp_path, monkeypatch, instrument):
    """The RA, Dec and exposure time of a spec2d frame must be read for all
    slicer spectrographs.

    Before version 3.0.2, this only worked for KCWI and KCRM, so no datacubes
    could be made for GNIRS and MAAT.
    """
    coadd, flux = _load_synthetic_frame(
        instrument, tmp_path, monkeypatch, lambda wave: np.full(wave.shape, 7.0), 1.2
    )
    assert np.allclose(flux, 7.0, rtol=1e-3), \
        f'{instrument}: expected 7.0 counts/s/Angstrom, not {np.median(flux):.3f}'
    assert np.allclose([coadd.ifu_ra[0], coadd.ifu_dec[0]], [150.0, 10.0], atol=1e-6, rtol=0), \
        f'{instrument}: wrong coordinates, {coadd.ifu_ra[0]}, {coadd.ifu_dec[0]}'


@pytest.mark.parametrize('dispname, onset', [('R300B', 6500.0), ('R1000B', 6300.0)])
def test_load_data_second_order(tmp_path, monkeypatch, caplog, dispname, onset):
    """The second-order light must be subtracted only if this is requested, and
    this must be recorded in the header.
    """
    spectrograph = load_spectrograph('gtc_maat')

    def first(wave):
        # Fainter in the near-UV, as for real data because of the throughput
        return 50.0 * (wave / 5000.0)**2

    def total(wave):
        wave2, ratio = spectrograph.second_order_ratio(dispname, wave)
        return first(wave) + np.where(wave > onset, ratio * first(wave2), 0.0)

    ivar = {}
    for subtract, expected in [(False, total), (True, first)]:
        caplog.clear()
        with caplog.at_level('WARNING', logger='pypeit'):
            coadd = _make_synthetic_coadd(
                'gtc_maat', tmp_path, monkeypatch, total, 1.2, wave_range=(3300.0, 9300.0),
                output_filename=f'{dispname}_{subtract}', subtract_second_order=subtract,
                dispname=dispname
            )
            coadd.run()
        good = coadd.all_slitid[0] > 0
        area = np.abs(np.linalg.det(coadd.all_wcs[0].wcs.cd[:2,:2])) * 3600.0**2
        ratio = (coadd.all_sci[0] * area)[good] / expected(coadd.all_wave[0])[good]
        # NOTE: The pixels of this frame are 150 Angstrom wide
        assert np.all(np.abs(ratio - 1) < 0.03), \
            f'subtract_second_order={subtract}: the flux is wrong by {np.max(np.abs(ratio - 1))}'
        hdr = fits.getheader(tmp_path / 'Science_cube' / f'{dispname}_{subtract}.fits')
        assert hdr.get('SECORDER', False) == subtract, \
            'the header should record if the second-order light has been subtracted'
        text = 'has been subtracted from' if subtract else '"subtract_second_order = True"'
        assert text in caplog.messages[-1], f'wrong warning: {caplog.messages[-1]}'
        ivar[subtract] = coadd.all_ivar[0][good]
    assert np.all(ivar[True] <= ivar[False]) and np.any(ivar[True] < ivar[False]), \
        'the errors should include those of the second-order light'


@pytest.mark.parametrize('instrument, expected', [
    ('keck_kcwi', 'There is no correction'), ('gtc_maat', 'do not include the wavelengths')
])
def test_load_data_no_second_order(tmp_path, monkeypatch, caplog, instrument, expected):
    """If the second-order light cannot be subtracted, there must be a warning,
    and the data must not change.
    """
    with caplog.at_level('WARNING', logger='pypeit'):
        coadd, flux = _load_synthetic_frame(
            instrument, tmp_path, monkeypatch, lambda wave: np.full(wave.shape, 7.0), 1.2,
            subtract_second_order=True
        )
    assert any(expected in m for m in caplog.messages), f'"{expected}" should be in a warning'
    assert np.allclose(flux, 7.0, rtol=1e-3), 'the data should not change'
    assert 'SECORDER' not in coadd.all_header[0], 'nothing has been subtracted'


# ---------------------------------------------------------------------------
# Flux calibration. The UVIS algorithm corrects the standard star for
# atmospheric extinction, but the IR algorithm does not, so its zeropoints
# include the extinction at the airmass of the standard star. In both cases,
# the extinction of the science data must be corrected exactly once.
# ---------------------------------------------------------------------------

STD_AIRMASS = 1.3


def _make_synthetic_sensfunc(algorithm, flam, sens_factor, atmext, wave_min=3500., wave_max=3800.):
    """
    Build the sensitivity function of a standard star that is observed at an
    airmass of STD_AIRMASS, with the functions used by the UVIS and IR
    algorithms.

    Parameters
    ----------
    algorithm : str
        Algorithm of the sensitivity function (UVIS or IR).
    flam : float
        True flux of the standard star, the same at all wavelengths.
    sens_factor : float
        Flux (F_lam) per count/s/Angstrom above the atmosphere.
    atmext : :class:`~pypeit.core.atmextinction.AtmosphericExtinction`
        Atmospheric extinction.
    wave_min, wave_max : float, optional
        Wavelength range of the sensitivity function.

    Returns
    -------
    :class:`~pypeit.sensfunc.SensFunc`
    """
    wave = np.arange(wave_min, wave_max + 1., 2.)
    exptime = 10.
    gpm = np.ones(wave.size, dtype=bool)
    nlam = flam / sens_factor / atmext.correction_factor(wave, airmass=STD_AIRMASS)
    if algorithm == 'UVIS':
        nlam, _, _ = flux_calib.counts2Nlam(
            wave, nlam * exptime * 2., np.ones(wave.size), gpm, exptime, STD_AIRMASS, atmext
        )
    zeropoint, _ = flux_calib.compute_zeropoint(wave, nlam, gpm, np.full(wave.size, flam))
    return sensfunc.SensFunc.from_dict(dict(
        algorithm=algorithm, airmass=STD_AIRMASS, wave=wave[:,None], zeropoint=zeropoint[:,None]
    ))


@pytest.mark.parametrize('algorithm', ['UVIS', 'IR'])
@pytest.mark.parametrize('airmass', [STD_AIRMASS, 1.05, 1.9])
def test_load_data_corrects_extinction_once(tmp_path, monkeypatch, algorithm, airmass):
    """A source of known flux must be recovered by the flux calibration of a
    datacube, whichever sensitivity function algorithm is used, and whether it
    is observed at the same, a lower, or a higher airmass than the standard.

    Before version 3.0.2, the IR algorithm gave a flux that was too high by the
    extinction at the airmass of the standard star.
    """
    atmext = load_spectrograph('keck_kcwi').get_atmospheric_extinction('closest')
    flam, sens_factor = 3.0, 0.02
    sens = _make_synthetic_sensfunc(algorithm, flam, sens_factor, atmext)
    _, flux = _load_synthetic_frame(
        'keck_kcwi', tmp_path, monkeypatch,
        lambda wave: flam / sens_factor / atmext.correction_factor(wave, airmass=airmass),
        airmass, sens=sens
    )
    assert np.allclose(flux, flam, rtol=1e-3), \
        f'{algorithm} algorithm: the flux of a source at airmass {airmass} should be {flam}, ' \
        f'not {np.median(flux):.3f}'


@pytest.mark.parametrize('native', [True, False])
def test_voxels_outside_sensfunc_range_are_masked(tmp_path, monkeypatch, caplog, native):
    """The voxels outside the wavelength range of the sensitivity function must
    be masked, with a warning, and the rest of the datacube must not change.
    """
    atmext = load_spectrograph('gtc_maat').get_atmospheric_extinction('closest')
    sens = _make_synthetic_sensfunc('IR', 3.0, 0.02, atmext, wave_min=3620., wave_max=3650.)
    cubes = {}
    for name, this_sens in [('nosens', None), ('sens', sens)]:
        coadd = _make_synthetic_coadd(
            'gtc_maat', tmp_path, monkeypatch, lambda wave: np.full(wave.shape, 7.0), 1.2,
            sens=this_sens, output_filename=name
        )
        caplog.clear()
        with caplog.at_level('WARNING', logger='pypeit'):
            coadd.run()
        # The warning must be in the list printed after the datacubes are made
        warned = 'Only 3620.0-3650.0 Angstrom can be flux calibrated' in caplog.messages[-1]
        assert warned == (this_sens is not None), \
            'the warning should be printed only if there are voxels that cannot be calibrated'
        outfile = tmp_path / 'Science_cube' / (f'{name}_native.fits' if native else f'{name}.fits')
        assert outfile.is_file(), f'{outfile} was not written'
        cubes[name] = DataCube.from_file(str(outfile))
    nosens, cube = cubes['nosens'], cubes['sens']
    assert np.array_equal(cube.wave, nosens.wave), \
        'the wavelength range of the datacube should not depend on the sensitivity function'
    assert cube.flux.shape == nosens.flux.shape, 'the size of the datacube should not change'
    dwave = np.median(np.diff(cube.wave))
    outside = (cube.wave < 3620. - dwave) | (cube.wave > 3650. + dwave)
    inside = (cube.wave > 3620. + dwave) & (cube.wave < 3650. - dwave)
    assert np.sum(outside) > 10 and np.sum(inside) > 10, 'the test needs both types of voxels'
    assert np.any(nosens.bpm[outside] == 0), 'these voxels are good without flux calibration'
    assert np.all(cube.bpm[outside] == 1), 'voxels outside the range should be masked'
    assert np.all(cube.flux[outside] == 0), 'masked voxels should have zero flux'
    assert np.array_equal(cube.bpm[inside], nosens.bpm[inside]), \
        'the mask of the calibrated voxels should not change'
    good = cube.bpm == 0
    assert np.all(cube.flux[good] > 0) and np.all(cube.sig[good] > 0), \
        'all unmasked voxels should be flux calibrated'
    assert np.all(np.isfinite(cube.sig)), 'the errors should be finite'


def test_sensfunc_without_overlap(tmp_path, monkeypatch):
    """A sensitivity function that does not overlap with the data is an error."""
    atmext = load_spectrograph('gtc_maat').get_atmospheric_extinction('closest')
    sens = _make_synthetic_sensfunc('IR', 3.0, 0.02, atmext, wave_min=5000., wave_max=6000.)
    with pytest.raises(PypeItError, match='does not overlap'):
        _load_synthetic_frame(
            'gtc_maat', tmp_path, monkeypatch, lambda wave: np.full(wave.shape, 7.0), 1.2,
            sens=sens
        )


# ---------------------------------------------------------------------------
# Warnings printed after the datacubes are made
# ---------------------------------------------------------------------------

def _run_synthetic_coadd(tmp_path, monkeypatch, caplog, **kwargs):
    """
    Make the datacubes of a synthetic KCWI frame, which covers 3600-3678
    Angstrom.

    Returns
    -------
    coadd : :class:`~pypeit.coadd3d.SlicerIFUCoAdd3D`
    messages : list
        The messages of the final list of warnings.
    """
    coadd = _make_synthetic_coadd(
        'keck_kcwi', tmp_path, monkeypatch, lambda wave: np.full(wave.shape, 7.0), 1.2, **kwargs
    )
    caplog.clear()
    with caplog.at_level('WARNING', logger='pypeit'):
        coadd.run()
    return coadd, [m for m in caplog.messages if m.startswith('(')]


def test_no_datacube_warnings(tmp_path, monkeypatch, caplog):
    """There should be no warnings if the datacube has the range of the data."""
    coadd, messages = _run_synthetic_coadd(tmp_path, monkeypatch, caplog)
    assert len(messages) == 0, f'no warnings were expected, not {messages}'
    cube = DataCube.from_file(str(tmp_path / 'Science_cube' / 'test_load_data.fits'))
    assert abs(coadd.cube_range['wave'][0] - cube.wave[0]) <= coadd.voxel_size['wave'] \
        and abs(coadd.cube_range['wave'][1] - cube.wave[-1]) <= coadd.voxel_size['wave'], \
        'the recorded wavelength range should be that of the datacube'
    # Only native cubes
    coadd, messages = _run_synthetic_coadd(
        tmp_path, monkeypatch, caplog, combine=False, output_filename='native'
    )
    assert len(messages) == 0, f'no warnings were expected for native cubes, not {messages}'


@pytest.mark.parametrize('limits, expected', [
    ({'wave_min': 3630.0}, []),
    ({'wave_min': 3000.0}, ['wavelength range of the datacube']),
    ({'wave_max': 3900.0}, ['wavelength range of the datacube']),
    ({'dec_max': 10.1}, ['Dec range of the datacube']),
    ({'dec_min': 9.9}, ['Dec range of the datacube']),
    ({'dec_min': 9.9, 'wave_min': 3000.0},
     ['Dec range of the datacube', 'wavelength range of the datacube'])
])
def test_datacube_larger_than_data(tmp_path, monkeypatch, caplog, limits, expected):
    """A datacube that is larger than the data must give a warning.  The limits
    set by the user must be used, also if only one limit is set.
    """
    coadd, messages = _run_synthetic_coadd(tmp_path, monkeypatch, caplog, **limits)
    assert len(messages) == len(expected), f'expected {len(expected)} warnings, not {messages}'
    for i, (message, text) in enumerate(zip(messages, expected)):
        assert message.startswith(f'({i+1}/{len(expected)}) The {text}'), \
            f'wrong warning: {message}'
        assert 'larger than that of the data' in message, f'wrong warning: {message}'
    for key, value in limits.items():
        coord, side = key.split('_')
        limit = coadd.cube_range[coord][0 if side == 'min' else 1]
        assert abs(limit - value) <= 1.5 * coadd.voxel_size[coord], \
            f'the datacube should have {key}={value}, not {limit}'


def test_datacube_smaller_than_data(tmp_path, monkeypatch, caplog):
    """A datacube that does not include all spaxels must give a warning."""
    coadd, _ = _run_synthetic_coadd(tmp_path, monkeypatch, caplog)
    dec_min, dec_max = coadd.cube_range['dec']
    _, messages = _run_synthetic_coadd(
        tmp_path, monkeypatch, caplog, output_filename='small', dec_min=0.5*(dec_min + dec_max)
    )
    assert len(messages) == 1, f'one warning was expected, not {messages}'
    assert 'The Dec range of the datacube' in messages[0] and 'smaller than' in messages[0], \
        f'wrong warning: {messages[0]}'


def test_datacube_beyond_arc_lines():
    """Wavelengths far beyond the arc lines must give a warning, unless they
    are masked because they cannot be flux calibrated.
    """
    spectrograph = load_spectrograph('keck_kcwi')
    kwargs = dict(line_range=(3651.0, 9151.0))
    wave = {'wave': (1724.0, 9782.0)}
    for sens_range, expected in [
        (None, ['based on arc lines']),
        ({'sens.fits': (1000.0, 10000.0)}, ['based on arc lines']),
        ({'sens.fits': (3400.0, 9400.0)}, ['26% of the wavelength range'])
    ]:
        messages = spectrograph.warnings_coadd_datacube(
            'BL', wave, wave, {'wave': 2.5}, sens_range=sens_range, **kwargs
        )
        assert len(messages) == len(expected) and \
            all(text in message for text, message in zip(expected, messages)), \
            f'expected {expected} with a sensitivity function that covers {sens_range}, ' \
            f'not {messages}'
    # Most datacubes extend a little beyond the arc lines
    wave = {'wave': (3951.0, 4468.0)}
    messages = spectrograph.warnings_coadd_datacube(
        'BH2', wave, wave, {'wave': 0.1}, line_range=(4006.0, 4416.0)
    )
    assert len(messages) == 0, f'no warnings were expected for a small difference, not {messages}'


def test_arc_line_range():
    """The range of the arc lines is the one common to all slits, without those
    that have no wavelength solution.
    """
    wavesol = Table({'IDs_Wave_range': [
        ' 3651.198 -  9151.183', '    0.000 -     0.000', ' 3660.000 -  9204.284'
    ]})
    assert arc_line_range(wavesol) == (3660.0, 9151.183), 'wrong range of arc lines'
    assert arc_line_range(wavesol[1:2]) is None, 'there are no lines without a solution'
    assert arc_line_range(None) is None, 'old spec2d files can have no wavelength diagnostics'


def test_extinction_airmass_unknown_algorithm():
    """The extinction cannot be corrected if the algorithm is not known."""
    sens = sensfunc.SensFunc.from_dict(dict(airmass=STD_AIRMASS))
    with pytest.raises(PypeItError, match='algorithm is None'):
        sens.extinction_airmass(1.1)


# ---------------------------------------------------------------------------
# Cross-correlation alignment sign convention. Unlike test_align_phase above
# (which builds its own ad hoc 2D WCS), this test builds the white-light
# image WCS via the REAL create_wcs()/generate_WCS() pipeline, so it jointly
# exercises the actual cdelt[0]=-dspat sky-right convention together with
# SlicerIFUCoAdd3D.run_align()'s pixel-shift -> RA/Dec-offset conversion,
# exactly as they are coupled in production (coadd3d.py's run_align()).
# ---------------------------------------------------------------------------

def test_align_phase_offset_sign_convention_via_real_wcs_pipeline():
    """The RA/Dec offset recovered by cross-correlation alignment must match
    the true registration difference between two frames, in both sign and
    magnitude, when the white-light images are built through the real
    `create_wcs`/`generate_WCS`/`generate_image_subpixel` pipeline (not an ad
    hoc test WCS).

    Frame 1 and frame 2 share identical detector data and slit/tilt/alignment
    geometry; only their per-exposure WCS `crval` differ by a known,
    asymmetric RA/Dec amount (different in RA than in Dec), so a residual
    RA/Dec swap or sign error cannot hide behind a symmetric shift. The
    "true" offset is measured via `SlitTraceSet.get_radec_image()`, the same
    oracle used by the tests above.

    A single pass of `calculate_image_phase` (mirroring
    `SlicerIFUCoAdd3D.run_align()`'s 'phase' branch, coadd3d.py line ~1669)
    followed by its pixel-to-degrees conversion (`ra_shift *=
    -dspat/cosdec`) recovers the injected offset to within a fraction of the
    (coarse) synthetic detector's along-slit pixel scale -- iterating further
    does not meaningfully improve on this for this synthetic setup, so a
    single pass is used.
    """
    slits, tilts, astrom_trans, sciImg, ivarImg, wghtImg, waveImg, wave0, dwv, bright, faint = \
        _make_synthetic_three_slit_detector()
    slitid_img_gpm = slits.slit_img(pad=0)
    slitid_img_gpm[slitid_img_gpm < 0] = 0

    frame1_wcs = _make_synthetic_frame_wcs(150.0, 10.0, wave0, dwv)
    # An asymmetric (different in RA than in Dec) registration offset
    # between the two frames' own WCS.
    dra_true = 0.3 / 3600.0
    ddec_true = -0.7 / 3600.0
    frame2_wcs = _make_synthetic_frame_wcs(150.0 + dra_true, 10.0 + ddec_true, wave0, dwv)

    raimg1, decimg1, _ = slits.get_radec_image(frame1_wcs, astrom_trans, tilts)
    raimg2, decimg2, _ = slits.get_radec_image(frame2_wcs, astrom_trans, tilts)
    ra_off_true = raimg2[bright['row'], bright['col']] - raimg1[bright['row'], bright['col']]
    dec_off_true = decimg2[bright['row'], bright['col']] - decimg1[bright['row'], bright['col']]
    assert not np.isclose(abs(ra_off_true), abs(dec_off_true)), \
        'test setup error: the injected per-frame WCS offset should be asymmetric ' \
        'between RA and Dec'

    dspat_cube = 0.15 / 3600.0  # deg/pixel
    wavediff = waveImg.max() - waveImg.min()
    zero_offsets = [0.0, 0.0]

    # ---- Build the white-light image WCS/bins using the REAL create_wcs()
    # pipeline (collapse=True), not an ad hoc test WCS. ----
    ra_min, ra_max, dec_min, dec_max, _, _ = datacube.wcs_bounds(
        [raimg1, raimg2], [decimg1, decimg2], [waveImg, waveImg],
        [slitid_img_gpm, slitid_img_gpm], ra_offsets=zero_offsets, dec_offsets=zero_offsets
    )
    cosdec = np.cos(np.radians(0.5 * (dec_min + dec_max)))
    ra_pad = 3 * dspat_cube / cosdec
    dec_pad = 3 * dspat_cube
    image_wcs, voxedge, _ = datacube.create_wcs(
        [raimg1, raimg2], [decimg1, decimg2], [waveImg, waveImg],
        [slitid_img_gpm, slitid_img_gpm], dspat_cube, wavediff,
        ra_offsets=zero_offsets, dec_offsets=zero_offsets,
        ra_min=ra_min - ra_pad, ra_max=ra_max + ra_pad,
        dec_min=dec_min - dec_pad, dec_max=dec_max + dec_pad,
        collapse=True,
    )

    def whitelight_images(wcs_use):
        # No offset correction applied -- mirrors run_align()'s state before
        # an offset has been found.
        all_wl_imgs, *_ = datacube.generate_image_subpixel(
            wcs_use, voxedge, [sciImg, sciImg], [ivarImg, ivarImg], [waveImg, waveImg],
            [slitid_img_gpm, slitid_img_gpm], [wghtImg, wghtImg], [frame1_wcs, frame2_wcs],
            [tilts, tilts], [slits, slits], [astrom_trans, astrom_trans], all_dar=[None, None],
            ra_offset=zero_offsets, dec_offset=zero_offsets, spec_subpixel=1, spat_subpixel=5,
            slice_subpixel=5, combine=False, correct_dar=False
        )
        return all_wl_imgs

    def recover_offset(wcs_use):
        all_wl_imgs = whitelight_images(wcs_use)
        ref_img = all_wl_imgs[:, :, 0].copy()
        # Mirrors coadd3d.py's run_align() 'phase' branch (line ~1669-1677).
        dec_shift_pix, ra_shift_pix = calculate_image_phase(ref_img, all_wl_imgs[:, :, 1], maskval=0.0)
        ra_shift = ra_shift_pix * (-dspat_cube / cosdec)
        dec_shift = dec_shift_pix * dspat_cube
        return -ra_shift, -dec_shift

    # ---- Build the "regressed" WCS now, from image_wcs's own crval/cdelt,
    # simulating a generate_WCS() regression where RA no longer decreases
    # with pixel index (cdelt[0] flipped from -dspat to +dspat, with crpix
    # correspondingly re-anchored to keep the same data within the valid
    # pixel range, exactly as the two are paired in generate_WCS()). This
    # must be done BEFORE image_wcs is used in wcs_world2pix/wcs_pix2world
    # below (via recover_offset -> generate_image_subpixel): astropy's WCS
    # silently normalizes the wavelength axis' cdelt/crval to metres the
    # first time the WCS is evaluated (its `cunit=Angstrom` is not wcslib's
    # canonical spectral unit), so reading `.wcs.cdelt` afterwards would
    # pick up that already-converted (and, fed back into generate_WCS()'s
    # hard-coded `cunit=Angstrom`, badly inconsistent) value instead.
    coord_min = list(image_wcs.wcs.crval)
    coord_dlt = list(image_wcs.wcs.cdelt)
    wrong_wcs = datacube.generate_WCS(coord_min, [-coord_dlt[0], coord_dlt[1], coord_dlt[2]], 0)

    atol = 0.5 / 3600.0 / 3  # 1/3 of the synthetic detector's 0.5"/pixel along-slit scale

    # ---- Recovered offset must match the true injected registration
    # difference in both sign and magnitude, on both axes independently. ----
    ra_off_rec, dec_off_rec = recover_offset(image_wcs)
    assert np.isclose(ra_off_rec, ra_off_true, atol=atol), \
        f"recovered RA offset ({ra_off_rec * 3600:.3f}\") does not match the injected " \
        f"registration offset ({ra_off_true * 3600:.3f}\")"
    assert np.isclose(dec_off_rec, dec_off_true, atol=atol), \
        f"recovered Dec offset ({dec_off_rec * 3600:.3f}\") does not match the injected " \
        f"registration offset ({dec_off_true * 3600:.3f}\")"

    # ---- Sensitivity check: with the regressed WCS above, the white-light
    # images are built with a mirrored RA-vs-pixel mapping, but run_align()'s
    # pixel-to-degrees conversion still hard-codes the *current*, correct
    # convention (`-dspat/cosdec`) -- so the recovered RA offset's sign
    # should flip, while the (unrelated) Dec axis recovery should be
    # unaffected. This proves the assertions above are actually sensitive to
    # the sky-right convention, not passing regardless of it. ----
    ra_off_wrong, dec_off_wrong = recover_offset(wrong_wcs)
    assert np.isclose(ra_off_wrong, -ra_off_true, atol=atol), \
        "flipping generate_WCS()'s cdelt[0] sign should flip the recovered RA offset's sign " \
        f"(got {ra_off_wrong * 3600:.3f}\", expected close to {-ra_off_true * 3600:.3f}\")"
    assert np.isclose(dec_off_wrong, dec_off_true, atol=atol), \
        "flipping generate_WCS()'s cdelt[0] (RA) sign should not affect the recovered Dec " \
        f"offset (got {dec_off_wrong * 3600:.3f}\", expected close to {dec_off_true * 3600:.3f}\")"


# ---------------------------------------------------------------------------
# imshow/orientation sanity check: turns the "does it look sky-right" visual
# question into a programmatic assertion that runs in CI.
# ---------------------------------------------------------------------------

def test_whitelight_imshow_is_sky_right_and_north_up():
    """A whitelight image collapsed from a synthetic cube must be
    "sky-right" when displayed with `imshow(origin='lower')`: RA increasing
    to the left (East left) and Dec increasing upward (North up).

    The RA check uses the two actual injected point sources (in different
    slits, hence well-separated in RA): whichever has the higher RA must sit
    at a smaller column index. The two sources' Dec values happen to be
    nearly identical in this synthetic setup (both sit near the center of
    their own slit), so the Dec/North-up check instead queries the actual
    constructed cube WCS directly at two well-separated row indices -- this
    also closes a gap left by `test_generate_wcs_sky_right_convention`
    above, which only checks the RA axis.
    """
    cube_wcs, flxcube, raimg, decimg, bright, faint, dspat_cube = \
        _build_synthetic_single_exposure_cube()
    whitelight = flxcube.sum(axis=0)
    cube_celestial = cube_wcs.celestial

    # ---- RA check ("East left"): whichever injected source has the higher
    # RA must appear at the smaller column index. ----
    ra_bright, dec_bright = raimg[bright['row'], bright['col']], decimg[bright['row'], bright['col']]
    ra_faint, dec_faint = raimg[faint['row'], faint['col']], decimg[faint['row'], faint['col']]
    # Note: np.isclose's default rtol is far too loose for RA values (~150
    # deg) that differ only by a fraction of an arcsecond, so compare the
    # absolute separation directly against the cube's own pixel scale.
    assert abs(ra_bright - ra_faint) > dspat_cube, \
        'test setup error: the two injected sources should have distinguishably different RA'

    ix_bright, _ = cube_celestial.wcs_world2pix(np.array([ra_bright]), np.array([dec_bright]), 0)
    ix_faint, _ = cube_celestial.wcs_world2pix(np.array([ra_faint]), np.array([dec_faint]), 0)
    assert (ix_bright[0] < ix_faint[0]) == (ra_bright > ra_faint), \
        'the source with the higher RA should appear at a smaller column index ' \
        '(RA increasing to the left, i.e. East left)'

    # ---- Dec check ("North up"): querying the cube's own WCS directly at
    # two well-separated row indices, Dec must increase with row index. ----
    ny = whitelight.shape[0]
    row_lo, row_hi = 2, ny - 3
    assert row_lo < row_hi, 'test setup error: the synthetic cube is too small for this check'
    _, dec_lo = cube_celestial.wcs_pix2world(np.array([0]), np.array([row_lo]), 0)
    _, dec_hi = cube_celestial.wcs_pix2world(np.array([0]), np.array([row_hi]), 0)
    assert dec_hi[0] > dec_lo[0], \
        'Dec should increase with row index when displayed with imshow(origin="lower") ' \
        '(North up)'


def test_resample_spec_to_grid_identity():
    """Resampling onto the native grid reproduces flux/ivar on interior pixels.

    The flux-conserving resampler maps each interior output pixel one-to-one
    onto its native pixel, so the values are reproduced exactly there.  The two
    edge pixels can be flagged as partially covered (output borders float just
    outside the native coverage), so they are excluded from the comparison.
    """
    wave = np.linspace(4000.0, 5000.0, 101)
    flux = np.sin(wave / 100.0) + 5.0
    ivar = np.full_like(wave, 4.0)
    fg, ig, cov = datacube.resample_spec_to_grid(wave, flux, ivar, wave)
    interior = slice(1, -1)
    assert np.all(cov[interior]), \
        "interior output pixels should all be flagged as covered"
    np.testing.assert_allclose(
        fg[interior], flux[interior], rtol=1e-6,
        err_msg="resampled flux should match the input on interior pixels")
    np.testing.assert_allclose(
        ig[interior], ivar[interior], rtol=1e-6,
        err_msg="resampled ivar should match the input on interior pixels")


def test_resample_spec_to_grid_propagates_variance_in_quadrature():
    """Error is propagated in quadrature (variance space), not ivar space.

    Resampling onto the native grid leaves the per-pixel variance unchanged on
    interior pixels, so the returned inverse variance matches the input there.
    A naive average of the inverse variance would not preserve this.
    """
    wave = np.linspace(4000.0, 4100.0, 51)
    flux = np.ones_like(wave)
    # Inverse variance varying across the spectrum.
    ivar = np.linspace(1.0, 9.0, wave.size)
    fg, ig, cov = datacube.resample_spec_to_grid(wave, flux, ivar, wave)
    interior = slice(1, -1)
    np.testing.assert_allclose(
        ig[interior], ivar[interior], rtol=1e-6,
        err_msg="variance must be propagated in quadrature; interior ivar "
                "should match the input")


def test_resample_spec_to_grid_zero_outside_coverage():
    """Grid points outside the native wavelength range stay zero."""
    wave = np.linspace(4500.0, 4600.0, 51)
    flux = np.ones_like(wave)
    ivar = np.ones_like(wave)
    grid = np.linspace(4000.0, 5000.0, 101)
    fg, ig, cov = datacube.resample_spec_to_grid(wave, flux, ivar, grid)
    outside = (grid < 4500.0) | (grid > 4600.0)
    assert np.all(fg[outside] == 0.0), \
        "flux outside the native coverage should be zero"
    assert np.all(ig[outside] == 0.0), \
        "ivar outside the native coverage should be zero"
    assert not np.any(cov[outside]), \
        "no output pixel outside the native coverage should be flagged covered"
    # Interior of the covered range carries real flux.
    assert np.any(cov), \
        "at least some output pixels within the native range should be covered"


def test_resample_spec_to_grid_ivar_none():
    """A None inverse variance yields all-zero ivar but valid flux."""
    wave = np.linspace(4000.0, 5000.0, 101)
    flux = np.ones_like(wave)
    grid = np.linspace(4100.0, 4900.0, 51)
    fg, ig, cov = datacube.resample_spec_to_grid(wave, flux, None, grid)
    assert np.all(cov), \
        "all in-range output pixels should be covered when resampling flat flux"
    np.testing.assert_allclose(
        fg[cov], 1.0, rtol=1e-6,
        err_msg="resampled flat (unit) flux should remain 1.0 where covered")
    assert np.all(ig == 0.0), \
        "ivar should be all zero when no input inverse variance is supplied"


def test_resample_spec_to_grid_below_min_good():
    """Too few valid samples returns all-zero arrays and an empty mask."""
    wave = np.array([4000.0, -1.0, 0.0])  # only one positive wavelength
    flux = np.array([1.0, 1.0, 1.0])
    ivar = np.array([1.0, 1.0, 1.0])
    grid = np.linspace(4000.0, 5000.0, 11)
    fg, ig, cov = datacube.resample_spec_to_grid(wave, flux, ivar, grid, min_good=2)
    assert not np.any(cov), \
        "too few valid samples should leave every output pixel uncovered"
    assert np.all(fg == 0.0), \
        "too few valid samples should give all-zero flux"
    assert np.all(ig == 0.0), \
        "too few valid samples should give all-zero ivar"


def test_resample_spec_to_grid_masked_native_pixels_drop_out():
    """Native pixels with ivar <= 0 are masked and carry no inverse variance."""
    wave = np.linspace(4000.0, 5000.0, 101)
    flux = np.ones_like(wave)
    ivar = np.zeros_like(wave)  # no weight anywhere
    fg, ig, cov = datacube.resample_spec_to_grid(wave, flux, ivar, wave)
    assert np.all(ig == 0.0), \
        "masked native pixels (ivar <= 0) should carry no inverse variance"
    # utils.inverse semantics: zero ivar -> zero variance contribution
    assert np.all(utils.inverse(ig) == 0.0), \
        "utils.inverse of zero ivar should be zero"


def _check_spat_flexure_args():
    """
    Science frame and coadd3d namespace for the tests of
    :func:`~pypeit.coadd3d.CoAdd3D.check_spat_flexure`.
    """
    from types import SimpleNamespace
    from pypeit.par.pypeitpar import CubePar
    nspec, nspat = 50, 100
    left = np.full((nspec, 2), 10.) + np.array([0., 45.])[None, :]
    right = left + 35.
    slits = slittrace.SlitTraceSet(left_init=left, right_init=right, pypeline='SlicerIFU',
                                   nspat=nspat, PYP_SPEC='dummy')
    sci_spat_flexure = np.array([[1.5, 1.5], [1.6, 1.7]])
    spec2DObj = SimpleNamespace(slits=slits, sci_spat_flexure=sci_spat_flexure)
    coadd = SimpleNamespace(initial_slits=True, cubepar=CubePar())
    return coadd, spec2DObj


def test_check_spat_flexure_within_tolerance(caplog):
    # An image from another frame (e.g., a sky frame) is applied to the science
    # frame pixel by pixel.  A difference in spatial flexure within the
    # tolerance is accepted, with a warning that gives the largest difference.
    coadd, spec2DObj = _check_spat_flexure_args()
    slits = spec2DObj.slits
    sky_spat_flexure = spec2DObj.sci_spat_flexure + np.array([[0., 0.1], [-0.15, 0.]])
    with caplog.at_level('WARNING', logger='pypeit'):
        SlicerIFUCoAdd3D.check_spat_flexure(
            coadd, spec2DObj, slits, sky_spat_flexure, 'sky', 'spec2d_sky.fits', 'skysub_frame'
        )
    assert any('differ by up to 0.150 pixels' in m for m in caplog.messages), \
        'A warning should give the largest difference between the slit edges'
    assert any('1.500 to 1.700 pixels' in m for m in caplog.messages), \
        'The warning should give the spatial flexure of the science frame'
    # Identical slit edges: no warning
    caplog.clear()
    with caplog.at_level('WARNING', logger='pypeit'):
        SlicerIFUCoAdd3D.check_spat_flexure(
            coadd, spec2DObj, slits, spec2DObj.sci_spat_flexure.copy(), 'sky',
            'spec2d_sky.fits', 'skysub_frame'
        )
    assert len(caplog.messages) == 0, 'No warning should be printed for the same spatial flexure'
    # The flexure can also be included in the slit edges of the other frame
    sky_slits = slittrace.SlitTraceSet(
        left_init=slits.left_init + spec2DObj.sci_spat_flexure[None, :, 0],
        right_init=slits.right_init + spec2DObj.sci_spat_flexure[None, :, 1],
        pypeline='SlicerIFU', nspat=slits.nspat, PYP_SPEC='dummy'
    )
    with caplog.at_level('WARNING', logger='pypeit'):
        SlicerIFUCoAdd3D.check_spat_flexure(
            coadd, spec2DObj, sky_slits, None, 'sky', 'spec2d_sky.fits', 'skysub_frame'
        )
    assert len(caplog.messages) == 0, 'The slit edges, including the flexure, should be compared'


def test_check_spat_flexure_exceeds_tolerance(caplog):
    # A difference in spatial flexure larger than the tolerance raises an
    # error that explains how to accept it
    coadd, spec2DObj = _check_spat_flexure_args()
    slits = spec2DObj.slits
    with pytest.raises(PypeItError) as excinfo:
        SlicerIFUCoAdd3D.check_spat_flexure(
            coadd, spec2DObj, slits, None, 'scale correction', 'spec2d_scale.fits', 'scale_corr'
        )
    msg = str(excinfo.value)
    assert 'differ by up to 1.700 pixels' in msg, 'The error should give the largest difference'
    assert 'tolerance of 0.2 pixels' in msg, 'The error should give the tolerance'
    assert 'not determined' in msg, 'The error should give the spatial flexure of both frames'
    assert 'spat_flexure_tol = 1.700' in msg, 'The error should say how to accept the difference'
    assert 'scale_corr = image' in msg, 'The error should give the alternative'
    # The tolerance given in the error message accepts the difference, with a
    # warning
    coadd.cubepar['spat_flexure_tol'] = float(msg.split('spat_flexure_tol = ')[1].split()[0])
    with caplog.at_level('WARNING', logger='pypeit'):
        SlicerIFUCoAdd3D.check_spat_flexure(
            coadd, spec2DObj, slits, None, 'scale correction', 'spec2d_scale.fits', 'scale_corr'
        )
    assert any('within the tolerance of 1.7 pixels' in m for m in caplog.messages), \
        'A difference equal to the tolerance should be accepted with a warning'


def test_check_spat_flexure_different_slits(caplog):
    # Frames with different slits cannot be compared, and a warning is printed
    coadd, spec2DObj = _check_spat_flexure_args()
    left = spec2DObj.slits.left_init[:, :1]
    slits3 = slittrace.SlitTraceSet(left_init=np.tile(left, (1, 3)) + [0., 30., 60.],
                                    right_init=np.tile(left, (1, 3)) + [25., 55., 85.],
                                    pypeline='SlicerIFU', nspat=spec2DObj.slits.nspat,
                                    PYP_SPEC='dummy')
    with caplog.at_level('WARNING', logger='pypeit'):
        SlicerIFUCoAdd3D.check_spat_flexure(
            coadd, spec2DObj, slits3, None, 'sky', 'spec2d_sky.fits', 'skysub_frame'
        )
    assert any('do not match' in m for m in caplog.messages), \
        'A warning should be printed for frames with different slits'


def test_sky_frame_bpm():
    # The bad pixels of a dedicated sky frame are masked in the science
    # frame, except for the pixels with low counts (MINCOUNTS) and the pixels
    # masked during the extraction of the sky frame (EXTRACT)
    from types import SimpleNamespace
    from pypeit.coadd3d import sky_frame_bpm
    from pypeit.images.imagebitmask import ImageBitMaskArray
    shape = (5, 5)
    bpmmask = ImageBitMaskArray(shape)
    bpmmask.turn_on('CR', select=(0, 0))
    bpmmask.turn_on('MINCOUNTS', select=(1, 1))
    bpmmask.turn_on('EXTRACT', select=(2, 2))
    bpmmask.turn_on('BPM', select=(3, 3))
    ivarraw = np.ones(shape)
    ivarraw[4, 4] = 0.0
    bpm = sky_frame_bpm(SimpleNamespace(bpmmask=bpmmask, ivarraw=ivarraw))
    expected = np.zeros(shape, dtype=bool)
    expected[0, 0] = expected[3, 3] = expected[4, 4] = True
    assert np.array_equal(bpm, expected), \
        'Only the CR, BPM and zero-ivar pixels of the sky frame should be masked'


def test_sky_subtracted_ivar():
    # The variance of a scaled sky frame is added to the variance of the
    # science frame, and pixels with zero inverse variance stay masked
    from pypeit.coadd3d import sky_subtracted_ivar
    ivar = np.array([4.0, 1.0, 0.0])
    sky_var = np.array([0.25, 1.0, 1.0])
    assert np.allclose(sky_subtracted_ivar(ivar, sky_var, 2.0), [0.8, 0.2, 0.0])

    # flux * sqrt(ivar) of a sky-subtracted white-noise image has a standard
    # deviation of 1
    rng = np.random.default_rng(1)
    npix = 100000
    sig_sci, sig_sky, scale = rng.uniform(0.5, 2.0, npix), rng.uniform(0.5, 2.0, npix), 1.3
    sci, sky = rng.normal(0.0, sig_sci), rng.normal(0.0, sig_sky)
    ivar = sky_subtracted_ivar(1 / sig_sci**2, sig_sky**2, scale)
    assert abs(np.std((sci - scale * sky) * np.sqrt(ivar)) - 1) < 0.01, \
        'The inverse variance does not describe the noise of the sky-subtracted image'


def test_get_current_skysub_sky_frame(monkeypatch):
    # A dedicated sky frame is scaled to the exposure time of the science
    # frame, and so are its variance and bad-pixel mask; the sky model of the
    # science frame has no variance or bad-pixel mask
    from types import SimpleNamespace
    from pypeit import spec2dobj
    from pypeit.images.imagebitmask import ImageBitMaskArray
    shape = (4, 6)
    bpmmask = ImageBitMaskArray(shape)
    bpmmask.turn_on('CR', select=(1, 2))
    sky = SimpleNamespace(sciimg=np.full(shape, 10.0), ivarraw=np.full(shape, 0.1),
                          bpmmask=bpmmask, scaleimg=np.ones(shape), slits=None,
                          sci_spat_flexure=None, head0=None)
    monkeypatch.setattr(spec2dobj.Spec2DObj, 'from_file', lambda *args, **kwargs: sky)
    # The sky frame has an exposure time of 50s, and the science frame 100s
    coadd = SimpleNamespace(skysub_default='image', detname='DET01', chk_version=False,
                            spectrograph=SimpleNamespace(get_meta_value=lambda hdr, key: 50.0))
    sci = SimpleNamespace(skymodel=np.full(shape, 5.0), scaleimg=np.ones(shape))

    this_skysub, skyImg, skyScl, skyVar, skyBpm = SlicerIFUCoAdd3D.get_current_skysub(
        coadd, sci, 100.0, opts_skysub='spec2d_sky.fits')
    assert this_skysub == 'spec2d_sky.fits'
    assert np.allclose(skyImg, 20.0), 'The sky frame should be scaled to the exposure time'
    assert np.allclose(skyVar, 40.0), \
        'The variance of the sky frame should be scaled by the square of the exposure time ratio'
    expected = np.zeros(shape, dtype=bool)
    expected[1, 2] = True
    assert np.array_equal(skyBpm, expected), 'The cosmic ray of the sky frame should be masked'

    this_skysub, skyImg, skyScl, skyVar, skyBpm = SlicerIFUCoAdd3D.get_current_skysub(
        coadd, sci, 100.0, opts_skysub='image')
    assert this_skysub == 'image' and np.allclose(skyImg, 5.0)
    assert skyVar is None and skyBpm is None, \
        'The sky model of the science frame should have no variance or bad-pixel mask'


def test_add_grating_corr_requires_waveimg(tmp_path):
    # The grating correction uses the wavelength image of the pixel flat, and
    # an old Flat file without it must be regenerated
    from types import SimpleNamespace
    from pypeit import flatfield
    nspec, nspat = 50, 100
    left = np.full((nspec, 1), 10.)
    slits = slittrace.SlitTraceSet(left_init=left, right_init=left + 35., pypeline='SlicerIFU',
                                   nspat=nspat, PYP_SPEC='dummy')
    flatimages = flatfield.FlatImages(pixelflat_raw=np.ones((nspec, nspat)),
                                      PYP_SPEC='dummy', spat_id=slits.spat_id)
    flatimages.set_paths(tmp_path, 'A', '1', 'DET01')
    flatimages.to_file()
    coadd = SimpleNamespace(flat_splines={}, chk_version=True)
    with pytest.raises(PypeItError, match='wavelength image'):
        SlicerIFUCoAdd3D.add_grating_corr(coadd, flatimages.get_path(), slits)


def test_spat_flexure_header(tmp_path):
    # The spatial flexure of each input frame is recorded in the datacube header
    hdr = make_test_cube_wcs().to_header()
    datacube.spat_flexure_header(hdr, np.array([[1.0, 2.0], [0.5, 1.5]]), 1)
    datacube.spat_flexure_header(hdr, None, 2)
    assert np.isclose(hdr['SPATF001'], 1.25), 'Incorrect mean spatial flexure'
    assert '0.50 to 2.00' in hdr.comments['SPATF001'], 'Incorrect spatial flexure range'
    assert hdr['SPATF002'] == 0.0, 'Undetermined spatial flexure should be recorded as zero'
    # The keywords are written to the datacube file
    ofile = tmp_path / 'spec3d_test.fits'
    make_test_datacube().to_file(str(ofile), hdr=hdr, overwrite=True)
    with fits.open(ofile) as hdus:
        assert np.isclose(hdus['FLUX'].header['SPATF001'], 1.25), \
            'Spatial flexure not written to the datacube'


@pytest.mark.parametrize('nwarn', [0, 2])
def test_coadd_datacube_final_message(tmp_path, monkeypatch, nwarn):
    """The last message of ``pypeit_coadd_datacube`` must be the number of
    warnings, if there are any.
    """
    (tmp_path / 'spec2d_test.fits').touch()
    coadd3d_file = tmp_path / 'test.coadd3d'
    coadd3d_file.write_text(
        '[rdx]\n    spectrograph = gtc_maat\n\nspec2d read\n'
        f'path {tmp_path}\nfilename\nspec2d_test.fits\nspec2d end\n'
    )

    def run():
        for i in range(nwarn):
            log.warning(f'Warning {i}')

    monkeypatch.setattr(
        CoAdd3D, 'get_instance', lambda *args, **kwargs: SimpleNamespace(run=run)
    )
    log_file = tmp_path / 'test.log'
    CoAddDataCube.main(CoAddDataCube.parse_args([
        str(coadd3d_file), '--log_file', str(log_file)
    ]))
    log.close_file()
    last = log_file.read_text().strip().split('\n')[-1]
    if nwarn == 0:
        assert 'Execution time' in last, f'there were no warnings, but the last message is: {last}'
    else:
        assert f'Number of warnings issued while making the datacubes: {nwarn}' in last, \
            f'the last message should be the number of warnings, not: {last}'
        assert str(log_file) in last, 'the user should be told where the warnings are'
