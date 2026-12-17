"""
Module to run tests on FlatField class
"""
from pathlib import Path

from IPython import embed

import numpy as np

from astropy.io import fits

from pypeit import flatfield
from pypeit.core.bspline import Knots
from pypeit.containers.bspline import BSplineContainer
from pypeit.spectrographs.util import load_spectrograph
from pypeit.tests.tstutils import data_output_path


def test_flatimages():
    tmp = np.ones((1000, 100)) * 10.
    x = np.random.rand(500)
    # Create bspline
    bsp = 0.01 * (np.max(x) - np.min(x))
    spat_bspline1 = BSplineContainer(x=x, knots=Knots(spacing=bsp), nord=4)
    spat_bspline2 = BSplineContainer(x=x, knots=Knots(spacing=bsp), nord=4)
    instant_dict = dict(pixelflat_raw=tmp,
                        pixelflat_norm=np.ones_like(tmp),
                        pixelflat_model=None,
                        pixelflat_spat_bsplines=np.asarray([spat_bspline1, spat_bspline2]),
                        pixelflat_spec_illum=None,
                        pixelflat_spec_illum_wave=np.linspace(4000., 5000., 11),
                        pixelflat_spec_illum_scale=np.ones((2, 2, 11)),
                        pixelflat_spat_flexure=None,
                        pixelflat_edge_tweak=np.array([[0.4, -0.3], [0., 0.]]),
                        illumflat_raw=tmp,
                        illumflat_spat_bsplines=np.asarray([spat_bspline1, spat_bspline2]),
                        illumflat_spat_flexure=None,
                        illumflat_edge_tweak=np.array([[0.6, -0.5], [0.1, -0.2]]),
                        spat_id=np.asarray([100, 200]),
                        PYP_SPEC="specname")

    flatImages = flatfield.FlatImages(**instant_dict)
    assert flatImages.pixelflat_model is None
    assert flatImages.pixelflat_spec_illum is None
    assert flatImages.pixelflat_spat_bsplines is not None
    flatImages.set_paths(data_output_path(''), 'A', '1', 'DET01')

    # I/O
    ofile = Path(flatImages.get_path()).absolute()
    flatImages.to_file(overwrite=True)
    assert ofile.exists(), 'File not written'

    _flatImages = flatfield.FlatImages.from_file(ofile)

    # Test
    for key in instant_dict.keys():
        if key == 'pixelflat_spat_bsplines':
            assert np.array_equal(flatImages[key][0].breakpoints,
                                  _flatImages[key][0].breakpoints), 'pixelflat breakpoints changed'
            continue
        if key == 'illumflat_spat_bsplines':
            assert np.array_equal(flatImages[key][0].breakpoints,
                                  _flatImages[key][0].breakpoints), 'illumflat breakpoints changed'
            continue
        if isinstance(instant_dict[key], np.ndarray):
            assert np.array_equal(flatImages[key],_flatImages[key]), \
                f'{key} must be unchanged after writing and reading the file'
        else:
            assert flatImages[key] == _flatImages[key]

    ofile.unlink()


def test_fit_det_response():
    spec = load_spectrograph('keck_kcwi')
    # Generate a good pixel mask
    frsize = 4100
    gpm = np.ones((frsize,frsize), dtype=bool)
    # Generate a fake image
    sinemodel = lambda xx, yy, amp, scl, phase, wavelength, angle: 1 + (amp + xx * scl) * np.sin(
                2 * np.pi * (xx * np.cos(angle*np.pi / 180.0) + yy * np.sin(angle*np.pi / 180.0)) / wavelength + phase)
    x = np.arange(frsize)
    y = np.arange(frsize)
    xx, yy = np.meshgrid(x, y, indexing='ij')
    amp, scale, wavelength, phase, angle = 0.02, 0.0, 1.41*frsize/31.5, 0.0, -45.34
    img = sinemodel(xx, yy, amp, scale, phase, wavelength, angle)
    model = spec.fit_2d_det_response(img, gpm)
    assert np.allclose(img, model, atol=0.001), 'structure fitting failed.'


def test_load_pixflat_preserves_calib_key(tmp_path):
    """
    ``load_pixflat`` merges a user/archived pixel flat into the existing
    ``FlatImages``.  The merge rebuilds the object from datamodel fields
    only, so the calibration identifiers must be carried over explicitly;
    otherwise ``calib_key`` is None and ``get_path()`` raises (this broke
    the flats state recording for keck_lris_blue, which uses an archived
    pixel flat).
    """
    spec = load_spectrograph('keck_lris_blue')
    cal_dir = str(tmp_path)
    # Minimal archived pixel-flat file: one extension per detector, named
    # '<detname>-PIXELFLAT_NORM', as load_pixflat expects.
    pixflat_file = str(tmp_path / 'mypixflat.fits')
    fits.HDUList([
        fits.PrimaryHDU(),
        fits.ImageHDU(np.full((10, 10), 0.5, dtype=float),
                      name='DET01-PIXELFLAT_NORM')]).writeto(pixflat_file,
                                                             overwrite=True)
    # An existing FlatImages with calibration identifiers set
    flats = flatfield.FlatImages(pixelflat_norm=np.ones((10, 10)))
    flats.calib_key = 'B_1_DET01'
    flats.calib_dir = cal_dir
    merged = flatfield.load_pixflat(pixflat_file, spec, 1, flats,
                                    calib_dir=cal_dir, chk_version=False)
    # The merged result keeps the user pixel flat...
    assert np.allclose(merged.pixelflat_norm, 0.5)
    # ...and, crucially, the calibration identifiers so get_path() works.
    assert merged.calib_key == 'B_1_DET01'
    assert merged.calib_dir == cal_dir
    assert Path(merged.get_path()).name == 'Flat_B_1_DET01.fits'




def _spec_illum_slits():
    """
    Two slits, and the curves of their relative spectral illumination (one
    iteration, linear in wavelength, so that their interpolation is exact).
    """
    from pypeit.slittrace import SlitTraceSet
    nspec, nspat = 40, 80
    left = np.full((nspec, 2), 8.) + np.array([0., 35.])[None, :]
    right = left + 28.
    slits = SlitTraceSet(left_init=left, right_init=right, pypeline='SlicerIFU', nspat=nspat,
                         PYP_SPEC='dummy')
    wave = np.linspace(3900., 4700., 50)
    scale = np.array([[1.2 + 2e-4 * (wave - 4000.), 0.9 - 1e-4 * (wave - 4000.)]])
    return slits, wave, scale


def _spec_illum_expected(slits, spat_flexure, slit_value):
    """
    Image with the value of ``slit_value(slit_idx, spec)`` on the pixels of
    each slit (at the given spatial flexure), and 1 elsewhere.
    """
    slitidx_img = slits.slit_img(
        pad=0, initial=True, spat_flexure=spat_flexure, use_spatial=False
    )
    img = np.ones((slits.nspec, slits.nspat))
    for slit_idx in range(slits.nslits):
        spec, spat = np.where(slitidx_img == slit_idx)
        img[spec, spat] = slit_value(slit_idx, spec)
    return img


def _spec_illum_rawimage(sci_spat_flexure):
    """
    A minimal image to be flat fielded (without reading a raw file).
    """
    from pypeit.images.rawimage import RawImage
    from pypeit.par.pypeitpar import ProcessImagesPar
    raw = object.__new__(RawImage)
    raw.par = ProcessImagesPar(use_overscan=False, use_illumflat=False, use_specillum=True)
    raw.steps = dict(flatfield=False)
    raw.nimg = 1
    raw.image = np.ones((1, 40, 80))
    raw.spat_flexure = sci_spat_flexure
    return raw


def test_flatfield_spec_illum_flexure():
    # The relative spectral illumination is evaluated from its curves at the
    # wavelengths of the frame, i.e., on the slits of the frame at its own
    # spatial flexure.  No image is resampled.
    from types import SimpleNamespace
    slits, wave, scale = _spec_illum_slits()
    flat_spat_flexure = np.full((2, 2), 0.4)
    sci_spat_flexure = np.array([[2.2, 2.6], [1.8, 2.0]])
    # The wavelength of a pixel depends on its slit and spectral row; the
    # tilts are the spectral row
    wave_of = lambda slit_idx, spec: 4000. + 10. * spec + 30. * slit_idx
    wavetilts = SimpleNamespace(
        fit2tiltimg=lambda slitmask, spat_flexure=None:
            np.tile(np.arange(slits.nspec, dtype=float)[:, None], (1, slits.nspat))
    )
    wv_calib = SimpleNamespace(
        build_waveimg=lambda tilts, _slits, spat_flexure=None: _spec_illum_expected(
            _slits, spat_flexure, lambda i, spec: wave_of(i, tilts[spec, 0])
        )
    )
    # The relative spectral illumination of each slit at the wavelength of a pixel
    illum_of = lambda slit_idx, spec: np.interp(wave_of(slit_idx, spec), wave, scale[0, slit_idx])
    flat_spec_illum = _spec_illum_expected(slits, flat_spat_flexure, illum_of)
    flatimages = flatfield.FlatImages(pixelflat_norm=np.ones((slits.nspec, slits.nspat)),
                                      pixelflat_spec_illum=flat_spec_illum,
                                      pixelflat_spec_illum_wave=wave,
                                      pixelflat_spec_illum_scale=scale,
                                      pixelflat_spat_flexure=flat_spat_flexure,
                                      PYP_SPEC='dummy', spat_id=slits.spat_id)
    # The curves reproduce the image of the pixel flat
    flat_waveimg = wv_calib.build_waveimg(
        wavetilts.fit2tiltimg(None), slits, spat_flexure=flat_spat_flexure
    )
    assert np.allclose(
        flatimages.fit2specillum(slits, flat_waveimg, spat_flexure=flat_spat_flexure),
        flat_spec_illum, rtol=1e-12, atol=0
    ), 'The curves should reproduce the relative spectral illumination of the pixel flat'
    raw = _spec_illum_rawimage(sci_spat_flexure)
    raw.flatfield(flatimages, slits=slits, wavetilts=wavetilts, wv_calib=wv_calib)
    expected = _spec_illum_expected(slits, sci_spat_flexure, illum_of)
    assert not np.array_equal(expected, flat_spec_illum), 'Test requires a change of flexure'
    assert np.allclose(raw.image[0] * expected, 1., rtol=1e-12, atol=0), \
        'The spectral illumination should be evaluated at the spatial flexure of the frame'


def test_flatfield_spec_illum_same_flexure():
    # A frame with the same spatial flexure as the pixel flat uses its image
    # directly, without constructing the wavelength image of the frame
    from types import SimpleNamespace
    slits, wave, scale = _spec_illum_slits()
    flat_spat_flexure = np.full((2, 2), 0.4)
    flat_spec_illum = np.linspace(0.8, 1.2, slits.nspec * slits.nspat).reshape(
        slits.nspec, slits.nspat
    )
    flatimages = flatfield.FlatImages(pixelflat_norm=np.ones((slits.nspec, slits.nspat)),
                                      pixelflat_spec_illum=flat_spec_illum,
                                      pixelflat_spec_illum_wave=wave,
                                      pixelflat_spec_illum_scale=scale,
                                      pixelflat_spat_flexure=flat_spat_flexure,
                                      PYP_SPEC='dummy', spat_id=slits.spat_id)

    def _fail(*args, **kwargs):
        raise AssertionError('The wavelength image should not be constructed')

    tilts_stub = SimpleNamespace(fit2tiltimg=_fail)
    wvcalib_stub = SimpleNamespace(build_waveimg=_fail)
    raw = _spec_illum_rawimage(flat_spat_flexure.copy())
    raw.flatfield(flatimages, slits=slits, wavetilts=tilts_stub, wv_calib=wvcalib_stub)
    assert np.array_equal(raw.image[0], 1. / flat_spec_illum), \
        'The image of the pixel flat should be applied for the same spatial flexure'
    # No spatial flexure for either frame
    flatimages.pixelflat_spat_flexure = None
    raw = _spec_illum_rawimage(None)
    raw.flatfield(flatimages, slits=slits, wavetilts=tilts_stub, wv_calib=wvcalib_stub)
    assert np.array_equal(raw.image[0], 1. / flat_spec_illum), \
        'The image of the pixel flat should be applied if neither flexure is determined'


def test_flatfield_spec_illum_no_tilts(caplog):
    # Without the tilts, the relative spectral illumination cannot be
    # evaluated at the spatial flexure of the frame: the image of the pixel
    # flat is applied, with a warning
    slits, wave, scale = _spec_illum_slits()
    flat_spec_illum = np.full((slits.nspec, slits.nspat), 1.25)
    flatimages = flatfield.FlatImages(pixelflat_norm=np.ones((slits.nspec, slits.nspat)),
                                      pixelflat_spec_illum=flat_spec_illum,
                                      pixelflat_spec_illum_wave=wave,
                                      pixelflat_spec_illum_scale=scale,
                                      pixelflat_spat_flexure=None,
                                      PYP_SPEC='dummy', spat_id=slits.spat_id)
    raw = _spec_illum_rawimage(np.full((2, 2), 1.5))
    with caplog.at_level('WARNING', logger='pypeit'):
        raw.flatfield(flatimages, slits=slits)
    assert np.array_equal(raw.image[0], 1. / flat_spec_illum), \
        'The image of the pixel flat should be applied without the tilts'
    assert any('cannot be evaluated' in m for m in caplog.messages), \
        'A warning should be printed if the flexures differ and the tilts are not provided'


def test_illum_profile_spectral_curves():
    # The relative spectral illumination image is constructed from curves that
    # can be evaluated at the wavelengths of any frame
    from pypeit.slittrace import SlitTraceSet
    nspec, nspat = 300, 100
    left = np.full((nspec, 3), 5.) + np.array([0., 32., 64.])[None, :]
    slits = SlitTraceSet(left_init=left, right_init=left + 26., pypeline='SlicerIFU',
                         nspat=nspat, PYP_SPEC='dummy')
    slitidx_img = slits.slit_img(pad=0, initial=True, use_spatial=False)
    spec = np.tile(np.arange(nspec, dtype=float)[:, None], (1, nspat))
    # Each slit covers a slightly different wavelength range, and has a
    # different relative throughput
    waveimg = np.zeros((nspec, nspat))
    rawimg = np.zeros((nspec, nspat))
    for slit_idx in range(slits.nslits):
        onslit = slitidx_img == slit_idx
        waveimg[onslit] = 4000. + 3. * spec[onslit] + 20. * slit_idx
        throughput = 1. + 0.1 * (slit_idx - 1) * (waveimg[onslit] - 4400.) / 500.
        rawimg[onslit] = 1e3 * (1.2 + np.sin(waveimg[onslit] / 150.)) * throughput
    scale_img, wave, scale = flatfield.illum_profile_spectral(
        rawimg, waveimg, slits, slit_illum_ref_idx=1, smooth_npix=10, trim=2
    )
    assert scale.ndim == 3 and scale.shape[1:] == (slits.nslits, wave.size), \
        'The curves should have shape (niter, nslits, nwave)'
    assert np.all(scale[:, 1] == 1.), 'The curves of the reference slit should be 1'
    assert np.array_equal(
        flatfield.spec_illum_image(
            waveimg, slits.slit_img(pad=0, initial=True), slits.spat_id, wave, scale
        ),
        scale_img
    ), 'The image should be constructed from the curves'
    flatimages = flatfield.FlatImages(pixelflat_spec_illum_wave=wave,
                                      pixelflat_spec_illum_scale=scale, spat_id=slits.spat_id)
    assert np.array_equal(flatimages.fit2specillum(slits, waveimg), scale_img), \
        'The curves should reproduce the image at the wavelengths of the pixel flat'
    # The relative throughput is recovered (away from the ends of the spectra)
    mid = (spec > 30) & (spec < nspec - 30)
    for slit_idx in [0, 2]:
        onslit = (slitidx_img == slit_idx) & mid
        throughput = 1. + 0.1 * (slit_idx - 1) * (waveimg[onslit] - 4400.) / 500.
        assert np.allclose(scale_img[onslit], throughput, rtol=0.02), \
            f'The relative throughput of slit {slit_idx} should be recovered'


def test_flatfield_fit_padded_slits(tmp_path):
    # The spectral model of each slit must be evaluated over the padded slit,
    # so that the illumination profile close to (and beyond) the slit edges,
    # and therefore the tweaked slit edges, are correct
    from scipy.special import erf, erfinv
    from pypeit.images.detector_container import DetectorContainer
    from pypeit.images.pypeitimage import PypeItImage
    from pypeit.par.pypeitpar import FlatFieldPar
    from pypeit.slittrace import SlitTraceSet
    from pypeit.tests import tstutils
    from pypeit.wavetilts import WaveTilts
    nspec, nspat = 200, 100
    spec = np.arange(nspec)
    left = np.column_stack([12.3 + 0.004 * spec, 56.6 + 0.004 * spec])
    right = left + 31.
    slits = SlitTraceSet(left_init=left, right_init=right, pypeline='MultiSlit', nspat=nspat,
                         PYP_SPEC='dummy')
    slits.set_paths(tmp_path, 'A', '1', 'DET01')
    slits.to_file()
    # The tilts are the spectral coordinate
    coeffs = np.zeros((2, 2, 2))
    coeffs[:2, 0, :] = 0.5
    wvtilts = WaveTilts(coeffs=coeffs, nslit=slits.nslits, spat_id=slits.spat_id,
                        spat_order=np.array([1, 1]), spec_order=np.array([1, 1]),
                        func2d='legendre2d', slits_filename=Path(slits.get_path()).name)
    wvtilts.set_paths(tmp_path, 'A', '1', 'DET01')
    # The flat is not illuminated in the first 40 spectral rows, so the
    # spectral model is not defined there
    blaze = 1e4 * np.clip((spec - 40) / 50., 0, None) * (1.5 - spec / nspec)
    sig = 0.8
    xx = np.arange(nspat)[None, :]
    illum = sum(0.5 * (erf((xx - left[:, i, None]) / (np.sqrt(2) * sig))
                       - erf((xx - right[:, i, None]) / (np.sqrt(2) * sig)))
                for i in range(slits.nslits))
    model = blaze[:, None] * illum + 5.
    rng = np.random.default_rng(1)
    rawflat = PypeItImage(rng.normal(model, np.sqrt(model)), ivar=1 / model)
    rawflat.detector = DetectorContainer(**tstutils.default_detector())
    flatpar = FlatFieldPar()
    flatField = flatfield.FlatField(rawflat, load_spectrograph('shane_kast_blue'), flatpar, slits,
                                    wavetilts=wvtilts)
    flatField.fit(doqa=False)
    # The illumination profile beyond the slit edges (in the padding) must be
    # close to 0
    width = np.median(right - left)
    outside = np.array([-3., width + 3.]) / width
    for bspl in flatField.list_of_spat_bsplines:
        assert np.all(np.absolute(bspl.value(outside)[0]) < 0.1), \
            'Illumination profile beyond the slit edges is wrong'
    # The tweaked edges must be where the illumination profile reaches the
    # threshold
    inset = sig * np.sqrt(2) * erfinv(2 * flatpar['tweak_slits_thresh'] - 1)
    assert np.allclose(np.median(slits.left_tweak - left, axis=0), inset, atol=0.35), \
        'Incorrect tweaked left edges'
    assert np.allclose(np.median(slits.right_tweak - right, axis=0), -inset, atol=0.35), \
        'Incorrect tweaked right edges'
    # The recorded edge tweak must reproduce the tweaked edges exactly
    assert np.all(flatField.edge_tweak[:,0] > 0) and np.all(flatField.edge_tweak[:,1] < 0), \
        'The edges should be tweaked toward the slit center'
    assert np.array_equal(slits.left_tweak, left + flatField.edge_tweak[None,:,0]) \
            and np.array_equal(slits.right_tweak, right + flatField.edge_tweak[None,:,1]), \
        'The tweaked edges must be the initial edges plus the recorded edge tweak'


def test_flatfield_fit_touching_slits(tmp_path):
    # Where the padded footprints of two slits overlap, the padding of the
    # second slit covers some pixels of the first slit.  These pixels must be
    # fit and modelled with the first slit (with its own tilts), so that the
    # flat-field model of these pixels is that of the first slit.
    from scipy.special import erf
    from pypeit.images.detector_container import DetectorContainer
    from pypeit.images.pypeitimage import PypeItImage
    from pypeit.par.pypeitpar import FlatFieldPar
    from pypeit.slittrace import SlitTraceSet
    from pypeit.tests import tstutils
    from pypeit.wavetilts import WaveTilts
    nspec, nspat, gap = 300, 100, 0.5
    spec = np.arange(nspec)
    left = np.column_stack([12.3 + 0.004 * spec, 43.3 + gap + 0.004 * spec])
    right = left + 31.
    slits = SlitTraceSet(left_init=left, right_init=right, pypeline='MultiSlit', nspat=nspat,
                         PYP_SPEC='dummy')
    slits.set_paths(tmp_path, 'A', '1', 'DET01')
    slits.to_file()
    # The tilts of the second slit are offset by 30 spectral pixels (as for
    # neighbouring echelle orders)
    offset = 30.
    coeffs = np.zeros((2, 2, 2))
    coeffs[:2, 0, :] = 0.5
    coeffs[0, 0, 1] += offset / (nspec - 1)
    wvtilts = WaveTilts(coeffs=coeffs, nslit=slits.nslits, spat_id=slits.spat_id,
                        spat_order=np.array([1, 1]), spec_order=np.array([1, 1]),
                        func2d='legendre2d', slits_filename=Path(slits.get_path()).name)
    wvtilts.set_paths(tmp_path, 'A', '1', 'DET01')
    # The spectral shape of each slit is a function of its own tilts
    sig = 0.8
    xx = np.arange(nspat)[None, :]
    model = np.full((nspec, nspat), 5.)
    for i in range(slits.nslits):
        blaze = 1e4 * (1.2 + np.sin(2 * np.pi * (spec + i * offset) / 150.))
        model += blaze[:, None] * 0.5 * (erf((xx - left[:, i, None]) / (np.sqrt(2) * sig))
                                         - erf((xx - right[:, i, None]) / (np.sqrt(2) * sig)))
    rng = np.random.default_rng(1)
    rawflat = PypeItImage(rng.normal(model, np.sqrt(model)), ivar=1 / model)
    rawflat.detector = DetectorContainer(**tstutils.default_detector())
    flatpar = FlatFieldPar()
    flatField = flatfield.FlatField(rawflat, load_spectrograph('shane_kast_blue'), flatpar, slits,
                                    wavetilts=wvtilts)
    flatField.fit(doqa=False)
    # Pixels of the first slit that are assigned to the second slit
    padded = slits.slit_img(initial=True, pad=flatpar['slit_illum_pad'])
    onslit0 = slits.slit_img(slitidx=0) == slits.spat_id[0]
    shared = onslit0 & (padded == slits.spat_id[1])
    assert np.sum(shared) > 3 * nspec, 'Test is not sensitive: the slits should overlap'
    trimmed0 = slits.slit_img(slitidx=0, pad=-flatpar['slit_trim']) == slits.spat_id[0]
    assert np.any(trimmed0 & shared), 'Test is not sensitive: the trimmed slit should overlap'
    # The pixel flat must be unity, within the noise (5 sigma)
    assert np.all(np.absolute(flatField.mspixelflat[shared] - 1) * np.sqrt(model[shared]) < 5), \
        'Incorrect pixel flat of the pixels shared with the neighbouring slit'
    assert np.std(flatField.flat_model[trimmed0] / model[trimmed0]) < 0.01, \
        'Incorrect flat-field model of the first slit'


def test_flatfield_fit_padded_touching_slits(tmp_path):
    # Three slits, 1.5 pixels apart, with a global padding of 2 pixels (as for
    # the orders of some echelle spectrographs), so that the padded slits
    # overlap.  The pixels of each slit (even those in the padding of its
    # neighbour) must be used to fit its spectral and spatial response, so
    # that the pixel flat is unity up to the slit edges.
    # NOTE: The pixels within slit_trim of the edges are set to 1, so a small
    # slit_trim is used.
    from scipy.special import erf
    from pypeit.images.detector_container import DetectorContainer
    from pypeit.images.pypeitimage import PypeItImage
    from pypeit.par.pypeitpar import FlatFieldPar
    from pypeit.slittrace import SlitTraceSet
    from pypeit.tests import tstutils
    from pypeit.wavetilts import WaveTilts
    nspec, nspat, width, gap, nslit = 300, 80, 14., 1.5, 3
    spec = np.arange(nspec)
    left = np.column_stack([10.3 + k * (width + gap) + 0.01 * spec for k in range(nslit)])
    right = left + width
    slits = SlitTraceSet(left_init=left, right_init=right, pypeline='MultiSlit', nspat=nspat,
                         PYP_SPEC='dummy', pad=np.array([2., 2.]))
    slits.set_paths(tmp_path, 'A', '1', 'DET01')
    slits.to_file()
    # The tilts of neighbouring slits are offset by 30 spectral pixels
    offset = 30.
    coeffs = np.zeros((2, 2, nslit))
    coeffs[:2, 0, :] = 0.5
    coeffs[0, 0, :] += offset * np.arange(nslit) / (nspec - 1)
    wvtilts = WaveTilts(coeffs=coeffs, nslit=nslit, spat_id=slits.spat_id,
                        spat_order=np.ones(nslit, dtype=int), spec_order=np.ones(nslit, dtype=int),
                        func2d='legendre2d', slits_filename=Path(slits.get_path()).name)
    wvtilts.set_paths(tmp_path, 'A', '1', 'DET01')
    # The spectral shape of each slit is a function of its own tilts
    sig = 0.8
    xx = np.arange(nspat)[None, :]
    model = np.full((nspec, nspat), 5.)
    for i in range(nslit):
        blaze = 1e4 * (1.2 + np.sin(2 * np.pi * (spec + i * offset) / 150.))
        model += blaze[:, None] * 0.5 * (erf((xx - left[:, i, None]) / (np.sqrt(2) * sig))
                                         - erf((xx - right[:, i, None]) / (np.sqrt(2) * sig)))
    rng = np.random.default_rng(1)
    rawflat = PypeItImage(rng.normal(model, np.sqrt(model)), ivar=1 / model)
    rawflat.detector = DetectorContainer(**tstutils.default_detector())
    flatpar = FlatFieldPar()
    flatpar['slit_trim'] = 1
    flatpar['tweak_slits'] = False
    flatField = flatfield.FlatField(rawflat, load_spectrograph('shane_kast_blue'), flatpar, slits,
                                    wavetilts=wvtilts)
    flatField.fit(doqa=False)
    # The (median) pixel flat of the middle slit, 1 to 5 pixels inside its
    # edges, must be unity
    rows = np.arange(50, nspec - 50)
    for inside in range(1, 5):
        for edge, col in [('left', np.ceil(left[rows, 1]) + inside),
                          ('right', np.floor(right[rows, 1]) - inside)]:
            pixflat = np.median(flatField.mspixelflat[rows, col.astype(int)])
            assert np.absolute(pixflat - 1) < 0.03, \
                f'Incorrect pixel flat {inside}-{inside+1} pixels inside the {edge} edge'


def _linear_bspline():
    """A B-spline whose value is its argument, i.e., the spatial coordinate."""
    x = np.linspace(-0.5, 1.5, 201)
    bspl = BSplineContainer(x=x, knots=Knots(spacing=0.1), nord=4)
    bspl.fit(x, x)
    return bspl


def test_fit2illumflat_edge_tweak():
    # The spatial b-splines of a flat must be evaluated at its own tweaked
    # edges, even if the tweaked edges of the slits are those of another flat
    from pypeit.slittrace import SlitTraceSet
    nspec, nspat = 30, 100
    left = np.full((nspec, 2), 10.) + np.array([0., 50.])[None, :]
    right = left + 30.
    slits = SlitTraceSet(left_init=left, right_init=right, pypeline='MultiSlit', nspat=nspat,
                         PYP_SPEC='dummy')
    pixel_tweak = np.array([[0.5, -0.7], [1.2, -0.4]])
    illum_tweak = np.array([[2.5, -2.1], [3.0, -2.6]])
    # As left by the last flat that was fit (the illumination flat)
    slits.init_tweaked()
    slits.left_tweak += illum_tweak[None,:,0]
    slits.right_tweak += illum_tweak[None,:,1]
    bsplines = np.asarray([_linear_bspline(), _linear_bspline()])
    flats = flatfield.FlatImages(pixelflat_raw=np.ones((nspec, nspat)),
                                 pixelflat_spat_bsplines=bsplines,
                                 pixelflat_edge_tweak=pixel_tweak,
                                 illumflat_raw=np.ones((nspec, nspat)),
                                 illumflat_spat_bsplines=bsplines,
                                 illumflat_edge_tweak=illum_tweak,
                                 PYP_SPEC='dummy', spat_id=slits.spat_id)
    spat_flexure = np.array([[0.3, 0.6], [0.3, 0.6]])
    xx = np.arange(nspat)[None, :]
    for frametype, tweak in [('pixel', pixel_tweak), ('illum', illum_tweak)]:
        illum = flats.fit2illumflat(slits, frametype=frametype, spat_flexure=spat_flexure)
        for i in range(slits.nslits):
            # The spatial coordinate at the tweaked edges of this flat
            _left = left[:,i,None] + tweak[i,0] + spat_flexure[i,0]
            _right = right[:,i,None] + tweak[i,1] + spat_flexure[i,1]
            expected = (xx - _left) / (_right - _left)
            inside = (expected > 0.05) & (expected < 0.95)
            assert np.allclose(illum[inside], expected[inside], rtol=0, atol=1e-6), \
                f'The {frametype}flat b-splines must be evaluated at the {frametype}flat ' \
                f'tweaked edges of slit {i}'
    # Without an edge tweak, the tweaked edges of the slits are used, as before
    flats.illumflat_edge_tweak = None
    no_tweak = flats.fit2illumflat(slits, frametype='illum', spat_flexure=spat_flexure)
    flats.illumflat_edge_tweak = illum_tweak
    assert np.array_equal(no_tweak, illum), \
        'With the same edges, the result must be identical to using the tweaked edges of the slits'


def test_fit2illumflat_finecorr_per_slit():
    # A slit without a fine correction must not be corrected, and must not
    # stop the other slits from being corrected
    from pypeit.core import fitting
    from pypeit.slittrace import SlitTraceSet
    nspec, nspat = 30, 100
    left = np.full((nspec, 2), 10.) + np.array([0., 50.])[None, :]
    right = left + 30.
    slits = SlitTraceSet(left_init=left, right_init=right, pypeline='MultiSlit', nspat=nspat,
                         PYP_SPEC='dummy')
    rng = np.random.default_rng(2)
    xfit, yfit = rng.uniform(size=(2, 100))

    def constant_fit(value):
        return fitting.robust_fit(xfit, np.full(xfit.size, value), [1, 1], x2=yfit,
                                  function='legendre2d', minx=0., maxx=1., minx2=0., maxx2=1.)

    # The first slit of the illumination flat has no fine correction
    flats = flatfield.FlatImages(pixelflat_raw=np.ones((nspec, nspat)),
                                 pixelflat_spat_bsplines=np.asarray([_linear_bspline()] * 2),
                                 pixelflat_finecorr=np.asarray([constant_fit(0.9)] * 2),
                                 illumflat_spat_bsplines=np.asarray([_linear_bspline()] * 2),
                                 illumflat_finecorr=np.asarray([fitting.PypeItFit(None),
                                                                constant_fit(1.02)]),
                                 PYP_SPEC='dummy', spat_id=slits.spat_id)
    finecorr = flats.fit2illumflat(slits, frametype='illum', finecorr=True)
    slitidx_img = slits.slit_img(use_spatial=False)
    assert np.all(np.isfinite(finecorr)), 'The fine correction must be finite'
    assert np.allclose(finecorr[slitidx_img == 0], 1.), \
        'A slit without a fine correction must not be corrected'
    assert np.allclose(finecorr[slitidx_img == 1], 1.02), \
        'The fine correction of the illumination flat must be used for the other slits'
    # The same if the slit without a fine correction is not the first
    flats.illumflat_finecorr = flats.illumflat_finecorr[::-1]
    finecorr = flats.fit2illumflat(slits, frametype='illum', finecorr=True)
    assert np.allclose(finecorr[slitidx_img == 0], 1.02) \
            and np.allclose(finecorr[slitidx_img == 1], 1.), \
        'Each slit must be checked for its own fine correction'
