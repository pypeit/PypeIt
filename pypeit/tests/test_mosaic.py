from pathlib import Path
from IPython import embed

import numpy as np
import pytest

from astropy.io import fits

from pypeit import PypeItDataModelError
from pypeit.core.mosaic import (
    apply_mosaic_order0_map, build_image_mosaic, build_image_mosaic_transform,
    build_mosaic_order0_map
)
from pypeit.tests.tstutils import data_output_path
from pypeit.images.mosaic import Mosaic
from pypeit.spectrographs.util import load_spectrograph


def test_io():
    # Create the mosaic
    spec = load_spectrograph('keck_deimos')
    mpar = spec.get_mosaic_par((1,5))

    # Write it
    ofile = data_output_path('tmp_mosaic.fits')
    mpar.to_file(ofile, overwrite=True)

    # Try to read it
    _mpar = Mosaic.from_file(ofile)

    # Change the version
    _ofile = data_output_path('tmp_mosaic_wrongver.fits')
    with fits.open(ofile) as hdu:
        hdu['MOSAIC'].header['DMODVER'] = '1.0.0'
        hdu.writeto(_ofile, overwrite=True)

    # Reading should fail because version is checked by default
    with pytest.raises(PypeItDataModelError):
        _mpar = Mosaic.from_file(_ofile)

    # Should not fail because skipping the version check    
    _mpar = Mosaic.from_file(_ofile, chk_version=False)

    # Remove files
    Path(ofile).unlink()
    Path(_ofile).unlink()


def test_order0_shared_mosaic_map_parity():
    rng = np.random.default_rng(77)
    imgs = [rng.normal(100.0, 10.0, size=(64, 48)) for _ in range(2)]
    ints = [rng.integers(0, 4, size=(64, 48)) for _ in range(2)]

    # Non-overlapping rotated/shifted pair
    tforms = [
        build_image_mosaic_transform((64, 48), (0.0, 0.0), 0.35, (1, 1)),
        build_image_mosaic_transform((64, 48), (4.2, 52.7), -0.4, (1, 1))
    ]
    ref_img, _, ref_npix, ref_tforms = build_image_mosaic(imgs, tforms, order=0)
    ref_int, _, _, _ = build_image_mosaic(
        [a.astype(float) for a in ints], ref_tforms, mosaic_shape=ref_img.shape, order=0
    )

    coord_map, got_npix, got_tforms = build_mosaic_order0_map(
        [a.shape for a in imgs], tforms
    )
    got_img = apply_mosaic_order0_map(imgs, coord_map)
    got_int = apply_mosaic_order0_map(ints, coord_map)
    assert np.array_equal(got_npix, ref_npix), 'Order-0 map npix must match build_image_mosaic'
    assert np.array_equal(got_img, ref_img), 'Order-0 map float image must match bit-for-bit'
    assert np.array_equal(got_int, ref_int), 'Order-0 map int image must match bit-for-bit'
    assert len(got_tforms) == len(ref_tforms), 'Adjusted transform count must match'

    # Overlapping pair with non-zero cval
    tforms_ov = [
        build_image_mosaic_transform((64, 48), (0.0, 0.0), 0.2, (1, 1)),
        build_image_mosaic_transform((64, 48), (10.0, 20.0), -0.1, (1, 1))
    ]
    ref_ov, _, ref_npix_ov, _ = build_image_mosaic(
        imgs, tforms_ov, cval=-5.0, order=0
    )
    cmap_ov, got_npix_ov, _ = build_mosaic_order0_map(
        [a.shape for a in imgs], tforms_ov
    )
    got_ov = apply_mosaic_order0_map(imgs, cmap_ov, cval=-5.0)
    assert np.array_equal(got_npix_ov, ref_npix_ov), 'Overlapping npix must match'
    assert np.array_equal(got_ov, ref_ov), 'Overlapping order-0 mosaic must match bit-for-bit'

