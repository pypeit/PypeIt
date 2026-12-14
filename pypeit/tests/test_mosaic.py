from pathlib import Path
from IPython import embed

import numpy as np
import pytest

from astropy.io import fits

from pypeit import PypeItDataModelError
from pypeit.core import mosaic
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


def test_transform():
    """
    The mosaic transform of a shift, of a rotation, and of a rotation with binning.
    """
    tform = mosaic.build_image_mosaic_transform((256, 512), (10., 10.), 0., (1, 1))
    expected = np.array([[1., 0., 10.], [0., 1., 10.], [0., 0., 1.]])
    assert np.array_equal(tform, expected), 'A pure shift should give a translation'

    tform = mosaic.build_image_mosaic_transform((256, 512), (0., 0.), 45., (1, 1))
    assert np.allclose(np.absolute(tform[:2,:2].ravel()), np.repeat([np.sqrt(0.5)], 4)), (
        'A 45 degree rotation should give matrix elements of magnitude sqrt(1/2)'
    )

    tform = mosaic.build_image_mosaic_transform((128, 512), (0., 0.), 45., (2, 1))
    assert np.allclose(np.diag(tform)[:2], np.repeat([np.sqrt(0.5)], 2)), (
        'The diagonal of the binned rotation should be sqrt(1/2)'
    )
    assert np.allclose(
        np.diag(np.fliplr(tform[:2,:2])), np.sqrt(0.5) * np.array([0.5, -2])
    ), 'The off-diagonal elements of the binned rotation should be scaled by the binning'
