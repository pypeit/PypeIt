"""
Tests of the optical models in :mod:`pypeit.spectrographs.opticalmodel`.
"""
import numpy as np

from pypeit.spectrographs.keck_deimos import DEIMOSCameraDistortion
from pypeit.spectrographs.opticalmodel import DetectorMap


def test_detectormap():
    """
    Converting detector pixel coordinates to image coordinates and back recovers them.
    """
    d = DetectorMap()
    xpix = np.array([[24, 20], [24, 20]])
    ypix = np.array([[1000, 996], [1000, 996]])
    ximg, yimg = d.image_coordinates(xpix, ypix)
    assert ximg.shape == yimg.shape, 'The image coordinates should have the same shape'
    _, _xpix, _ypix = d.ccd_coordinates(ximg, yimg)
    assert np.all(np.isclose(_xpix, xpix) & np.isclose(_ypix, ypix)), (
        'The pixel coordinates should be recovered'
    )


def test_deimos_distortion():
    """
    Removing and then applying the DEIMOS camera distortion recovers the input.
    """
    c = DEIMOSCameraDistortion()
    assert abs(c.apply_distortion(c.remove_distortion(0.5)) - 0.5) < 1e-5, (
        'The distortion should be recovered to within 1e-5'
    )
