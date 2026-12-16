"""
Tests for the slit-edge tracing.
"""
import numpy as np
import pytest

from pypeit.edgetrace import EdgeTraceSet
from pypeit.images.buildimage import TraceImage
from pypeit.spectrographs.util import load_spectrograph


@pytest.fixture(scope='module')
def edges():
    """
    Edges traced in a simulated flat with two slits.
    """
    spectrograph = load_spectrograph('shane_kast_blue')
    par = spectrograph.default_pypeit_par()['calibrations']['slitedges']
    image = np.full((200, 150), 10.)
    image[:,20:60] = 1000.
    image[:,90:130] = 1000.
    trace_image = TraceImage(
        image, ivar=np.ones(image.shape), detector=spectrograph.get_detector_par(1),
        PYP_SPEC=spectrograph.name
    )
    return EdgeTraceSet(trace_image, spectrograph, par, auto=True)


def test_show_data(edges):
    data = edges.show_data()
    assert data.synced, 'The edges should be synchronized into slits'
    assert np.allclose(data.fit[100,data.is_left], [20, 90], atol=1.), \
        'The left edges should be at the start of the slits'
    assert np.allclose(data.fit[100,data.is_right], [60, 130], atol=1.), \
        'The right edges should be at the end of the slits'
    assert len(data.slit_ids) == 2, 'Each slit should have an ID'
    assert data.err is None and data.msk is None, \
        'The errors and masked data should only be included if requested'
    data = edges.show_data(flag='any', include_error=True)
    assert data.err.shape == data.cen.shape, 'The errors should be included'
    assert data.msk.shape == data.cen.shape, 'The masked data should be included'


def test_ginga_products(edges):
    images, overlay = edges.ginga_products()
    assert [name for _, name in images] == ['Trace Image', 'Sobel Filtered'], \
        'The trace and Sobel-filtered images should be shown'
    assert overlay['left'].shape == overlay['right'].shape == (200, 2), \
        'The edges of both slits should be shown'

    # Show other slits instead
    slits = edges.get_slits()
    slits.left_init += 5.
    _, shifted = edges.ginga_products(slits=slits)
    assert np.allclose(shifted['left'], slits.left_init), \
        'The slits provided should be shown instead of the edges'
