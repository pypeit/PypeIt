"""
Module to run tests on SlitTraceSet
"""
from pathlib import Path

from IPython import embed

import numpy as np

from astropy.io import fits

from pypeit.slittrace import SlitTraceSet, SlitTraceBitMask
from pypeit.par.pypeitpar import EdgeTracePar
from pypeit.tests.tstutils import data_output_path


def test_bits():
    # Make sure bits are correct
    bm = SlitTraceBitMask()
    assert bm.bits['SHORTSLIT'] == 0, 'Bits changed'
    assert bm.bits['BOXSLIT'] == 1, 'Bits changed'
    assert bm.bits['USERIGNORE'] == 2, 'Bits changed'
    assert bm.bits['BADWVCALIB'] == 3, 'Bits changed'
    assert bm.bits['BADTILTCALIB'] == 4, 'Bits changed'
    assert bm.bits['BADALIGNCALIB'] == 5, 'Bits changed'
    assert bm.bits['SKIPFLATCALIB'] == 6, 'Bits changed'
    assert bm.bits['BADFLATCALIB'] == 7, 'Bits changed'
    assert bm.bits['BADREDUCE'] == 8, 'Bits changed'
    assert bm.bits['BADSKYSUB'] == 9, 'Bits changed'
    assert bm.bits['BADEXTRACT'] == 10, 'Bits changed'


def test_init():
    slits = SlitTraceSet(left_init=np.full((1000,3), 2, dtype=float),
                         right_init=np.full((1000,3), 8, dtype=float),
                         pypeline='MultiSlit',
                         nspat=10, PYP_SPEC='dummy')

    left, right, _ = slits.select_edges()
    center = (left+right)/2
    assert np.all(center == 5), 'Bad center'


def test_io():

    slits = SlitTraceSet(np.full((1000,3), 2, dtype=float), np.full((1000,3), 8, dtype=float),
                         'MultiSlit', nspat=10, PYP_SPEC='dummy')
    slits.set_paths(data_output_path(''), 'A', '1', 'DET01')
    ofile = Path(slits.get_path()).absolute()

    # Try to save it
    slits.to_file(overwrite=True)
    assert ofile.exists(), 'File not written'

    # Instantiate an empty SlitTraceSet with the same file, and
    # indicate it should be reused
    _slits = SlitTraceSet.from_file(ofile)
    assert np.array_equal(_slits.left_init, np.full((1000,3), 2, dtype=float)), 'Bad left read'
    # And that it's the same as the existing one
    assert np.array_equal(_slits.left_init, slits.left_init), 'Bad left read'

    ofile.unlink()


def test_pad_par():
    # The slitedges `pad` parameter must be stored as a header-safe list (not a
    # numpy array), since it is written to a FITS header via ParSet.to_header.

    # A scalar is expanded to a symmetric 2-element list
    par = EdgeTracePar(pad=5)
    assert isinstance(par['pad'], list), 'pad should be stored as a list'
    assert par['pad'] == [5.0, 5.0], 'Scalar pad not expanded correctly'

    # A 2-element input (e.g. `pad = 8,3` in a .pypeit file) is preserved in order
    par = EdgeTracePar(pad=[8, 3])
    assert isinstance(par['pad'], list), 'pad should be stored as a list'
    assert par['pad'] == [8.0, 3.0], 'Asymmetric pad not preserved'

    # A single-element list is expanded to a symmetric 2-element list
    par = EdgeTracePar(pad=[4])
    assert par['pad'] == [4.0, 4.0], 'Single-element pad not expanded correctly'

    # Writing to a FITS header must not raise (arrays are illegal header values)
    hdr = fits.Header()
    par.to_header(hdr)

    # ... and the value round-trips back to the same list
    par_rt = EdgeTracePar.from_header(hdr)
    assert par_rt['pad'] == [4.0, 4.0], 'pad did not round-trip through the header'


def test_pad():
    # SlitTraceSet requires pad as an ndarray (as the consumers now supply via
    # np.asarray) and normalizes it to a 2-element array.

    # A single-element array is expanded to a symmetric 2-element array
    slits = SlitTraceSet(np.full((1000, 3), 2, dtype=float), np.full((1000, 3), 8, dtype=float),
                         'MultiSlit', nspat=10, PYP_SPEC='dummy',
                         pad=np.asarray([3.0], dtype=float))
    assert isinstance(slits.pad, np.ndarray), 'pad should be an ndarray on SlitTraceSet'
    assert np.array_equal(slits.pad, np.array([3.0, 3.0])), 'Single-element pad not expanded correctly'

    # A 2-element list (as delivered by EdgeTracePar) is preserved in order
    slits = SlitTraceSet(np.full((1000, 3), 2, dtype=float), np.full((1000, 3), 8, dtype=float),
                         'MultiSlit', nspat=10, PYP_SPEC='dummy',
                         pad=np.asarray([8.0, 3.0], dtype=float))
    assert np.array_equal(slits.pad, np.array([8.0, 3.0])), 'Asymmetric pad not preserved'

    # pad survives a write/read round-trip to disk
    slits.set_paths(data_output_path(''), 'A', '1', 'DET01')
    ofile = Path(slits.get_path()).absolute()
    slits.to_file(overwrite=True)
    assert ofile.exists(), 'File not written'
    _slits = SlitTraceSet.from_file(ofile)
    assert np.array_equal(_slits.pad, np.array([8.0, 3.0])), 'pad did not round-trip through file'

    ofile.unlink()


def test_io_single():
    # NOTE this is just a test string. The file itself is not actually read, so it is not required to run the test.
    file = '/home/xavier/Projects/PypeIt-development-suite/RAW_DATA/keck_deimos/830G_M_8500/DE.20100913.57006.fits.gz'
    slits = SlitTraceSet(np.full((1000, 1), 2, dtype=float), np.full((1000, 1), 8, dtype=float),
                         'MultiSlit',
                         nspat=10, PYP_SPEC='dummy',
                         maskfile=file)
    slits.set_paths(data_output_path(''), 'A', '1', 'DET01')
    ofile = Path(slits.get_path()).absolute()

    # Try to save it
    slits.to_file()

    # And read it back in
    _slits = SlitTraceSet.from_file(ofile)

    assert np.array_equal(_slits.left_init, np.full((1000, 1), 2, dtype=float)), 'Bad left read'
    # And that it's the same as the existing one
    assert np.array_equal(_slits.left_init, slits.left_init), 'Bad left read'

    ofile.unlink()


def test_slit_img_and_spatial_coordinate_image():
    nspec, nspat = 80, 60
    spec = np.arange(nspec)
    spat = np.arange(nspat)
    bend = 2.5 * (spec / nspec)**2
    left = np.column_stack([2.0 + bend, 20.0 - bend, 42.0 + 0.5 * bend])
    right = np.column_stack([12.0 + bend, 33.0 - bend, 55.0 + 0.5 * bend])
    slits = SlitTraceSet(
        left, right, 'MultiSlit', nspat=nspat, PYP_SPEC='dummy',
        specmin=np.array([5.0, -1.0, 10.5]),
        specmax=np.array([75.0, 80.0, 65.2])
    )
    slits.spat_id = np.array([-5, 25, 48])

    # Reference slit_img computed over the full grid
    expected_slitid = np.full((nspec, nspat), -1, dtype=int)
    for i in range(slits.nslits):
        indx = (
            (spat[None,:] > left[:,i,None]) & (spat[None,:] < right[:,i,None])
            & (spec > slits.specmin[i])[:,None] & (spec < slits.specmax[i])[:,None]
        )
        expected_slitid[indx] = slits.spat_id[i]

    got_slitid = slits.slit_img()
    assert np.array_equal(got_slitid, expected_slitid), \
        'slit_img must match the full-grid mask bit-for-bit'

    # Reference spatial_coordinate_image(full=False) with internal slitid_img
    expected_coo = np.zeros((nspec, nspat), dtype=float)
    slitwidth = right - left
    for i in range(slits.nslits):
        coo = (spat[None,:] - left[:,i,None]) / slitwidth[:,i,None]
        indx = expected_slitid == slits.spat_id[i]
        expected_coo[indx] = coo[indx]

    assert np.array_equal(slits.spatial_coordinate_image(), expected_coo), \
        'spatial_coordinate_image(slitid_img=None) must match full-grid reference'

    # External padded slitid_img with unpadded coordinates (multi-slit and single-slit)
    padded_slitid = slits.slit_img(pad=3)
    expected_padded_coo = np.zeros((nspec, nspat), dtype=float)
    for i in range(slits.nslits):
        coo = (spat[None,:] - left[:,i,None]) / slitwidth[:,i,None]
        indx = padded_slitid == slits.spat_id[i]
        expected_padded_coo[indx] = coo[indx]

    assert np.array_equal(
        slits.spatial_coordinate_image(slitid_img=padded_slitid), expected_padded_coo
    ), 'spatial_coordinate_image with external padded slitid_img must match full-grid reference'

    # Single-slit subset with external slitid_img
    expected_single = np.zeros((nspec, nspat), dtype=float)
    coo1 = (spat[None,:] - left[:,1,None]) / slitwidth[:,1,None]
    indx1 = padded_slitid == slits.spat_id[1]
    expected_single[indx1] = coo1[indx1]
    assert np.array_equal(
        slits.spatial_coordinate_image(slitidx=1, slitid_img=padded_slitid), expected_single
    ), 'Single-slit spatial_coordinate_image with external slitid_img must match reference'

    # full=True for single slit
    assert np.array_equal(slits.spatial_coordinate_image(slitidx=1, full=True), coo1), \
        'spatial_coordinate_image(full=True) must match full-grid coordinates'


def test_show_data():
    left = np.column_stack([np.full(50, 10.), np.full(50, 40.)])
    slits = SlitTraceSet(
        left, left + 20., 'MultiSlit', nspat=100, PYP_SPEC='dummy',
        maskdef_id=np.array([7, 8])
    )
    data = slits.show_data()
    assert np.array_equal(data.cen[:,data.is_left], left), 'The left edges should be shown'
    assert np.array_equal(data.cen[:,data.is_right], left + 20.), \
        'The right edges should be shown'
    assert data.synced and np.all(data.gpm), 'All the slits should be shown'
    assert np.array_equal(data.slit_ids, slits.slitord_id), 'The slits should have their IDs'
    assert np.array_equal(data.maskdef_ids, [7, 8]), 'The slits should have their mask IDs'
    assert data.err is None and data.msk is None, 'Slits have no errors or masked measurements'
