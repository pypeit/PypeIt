"""
Tests for the spec2d display preparation functions.
"""
from astropy.io import fits
import numpy as np

from pypeit.display import spec2d_data


def test_read_spec1d_traces(tmp_path):
    nspec = 50
    ofile = tmp_path / 'spec1d.fits'
    hdus = [fits.PrimaryHDU()]
    for name, det, spat, objname in [('SPAT0100-SLIT0001-DET01', 'DET01', 100., None),
                                     ('SPAT0300-SLIT0001-DET02', 'DET02', 300., None),
                                     ('SPAT0200-SLIT0001-DET01', 'DET01', 200., 'gal1')]:
        hdu = fits.BinTableHDU.from_columns(
            [fits.Column(name='TRACE_SPAT', format='D', array=np.full(nspec, spat))], name=name
        )
        hdu.header['DMODCLS'] = 'SpecObj'
        hdu.header['DET'] = det
        hdu.header['NAME'] = name
        if objname is not None:
            hdu.header['MASKDEF_OBJNAME'] = objname
            hdu.header['MASKDEF_EXTRACT'] = True
        hdus.append(hdu)
    fits.HDUList(hdus).writeto(ofile)

    traces, names, maskdef_extract, manual_extract \
            = spec2d_data.read_spec1d_traces(ofile, 'DET01')
    assert traces.shape == (nspec, 2), 'Only traces on the detector should be kept'
    assert np.all(traces[:,1] == 200.), 'Traces should be in columns'
    assert names[1].endswith('OBJNAME:gal1'), \
        'The slit-mask object name should be added to the trace name'
    assert maskdef_extract.tolist() == [False, True], 'Slit-mask extractions should be flagged'
    assert not np.any(manual_extract), 'No object was extracted manually'
    assert spec2d_data.read_spec1d_traces(ofile, 'DET03') == (None, None, None, None), \
        'A detector without objects should have no traces'


def test_channel_suffix():
    sciimg = np.zeros((10, 5))
    data = spec2d_data.Spec2DDisplay(file='spec2d.fits', detname='DET01', detnames=['DET01'],
                                     sciimg=sciimg, img_gpm=np.ones(sciimg.shape, dtype=bool),
                                     bpmmask=np.zeros(sciimg.shape, dtype=int))
    data.channels = [data.make_channel(0), data.make_channel('mask')]
    data.set_suffix(' (2)')
    assert [chan.name for chan in data.channels] == ['sciimg-DET01 (2)', 'MASK (2)'], \
        'The suffix should be added to the names of all channels'
    assert data.make_channel(0).name == 'sciimg-DET01 (2)', \
        'Channels added later should get the same suffix'
