"""
Test the selection of the detector of each slit by ``pypeit_setup_coadd2d``.
"""
from astropy.io import fits
import pytest

from pypeit import PypeItError
from pypeit import inputfiles
from pypeit.scripts.setup_coadd2d import SetupCoAdd2D


def _write_spec2d(path, detnames):
    # Stand-in for a JWST/NIRSpec spec2d file: only the primary header cards
    # read by pypeit_setup_coadd2d
    hdr = fits.Header()
    hdr['PYP_SPEC'] = 'jwst_nirspec'
    hdr['ALLSPEC2D_DETS'] = detnames
    fits.PrimaryHDU(header=hdr).writeto(path)


def _setup(tmp_path, slit_dets, *options):
    # Write two exposures for each slit and run the script; return the detnum
    # of the coadd2d file of each slit
    sci_dir = tmp_path / 'Science'
    sci_dir.mkdir()
    for slit, dets in slit_dets.items():
        for exp, detname in enumerate(dets):
            fname = f'spec2d_jw0000{exp}-J2255_NIRSPEC_20221028T062125.115_slit{slit}.fits'
            _write_spec2d(sci_dir / fname, detname)
    SetupCoAdd2D.main(
        SetupCoAdd2D.parse_args(['-d', str(sci_dir), '--slitname', *slit_dets.keys(), *options])
    )
    detnum = {}
    for slit in slit_dets:
        coadd2d_file = inputfiles.Coadd2DFile.from_file(
            str(tmp_path / f'jwst_nirspec_J2255_slit{slit}.coadd2d')
        )
        detnum[slit] = coadd2d_file.config['rdx'].get('detnum')
    return detnum


def test_slit_detector(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    detnum = _setup(tmp_path, {'S200A1': ['DET01', 'DET01'], 'S200A2': ['MSC01', 'MSC01']})
    assert detnum['S200A1'] == ['1'], 'A slit reduced on NRS1 should be coadded on detector 1.'
    assert detnum['S200A2'] == ['1,2'], \
        'A slit reduced on the NRS1+NRS2 mosaic should be coadded on the mosaic.'


def test_slit_detector_provided(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    detnum = _setup(tmp_path, {'S200A1': ['DET01', 'DET01']}, '--det', '2')
    assert detnum['S200A1'] == ['2'], 'The detector given with --det should be used.'


def test_slit_detector_mismatch(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(PypeItError, match='select one with --det'):
        _setup(tmp_path, {'S200A1': ['DET01', 'MSC01']})
