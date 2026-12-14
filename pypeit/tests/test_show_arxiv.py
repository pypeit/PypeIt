"""
Tests of ``pypeit_show_arxiv``.
"""
import matplotlib
import pytest

from pypeit.scripts import show_arxiv

matplotlib.use('agg')


@pytest.mark.remote_data
def test_show_arxiv():
    """
    The script shows an archived wavelength solution, here in test mode (no plot).
    """
    pargs = show_arxiv.ShowArxiv.parse_args(['gemini_gmos_r831_ham.fits', '--det', '1', '--test'])
    show_arxiv.ShowArxiv.main(pargs)
