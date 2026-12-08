"""
``long2pos_specphot``: the dispersion of a 4-arcsec bar's merged line list.

When both 0.7-arcsec neighbors identify the same lines, sorting by pixel puts
each line's two copies next to each other, so half the consecutive wavelength
differences are zero. The plain median was then zero, and the transferred
fit's RMS in pixels was infinite, which crashed the WaveCalib write
(Keck/MOSFIRE 2022-03-13 K).
"""
import numpy as np

from pypeit.spectrographs.keck_mosfire import KeckMOSFIRESpectrograph


def test_dispersion_ignores_duplicate_lines():
    waves = 19500.0 + 2.17 * np.array([10., 60., 140., 300., 420., 700., 900., 1200., 1500., 1800.])
    pix = (waves - 19500.0) / 2.17
    # the same lines from two neighbors, a few pixels apart
    tcent = np.concatenate([pix - 3.0, pix + 2.0])
    ids = np.concatenate([waves, waves])
    srt = np.argsort(tcent)
    tcent, ids = tcent[srt], ids[srt]
    # the old estimate
    assert np.median(np.abs(np.diff(ids) / np.diff(tcent))) == 0.0
    disp = KeckMOSFIRESpectrograph.long2pos_line_dispersion(tcent, ids)
    assert 1.5 < disp < 3.0


def test_dispersion_single_neighbor_and_degenerate():
    pix = np.array([10., 50., 90., 200.])
    waves = 20000.0 + 2.2 * pix
    assert np.isclose(KeckMOSFIRESpectrograph.long2pos_line_dispersion(pix, waves), 2.2)
    assert KeckMOSFIRESpectrograph.long2pos_line_dispersion(np.array([5.]), np.array([20000.])) == 1.0
    assert KeckMOSFIRESpectrograph.long2pos_line_dispersion(np.array([5., 9.]), np.array([20000., 20000.])) == 1.0
