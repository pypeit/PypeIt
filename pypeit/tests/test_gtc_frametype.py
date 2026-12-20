"""
Tests of the automatic frame typing of GTC/OSIRIS+ and GTC/MAAT frames.
"""
import numpy as np

from astropy.table import Table

from pypeit.metadata import PypeItMetaData
from pypeit.spectrographs.util import load_spectrograph

# Metadata of a synthetic night of MAAT data, modeled on the commissioning
# data of 2026-12-03.  The columns are: the frame name, the expected type
# (an empty string if the frame should not be typed), OBJECT, OBSMODE, GRISM,
# MASKNAME, CCDSUM (binning), EXPTIME, and the hours since 18 UT.
MAAT_FRAMES = [
    # Biases are typed whatever the mask
    ('bias1', 'bias', 'Bias', 'OsirisBias', 'R1000R', 'MAAT', '1,2', 0., 1.),
    ('bias2', 'bias', 'Bias', 'OsirisBias', 'R1000R', 'NOMASK', '1,2', 0., 1.1),
    # R1000B: a test sequence of Ne arcs and lamp flats, followed by the
    # calibration sequence
    ('b_tarc1', '', 'ArcLamp_Ne', 'OsirisCalibrationLamp', 'R1000B', 'MAAT', '1,2', 0.3, -3.),
    ('b_tarc2', '', 'ArcLamp_Ne', 'OsirisCalibrationLamp', 'R1000B', 'MAAT', '1,2', 1., -2.9),
    ('b_tflat', '', 'SpectralFlat', 'OsirisSpectralFlat', 'R1000B', 'MAAT', '1,2', 0.3, -2.8),
    # A manual test exposure; OBJECT does not match the lamps
    ('b_dark', '', 'ArcLamp_HgAr', 'OsirisDark', 'R1000B', 'MAAT', '1,2', 1., -2.7),
    ('b_sky1', '', 'SkyFlat', 'OsirisSkyFlat', 'R1000B', 'MAAT', '1,2', 6., -0.5),
    ('b_sky2', 'trace', 'SkyFlat', 'OsirisSkyFlat', 'R1000B', 'MAAT', '1,2', 14., -0.4),
    ('b_arc1', 'arc,tilt', 'ArcLamp_HgAr', 'OsirisCalibrationLamp', 'R1000B', 'MAAT', '1,2', 0.5,
     0.),
    ('b_arc2', 'arc,tilt', 'ArcLamp_Ne', 'OsirisCalibrationLamp', 'R1000B', 'MAAT', '1,2', 0.3,
     0.1),
    ('b_flat1', 'pixelflat', 'SpectralFlat', 'OsirisSpectralFlat', 'R1000B', 'MAAT', '1,2', 1.5,
     0.2),
    ('b_flat2', 'pixelflat', 'SpectralFlat', 'OsirisSpectralFlat', 'R1000B', 'MAAT', '1,2', 1.5,
     0.3),
    ('b_sci', 'science', 'IRAS01005+7910', 'OsirisLongSlitSpectroscopy', 'R1000B', 'MAAT',
     '1,2', 300., 2.),
    ('b_std', 'science', 'STD_BLUE', 'OsirisLongSlitSpectroscopy', 'R1000B', 'MAAT', '1,2', 40.,
     7.),
    ('b_dome1', 'illumflat', 'SpectralFlat', 'OsirisDomeFlat', 'R1000B', 'MAAT', '1,2', 10.,
     14.),
    ('b_dome2', 'illumflat', 'SpectralFlat', 'OsirisDomeFlat', 'R1000B', 'MAAT', '1,2', 10.,
     14.1),
    # R300B: lamp flats retaken with a shorter exposure time, and a morning
    # twilight sequence
    ('c_sci', 'science', 'SN2025wny', 'OsirisLongSlitSpectroscopy', 'R300B', 'MAAT', '1,2',
     1200., 3.),
    ('c_arc1', 'arc,tilt', 'ArcLamp_HgAr', 'OsirisCalibrationLamp', 'R300B', 'MAAT', '1,2', 0.15,
     3.3),
    ('c_arc2', 'arc,tilt', 'ArcLamp_Ne', 'OsirisCalibrationLamp', 'R300B', 'MAAT', '1,2', 0.1,
     3.31),
    ('c_flat1', '', 'SpectralFlat', 'OsirisSpectralFlat', 'R300B', 'MAAT', '1,2', 1.5, 3.32),
    ('c_flat2', 'pixelflat', 'SpectralFlat', 'OsirisSpectralFlat', 'R300B', 'MAAT', '1,2', 0.5,
     3.33),
    ('c_flat3', 'pixelflat', 'SpectralFlat', 'OsirisSpectralFlat', 'R300B', 'MAAT', '1,2', 0.5,
     3.34),
    ('c_sky1', '', 'SkyFlat', 'OsirisSkyFlat', 'R300B', 'MAAT', '1,2', 30., 13.),
    ('c_sky2', 'trace', 'SkyFlat', 'OsirisSkyFlat', 'R300B', 'MAAT', '1,2', 120., 13.1),
    ('c_sky3', '', 'SkyFlat', 'OsirisSkyFlat', 'R300B', 'MAAT', '1,2', 120., 13.2),
    ('c_sky4', '', 'SkyFlat', 'OsirisSkyFlat', 'R300B', 'MAAT', '1,2', 5., 13.3),
    ('c_dome', 'illumflat', 'SpectralFlat', 'OsirisDomeFlat', 'R300B', 'MAAT', '1,2', 3.5, 14.),
    # R1000R: two Xe arcs, and no twilight flats, so the dome flats are used
    # to trace the slits
    ('r_arc1', '', 'ArcLamp_Xe', 'OsirisCalibrationLamp', 'R1000R', 'MAAT', '1,2', 10., 0.5),
    ('r_arc2', 'arc,tilt', 'ArcLamp_Xe', 'OsirisCalibrationLamp', 'R1000R', 'MAAT', '1,2', 1.,
     0.6),
    ('r_flat', 'pixelflat', 'SpectralFlat', 'OsirisSpectralFlat', 'R1000R', 'MAAT', '1,2', 1.5,
     0.7),
    ('r_sci', 'science', 'ASTROMETRIC_TEST', 'OsirisLongSlitSpectroscopy', 'R1000R', 'MAAT',
     '1,2', 1., 6.),
    ('r_dome1', 'illumflat,trace', 'SpectralFlat', 'OsirisDomeFlat', 'R1000R', 'MAAT', '1,2',
     10., 14.2),
    ('r_dome2', 'illumflat,trace', 'SpectralFlat', 'OsirisDomeFlat', 'R1000R', 'MAAT', '1,2',
     10., 14.3),
    # Grismless acquisition images
    ('o_acq', 'science', 'J0035-0918', 'OsirisLongSlitSpectroscopy', 'OPEN', 'MAAT', '1,2', 10.,
     2.5),
    # An acquisition taken in the lamp-flat mode with the lamps off
    ('o_flatmode', '', 'J042528.23+431346.7', 'OsirisSpectralFlat', 'OPEN', 'MAAT', '1,2', 30.,
     4.),
    # Frames taken without the MAAT mask (other than biases) are not typed
    ('n_flat', '', 'ICMSpectralFlat', 'OsirisSpectralFlat', 'R1000B', 'LongSlits12.0Arcsec',
     '1,2', 2.5, 5.),
    ('n_std', '', 'Throughput', 'OsirisLongSlitSpectroscopy', 'R300B', 'LongSlits12.0Arcsec',
     '1,2', 20., 7.5),
    ('n_dark', '', '', 'OsirisDark', 'R1000R', 'MAAT', '2,2', 1., 1.5)
]


def _frame_table(frames):
    """
    Construct the metadata table of a list of synthetic frames.
    """
    names, _, target, idname, dispname, decker, binning, exptime, hours = map(list, zip(*frames))
    nframes = len(frames)
    return Table({
        'filename': [f'{name}.fits' for name in names], 'directory': ['.'] * nframes,
        'target': target, 'idname': idname, 'dispname': dispname, 'decker': decker,
        'binning': binning, 'exptime': np.array(exptime, dtype=float),
        'mjd': 61377.75 + np.array(hours) / 24., 'ra': np.full(nframes, 133.15),
        'dec': np.full(nframes, 24.68), 'airmass': np.ones(nframes, dtype=float)
    })


def test_maat_frame_types():
    spec = load_spectrograph('gtc_maat')
    fitstbl = PypeItMetaData(spec, spec.default_pypeit_par(), data=_frame_table(MAAT_FRAMES))
    fitstbl.get_frame_types(flag_unknown=True)
    for frame, frametype in zip(MAAT_FRAMES, fitstbl['frametype']):
        expected = 'None' if frame[1] == '' else frame[1]
        assert sorted(frametype.split(',')) == sorted(expected.split(',')), \
            f'MAAT frame {frame[0]} should be typed {expected}, not {frametype}'


def test_osiris_plus_frame_types():
    # OSIRIS+ frames are typed by OBJECT and exposure time, and all lamp flats
    # are used for all flat types
    frames = [
        ('arc', 'arc,tilt', 'ArcLamp_HgAr', 'OsirisCalibrationLamp', 'R2500R',
         'LongSlits0.6Arcsec', '2,2', 25.2, 0.),
        ('arc2', 'arc,tilt', 'ArcLamp_Ne', 'OsirisCalibrationLamp', 'R2500R',
         'LongSlits0.6Arcsec', '2,2', 1.5, 0.1),
        ('flat', 'pixelflat,illumflat,trace', 'SpectralFlat', 'OsirisSpectralFlat', 'R2500R',
         'LongSlits0.6Arcsec', '2,2', 19.2, 0.2),
        ('flat2', 'pixelflat,illumflat,trace', 'SpectralFlat', 'OsirisSpectralFlat', 'R2500R',
         'LongSlits0.6Arcsec', '2,2', 19.2, 0.3),
        ('std', 'standard', 'SPSTD_Ross640', 'OsirisLongSlitSpectroscopy', 'R2500R',
         'LongSlits2.5Arcsec', '2,2', 240., 1.),
        ('sci', 'science', 'AT2021biy', 'OsirisLongSlitSpectroscopy', 'R2500R',
         'LongSlits0.6Arcsec', '2,2', 600., 2.),
        ('bias', 'bias', 'BIAS', 'OsirisBias', 'OPEN', 'NOMASK', '2,2', 0., 3.),
        # Short acquisition images are only typed as standards (because of the
        # minimum exposure time of science frames)
        ('acq', 'standard', 'SPSTD_Ross640', 'OsirisLongSlitSpectroscopy', 'OPEN', 'NOMASK',
         '2,2', 0.5, 0.9),
        ('acq2', 'standard', 'AT2021biy', 'OsirisLongSlitSpectroscopy', 'OPEN', 'NOMASK', '2,2',
         10., 1.9)
    ]
    tbl = _frame_table(frames)
    # The standard is identified by its proximity to Ross 640
    for i in [4, 7]:
        tbl['ra'][i], tbl['dec'][i] = 247.0704, 36.7709
    spec = load_spectrograph('gtc_osiris_plus')
    fitstbl = PypeItMetaData(spec, spec.default_pypeit_par(), data=tbl)
    fitstbl.get_frame_types(flag_unknown=True)
    for frame, frametype in zip(frames, fitstbl['frametype']):
        assert sorted(frametype.split(',')) == sorted(frame[1].split(',')), \
            f'OSIRIS+ frame {frame[0]} should be typed {frame[1]}, not {frametype}'


def test_vet_assigned_ftypes_standard_only():
    # The base Spectrograph.vet_assigned_ftypes only resolves frames assigned
    # both the science and standard types; a frame assigned only the standard
    # type keeps it, even when another frame is found to be a standard star
    frames = [
        ('std', 'standard', 'SPSTD_Ross640', 'OsirisLongSlitSpectroscopy', 'R2500R',
         'LongSlits2.5Arcsec', '2,2', 240., 1.),
        ('sci', 'science', 'AT2021biy', 'OsirisLongSlitSpectroscopy', 'R2500R',
         'LongSlits0.6Arcsec', '2,2', 200., 2.),
        ('acq', 'standard', 'AT2021biy', 'OsirisLongSlitSpectroscopy', 'OPEN', 'NOMASK', '2,2',
         10., 1.9)
    ]
    tbl = _frame_table(frames)
    tbl['ra'][0], tbl['dec'][0] = 247.0704, 36.7709
    spec = load_spectrograph('gtc_osiris_plus')
    fitstbl = PypeItMetaData(spec, spec.default_pypeit_par(), data=tbl)
    bitmask = fitstbl.type_bitmask
    type_bits = np.zeros(len(fitstbl), dtype=bitmask.minimum_dtype())
    type_bits[:2] = bitmask.turn_on(type_bits[:2], flag=['science', 'standard'])
    type_bits[2] = bitmask.turn_on(type_bits[2], flag='standard')
    spec.vet_assigned_ftypes(type_bits, fitstbl)
    for frame, bits in zip(frames, type_bits):
        frametype = ','.join(bitmask.flagged_bits(bits))
        assert frametype == frame[1], \
            f'Frame {frame[0]} should be typed {frame[1]} after vetting, not {frametype}'


def test_gtc_detectors_do_not_mask_low_counts():
    # Processed pixels with low (e.g., negative) counts are valid measurements
    # of a faint sky, and must not be flagged MINCOUNTS
    for name, ndet in [('gtc_osiris', 2), ('gtc_osiris_plus', 1), ('gtc_maat', 1)]:
        spec = load_spectrograph(name)
        for det in range(1, ndet + 1):
            assert spec.get_detector_par(det).mincounts == -1e10, \
                f'{name} detector {det} should not mask pixels with low counts'
