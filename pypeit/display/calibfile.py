"""
Identify the calibration files that ``pypeit_show_calib`` can show.

This is used by both the script, to refuse other files before a viewer is
opened, and the PypeIt viewer.  It does not import the calibration classes,
which would slow down the script.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from pathlib import Path

from astropy.io import fits

from pypeit import PypeItError


def calib_class(calib_file):
    """
    Return the name of the class of the data in a calibration file.

    Calibrations with their own display (``EdgeTraceSet``, ``FlatImages``,
    and ``WaveTilts``) are identified by the ``DMODCLS`` keyword of any
    extension, because their files can start with the extensions of a nested
    data container (e.g., the ``TraceImage`` of an Edges file).  Other files
    are identified by the ``DMODCLS`` keyword of their first extension.

    Parameters
    ----------
    calib_file : :obj:`str`, :class:`pathlib.Path`
        The calibration file.

    Returns
    -------
    :obj:`str`
        The class name (e.g., ``'ArcImage'`` or ``'EdgeTraceSet'``), or None
        if not available.
    """
    with fits.open(calib_file) as hdu:
        if len(hdu) < 2:
            return None
        first = hdu[1].header.get('DMODCLS')
        for h in hdu[1:]:
            clsname = h.header.get('DMODCLS')
            if clsname in ['EdgeTraceSet', 'FlatImages', 'WaveTilts']:
                return clsname
        return first


def single_image_class(calib_file):
    """
    Return the name of the class of a single-image calibration file.

    The single-image calibrations are the subclasses of
    :class:`~pypeit.images.pypeitimage.PypeItCalibrationImage` in
    :mod:`pypeit.images.buildimage`, and
    :class:`~pypeit.alignframe.Alignments`.

    Parameters
    ----------
    calib_file : :obj:`str`, :class:`pathlib.Path`
        The calibration file.

    Returns
    -------
    :obj:`str`
        The class name; see :func:`calib_class`.

    Raises
    ------
    :class:`~pypeit.PypeItError`
        Raised if the file is not a single-image calibration, naming the
        script to use instead.
    """
    clsname = calib_class(calib_file)
    if clsname is None:
        raise PypeItError(
            f'{Path(calib_file).name} is not a PypeIt calibration file.  Use pypeit_view_fits.'
        )
    if clsname in [
        'ArcImage', 'AlignImage', 'BiasImage', 'DarkImage', 'TiltImage', 'ScatteredLightImage',
        'TraceImage', 'SkyRegions', 'Alignments'
    ]:
        return clsname
    script = {
        'EdgeTraceSet': 'pypeit_chk_edges', 'FlatImages': 'pypeit_chk_flats',
        'WaveTilts': 'pypeit_chk_tilts', 'ScatteredLight': 'pypeit_chk_scattlight',
        'WaveCalib': 'pypeit_chk_wavecalib', 'SlitTraceSet': 'pypeit_parse_slits',
        'Spec2DObj': 'pypeit_show_2dspec', 'SpecObj': 'pypeit_show_1dspec',
        'OneSpec': 'pypeit_show_1dspec'
    }.get(clsname, 'pypeit_view_fits')
    raise PypeItError(
        f'{Path(calib_file).name} contains {clsname} data; pypeit_show_calib only shows '
        f'single-image calibrations.  Use {script}.'
    )
