"""
Display of the spec2d files; see ``pypeit_show_2dspec``.

The spec2d file (and its spec1d file, if present) is read to construct the
images, cut levels, slit edges, and object traces to show.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from ginga.gw import Widgets

from pypeit import log
from pypeit import PypeItError, PypeItDataModelError, PypeItBitMaskError
from pypeit import __version__
from pypeit import io
from pypeit import specobjs
from pypeit import spec2dobj
from pypeit.display import display
from pypeit.display.viewer.panel import PypeItView
from pypeit.display.viewer.shell import wrap_shell
from pypeit.display.viewer.slits import SlitTable
from pypeit.display.viewer.state import Overlay, ViewState
from pypeit.display.viewer.state import channel_suffix, display_view, show_channel
from pypeit.images.detector_container import DetectorContainer


#: Names of the channels shown for each detector, in order; the index is the
#: channel number used by the ``--channels`` option of ``pypeit_show_2dspec``.
CHANNEL_NAMES = ['sciimg', 'skysub', 'sky_resid', 'resid']


@dataclass
class ChannelImage:
    """
    An image to show in one ginga channel.

    Attributes
    ----------
    name : :obj:`str`
        Channel name.
    image : :class:`numpy.ndarray`
        Image to show.
    cuts : :obj:`tuple`, optional
        Lower and upper cut levels.
    show_traces : :obj:`bool`
        Overplot the object traces in this channel.
    show_slits : :obj:`bool`
        Overplot the slit edges in this channel.
    key : :obj:`int`, :obj:`str`
        Index of the channel in :data:`CHANNEL_NAMES`, or ``'mask'`` for the
        mask channel.
    """
    name: str
    image: np.ndarray
    cuts: tuple = None
    show_traces: bool = True
    show_slits: bool = True
    key: object = None


@dataclass
class Spec2DDisplay:
    """
    Everything needed to display one detector of a spec2d file.

    Attributes
    ----------
    file : :class:`pathlib.Path`
        The spec2d file.
    detname : :obj:`str`
        Name of the detector or mosaic shown.
    detnames : :obj:`list`
        Names of all detectors/mosaics in the file.
    pyp_spec : :obj:`str`
        PypeIt name of the spectrograph, if available.
    waveimg : :class:`numpy.ndarray`
        Wavelength image, if available.
    rms_img : :class:`numpy.ndarray`
        Image with the RMS of the wavelength solution of the slit that each
        pixel falls in (see :func:`wave_rms_image`), shown with the wavelength
        in the cursor readout.  None if not requested or not available.
    channels : :obj:`list`
        :class:`ChannelImage` objects for each channel to show.  Other
        channels can be constructed using :meth:`make_channel`.
    left, right : :class:`numpy.ndarray`
        Left and right edges of the selected slits, shape
        :math:`(N_{\\rm spec}, N_{\\rm slit})`.  None if not available.
    slit_ids : :class:`numpy.ndarray`
        Slit or order IDs of the selected slits.
    maskdef_ids : :class:`numpy.ndarray`
        Slit-mask IDs of the selected slits.
    traces : :class:`numpy.ndarray`
        Spatial positions of the object traces for this detector, shape
        :math:`(N_{\\rm spec}, N_{\\rm obj})`.  None if there are none.
    trace_names : :class:`numpy.ndarray`
        Names of the traced objects.
    maskdef_extract : :class:`numpy.ndarray`
        Flags for objects extracted using the slit-mask design.
    manual_extract : :class:`numpy.ndarray`
        Flags for manually extracted objects.
    prefix : :obj:`str`
        Prefix for the channel names.
    suffix : :obj:`str`
        Suffix for the channel names; see :meth:`set_suffix`.
    id_name : :obj:`str`
        What the slit IDs are: ``'Order'`` for echelle data, ``'Slit'``
        otherwise.
    removetrace : :obj:`bool`
        Do not overplot the object traces in the skysub, sky_resid, and resid
        channels.
    showmask : :obj:`list`
        Mask flags used to construct the mask channel; see
        :func:`load_spec2d_display`.
    sciimg, skymodel, objmodel, ivarmodel : :class:`numpy.ndarray`
        The science image, sky and object models, and the inverse variance of
        the model, used to construct the channel images.
    img_gpm, model_gpm : :class:`numpy.ndarray`
        Good-pixel masks for the science and model images.
    bpmmask : :class:`~pypeit.images.imagebitmask.ImageBitMaskArray`
        Bit mask of the science image.  Can also be a :class:`numpy.ndarray`.
    """
    file: Path
    detname: str
    detnames: list
    pyp_spec: str = None
    waveimg: np.ndarray = None
    rms_img: np.ndarray = None
    channels: list = field(default_factory=list)
    left: np.ndarray = None
    right: np.ndarray = None
    slit_ids: np.ndarray = None
    maskdef_ids: np.ndarray = None
    traces: np.ndarray = None
    trace_names: np.ndarray = None
    maskdef_extract: np.ndarray = None
    manual_extract: np.ndarray = None
    prefix: str = ''
    suffix: str = ''
    id_name: str = 'Slit'
    removetrace: bool = False
    showmask: list = None
    sciimg: np.ndarray = None
    skymodel: np.ndarray = None
    objmodel: np.ndarray = None
    ivarmodel: np.ndarray = None
    img_gpm: np.ndarray = None
    model_gpm: np.ndarray = None
    bpmmask: object = None

    def channel_name(self, key):
        """
        Return the name of a channel.

        Parameters
        ----------
        key : :obj:`int`, :obj:`str`
            Index of the channel in :data:`CHANNEL_NAMES`, or ``'mask'``.

        Returns
        -------
        :obj:`str`
            Channel name.
        """
        if key == 'mask':
            return f'{self.prefix}MASK{self.suffix}'
        return f'{self.prefix}{CHANNEL_NAMES[key]}-{self.detname}{self.suffix}'

    def set_suffix(self, suffix):
        """
        Set the suffix of the channel names, e.g. to avoid replacing channels
        that show another file.

        Parameters
        ----------
        suffix : :obj:`str`
            The suffix, e.g. ``' (2)'``.
        """
        self.suffix = suffix
        for chan in self.channels:
            chan.name = self.channel_name(chan.key)

    def make_channel(self, key):
        """
        Construct the image for a channel.

        Parameters
        ----------
        key : :obj:`int`, :obj:`str`
            Index of the channel in :data:`CHANNEL_NAMES`, or ``'mask'`` for
            the mask channel.

        Returns
        -------
        :class:`ChannelImage`
            The channel image, or None if the data needed are not available.
        """
        name = self.channel_name(key)
        if key == 'mask':
            if self.bpmmask is None:
                return None
            if isinstance(self.bpmmask, np.ndarray):
                _mask = self.bpmmask
            else:
                _mask = (
                    self.bpmmask.mask if self.showmask is None or len(self.showmask) == 0
                    else self.bpmmask.flagged(flag=self.showmask)
                )
            return ChannelImage(
                name=name, image=_mask, show_traces=False, show_slits=False, key=key
            )
        if key == 0:
            # SCIIMG
            return ChannelImage(
                name=name, image=self.sciimg, cuts=_cuts(self.sciimg, self.img_gpm), key=key
            )
        if key == 1 and self.skymodel is not None:
            # SKYSUB
            image = (self.sciimg - self.skymodel) * self.model_gpm.astype(float)
            return ChannelImage(
                name=name, image=image, cuts=_cuts(image, self.model_gpm),
                show_traces=not self.removetrace, key=key
            )
        if key == 2 and self.skymodel is not None:
            # SKYRESIDS
            image = (
                (self.sciimg - self.skymodel) * np.sqrt(self.ivarmodel)
                * self.model_gpm.astype(float)
            )
            return ChannelImage(
                name=name, image=image, cuts=(-5.0, 5.0), show_traces=not self.removetrace, key=key
            )
        if key == 3 and self.objmodel is not None:
            # RESIDS: full model residual map
            image = (
                (self.sciimg - self.skymodel - self.objmodel) * np.sqrt(self.ivarmodel)
                * self.img_gpm.astype(float)
            )
            return ChannelImage(
                name=name, image=image, cuts=(-5.0, 5.0), show_traces=not self.removetrace, key=key
            )
        return None


def wave_rms_image(slits, wavesol, flexure=None):
    """
    Construct an image with the RMS of the wavelength solution of each slit.

    Each wavelength solution has a single RMS, measured in pixels, so every
    pixel in a given slit (or echelle order) is assigned the same value.

    Parameters
    ----------
    slits : :class:`~pypeit.slittrace.SlitTraceSet`
        Slit traces used to associate each pixel with a slit.
    wavesol : :class:`astropy.table.Table`
        Wavelength-calibration diagnostics table, as constructed by
        :func:`~pypeit.wavecalib.WaveCalib.wave_diagnostics`.  Can be None.
    flexure : :obj:`float`, optional
        Spatial flexure shift, in pixels, applied to the slit edges.

    Returns
    -------
    :class:`numpy.ndarray`
        Image with the RMS, in pixels, of the wavelength solution for the slit
        that each pixel falls in.  Pixels that are not in an unmasked slit, or
        that are in a slit without a wavelength solution, are set to 0.  None
        is returned if the diagnostics table is unavailable.
    """
    if wavesol is None or any(c not in wavesol.colnames for c in ['SpatOrderID', 'RMS']):
        return None

    # RMS for each slit, matched by spatial/order ID; 0 means no solution
    wave_id = np.asarray(wavesol['SpatOrderID'])
    wave_rms = np.asarray(wavesol['RMS'], dtype=float)
    slit_rms = np.zeros(slits.nslits, dtype=float)
    for i, slitord_id in enumerate(slits.slitord_id):
        indx = np.where(wave_id == slitord_id)[0]
        if indx.size > 0:
            slit_rms[i] = wave_rms[indx[0]]

    # Pixels outside of all (unmasked) slits have an index of -1
    slitidx_img = slits.slit_img(flexure=flexure, use_spatial=False)
    return np.where(slitidx_img >= 0, slit_rms[slitidx_img], 0.)


def get_detnames(file):
    """
    Return the names of the detectors/mosaics in a spec2d file.

    Parameters
    ----------
    file : :obj:`str`, :class:`pathlib.Path`
        spec2d file.

    Returns
    -------
    :obj:`list`
        Detector/mosaic names (e.g., ``['DET01', 'MSC02']``).
    """
    return fits.getval(file, 'HIERARCH ALLSPEC2D_DETS').split(',')


def parse_detname(file, det=None):
    """
    Return the name of a detector in a spec2d file.

    Parameters
    ----------
    file : :obj:`str`, :class:`pathlib.Path`
        spec2d file.
    det : :obj:`str`, :obj:`int`, optional
        Detector name (e.g., ``'DET01'`` or ``'MSC01'``) or number.  If None,
        use the first detector in the file.  If a number, the name is
        constructed assuming the reduction is for a single detector.

    Returns
    -------
    :obj:`str`
        Detector name.
    """
    if det is None:
        return get_detnames(file)[0]
    try:
        _det = int(det)
    except (TypeError, ValueError):
        return str(det)
    return DetectorContainer.get_name(_det)


def read_spec1d_traces(file, detname):
    """
    Read the object traces for one detector from a spec1d file.

    Only the traces and the few header keywords needed for display are read,
    which is much faster than reading the full
    :class:`~pypeit.specobjs.SpecObjs` object for files with many objects
    (e.g., fiber-fed IFUs).

    Parameters
    ----------
    file : :obj:`str`, :class:`pathlib.Path`
        spec1d file.
    detname : :obj:`str`
        Name of the detector or mosaic.

    Returns
    -------
    :obj:`tuple`
        Four objects: the traces, shape :math:`(N_{\\rm spec}, N_{\\rm obj})`,
        the object names, and the flags for objects extracted using the
        slit-mask design and manually extracted objects.  All are None if
        there are no objects for this detector.
    """
    traces, names, maskdef_extract, manual_extract = [], [], [], []
    with io.fits_open(file) as hdu:
        for h in hdu[1:]:
            hdr = h.header
            if hdr.get('DMODCLS') != 'SpecObj' or hdr.get('DET') != detname:
                continue
            traces.append(h.data['TRACE_SPAT'])
            name = hdr.get('NAME', h.name)
            objname = hdr.get('MASKDEF_OBJNAME')
            names.append(f'{name}     OBJNAME:{objname}' if objname is not None else name)
            maskdef_extract.append(hdr.get('MASKDEF_EXTRACT') is True)
            manual_extract.append(hdr.get('HAND_EXTRACT_FLAG') is True)
    if len(traces) == 0:
        return None, None, None, None
    return (
        np.column_stack(traces), np.array(names), np.array(maskdef_extract),
        np.array(manual_extract)
    )


def _cuts(image, gpm, lower=1.0, upper=4.0):
    """
    Cut levels from sigma-clipped statistics of the good pixels.
    """
    if not np.any(gpm):
        return None
    mean, med, sigma = sigma_clipped_stats(image[gpm], sigma_lower=5.0, sigma_upper=5.0)
    return (mean - lower*sigma, mean + upper*sigma)


def _old_datamodel_message(file, chk_version):
    """
    Error/warning message for a file with an incompatible datamodel.
    """
    try:
        # Try to get the pypeit version used to write this file
        file_pypeit_version = fits.getval(file, 'VERSPYP', 0)
    except KeyError:
        file_pypeit_version = '*unknown*'
    if chk_version:
        addendum = (
            'To allow the script to attempt to read the data anyway, use the '
            '--try_old command-line option.  This will first try to simply '
            'ignore the version number.  If the datamodels are incompatible '
            '(e.g., the new datamodel contains components not in a previous '
            'version), this may not be enough and the script will continue by '
            'trying to parse only the components necessary for use by this '
            'script. In either case, BEWARE that the displayed data may be in '
            'error!'
        )
    else:
        addendum = (
            'The datamodels are sufficiently different that the script will now '
            'try to parse only the components necessary for use by this '
            'script.  BEWARE that the displayed data may be in error!'
        )
    return (
        f'Your installed version of PypeIt ({__version__}) cannot be used to parse '
        f'{file}, which was reduced using version {file_pypeit_version}.  You '
        'are strongly encouraged to re-reduce your data using this (or, better yet, '
        'the most recent) version of PypeIt.  '
        + addendum
    )


def _read_old_datamodel(file, detname):
    """
    Read the components needed for display directly from the FITS extensions.

    Returns the images, the image and model good-pixel masks, the bitmask
    image, the wavelength image, and the slit data (edges, mask, spat_id,
    maskdef_id, slit/order IDs, and the pypeline).
    """
    slit_left = slit_right = slit_mask = slit_spat_id = slit_mask_id = slit_slid_IDs = None
    pypeline = None
    with io.fits_open(file) as hdu:
        names = [h.name for h in hdu]
        if not any([detname in n for n in names]):
            raise PypeItError(f'Provided file has no extensions including {detname}.')
        for ext in ['SCIIMG', 'SKYMODEL', 'OBJMODEL', 'IVARMODEL']:
            if f'{detname}-{ext}' not in names:
                raise PypeItError(f'{file} missing extension {detname}-{ext}.')

        sciimg = hdu[f'{detname}-SCIIMG'].data
        skymodel = hdu[f'{detname}-SKYMODEL'].data
        objmodel = hdu[f'{detname}-OBJMODEL'].data
        ivarmodel = hdu[f'{detname}-IVARMODEL'].data
        _ext = f'{detname}-BPMMASK'
        bpmmask = None if _ext not in names else hdu[_ext].data
        _ext = f'{detname}-WAVEIMG'
        waveimg = None if _ext not in names else hdu[_ext].data

        img_gpm = np.ones(sciimg.shape, dtype=bool) if bpmmask is None else bpmmask == 0

        _ext = f'{detname}-SLITS'
        if _ext not in names:
            log.warning(f'{file} missing extension {_ext}; cannot show slit edges.')
        else:
            data = hdu[_ext].data
            columns = hdu[_ext].columns.names
            slit_spat_id = None if 'spat_id' not in columns else data['spat_id']
            slit_left = (
                data['left_tweak'].T if 'left_tweak' in columns
                else (None if 'left_init' not in columns else data['left_init'].T)
            )
            slit_right = (
                data['right_tweak'].T if 'right_tweak' in columns
                else (None if 'right_init' not in columns else data['right_init'].T)
            )
            slit_mask = None if 'mask' not in columns else data['mask']
            slit_mask_id = None if 'maskdef_id' not in columns else data['maskdef_id']
            hdr = hdu[f'{detname}-SCIIMG'].header
            if 'SCI_SPAT_FLEXURE' in hdr and slit_left is not None and slit_right is not None:
                sci_spat_flexure = float(hdr['SCI_SPAT_FLEXURE'])
                slit_left = slit_left + sci_spat_flexure
                slit_right = slit_right + sci_spat_flexure
                log.info(f'Offseting slits by {sci_spat_flexure} pixels.')
            # The pypeline is recorded with the slits
            slits_hdr = hdu[_ext].header
            pypeline = slits_hdr['PYPELINE'] if 'PYPELINE' in slits_hdr else hdr.get('PYPELINE')
            if pypeline in ['MultiSlit', 'SlicerIFU', 'Fiber']:
                slit_slid_IDs = slit_spat_id
            elif pypeline == 'Echelle':
                slit_slid_IDs = None if 'ech_order' not in columns else data['ech_order']

    return (
        sciimg, skymodel, objmodel, ivarmodel, img_gpm, img_gpm.copy(), bpmmask, waveimg,
        (slit_left, slit_right, slit_mask, slit_spat_id, slit_mask_id, slit_slid_IDs, pypeline)
    )


def load_spec2d_display(
    file, det=None, channels=None, prefix='', showmask=None, removetrace=False,
    ignore_extract_mask=False, spat_id=None, maskID=None, try_old=False, show_wave_rms=False
):
    """
    Read a spec2d file and construct what is needed to display one detector.

    Parameters
    ----------
    file : :obj:`str`, :class:`pathlib.Path`
        spec2d file.  The spec1d file, if it exists, is found by replacing
        ``spec2d`` with ``spec1d`` in the file name.
    det : :obj:`str`, :obj:`int`, optional
        Detector to show; see :func:`parse_detname`.
    channels : array-like, optional
        Indices of the channels to show; see :data:`CHANNEL_NAMES`.  If None,
        show all channels.
    prefix : :obj:`str`, optional
        Prefix for the channel names.
    showmask : :obj:`list`, optional
        If not None, include a channel with the mask.  If an empty list, the
        mask bit values are shown; otherwise the image flags the pixels with
        any of the listed mask flags.
    removetrace : :obj:`bool`, optional
        Do not overplot the object traces in the skysub, sky_resid, and resid
        channels.
    ignore_extract_mask : :obj:`bool`, optional
        Ignore the extraction mask when constructing the model images.
    spat_id : :obj:`int`, optional
        Only show the slit with this spatial ID.
    maskID : :obj:`int`, optional
        Only show the slit with this slit-mask ID.
    try_old : :obj:`bool`, optional
        Attempt to read files written with an older datamodel.
    show_wave_rms : :obj:`bool`, optional
        Construct the image with the RMS of the wavelength solution of each
        slit (see :func:`wave_rms_image`), shown with the wavelength in the
        cursor readout.

    Returns
    -------
    :class:`Spec2DDisplay`
        The images and overlays to display.
    """
    _file = Path(file).absolute()
    detname = parse_detname(_file, det=det)
    detnames = get_detnames(_file)
    chk_version = not try_old
    show_channels = (
        list(range(len(CHANNEL_NAMES))) if channels is None else [int(c) for c in channels]
    )
    try:
        pyp_spec = fits.getval(_file, 'PYP_SPEC', 0)
    except (KeyError, OSError):
        pyp_spec = None

    # Try to read the Spec2DObj using the current datamodel, but allowing
    # for the datamodel version to be different
    # NOTE: Without version checking, files with an older datamodel can fail
    # to parse in other ways; they are then read component by component below.
    errors = (
        (PypeItDataModelError, PypeItBitMaskError) if chk_version
        else (PypeItDataModelError, PypeItBitMaskError, TypeError, ValueError, KeyError)
    )
    try:
        spec2DObj = spec2dobj.Spec2DObj.from_file(_file, detname, chk_version=chk_version)
    except errors:
        message = _old_datamodel_message(_file, chk_version)
        if chk_version:
            raise PypeItError(message)
        log.warning(message)
        spec2DObj = None

    spec1d_file = None
    if spec2DObj is None:
        sciimg, skymodel, objmodel, ivarmodel, img_gpm, model_gpm, bpmmask, waveimg, slits = (
            _read_old_datamodel(_file, detname)
        )
        slit_left, slit_right, slit_mask, slit_spat_id, slit_mask_id, slit_slid_IDs, pypeline = (
            slits
        )
        rms_img = None
        if show_wave_rms:
            log.warning(
                'Cannot show the wavelength RMS when the spec2d file cannot be '
                'parsed directly.'
            )
        # Ignore any spec1d file
    else:
        # Use the parsed SpecObjs object
        sciimg = spec2DObj.sciimg
        skymodel = spec2DObj.skymodel
        objmodel = spec2DObj.objmodel
        ivarmodel = spec2DObj.ivarmodel
        bpmmask = spec2DObj.bpmmask
        waveimg = spec2DObj.waveimg
        # RMS of the wavelength solution in each slit, shown with the wavelength
        rms_img = None
        if show_wave_rms and waveimg is not None:
            rms_img = wave_rms_image(
                spec2DObj.slits, spec2DObj.wavesol, flexure=spec2DObj.sci_spat_flexure
            )
            if rms_img is None:
                log.warning(
                    f'{_file} does not include the wavelength-calibration '
                    'diagnostics; cannot show the wavelength RMS.'
                )

        img_gpm = spec2DObj.select_flag(invert=True)
        if not np.any(img_gpm):
            log.warning('The full science image is masked!')

        model_gpm = img_gpm.copy()
        if ignore_extract_mask:
            model_gpm |= spec2DObj.select_flag(flag='EXTRACT')

        if spec2DObj.sci_spat_flexure is not None:
            log.info(f'Offseting slits by {spec2DObj.sci_spat_flexure}')
        slit_left, slit_right, slit_mask = spec2DObj.slits.select_edges(
            flexure=spec2DObj.sci_spat_flexure
        )
        slit_spat_id = spec2DObj.slits.spat_id
        slit_mask_id = spec2DObj.slits.maskdef_id
        slit_slid_IDs = spec2DObj.slits.slitord_id
        pypeline = spec2DObj.slits.pypeline

        # Object traces from spec1d file
        spec1d_file = _file.with_name(_file.name.replace('spec2d', 'spec1d'))
        if spec1d_file.suffix == '.gz':
            spec1d_file = spec1d_file.with_suffix('')
        if not spec1d_file.is_file():
            log.warning(
                f'Could not find spec1d file: {spec1d_file}\n'
                'No objects were extracted.'
            )
            spec1d_file = None

    out = Spec2DDisplay(
        file=_file, detname=detname, detnames=detnames, pyp_spec=pyp_spec, waveimg=waveimg,
        rms_img=rms_img, prefix=prefix, removetrace=removetrace,
        id_name='Order' if pypeline == 'Echelle' else 'Slit', showmask=showmask, sciimg=sciimg,
        skymodel=skymodel, objmodel=objmodel, ivarmodel=ivarmodel, img_gpm=img_gpm,
        model_gpm=model_gpm, bpmmask=bpmmask
    )

    # Select the slits to show
    if slit_mask is not None and slit_left is not None and slit_right is not None:
        # TODO: This may be too restrictive, i.e. ignore BADFLTCALIB??
        slit_gpm = slit_mask == 0
        if slit_spat_id is not None and spat_id is not None:
            slit_gpm &= slit_spat_id == spat_id
        # TODO: Should this be 'elif'?  Why not just 'if'?  I.e., are
        # spat_id and maskdef_id mutually exclusive?
        elif slit_mask_id is not None and maskID is not None:
            slit_gpm &= slit_mask_id == maskID
        out.left = slit_left[:, slit_gpm]
        out.right = slit_right[:, slit_gpm]
        out.slit_ids = None if slit_slid_IDs is None else slit_slid_IDs[slit_gpm]
        out.maskdef_ids = None if slit_mask_id is None else slit_mask_id[slit_gpm]

    # Object traces for this detector
    if spec1d_file is not None:
        try:
            out.traces, out.trace_names, out.maskdef_extract, out.manual_extract = (
                read_spec1d_traces(spec1d_file, detname)
            )
        except (KeyError, ValueError, TypeError):
            # Fall back to reading the full SpecObjs object
            sobjs = specobjs.SpecObjs.from_fitsfile(spec1d_file, chk_version=False)
            in_det = np.where(sobjs.DET == detname)[0]
            if len(in_det) > 0:
                out.traces = np.column_stack([sobjs[k]['TRACE_SPAT'] for k in in_det])
                names = []
                for k in in_det:
                    objname = sobjs[k].MASKDEF_OBJNAME
                    names.append(
                        f'{sobjs[k].NAME}     OBJNAME:{objname}' if objname is not None
                        else sobjs[k].NAME
                    )
                out.trace_names = np.array(names)
                out.maskdef_extract = np.array([sobjs[k].MASKDEF_EXTRACT is True for k in in_det])
                out.manual_extract = np.array([sobjs[k].hand_extract_flag is True for k in in_det])
        if out.traces is None:
            log.warning('spec1d file found, but no objects were extracted for this detector.')

    # The channels to show
    for key in (['mask'] if showmask is not None else []) + show_channels:
        chan = out.make_channel(key)
        if chan is not None:
            out.channels.append(chan)
    return out


def show_2dspec(fv, args, job):
    """
    Show the images in a spec2d file, with the slit edges and object traces.

    Handler for ``pypeit_show_2dspec``; see
    :class:`~pypeit.scripts.show_2dspec.Show2DSpec` for the arguments.  The
    display is controlled by the ``Spec2dView`` plugin.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : :class:`argparse.Namespace`
        Arguments parsed by ``pypeit_show_2dspec``.
    job : :class:`~pypeit.display.viewer.jobs.RemoteJob`
        The job running the command.
    """
    channels = (
        None if args.channels is None else [int(item) for item in str(args.channels).split(',')]
    )
    data = load_spec2d_display(
        args.file, det=args.det, channels=channels, prefix=args.prefix, showmask=args.showmask,
        removetrace=args.removetrace, ignore_extract_mask=args.ignore_extract_mask,
        spat_id=args.spat_id, maskID=args.maskID, try_old=args.try_old,
        show_wave_rms=args.show_wave_rms
    )
    job.check_cancel()

    # The mask channel goes last, so that the Spec2dView plugin is on an
    # image channel
    data.channels.sort(key=lambda chan: chan.key == 'mask')
    state = spec2d_state(args, data)
    names = [chan.name for chan in data.channels]
    state.suffix = fv.gui_call(channel_suffix, fv, args, 'show_2dspec', state.path, names)
    # The view plugin adds channels with the same suffix
    data.set_suffix(state.suffix)
    channels = [
        dict(chname=name, image=chan.image, cuts=chan.cuts, overlays=spec2d_overlays(chan))
        for name, chan in zip(names, data.channels)
    ]
    display_view(fv, job, state, channels, plugin_name='Spec2dView')


def spec2d_state(args, data):
    """
    Construct the display state of a spec2d file.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Arguments of ``pypeit_show_2dspec``.
    data : :class:`Spec2DDisplay`
        The data to show.

    Returns
    -------
    :class:`ViewState`
        The display state, without channels.
    """
    state = ViewState('show_2dspec', args, data.file)
    state.data = data
    state.waveimg = data.waveimg
    state.rms_img = data.rms_img
    state.options = dict(detname=data.detname, detectors=data.detnames)
    if data.left is not None:
        state.overlays.append(
            Overlay(
                'Slit edges', 'pypeit_slits', display.show_slits, left=data.left, right=data.right,
                slit_ids=data.slit_ids, maskdef_ids=data.maskdef_ids
            )
        )
        if data.left.shape[1] > 0:
            state.slits = SlitTable(
                data.left, data.right, slit_ids=data.slit_ids, maskdef_ids=data.maskdef_ids,
                id_name=data.id_name
            )
    if data.traces is not None:
        state.overlays.append(
            Overlay(
                'Object traces', 'pypeit_traces', display.show_trace, trace=data.traces,
                trc_name=data.trace_names, maskdef_extr=data.maskdef_extract,
                manual_extr=data.manual_extract
            )
        )
    return state


def spec2d_overlays(chan):
    """
    Return the names of the overlays drawn on a channel of a spec2d display.

    Parameters
    ----------
    chan : :class:`ChannelImage`
        The channel.

    Returns
    -------
    :obj:`list`
        The overlay names.
    """
    return (
        (['Slit edges'] if chan.show_slits else [])
        + (['Object traces'] if chan.show_traces else [])
    )


class Spec2dView(PypeItView):
    """
    Controls the display of a spec2d file made by ``pypeit_show_2dspec``.

    The display has up to five channels for one detector or mosaic: the
    processed science image (``sciimg``), the sky-subtracted image
    (``skysub``), the sky residuals (``sky_resid``), the full residuals after
    removing the objects too (``resid``), and optionally the mask bits
    (``MASK``).  The channels are locked together in pan and zoom.  The
    cursor readout shows the wavelength (and, optionally, the RMS of the
    wavelength solution) at the cursor.

    **Overlays**: the slit edges (green left, magenta right) with the slit
    IDs (aquamarine) and the slit-mask IDs (cyan), and the extracted object
    traces and names (orange; yellow for objects extracted at their
    slit-mask positions and light blue for manual extractions).  For files
    with many traces (e.g., fiber-fed IFUs), the traces are drawn only when
    the view is zoomed in enough to distinguish them; hover over a trace to
    see its name.

    **Channels**: add or remove each channel; the channel that holds this
    panel cannot be removed.

    **Options**, equivalent to the ``pypeit_show_2dspec`` options:

    - **Detector** (``--det``): the detector or mosaic to show; changing it
      shows the new detector at once.
    - **Wavelength RMS** (``--show_wave_rms``): show the RMS of the
      wavelength solution of the slit under the cursor.
    - **Ignore extraction mask** (``--ignore_extract_mask``): ignore the
      extraction mask in the sky-subtracted images.
    """
    script = 'pypeit_show_2dspec'

    def build_extra(self, vbox):
        """
        Add the Channels frame.

        Parameters
        ----------
        vbox : ``ginga.gw.Widgets.VBox``
            Container for the frames.
        """
        data = self.state.data
        fr = Widgets.Frame('Channels')
        box = Widgets.VBox()
        self.w['channels'] = {}
        here = None if len(self.state.chnames) == 0 else self.state.chnames[0]
        for key, name in list(enumerate(CHANNEL_NAMES)) + [('mask', 'mask')]:
            cb = Widgets.CheckBox(name)
            chname = data.channel_name(key)
            cb.set_state(chname in self.state.chnames)
            if chname == here:
                cb.set_enabled(False)
                cb.set_tooltip('This panel is on this channel, so it cannot be removed')
            else:
                cb.set_tooltip(
                    'Show the mask bit values' if key == 'mask' else f'Show the {name} image'
                )
            cb.add_callback('activated', self.toggle_channel_cb, key)
            box.add_widget(cb, stretch=0)
            self.w['channels'][key] = cb
        fr.set_widget(box)
        vbox.add_widget(fr, stretch=0)

    def build_options(self, vbox):
        """
        Add the detector and image options.

        Parameters
        ----------
        vbox : ``ginga.gw.Widgets.VBox``
            Container for the widgets.

        Returns
        -------
        :obj:`bool`
            True, because options were added.
        """
        args = self.state.args
        detectors = self.state.options['detectors']
        hbox = Widgets.HBox()
        hbox.add_widget(Widgets.Label('Detector:'), stretch=0)
        combo = Widgets.ComboBox()
        for det in detectors:
            combo.append_text(det)
        combo.set_index(detectors.index(self.state.options['detname']))
        combo.add_callback('activated', lambda w, idx: self.show_cb())
        hbox.add_widget(combo, stretch=1)
        vbox.add_widget(hbox, stretch=0)
        self.w['det'] = combo

        for key, label, value, tip in (
            (
                'show_wave_rms', 'Wavelength RMS', args.show_wave_rms,
                'Show the RMS of the wavelength solution in the cursor readout'
            ),
            (
                'ignore_extract_mask', 'Ignore extraction mask', args.ignore_extract_mask,
                'Ignore the extraction mask in the sky-subtracted images'
            )
        ):
            cb = Widgets.CheckBox(label)
            cb.set_state(value)
            cb.set_tooltip(tip)
            vbox.add_widget(cb, stretch=0)
            self.w[key] = cb
        return True

    def options_args(self, args):
        """
        Return the arguments with the detector, channels and image options set.

        Parameters
        ----------
        args : :class:`argparse.Namespace`
            A copy of the current arguments.

        Returns
        -------
        :class:`argparse.Namespace`
            The arguments to re-run ``show_2dspec`` with.
        """
        args.det = self.state.options['detectors'][self.w['det'].get_index()]
        shown = [key for key, cb in self.w['channels'].items() if key != 'mask' and cb.get_state()]
        args.channels = (
            None if len(shown) == len(CHANNEL_NAMES) else ','.join(str(key) for key in shown)
        )
        if not self.w['channels']['mask'].get_state():
            args.showmask = None
        elif args.showmask is None:
            args.showmask = []
        args.show_wave_rms = self.w['show_wave_rms'].get_state()
        args.ignore_extract_mask = self.w['ignore_extract_mask'].get_state()
        return args

    def toggle_channel_cb(self, w, state, key):
        """
        Callback of the channel check boxes: add or remove one channel.

        The other channels are not changed.

        Parameters
        ----------
        w : ``ginga.gw.Widgets.CheckBox``
            The check box.
        state : :obj:`bool`
            True to add the channel.
        key : :obj:`int`, :obj:`str`
            Index of the channel in
            :data:`CHANNEL_NAMES`, or ``'mask'``.
        """
        data = self.state.data
        viewer = wrap_shell(self.fv)
        chname = data.channel_name(key)
        if not state:
            if chname in self.state.chnames:
                self.state.chnames.remove(chname)
            for overlay in self.state.overlays:
                if chname in overlay.chnames:
                    overlay.chnames.remove(chname)
            viewer.delete_channel(chname)
            return

        if key == 'mask' and data.showmask is None:
            data.showmask = []
        chan = data.make_channel(key)
        if chan is None:
            w.set_state(False)
            self.fv.show_error('The data needed to show this channel are not available.')
            return
        show_channel(
            viewer, self.state, chan.name, chan.image, cuts=chan.cuts,
            overlays=spec2d_overlays(chan)
        )
        if len(self.state.chnames) > 1:
            # Match the pan and zoom of the channels already shown
            viewer.set_wcs_match(self.state.chnames[0], chnames=self.state.chnames)
            viewer.fit_channels(chnames=[chan.name], fit=False)
        else:
            viewer.fit_channels(chnames=[chan.name])
        self.fv.change_channel(chan.name)

    def start(self):
        """
        Called when the plugin is started.
        """
        self.fv.add_callback('delete-channel', self.delete_channel_cb)

    def stop(self):
        """
        Called when the plugin is closed.
        """
        self.fv.remove_callback('delete-channel', self.delete_channel_cb)
        super().stop()

    def delete_channel_cb(self, fv, channel):
        """
        Callback when a channel is deleted (e.g., by closing its tab): update
        the channel check boxes.

        Parameters
        ----------
        fv : ``ginga.rv.Control.GingaShell``
            The ginga reference viewer shell.
        channel : ``ginga.rv.Channel.Channel``
            The deleted channel.
        """
        if self.state is None or channel.name not in self.state.chnames:
            return
        self.state.chnames.remove(channel.name)
        if not self.gui_up:
            return
        for key, cb in self.w['channels'].items():
            if self.state.data.channel_name(key) == channel.name:
                cb.set_state(False)
