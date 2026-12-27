"""
Displays of the calibrations without a module of their own; see
``pypeit_show_calib``, ``pypeit_chk_alignments``, and
``pypeit_chk_scattlight``.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from pathlib import Path

from astropy.io import fits
from ginga.gw import Widgets

from pypeit import alignframe
from pypeit import log
from pypeit import PypeItError
from pypeit import scattlight
from pypeit import slittrace
from pypeit.display import calibfile
from pypeit.display import display
from pypeit.display.viewer.panel import PypeItView
from pypeit.display.viewer.slits import find_slits_file, read_slits, slit_overlay
from pypeit.display.viewer.state import Overlay, ViewState, display_view
from pypeit.images import buildimage
from pypeit.images.detector_container import DetectorContainer
from pypeit.images.mosaic import Mosaic


def read_calib_image(calib_file, det=None, chk_version=True):
    """
    Read a single-image calibration file, e.g. a Bias or Arc file.

    The class of the calibration is identified by
    :func:`~pypeit.display.calibfile.single_image_class`.  If the file cannot
    be parsed with the current datamodel and ``chk_version`` is False, its
    first image extension is read directly.

    The images of some mosaics (e.g., Bias files) are stored separately for
    each detector, in a 3D array.  Only one of the detectors is returned.

    Parameters
    ----------
    calib_file : :obj:`str`, :class:`pathlib.Path`
        The calibration file.
    det : :obj:`str`, :obj:`int`, optional
        Name (e.g., ``'DET02'``) or number of the detector to read, if the
        file has separate images for each detector; ignored otherwise.  If
        None, use the first one.
    chk_version : :obj:`bool`, optional
        Require the datamodel version of the file to match the current one.

    Returns
    -------
    :obj:`dict`
        Dictionary with the ``image``, the inverse variance (``ivar``) and
        mask bits (``mask``), which are None if not available, the
        calibration key and directory (``calib_key``, ``calib_dir``), which
        are None if unknown, and the names of the detectors with separate
        images (``detectors``, an empty list if there is only one image) and
        of the one read (``detname``, None if there is only one image).

    Raises
    ------
    :class:`~pypeit.PypeItError`
        Raised if the file is not a single-image calibration, naming the
        script to use instead, if it has no image, or if it does not have the
        requested detector.
    """
    clsname = calibfile.single_image_class(calib_file)
    cls = alignframe.Alignments if clsname == 'Alignments' else getattr(buildimage, clsname)
    ivar, mask, calib_key, calib_dir, names = None, None, None, None, None
    try:
        calib = cls.from_file(calib_file, chk_version=chk_version)
        image = calib.alignframe if clsname == 'Alignments' else calib.image
        if image is None:
            raise PypeItError(f'{calib_file} has no {clsname} image.')
    except (PypeItError, TypeError, ValueError, KeyError):
        # Files written by older versions of PypeIt can fail in several ways
        if chk_version:
            raise
        log.warning(f'Could not parse {calib_file} as a {clsname}; showing its first image.')
        with fits.open(calib_file) as hdu:
            images = [h.data for h in hdu if h.data is not None and h.data.ndim in (2, 3)]
        if len(images) == 0:
            raise PypeItError(f'{calib_file} has no image to show.')
        image = images[0]
    else:
        calib_key, calib_dir = calib.calib_key, calib.calib_dir
        if clsname != 'Alignments':
            ivar = calib.ivar
            mask = None if calib.fullmask is None else calib.fullmask.mask
            if isinstance(calib.detector, Mosaic):
                names = [detector.name for detector in calib.detector.detectors]

    detectors, detname = [], None
    if image.ndim == 3:
        # The images are in the same order as the detectors in the mosaic.  If
        # the detectors are unknown, number the images.
        detectors = (
            [str(i+1) for i in range(image.shape[0])]
            if names is None or len(names) != image.shape[0] else names
        )
        indx = detector_index(detectors, det=det)
        detname = detectors[indx]
        image = image[indx]
        ivar = None if ivar is None else ivar[indx]
        mask = None if mask is None else mask[indx]
    elif det is not None:
        log.warning(f'{Path(calib_file).name} has a single image; ignoring --det.')
    return dict(
        image=image, ivar=ivar, mask=mask, calib_key=calib_key, calib_dir=calib_dir,
        detectors=detectors, detname=detname
    )


def detector_index(detectors, det=None):
    """
    Return the index of a detector in a list of detector names.

    Parameters
    ----------
    detectors : :obj:`list`
        Detector names, e.g. ``['DET01', 'DET02']``.
    det : :obj:`str`, :obj:`int`, optional
        Detector name or number.  If None, use the first detector.

    Returns
    -------
    :obj:`int`
        The index in ``detectors``.

    Raises
    ------
    :class:`~pypeit.PypeItError`
        Raised if the detector is not in the list.
    """
    if det is None:
        return 0
    name = str(det)
    if name not in detectors and name.isdigit():
        name = DetectorContainer.get_name(int(name))
    if name not in detectors:
        raise PypeItError(
            f'Detector {det} not found.  The available detectors are: {", ".join(detectors)}.'
        )
    return detectors.index(name)


def show_calib(fv, args, job):
    """
    Show a calibration file.

    Handler for ``pypeit_show_calib``; see
    :class:`~pypeit.scripts.show_calib.ShowCalib` for the arguments.

    Only single-image calibration files (e.g. Bias, Arc, Dark, Tiltimg or
    Alignment) are shown; their display is controlled by the ``CalibView``
    plugin.  If the file has separate images for each detector of a mosaic,
    one detector is shown at a time.  Other files are refused; see
    :func:`~pypeit.display.calibfile.single_image_class`.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : :class:`argparse.Namespace`
        Arguments parsed by ``pypeit_show_calib``.
    job : :class:`~pypeit.display.viewer.jobs.RemoteJob`
        The job running the command.

    Raises
    ------
    :class:`~pypeit.PypeItError`
        Raised if the file is not a single-image calibration, naming the
        script to use instead.
    """
    chk_version = not args.try_old
    calib = read_calib_image(args.file, det=args.det, chk_version=chk_version)
    job.check_cancel()

    state = ViewState('show_calib', args, args.file)
    state.options = dict(detname=calib['detname'], detectors=calib['detectors'])
    if args.slits and calib['detname'] is not None:
        log.warning(
            'The slits are traced on the mosaic, so they cannot be shown on the images of its '
            'individual detectors.'
        )
    elif args.slits:
        slits_file = find_slits_file(
            calib['calib_key'], calib['calib_dir'], Path(args.file).parent
        )
        slits = read_slits(slits_file, chk_version=chk_version)
        if slits is not None:
            overlay, state.slits = slit_overlay(slits, shape=calib['image'].shape)
            if overlay is not None:
                state.overlays.append(overlay)

    stem = Path(args.file).name.split('.')[0]
    if calib['detname'] is not None:
        stem = f'{stem}-{calib["detname"]}'
    keys = ['Slit edges']
    channels = [dict(image=calib['image'], chname=stem, cuts=None, overlays=keys)]
    if args.ivar:
        if calib['ivar'] is None:
            log.warning(f'{args.file} has no inverse variance image.')
        else:
            channels.append(
                dict(image=calib['ivar'], chname=f'{stem}-ivar', cuts=None, overlays=keys)
            )
    if args.mask:
        if calib['mask'] is None:
            log.warning(f'{args.file} has no mask.')
        else:
            channels.append(
                dict(image=calib['mask'], chname=f'{stem}-mask', cuts=None, overlays=keys)
            )
    display_view(fv, job, state, channels, plugin_name='CalibView')


def chk_alignments(fv, args, job):
    """
    Show the alignment image with the alignment traces.

    Handler for ``pypeit_chk_alignments``; see
    :class:`~pypeit.scripts.chk_alignments.ChkAlignments` for the arguments.
    The display is controlled by the ``FileView`` plugin.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : :class:`argparse.Namespace`
        Arguments parsed by ``pypeit_chk_alignments``.
    job : :class:`~pypeit.display.viewer.jobs.RemoteJob`
        The job running the command.
    """
    alignments = alignframe.Alignments.from_file(args.file, chk_version=not args.try_old)
    job.check_cancel()

    state = ViewState('chk_alignments', args, args.file)
    # Show the traces of all the slits together
    traces = alignments.traces.reshape(alignments.traces.shape[0], -1)
    state.overlays.append(
        Overlay('Alignment traces', 'pypeit_alignments', display.show_trace, trace=traces)
    )
    channels = [
        dict(image=alignments.alignframe, chname=args.chname, overlays=['Alignment traces'])
    ]
    display_view(fv, job, state, channels, plugin_name='FileView')


def chk_scattlight(fv, args, job):
    """
    Show the scattered-light data, model and residuals.

    Handler for ``pypeit_chk_scattlight``; see
    :class:`~pypeit.scripts.chk_scattlight.ChkScattLight` for the arguments.
    The display is controlled by the ``FileView`` plugin.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : :class:`argparse.Namespace`
        Arguments parsed by ``pypeit_chk_scattlight``.
    job : :class:`~pypeit.display.viewer.jobs.RemoteJob`
        The job running the command.
    """
    if args.spec2d is not None:
        raise PypeItError('Displaying the spec2d scattered light is not currently supported.')
    chk_version = not args.try_old
    model = scattlight.ScatteredLight.from_file(args.file, chk_version=chk_version)
    slits = slittrace.SlitTraceSet.from_file(args.slits, chk_version=chk_version)
    images = model.ginga_products(slits=slits, mask=args.mask)
    job.check_cancel()

    state = ViewState('chk_scattlight', args, args.file)
    overlay, state.slits = slit_overlay(slits)
    if overlay is not None:
        state.overlays.append(overlay)
    channels = [
        dict(image=img, chname=chname, cuts=cuts, overlays=['Slit edges'])
        for img, chname, cuts in images
    ]
    display_view(fv, job, state, channels, plugin_name='FileView')


class CalibView(PypeItView):
    """
    Controls the display of a single-image calibration file (e.g. Bias, Arc,
    Dark, Tiltimg or Alignment) made by ``pypeit_show_calib``.

    The calibration image is shown in a channel named after the file,
    optionally with its inverse variance (``-ivar``) and mask bits (``-mask``)
    in channels locked to it in pan and zoom.

    **Overlays**: if requested, the slit edges (green left, magenta right) and
    the slit IDs (aquamarine, with the slit-mask IDs in cyan).

    **Options**, equivalent to the ``pypeit_show_calib`` options:

    - **Detector** (``--det``): the detector to show; changing it shows the
      new detector at once.  This is only available if the file has separate
      images for each detector of a mosaic (e.g., Bias files).
    - **Inverse variance** (``--ivar``): add the inverse-variance channel.
    - **Mask** (``--mask``): add the mask-bits channel.
    - **Slits** (``--slits``): overlay the slit edges, if the Slits file is
      found in the calibration directory recorded in the file or in the
      directory of the file.
    """
    script = 'pypeit_show_calib'

    def build_options(self, vbox):
        """
        Add the detector, channel and slit options.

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
        if len(detectors) > 0:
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
        for key, label, tip in (
            ('ivar', 'Inverse variance', 'Add a channel with the inverse variance'),
            ('mask', 'Mask', 'Add a channel with the mask bits'),
            ('slits', 'Slits', 'Overlay the slit edges, if the Slits file is found')
        ):
            cb = Widgets.CheckBox(label)
            cb.set_state(getattr(args, key))
            cb.set_tooltip(tip)
            vbox.add_widget(cb, stretch=0)
            self.w[key] = cb
        return True

    def options_args(self, args):
        """
        Return the arguments with the detector, channel and slit options set.

        Parameters
        ----------
        args : :class:`argparse.Namespace`
            A copy of the current arguments.

        Returns
        -------
        :class:`argparse.Namespace`
            The arguments to re-run ``show_calib`` with.
        """
        args.det = (
            None if 'det' not in self.w
            else self.state.options['detectors'][self.w['det'].get_index()]
        )
        for key in ('ivar', 'mask', 'slits'):
            setattr(args, key, self.w[key].get_state())
        return args
