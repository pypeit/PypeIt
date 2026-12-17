# encoding: utf-8
"""
Defines parameter sets used to set the behavior for core pypeit
functionality.

For more details on the full parameter hierarchy and a tabulated
description of the keywords in each parameter set, see :ref:`parameters`.

For examples of how to change the parameters for a run of pypeit using
the pypeit input file, see :ref:`pypeit_file`.

**New Parameters**:

To add a new parameter, let's call it `foo`, to any of the provided
parameter sets:

    - Add ``foo=None`` to the ``__init__`` method of the relevant
      parameter set.  E.g.::

        def __init__(self, existing_par=None, foo=None):

    - Add any default value (the default value is ``None`` unless you set
      it), options list, data type, and description to the body of the
      ``__init__`` method.  E.g.::

        defaults['foo'] = 'bar'
        options['foo'] = [ 'bar', 'boo', 'fighters' ]
        dtypes['foo'] = str
        descr['foo'] = 'foo? who you callin a foo!  ' \
                       'Options are: {0}'.format(', '.join(options['foo']))

    - Add the parameter to the ``from_dict`` method:

        - If the parameter is something that does not require
          instantiation, add the keyword to the ``parkeys`` list in the
          ``from_dict`` method.  E.g.::

            parkeys = [ 'existing_par', 'foo' ]
            kwargs = {}
            for pk in parkeys:
                kwargs[pk] = cfg[pk] if pk in k else None

        - If the parameter is another :class:`~pypeit.par.parset.ParSet` or
          requires instantiation, provide the instantiation.  For example, see
          how the :class:`ProcessImagesPar` parameter set is defined in the
          :class:`FrameGroupPar` class.  E.g.::

            pk = 'foo'
            kwargs[pk] = FooPar.from_dict(cfg[pk]) if pk in k else None

**New Parameter Sets:**

To add an entirely new parameter set, use one of the existing parameter
sets as a template, then add the parameter set to :class:`PypeItPar`,
assuming you want it to be accessed throughout the code.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst

"""
from pathlib import Path
import os
import warnings
from IPython import embed
from collections import OrderedDict

import numpy as np

from configobj import ConfigObj

from pypeit.par.parset import ParSet
from pypeit.par import util
from pypeit.core.framematch import FrameTypeBitMask
from pypeit.core import parse
from pypeit.core.fitting import DEFAULT_POLYFIT2D_CHUNK
from pypeit import log
from pypeit import utils
from pypeit import PypeItError
from pypeit import dataPaths


def tuple_force(par):
    """
    Cast object as tuple.

    Args:
        par (object):
            Object to cast as a tuple.  Can be None; if so, the returned value
            is also None (*not* an empty tuple).  If this is already a tuple,
            this is the returned value.  If the input is a list with one tuple,
            the returned value is just the single tuple in the list (i.e, this
            does not convert the result to a tuple of one tuple).

    Returns:
        :obj:`tuple`: Casted result.
    """
    # Already has correct type
    if par is None or isinstance(par, tuple):
        return par

    # If the value is a list of one tuple, return the tuple.
    # TODO: This is a hack, and we should probably revisit how this is done.
    # The issue is that pypeit.utils.eval_tuple always returns a list of
    # tuples, something that's required for allowing lists of detector mosaics.
    # But elements of TelluricPar are forced to be tuples.  When constructing
    # the parameters to use in a given run, the sequence of merging the
    # defaults, configuration-specific, and user-provided parameters leads to
    # converting these TelluricPar parameters into multiply nested tuples.  This
    # hook avoids that.
    if isinstance(par, list) and len(par) == 1 and isinstance(par[0], tuple):
        return par[0]

    return tuple(par)


class FrameGroupPar(ParSet):
    """
    An abstracted group of parameters that defines how specific types of
    frames should be grouped and combined.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, frametype=None, useframe=None, exprng=None, process=None):
        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set
#        defaults['frametype'] = 'bias'
        defaults['frametype'] = frametype       # This is a kludge
        options['frametype'] = FrameGroupPar.valid_frame_types()
        dtypes['frametype'] = str
        descr['frametype'] = 'Frame type.  ' \
                             'Options are: {0}'.format(', '.join(options['frametype']))

        # TODO: Add overscan parameters for each frame type?
        # TODO: JFH This is not documented. What are the options for useframe and what the  does it do?
        defaults['useframe'] = None
        dtypes['useframe'] = str
        descr['useframe'] = 'A calibrations file to use if it exists.'

        defaults['exprng'] = [None, None]
        dtypes['exprng'] = list
        descr['exprng'] = 'Used in identifying frames of this type.  This sets the minimum ' \
                          'and maximum allowed exposure times.  There must be two items in ' \
                          'the list.  Use None to indicate no limit; i.e., to select exposures ' \
                          'with any time greater than 30 sec, use exprng = [30, None].'

        defaults['process'] = ProcessImagesPar()
        dtypes['process'] = [ ParSet, dict ]
        descr['process'] = 'Low level parameters used for basic image processing'

        # Instantiate the parameter set
        super(FrameGroupPar, self).__init__(list(pars.keys()),
                                            values=list(pars.values()),
                                            defaults=list(defaults.values()),
                                            options=list(options.values()),
                                            dtypes=list(dtypes.values()),
                                            descr=list(descr.values()))

        self.validate()

    @classmethod
    def from_dict(cls, frametype, cfg):
        k = np.array([*cfg.keys()])
        parkeys = ['useframe', 'exprng']
        # TODO: cfg can contain frametype but it is ignored...
        allkeys = parkeys + ['process', 'frametype']
        badkeys = np.array([pk not in allkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for FrameGroupPar.'.format(k[badkeys]))
        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        pk = 'process'
        kwargs[pk] = ProcessImagesPar.from_dict(cfg[pk]) if pk in k else None
        return cls(frametype=frametype, **kwargs)

    @staticmethod
    def valid_frame_types():
        """
        Return the list of valid frame types.
        """
        return FrameTypeBitMask().keys()

    @staticmethod
    def no_spatial_flexure_frame_types():
        """
        Return the list of frame types for which the spatial flexure cannot be
        determined, because they are processed before the slit edges are
        defined, or without the slit edges.
        """
        return ['bias', 'dark', 'trace', 'pinhole', 'slitless_pixflat', 'lampoffflats']

    def validate(self):
        if len(self.data['exprng']) != 2:
            raise ValueError('exprng must be a list with two items.')
        # Spatial flexure can only be determined for frames that are processed
        # with the slit edges
        process = self.data['process']
        if self.data['frametype'] in FrameGroupPar.no_spatial_flexure_frame_types() \
                and process is not None and 'spat_flexure_method' in process.keys() \
                and process['spat_flexure_method'] not in [None, 'skip']:
            raise ValueError(f'The spatial flexure cannot be determined for {self.data["frametype"]} '
                             'frames, because they are processed before the slit edges are '
                             'defined, or without the slit edges.  Set spat_flexure_method = skip '
                             f'for the {self.data["frametype"]} frames.')


class ProcessImagesPar(ParSet):
    """
    The parameters needed to perform basic image processing.

    These parameters are primarily used by
    :func:`~pypeit.images.buildimage.buildimage_fromlist`, the main function
    used to process and combine images.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, trim=None, apply_gain=None, orient=None,
                 overscan_method=None, overscan_par=None,
                 combine=None, satpix=None,
                 mask_cr=None, clip=None,
                 scale_to_mean=None,
                 #cr_sigrej=None,
                 n_lohi=None, #replace=None,
                 lamaxiter=None, grow=None,
                 comb_sigrej=None,
#                 calib_setup_and_bit=None,
                 rmcompact=None, sigclip=None, sigfrac=None, objlim=None,
                 cr_median_width=None,
                 use_biasimage=None, use_overscan=None, use_darkimage=None,
                 dark_expscale=None, correct_nonlinear=None,
                 empirical_rn=None, shot_noise=None, noise_floor=None,
                 use_pixelflat=None, use_illumflat=None, use_specillum=None,
                 skip_write_2d=None,
                 use_pattern=None, subtract_scattlight=None, scattlight=None, subtract_continuum=None,
                 spat_flexure_method=None, spat_flexure_polyord=None, spat_flexure_maxlag=None,
                 spat_flexure_sigdetect=None, spat_flexure_minfrac=None,
                 spat_flexure_vrange=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set

        # Raw image fussing
        defaults['trim'] = True
        dtypes['trim'] = bool
        descr['trim'] = 'Trim the image to the detector supplied region'

        defaults['apply_gain'] = True
        dtypes['apply_gain'] = bool
        descr['apply_gain'] = 'Convert the ADUs to electrons using the detector gain'

        defaults['orient'] = True
        dtypes['orient'] = bool
        descr['orient'] = 'Orient the raw image into the PypeIt frame'

        # Bias, overscan, dark, pattern (i.e. detector "signal")
        defaults['use_biasimage'] = True
        dtypes['use_biasimage'] = bool
        descr['use_biasimage'] = 'Use a bias image.  If True, one or more must be supplied in the PypeIt file.'

        defaults['use_overscan'] = True
        dtypes['use_overscan'] = bool
        descr['use_overscan'] = 'Subtract off the overscan.  Detector *must* have one or code will crash.'

        defaults['overscan_method'] = 'savgol'
        options['overscan_method'] = ProcessImagesPar.valid_overscan_methods()
        dtypes['overscan_method'] = str
        descr['overscan_method'] = 'Method used to fit the overscan. ' \
                            f'Options are: {", ".join(options["overscan_method"])}  Note: Method "polynomial" ' \
                            'is identical to "chebyshev"; the former is deprecated and will be removed.'

        defaults['overscan_par'] = [5, 65]
        dtypes['overscan_par'] = [int, list]
        descr['overscan_par'] = 'Parameters for the overscan subtraction.  For ' \
                                '\'chebyshev\' or \'polynomial\', set overcan_par = order; ' \
                                'for \'savgol\', set overscan_par = order, window size ; ' \
                                'for \'median\', set overscan_par = None or omit the keyword.'

        defaults['correct_nonlinear'] = None
        dtypes['correct_nonlinear'] = list
        descr['correct_nonlinear'] = 'Correct for non-linear response of the detector.  If None, ' \
                                     'no correction is performed. If a list, then the list should be ' \
                                     'the non-linear correction parameter (alpha), where the functional ' \
                                     'form is given by Ct = Cm (1 + alpha x Cm), with Ct and Cm the true ' \
                                     'and measured counts. This parameter is usually ' \
                                     'hard-coded for a given spectrograph, and should otherwise be left as None.' \

        defaults['use_darkimage'] = False
        dtypes['use_darkimage'] = bool
        descr['use_darkimage'] = 'Subtract off a dark image.  If True, one or more darks must ' \
                                 'be provided.'

        defaults['dark_expscale'] = False
        dtypes['dark_expscale'] = bool
        descr['dark_expscale'] = 'If designated dark frames are used and have a different ' \
                                 'exposure time than the science frames, scale the counts by ' \
                                 'the by the ratio in the exposure times to adjust the dark ' \
                                 'counts for the difference in exposure time.  WARNING: You ' \
                                 'should always take dark frames that have the same exposure ' \
                                 'time as your science frames, so use this option with care!'

        defaults['use_pattern'] = False
        dtypes['use_pattern'] = bool
        descr['use_pattern'] = 'Subtract off a detector pattern. This pattern is assumed to be ' \
                               'sinusoidal along one direction, with a frequency that is ' \
                               'constant across the detector.'

        defaults['subtract_continuum'] = False
        dtypes['subtract_continuum'] = bool
        descr['subtract_continuum'] = 'Subtract off the continuum level from an image. This parameter should only ' \
                                      'be set to True to combine arcs with multiple different lamps. ' \
                                      'For all other cases, this parameter should probably be False.'

        defaults['subtract_scattlight'] = False
        dtypes['subtract_scattlight'] = bool
        descr['subtract_scattlight'] = 'Subtract off the scattered light from an image. This parameter should only ' \
                                       'be set to True for spectrographs that have dedicated methods to subtract ' \
                                       'scattered light. For all other cases, this parameter should be False.'

        defaults['scattlight'] = ScatteredLightPar()
        dtypes['scattlight'] = [ParSet, dict]
        descr['scattlight'] = 'Scattered light subtraction parameters.'

        defaults['empirical_rn'] = False
        dtypes['empirical_rn'] = bool
        descr['empirical_rn'] = 'If True, use the standard deviation in the overscan region to ' \
                                'measure an empirical readnoise to use in the noise model.'

        defaults['shot_noise'] = True
        dtypes['shot_noise'] = bool
        descr['shot_noise'] = 'Use the bias- and dark-subtracted image to calculate and include ' \
                              'electron count shot noise in the image processing error budget'

        defaults['noise_floor'] = 0.0
        dtypes['noise_floor'] = float
        descr['noise_floor'] = 'Impose a noise floor by adding the provided fraction of the ' \
                               'bias- and dark-subtracted electron counts to the error budget.  ' \
                               'E.g., a value of 0.01 means that the S/N of the counts in the ' \
                               'image will never be greater than 100.'

        # Flats
        defaults['use_pixelflat'] = True
        dtypes['use_pixelflat'] = bool
        descr['use_pixelflat'] = 'Use the pixel flat to make pixel-level corrections.  A ' \
                                 'pixelflat image must be provied.'

        defaults['use_illumflat'] = True
        dtypes['use_illumflat'] = bool
        descr['use_illumflat'] = 'Use the illumination flat to correct for the illumination ' \
                                 'profile of each slit.'

        defaults['use_specillum'] = False
        dtypes['use_specillum'] = bool
        descr['use_specillum'] = 'Use the relative spectral illumination profiles to correct ' \
                                 'the spectral illumination profile of each slit. This is ' \
                                 'primarily used for slicer IFUs.  To use this, you must set ' \
                                 '``slit_illum_relative=True`` in the ``flatfield`` parameter set!'

        defaults['skip_write_2d'] = False
        dtypes['skip_write_2d'] = bool
        descr['skip_write_2d'] = 'Skip writing the 2D spectrum for science frames.  WARNING: ' \
                                 'This option should only be considered for reducing the volume ' \
                                 'of output data when processing large numbers of frames and only ' \
                                 'after ensuring the quality of the resulting reductions.'

        # Flexure
        defaults['spat_flexure_method'] = 'skip'
        options['spat_flexure_method'] = ProcessImagesPar.valid_spat_flexure_methods()
        dtypes['spat_flexure_method'] = str
        descr['spat_flexure_method'] = 'Correct slits, illumination flat, etc. for spatial flexure. ' \
                                       'Options are: {0}'.format(', '.join(options['spat_flexure_method'])) + \
                                       '"skip" means no correction is performed. ' \
                                       '"detector" means that a single shift is applied to all slits. ' \
                                       '"slit" means that each slit is shifted independently. ' \
                                       '"edge" means that each slit edge is shifted independently. ' \
                                       '"leftedge" means that the left slit edge will be used to determine ' \
                                           'the shift, and this value will be assigned to the right edge. ' \
                                       '"rightedge" means that the right slit edge will be used to determine ' \
                                           'the shift, and this value will be assigned to the left edge.  ' \
                                       'For the edge-based methods (edge, leftedge and rightedge), the ' \
                                       'slit edges should be placed at the steepest flux gradient when ' \
                                       'they are traced (see the refine_edges parameter of the slit edge ' \
                                       'tracing).'

        defaults['spat_flexure_polyord'] = None
        dtypes['spat_flexure_polyord'] = int
        descr['spat_flexure_polyord'] = 'Polynomial order to use when fitting the spatial flexure values ' \
                                        'of each slit edge'
        defaults['spat_flexure_maxlag'] = 20
        dtypes['spat_flexure_maxlag'] = int
        descr['spat_flexure_maxlag'] = 'Maximum of possible spatial flexure correction, in pixels'

        defaults['spat_flexure_sigdetect'] = 5.
        dtypes['spat_flexure_sigdetect'] = [int, float]
        descr['spat_flexure_sigdetect'] = 'Sigma threshold above fluctuations in the '  \
                                          'Sobel-filtered significance image, used for '  \
                                          'finding slit edges in the spectral image, '  \
                                          'for which the spatial flexure is computed.'

        defaults['spat_flexure_minfrac'] = 0.0
        dtypes['spat_flexure_minfrac'] = [int, float]
        descr['spat_flexure_minfrac'] = 'Minimum fraction of the traced slit-edge pixels that ' \
                                        'must coincide (within 2 pixels) with an edge detected ' \
                                        'in the image, after shifting the traced edges by the ' \
                                        'measured detector-level spatial flexure.  If fewer ' \
                                        'edge pixels are matched, the slit edges are deemed to ' \
                                        'be undetected and no spatial flexure is applied.  ' \
                                        'Note that the slit edges are only visible in the ' \
                                        'spectral rows where the frame is illuminated (e.g. ' \
                                        'sky or arc lines), so frames with a genuine flexure ' \
                                        'can have a small fraction.  The default (0) disables ' \
                                        'this check.  For the slit, edge, leftedge and ' \
                                        'rightedge methods, the slit edges are also deemed to ' \
                                        'be undetected if fewer than 25% of them can be ' \
                                        'refined.  This value must be between 0 and 1.'

        defaults['spat_flexure_vrange'] = None
        dtypes['spat_flexure_vrange'] = tuple
        descr['spat_flexure_vrange'] = 'This parameter is used when generating the QA plot for the spatial flexure. ' \
                                       'It sets the data range (vmin,vmax) used by the colormap when showing the ' \
                                       'spectral image. If None, the range is set automatically.'

        defaults['combine'] = 'mean'
        options['combine'] = ProcessImagesPar.valid_combine_methods()
        dtypes['combine'] = str
        descr['combine'] = 'Method used to combine multiple frames.  Options are: {0}'.format(
                                       ', '.join(options['combine']))

        defaults['clip'] = True
        dtypes['clip'] = bool
        descr['clip'] = 'Perform sigma clipping when combining.  Only used with combine=mean'

        defaults['scale_to_mean'] = False
        dtypes['scale_to_mean'] = bool
        descr['scale_to_mean'] = 'If True, scale the input images to have the same mean before combining.'

        defaults['comb_sigrej'] = None
        dtypes['comb_sigrej'] = float
        descr['comb_sigrej'] = 'Sigma-clipping level for when clip=True; ' \
                           'Use None for automatic limit (recommended).  '

        defaults['satpix'] = 'reject'
        options['satpix'] = ProcessImagesPar.valid_saturation_handling()
        dtypes['satpix'] = str
        descr['satpix'] = 'Handling of saturated pixels.  Options are: {0}'.format(
                                       ', '.join(options['satpix']))

        # TODO -- Make CR Parameters their own ParSet
        defaults['mask_cr'] = False
        dtypes['mask_cr'] = bool
        descr['mask_cr'] = 'Identify CRs and mask them'

#        # TODO: I don't think this is currently used; ``sigclip`` is used instead.
#        defaults['cr_sigrej'] = 20.0
#        dtypes['cr_sigrej'] = [int, float]
#        descr['cr_sigrej'] = 'Sigma level to reject cosmic rays (<= 0.0 means no CR removal)'

        defaults['n_lohi'] = [0, 0]
        dtypes['n_lohi'] = list
        descr['n_lohi'] = 'Number of pixels to reject at the lowest and highest ends of the ' \
                          'distribution; i.e., n_lohi = low, high.  Use None for no limit.'

        # TODO: I don't think this is currently used
#        defaults['replace'] = 'maxnonsat'
#        options['replace'] = ProcessImagesPar.valid_rejection_replacements()
#        dtypes['replace'] = str
#        descr['replace'] = 'If all pixels are rejected, replace them using this method.  ' \
#                           'Options are: {0}'.format(', '.join(options['replace']))

        defaults['lamaxiter'] = 1
        dtypes['lamaxiter'] = int
        descr['lamaxiter'] = 'Maximum number of iterations for LA cosmics routine.'

        defaults['grow'] = 1.5
        dtypes['grow'] = [int, float]
        descr['grow'] = 'Factor by which to expand regions with cosmic rays detected by the ' \
                        'LA cosmics routine.'

        defaults['rmcompact'] = True
        dtypes['rmcompact'] = bool
        descr['rmcompact'] = 'Remove compact detections in LA cosmics routine'

        # TODO: This is passed to lacosmic in
        # `pypeit.images.pypeitimage.PypeItImage.build_crmask`, *not*
        # `cr_sigrej`.
        defaults['sigclip'] = 4.5
        dtypes['sigclip'] = [int, float]
        descr['sigclip'] = 'Sigma level for rejection in LA cosmics routine'

        defaults['sigfrac'] = 0.3
        dtypes['sigfrac'] = [int, float]
        descr['sigfrac'] = 'Fraction for the lower clipping threshold in LA cosmics routine.'

        defaults['objlim'] = 3.0
        dtypes['objlim'] = [int, float]
        descr['objlim'] = 'Object detection limit in LA cosmics routine'

        defaults['cr_median_width'] = 0
        dtypes['cr_median_width'] = int
        descr['cr_median_width'] = 'Width (in pixels, along axis 1) of the row-local ' \
                                   'median filter applied by build_crmask before running ' \
                                   'L.A.Cosmic on the residual.  Useful for line-rich ' \
                                   'frames with small tilts (e.g. arcs, tilts) where the ' \
                                   'standard 3x3 Laplacian misses the bodies of extended ' \
                                   'trails.  Only active when mask_cr=True.  Set to 0 ' \
                                   '(default) to disable; set to an odd integer (e.g. 31) ' \
                                   'to enable.'

#        defaults['calib_setup_and_bit'] = None
#        dtypes['calib_setup_and_bit'] = str
#        descr['calib_setup_and_bit'] = 'Over-ride the calibration setup and bit, e.g. "A_7".  ' \
#                                       'Only recommended for use with quicklook.'

        # Instantiate the parameter set
        super(ProcessImagesPar, self).__init__(list(pars.keys()),
                                               values=list(pars.values()),
                                               defaults=list(defaults.values()),
                                               options=list(options.values()),
                                               dtypes=list(dtypes.values()),
                                               descr=list(descr.values()))

        # Check the parameters match the method requirements
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])
        parkeys = ['trim', 'apply_gain', 'orient', 'use_biasimage', 'subtract_continuum',
                   'subtract_scattlight', 'scattlight', 'use_pattern', 'use_overscan',
                   'overscan_method', 'overscan_par', 'use_darkimage', 'dark_expscale',
                   'spat_flexure_method', 'spat_flexure_polyord', 'spat_flexure_maxlag', 'spat_flexure_sigdetect',
                   'spat_flexure_minfrac', 'spat_flexure_vrange', 'use_illumflat', 'use_specillum', 'skip_write_2d',
                   'empirical_rn', 'shot_noise', 'noise_floor', 'use_pixelflat', 'combine',
                   'scale_to_mean', 'correct_nonlinear', 'satpix', #'calib_setup_and_bit',
                   'n_lohi', 'mask_cr', 'lamaxiter', 'grow', 'clip', 'comb_sigrej', 'rmcompact',
                   'sigclip', 'sigfrac', 'objlim', 'cr_median_width']

        # Provide a helpful message for the deprecated spat_flexure_correct parameter
        if 'spat_flexure_correct' in k:
            raise ValueError('The spat_flexure_correct parameter has been replaced by '
                             'spat_flexure_method.  Use spat_flexure_method = detector instead of '
                             'spat_flexure_correct = True, or spat_flexure_method = skip instead '
                             'of spat_flexure_correct = False.  See the spatial flexure '
                             'documentation for the other options.')

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for ProcessImagesPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        # Keywords that are ParSets
        pk = 'scattlight'
        kwargs[pk] = ScatteredLightPar.from_dict(cfg[pk]) if pk in k else None
        return cls(**kwargs)

    @staticmethod
    def valid_overscan_methods():
        """
        Return the valid overscan methods.
        """
        return ['chebyshev', 'polynomial', 'savgol', 'median', 'odd_even']

    @staticmethod
    def valid_combine_methods():
        """
        Return the valid methods for combining frames.
        """
        return ['median', 'mean' ]

    @staticmethod
    def valid_spat_flexure_methods():
        """
        Return the valid methods for determining the spatial flexure.
        """
        return ['skip', 'detector', 'slit', 'edge', 'leftedge', 'rightedge']

    @staticmethod
    def valid_saturation_handling():
        """
        Return the valid approachs to handling saturated pixels.
        """
        return [ 'reject', 'force', 'nothing' ]

#    @staticmethod
#    def valid_rejection_replacements():
#        """
#        Return the valid replacement methods for rejected pixels.
#        """
#        return [ 'min', 'max', 'mean', 'median', 'weightmean', 'maxnonsat' ]

    def validate(self):
        """
        Check the parameters are valid for the provided method.
        """

        if self.data['n_lohi'] is not None and len(self.data['n_lohi']) != 2:
            raise ValueError('n_lohi must be a list of two numbers.')

        # Check polynomial order is greater than or equal to zero
        if isinstance(self.data['spat_flexure_polyord'], int):
            if self.data['spat_flexure_polyord'] < 0:
                raise ValueError('spat_flexure_polyord must be greater than or equal to zero.')

        # Check the minimum fraction of matched slit-edge pixels
        if self.data['spat_flexure_minfrac'] is not None \
                and not 0 <= self.data['spat_flexure_minfrac'] <= 1:
            raise ValueError('spat_flexure_minfrac must be between 0 and 1.')

        if not self.data['use_overscan']:
            return
        if self.data['overscan_par'] is None:
            raise ValueError('No overscan method parameters defined!')

        # Convert param to list
        if isinstance(self.data['overscan_par'], int):
            self.data['overscan_par'] = [self.data['overscan_par']]

        if self.data['overscan_method'] in ['polynomial', 'chebyshev'] and len(self.data['overscan_par']) != 1:
            raise ValueError('For chebyshev/polynomial overscan method, set overscan_par = order')

        if self.data['overscan_method'] == 'savgol' and len(self.data['overscan_par']) != 2:
            raise ValueError('For savgol overscan method, set overscan_par = order, window size')

        if self.data['overscan_method'] == 'median' and self.data['overscan_par'] is not None:
            warnings.warn('No parameters necessary for median overscan method.  Ignoring input.')

        if not self.data['use_pixelflat'] \
                and (self.data['use_illumflat'] or self.data['use_specillum']):
            raise ValueError('To apply a slit-illumination or spectral flat-field correction, '
                             'you must also apply the pixel-flat correction.')


class FlatFieldPar(ParSet):
    """
    A parameter set holding the arguments for how to perform the field
    flattening.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, method=None, pixelflat_file=None, spec_samp_fine=None,
                 spec_samp_coarse=None, spat_samp=None, tweak_slits=None, tweak_method=None, tweak_slits_thresh=None,
                 tweak_slits_maxfrac=None, rej_sticky=None, slit_trim=None, slit_illum_pad=None,
                 illum_iter=None, illum_rej=None, twod_fit_npoly=None, saturated_slits=None,
                 slit_illum_relative=None, slit_illum_ref_idx=None, slit_illum_smooth_npix=None,
                 pixelflat_min_wave=None, pixelflat_max_wave=None, slit_illum_finecorr=None,
                 fit_2d_det_response=None, fiber_pixelflat=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set


        # ToDO there are only two methods. The bspline method and skip, so maybe we should rename the bspline method.
        defaults['method'] = 'bspline'
        options['method'] = FlatFieldPar.valid_methods()
        dtypes['method'] = str
        descr['method'] = 'Method used to flat field the data; use skip to skip flat-fielding.  ' \
                          'Options are: None, {0}'.format(', '.join(options['method']))

        # Pixel flat parameter keys
        defaults['pixelflat_file'] = None
        dtypes['pixelflat_file'] = str
        descr['pixelflat_file'] = 'Filename of the image to use for pixel-level field flattening'

        defaults['spec_samp_fine'] = 1.2
        dtypes['spec_samp_fine'] = [int, float]
        descr['spec_samp_fine'] = 'bspline break point spacing in units of pixels for spectral fit to flat field blaze function.'

        defaults['spec_samp_coarse'] = 50.0
        dtypes['spec_samp_coarse'] = [int, float]
        descr['spec_samp_coarse'] = 'bspline break point spacing in units of pixels for 2-d bspline-polynomial fit to ' \
                                    'flat field image residuals. This should be a large number unless you are trying to ' \
                                    'fit a sky flat with lots of narrow spectral features.'

        defaults['spat_samp'] = 5.0
        dtypes['spat_samp'] = [int, float]
        descr['spat_samp'] = 'Spatial sampling for slit illumination function. This is the width of the median ' \
                             'filter in pixels used to determine the slit illumination function, and thus sets the ' \
                             'minimum scale on which the illumination function will have features.'

        defaults['pixelflat_min_wave'] = None
        dtypes['pixelflat_min_wave'] = [int, float]
        descr['pixelflat_min_wave'] = 'All values of the normalized pixel flat are set to 1 for wavelengths below this value.'

        defaults['pixelflat_max_wave'] = None
        dtypes['pixelflat_max_wave'] = [int, float]
        descr['pixelflat_max_wave'] = 'All values of the normalized pixel flat are set to 1 for wavelengths above this value.'


        # Slits
        defaults['tweak_slits'] = True
        dtypes['tweak_slits'] = bool
        descr['tweak_slits'] = 'Use the illumination flat field to tweak the slit edges. ' \
                               'This will work even if illumflatten is set to False '

        defaults['tweak_method'] = 'threshold'
        options['tweak_method'] = FlatFieldPar.valid_tweak_methods()
        dtypes['tweak_method'] = str
        descr['tweak_method'] = 'Method used to tweak the slit edges (when "tweak_slits" is set to True).  ' \
                                'Options include: {0:s}. '.format(', '.join(options['tweak_method'])) + \
                                'The "threshold" method determines when the left and right slit edges ' \
                                'fall below a threshold relative to the peak illumination. ' \
                                'The "gradient" method determines where the gradient is the highest at ' \
                                'the left and right slit edges. This method performs better when there is ' \
                                'systematic vignetting in the spatial direction. ' \

        defaults['tweak_slits_thresh'] = 0.93
        dtypes['tweak_slits_thresh'] = float
        descr['tweak_slits_thresh'] = 'If tweak_slits is True, this sets the illumination function threshold used to ' \
                                      'tweak the slit boundaries based on the illumination flat. ' \
                                      'It should be a number less than 1.0'

        defaults['tweak_slits_maxfrac'] = 0.10
        dtypes['tweak_slits_maxfrac'] = float
        descr['tweak_slits_maxfrac'] = 'If tweak_slit is True, this sets the maximum fractional amount (of a slits width) ' \
                                       'allowed for trimming each (i.e. left and right) slit boundary, i.e. the default is 10% ' \
                                       'which means slits would shrink or grow by at most 20% (10% on each side)'


        defaults['rej_sticky'] = False
        dtypes['rej_sticky'] = bool
        descr['rej_sticky'] = 'Propagate the rejected pixels through the stages of the ' \
                              'flat-field fitting (i.e, from the spectral fit, to the spatial ' \
                              'fit, and finally to the 2D residual fit).  If False, pixels ' \
                              'rejected in each stage are included in each subsequent stage.'

        defaults['slit_trim'] = 3.
        dtypes['slit_trim'] = [int, float, tuple]
        descr['slit_trim'] = 'The number of pixels to trim each side of the slit when ' \
                             'selecting pixels to use for fitting the spectral response ' \
                             'function.  Single values are used for both slit edges; a ' \
                             'two-tuple can be used to trim the left and right sides differently.'

        defaults['slit_illum_pad'] = 5.
        dtypes['slit_illum_pad'] = [int, float]
        descr['slit_illum_pad'] = 'The number of pixels to pad the slit edges when constructing ' \
                                  'the slit-illumination profile. Single value applied to both ' \
                                  'edges.'

        defaults['slit_illum_finecorr'] = True
        dtypes['slit_illum_finecorr'] = bool
        descr['slit_illum_finecorr'] = 'If True, a fine correction to the spatial illumination profile ' \
                                       'will be performed. The fine correction is a low order 2D polynomial ' \
                                       'fit to account for a gradual change to the spatial illumination ' \
                                       'profile as a function of wavelength.'

        defaults['slit_illum_relative'] = False
        dtypes['slit_illum_relative'] = bool
        descr['slit_illum_relative'] = 'Generate an image of the relative spectral illumination ' \
                                       'for a multi-slit setup.  If you set ``use_specillum = ' \
                                       'True`` for any of the frames that use the flatfield ' \
                                       'model, this *must* be set to True. Currently, this is ' \
                                       'only used for SlicerIFU reductions.'

        defaults['illum_iter'] = 0
        dtypes['illum_iter'] = int
        descr['illum_iter'] = 'The number of rejection iterations to perform when constructing ' \
                              'the slit-illumination profile.  No rejection iterations are ' \
                              'performed if 0.  WARNING: Functionality still being tested.'

        defaults['illum_rej'] = 5.
        dtypes['illum_rej'] = [int, float]
        descr['illum_rej'] = 'The sigma threshold used in the rejection iterations used to ' \
                             'refine the slit-illumination profile.  Rejection iterations are ' \
                             'only performed if ``illum_iter > 0``.'

        dtypes['twod_fit_npoly'] = int
        descr['twod_fit_npoly'] = 'Order of polynomial used in the 2D bspline-polynomial fit to ' \
                                  'flat-field image residuals. The code determines the order of ' \
                                  'these polynomials to each slit automatically depending on ' \
                                  'the slit width, which is why the default is None. Alter ' \
                                  'this paramter at your own risk!'

        defaults['saturated_slits'] = 'crash'
        options['saturated_slits'] = FlatFieldPar.valid_saturated_slits_methods()
        dtypes['saturated_slits'] = str
        descr['saturated_slits'] = 'Behavior when a slit is encountered with a large fraction ' \
                                   'of saturated pixels in the flat-field.  The options are: ' \
                                   '\'crash\' - Raise an error and halt the data reduction; ' \
                                   '\'mask\' - Mask the slit, meaning no science data will be ' \
                                   'extracted from the slit; \'continue\' - ignore the ' \
                                   'flat-field correction, but continue with the reduction.'

        defaults['slit_illum_ref_idx'] = 0
        dtypes['slit_illum_ref_idx'] = int
        descr['slit_illum_ref_idx'] = 'The index of a reference slit (0-indexed) used for estimating ' \
                                      'the relative spectral sensitivity (or the relative blaze). This ' \
                                      'parameter is only used if ``slit_illum_relative = True``.'

        defaults['slit_illum_smooth_npix'] = 10
        dtypes['slit_illum_smooth_npix'] = int
        descr['slit_illum_smooth_npix'] = 'The number of pixels used to determine smoothly varying ' \
                                          'relative weights is given by ``nspec/slit_illum_smooth_npix``, ' \
                                          'where nspec is the number of spectral pixels.'

        defaults['fit_2d_det_response'] = False
        dtypes['fit_2d_det_response'] = bool
        descr['fit_2d_det_response'] = 'Set this variable to True if you want to compute and ' \
                                       'account for the detector response in the flatfield image. ' \
                                       'Note that ``detector response`` refers to pixel sensitivity ' \
                                       'variations that primarily depend on (x,y) detector coordinates. ' \
                                       'In most cases, the default 2D bspline is sufficient to account ' \
                                       'for detector response (i.e. set this parameter to False). Note ' \
                                       'that this correction will _only_ be performed for the spectrographs ' \
                                       'that have a dedicated response correction implemented. Currently,' \
                                       'this correction is only implemented for Keck+KCWI.'

        defaults['fiber_pixelflat'] = False
        dtypes['fiber_pixelflat'] = bool
        descr['fiber_pixelflat'] = 'For the Fiber pypeline only: build a standard 2D pixel flat from ' \
                                   'the flat frames (via the normal FlatField machinery) instead of ' \
                                   'using a unity pixel flat.  The default (False) is appropriate for ' \
                                   'in-focus fiber flats that illuminate only a few pixels under each ' \
                                   'fiber (e.g. MMT Binospec), where a 2D pixel flat would imprint ' \
                                   'fiber-profile structure.  Set True for instruments whose flats ' \
                                   'illuminate the full detector (e.g. defocused fiber flats), so a ' \
                                   'meaningful detector-response pixel flat can be measured.'

        # Instantiate the parameter set
        super(FlatFieldPar, self).__init__(list(pars.keys()),
                                           values=list(pars.values()),
                                           defaults=list(defaults.values()),
                                           options=list(options.values()),
                                           dtypes=list(dtypes.values()),
                                           descr=list(descr.values()))

        # Check the parameters match the method requirements
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])
        parkeys = ['method', 'pixelflat_file', 'spec_samp_fine', 'spec_samp_coarse',
                   'spat_samp', 'pixelflat_min_wave', 'pixelflat_max_wave',
                   'tweak_slits', 'tweak_method', 'tweak_slits_thresh', 'tweak_slits_maxfrac',
                   'rej_sticky', 'slit_trim', 'slit_illum_pad', 'slit_illum_relative',
                   'illum_iter', 'illum_rej', 'twod_fit_npoly', 'saturated_slits',
                   'slit_illum_ref_idx', 'slit_illum_smooth_npix', 'slit_illum_finecorr', 'fit_2d_det_response',
                   'fiber_pixelflat']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for FlatFieldPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    @staticmethod
    def valid_methods():
        """
        Return the valid flat-field methods
        """
        return ['bspline', 'skip'] # [ 'PolyScan', 'bspline' ]. Same here. Not sure what PolyScan is

    @staticmethod
    def valid_tweak_methods():
        """
        Return the valid options for tweaking slits.
        """
        return ['threshold', 'gradient']

    @staticmethod
    def valid_saturated_slits_methods():
        """
        Return the valid options for dealing with saturated slits.
        """
        return ['crash', 'mask', 'continue']

    def validate(self):
        """
        Check the parameters are valid for the provided method.
        """
        # Convert param to list
        #if isinstance(self.data['params'], int):
        #    self.data['params'] = [self.data['params']]

        # Check that there are the correct number of parameters
        #if self.data['method'] == 'PolyScan' and len(self.data['params']) != 3:
        #    raise ValueError('For PolyScan method, set params = order, number of '
        #                     'pixels, number of repeats')
        #if self.data['method'] == 'bspline' and len(self.data['params']) != 1:
        #    raise ValueError('For bspline method, set params = spacing (integer).')
        if self.data['pixelflat_file'] is None:
            return

        # Check the frame exists
        # only the file name is provided, so we need to check if the file exists
        # in the right place (data/pixelflats)
        file_path = dataPaths.pixelflat.get_file_path(self.data['pixelflat_file'], return_none=True)
        if file_path is None:
            raise PypeItError(
                f'Provided pixelflat file, {self.data["pixelflat_file"]} not found. It is not a direct path, '
                'a cached file, or a file that can be downloaded from a PypeIt repository.')

        # Check that if tweak slits is true that illumflatten is alwo true
        # TODO -- We don't need this set, do we??   See the desc of tweak_slits above
        #if self.data['tweak_slits'] and not self.data['illumflatten']:
        #    raise ValueError('In order to tweak slits illumflatten must be set to True')


class FlexurePar(ParSet):
    """
    A parameter set holding the arguments for how to perform flexure
    corrections, both spatial and spectral

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, spec_method=None, spec_maxshift=None, spectrum=None,
                 multi_min_SN=None, excessive_shift=None, minwave=None, maxwave=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set
        defaults['spec_method'] = 'skip'
        options['spec_method'] = FlexurePar.valid_methods()
        dtypes['spec_method'] = str
        descr['spec_method'] = 'Method used to correct for flexure. Use skip for no correction.  If ' \
                          'slitcen is used, the flexure correction is performed before the ' \
                          'extraction of objects (not recommended).  ' \
                          'Options are: None, {0}'.format(', '.join(options['spec_method']))

        defaults['spec_maxshift'] = 20
        dtypes['spec_maxshift'] = int
        descr['spec_maxshift'] = 'Maximum allowed spectral flexure shift in pixels.'

        defaults['spectrum'] = 'paranal_sky.fits'
        dtypes['spectrum'] = str
        descr['spectrum'] = ('Archive sky spectrum to be used for the flexure correction. '
                             'See ``pypeit/data/sky_spec/`` for a list of available sky spectra. '
                             'If ``model`` is used, a model sky spectrum will be generated '
                             'using :func:`~pypeit.wavemodel.nearIR_modelsky` and the spectral'
                             'resolution of the spectrum to be flexure corrected.')
        defaults['excessive_shift'] = 'use_median'
        options['excessive_shift'] = FlexurePar.valid_excessive_shift_methods()
        dtypes['excessive_shift'] = str
        descr['excessive_shift'] = 'Behavior when the measured spectral flexure shift is ' \
                                   'larger than ``spec_maxshift``.  The options are: ' \
                                   '\'crash\' - Raise an error and halt the data reduction; ' \
                                   '\'set_to_zero\' - Set the flexure shift to zero and continue ' \
                                   'with the reduction; \'continue\' - Use the large ' \
                                   'flexure value whilst issuing a warning; and \'use_median\' - ' \
                                   'Use the median flexure shift among all the objects in the same slit ' \
                                   '(if more than one object is detected) or among all ' \
                                   'the other slits; if not available, the flexure correction will not be applied.'

        defaults['minwave'] = None
        dtypes['minwave'] = [int, float]
        descr['minwave'] = 'Minimum wavelength to use for the correlation.  If ``None`` or less than ' \
                           'the minimum wavelength of either the object or archive sky spectrum, this ' \
                           'this parameter has no effect.'

        defaults['maxwave'] = None
        dtypes['maxwave'] = [int, float]
        descr['maxwave'] = 'Maximum wavelength to use for the correlation.  If ``None`` or greater than ' \
                           'the maximum wavelength of either the object or archive sky spectrum, this ' \
                           'this parameter has no effect.'

        # The following are all for MultiDet flexure
        defaults['multi_min_SN'] = 1
        dtypes['multi_min_SN'] = [int, float]
        descr['multi_min_SN'] = 'Minimum S/N for analyzing sky spectrum for flexure'

        # Instantiate the parameter set
        super(FlexurePar, self).__init__(list(pars.keys()),
                                         values=list(pars.values()),
                                         defaults=list(defaults.values()),
                                         options=list(options.values()),
                                         dtypes=list(dtypes.values()),
                                         descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):

        k = np.array([*cfg.keys()])
        parkeys = ['spec_method', 'spec_maxshift', 'spectrum',
                   'multi_min_SN', 'excessive_shift', 'minwave', 'maxwave']
#                   'spat_frametypes']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for FlexurePar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    @staticmethod
    def valid_methods():
        """
        Return the valid flat-field methods
        """
        return ['boxcar', 'slitcen', 'skip']

    @staticmethod
    def valid_excessive_shift_methods():
        """
        Return the valid options for dealing with excessive flexure shift.
        """
        return ['crash', 'set_to_zero', 'continue', 'use_median']

    def validate(self):
        """
        Check the parameters are valid for the provided method.
        """
        pass
        # TODO: This has to check both the local directory and the
        # directory in the source distribution
#        if self.data['spectrum'] is not None and not os.path.isfile(self.data['spectrum']):
#            raise ValueError('Provided archive spectrum does not exist: {0}.'.format(
#                             self.data['spectrum']))


class AlignPar(ParSet):
    """
    The parameter set used to hold arguments for tracing the
    alignments in an align frame.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """

    def __init__(self, locations=None, trace_npoly=None, trim_edge=None, snr_thresh=None, grow_slit_edge=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k, values[k]) for k in args[1:]])  # "1:" to skip 'self'

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set

        defaults['locations'] = [0.0, 1.0]
        dtypes['locations'] = [list, np.ndarray]
        descr['locations'] = 'Locations of the bars, in a list, specified as a fraction of the slit width'

        defaults['trace_npoly'] = 4
        dtypes['trace_npoly'] = int
        descr['trace_npoly'] = 'Order of the polynomial to use when fitting the trace of a single bar'

        defaults['trim_edge'] = [0, 0]
        dtypes['trim_edge'] = list
        descr['trim_edge'] = 'Trim the slit by this number of pixels left/right before finding alignment bars'

        defaults['snr_thresh'] = 1.0  # This must be low, because the routine will find the
        dtypes['snr_thresh'] = [int, float]
        descr['snr_thresh'] = 'S/N ratio threshold for finding an alignment trace. This should be a low ' \
                              'number to ensure that the algorithm finds all bars. The algorithm will ' \
                              'then only use the N most significant detections, where N is the number ' \
                              'of elements specified in the "locations" keyword argument'

        defaults['grow_slit_edge'] = 0.0
        dtypes['grow_slit_edge'] = [int, float]
        descr['grow_slit_edge'] = 'Grow the slit edges by this number of pixels when searching ' \
                                  'for alignnment traces. This parameter should typically be invoked ' \
                                  'when alignment fails because an alignment trace is falling off the edge of the ' \
                                  'slit. Both the left and right edges will be expanded by this number of pixels for ' \
                                  'the purpose of alignment trace finding.'


        # Instantiate the parameter set
        super(AlignPar, self).__init__(list(pars.keys()),
                                            values=list(pars.values()),
                                            defaults=list(defaults.values()),
                                            options=list(options.values()),
                                            dtypes=list(dtypes.values()),
                                            descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])
        parkeys = ['locations', 'trace_npoly', 'trim_edge', 'snr_thresh', 'grow_slit_edge']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for AlignPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    def validate(self):
        """
        Check the parameters are valid for the provided method.
        """
        pass


class ScatteredLightPar(ParSet):
    """
    The parameter set used to hold arguments for modelling the scattered light.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """

    def __init__(self, method=None, finecorr_method=None, finecorr_pad=None, finecorr_order=None, finecorr_mask=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k, values[k]) for k in args[1:]])  # "1:" to skip 'self'

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set

        defaults['method'] = 'model'
        options['method'] = ScatteredLightPar.valid_scattlight_methods()
        dtypes['method'] = str
        descr['method'] = 'Method used to fit the overscan. ' \
                          'Options are: {0}'.format(', '.join(options['method'])) + '. ' + \
                          '\'model\' will the scattered light model parameters derived from a ' \
                          'user-specified frame during their reduction (note, you will need to make sure ' \
                          'that you set appropriate scattlight frames in your .pypeit file for this option). ' \
                          '\'frame\' will use each individual frame to determine the scattered light ' \
                          'that affects this frame. ' \
                          '\'archive\' will use an archival model parameter solution for the scattered ' \
                          'light (note that this option is not currently available for all spectrographs).'

        defaults['finecorr_method'] = None
        options['finecorr_method'] = ScatteredLightPar.valid_finecorr_scattlight_methods()
        dtypes['finecorr_method'] = str
        descr['finecorr_method'] = 'If None, a fine correction to the scattered light will not be performed. ' \
                                   'Otherwise, the allowed methods include: ' \
                                   '{0}'.format(', '.join(options['finecorr_method'])) + '. ' + \
                                   '\'median\' will subtract a constant value from an entire CCD row, based on a ' \
                                   'median of the pixels that are not on slits (see also, \'finecorr_pad\'). ' \
                                   '\'poly\' will fit a polynomial to the scattered light in each row, based ' \
                                   'on the pixels that are not on slits (see also, \'finecorr_pad\').'

        defaults['finecorr_pad'] = 4
        dtypes['finecorr_pad'] = int
        descr['finecorr_pad'] = 'Number of unbinned pixels to extend the slit edges by when masking the slits for ' \
                                'the fine correction to the scattered light.'

        defaults['finecorr_order'] = 2
        dtypes['finecorr_order'] = int
        descr['finecorr_order'] = 'Polynomial order to use for the fine correction to the scattered light ' \
                                  'subtraction. It should be a low value.'

        defaults['finecorr_mask'] = None
        dtypes['finecorr_mask'] = [int, list]
        descr['finecorr_mask'] = 'A list containing the inter-slit regions that the user wishes to mask during ' \
                                 'the fine correction to the scattered light. Each integer corresponds to an ' \
                                 'inter-slit region. For example, "0" corresponds to all pixels left of the leftmost ' \
                                 'slit, while a value of "1" corresponds to all pixels between the first and second ' \
                                 'slit (counting from the left). It should be either a single integer value, or a ' \
                                 'list of integer values. The default (None) means that no inter-slit regions will ' \
                                 'be masked.'

        # Instantiate the parameter set
        super(ScatteredLightPar, self).__init__(list(pars.keys()),
                                                values=list(pars.values()),
                                                defaults=list(defaults.values()),
                                                options=list(options.values()),
                                                dtypes=list(dtypes.values()),
                                                descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])
        parkeys = ['method', 'finecorr_method', 'finecorr_pad', 'finecorr_order', 'finecorr_mask']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for ScatteredLightPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    def validate(self):
        """
        Check the parameters are valid for the provided method.
        """
        if self.data['method'] is not None and self.data['method'] not in self.valid_scattlight_methods():
            raise ValueError("If 'method' is not None it must be one of:\n"+", ".join(self.valid_scattlight_methods()))
        if self.data['finecorr_method'] is not None and self.data['finecorr_method'] not in self.valid_finecorr_scattlight_methods():
            raise ValueError("If 'finecorr_method' is not None it must be one of:\n"+", ".join(self.valid_finecorr_scattlight_methods()))

    @staticmethod
    def valid_scattlight_methods():
        """
        Return the valid scattered light methods.
        """
        return ['model', 'frame', 'archive', 'gaps']

    @staticmethod
    def valid_finecorr_scattlight_methods():
        """
        Return the valid scattered light methods.
        """
        return ['median', 'poly']


class Coadd1DPar(ParSet):
    """
    A parameter set holding the arguments for how to perform 1D coadds

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, ex_value=None, flux_value=None, nmaskedge=None,
                 sn_smooth_npix=None, sigrej_exp=None, wave_method=None, dv=None, dwave=None, dloglam=None,
                 wave_grid_min=None, wave_grid_max=None, spec_samp_fact=None, ref_percentile=None, maxiter_scale=None,
                 sigrej_scale=None, scale_method=None, sn_min_medscale=None, sn_min_polyscale=None,
                 weight_method=None, maxiter_reject=None,
                 lower=None, upper=None, maxrej=None, sn_clip=None, nbests=None, coaddfile=None,
                 mag_type=None, filter=None, filter_mag=None, filter_mask=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Extraction to use
        defaults['ex_value'] = 'OPT'
        options['ex_value'] = Coadd1DPar.valid_ex()
        dtypes['ex_value'] = str
        descr['ex_value'] = "The extraction to coadd, i.e. optimal or boxcar. Must be either 'OPT' or 'BOX'"

        # Fluxed?
        defaults['flux_value'] = True
        dtypes['flux_value'] = bool
        descr['flux_value'] = 'If True (default), the code will coadd the fluxed spectra (i.e. the FLAM) in the ' \
                              'spec1d files. If False, it will coadd the counts.'

        # Mask edge pixels?
        defaults['nmaskedge'] = 2
        dtypes['nmaskedge'] = int
        descr['nmaskedge'] = 'Number of edge pixels to mask. This should be removed/fixed.'

        defaults['sn_smooth_npix'] = None
        dtypes['sn_smooth_npix'] = [int, float]
        descr['sn_smooth_npix'] = 'Number of pixels to median filter by when computing S/N used to decide how to scale ' \
                                  'and weight spectra. If set to None (default), the code will determine the effective ' \
                                  'number of good pixels per spectrum in the stack that is being co-added and use 10% of ' \
                                  'this neff.'

        defaults['sigrej_exp'] = None
        dtypes['sigrej_exp'] = [int, float]
        descr['sigrej_exp'] = 'Rejection threshold used for rejecting exposures with S/N more than sigrej_exp*sigma ' \
                              'above the median S/N. If None (the default), no rejection is performed. Currently, ' \
                              'only available for multi-slit observations.' \

        defaults['wave_method'] = 'linear'
        dtypes['wave_method'] = str
        options['wave_method'] = Coadd1DPar.valid_wave_methods()
        descr['wave_method'] = "Method used to construct wavelength grid for coadding spectra. The routine that creates " \
                               "the wavelength is :func:`~pypeit.core.wavecal.wvutils.get_wave_grid`. The options are:" \
                               " "\
                               "'iref' -- Use the first wavelength array.  " \
                               "'velocity' -- Grid is uniform in velocity.  " \
                               "'log10' -- Grid is uniform in log10(wave). This is the same as velocity.  " \
                               "'linear' -- Grid is uniform in lambda.  " \
                               "'concatenate' -- Meld the input wavelength arrays"

        defaults['dv'] = None
        dtypes['dv'] = [int, float]
        descr['dv'] = "Dispersion in units of km/s in case you want to specify it in the get_wave_grid  (for the 'velocity' option), " \
                    "otherwise a median value is computed from the data."

        defaults['dwave'] = None
        dtypes['dwave'] = [int, float]
        descr['dwave'] = "Dispersion in Angstroms in case you want to specify it in the get_wave_grid  (for the 'linear' option), " \
                    "otherwise a median value is computed from the data."

        defaults['dloglam'] = None
        dtypes['dloglam'] = [int, float]
        descr['dloglam'] = "Dispersion in units of log10(wave) in case you want to specify it in the get_wave_grid  (for the 'velocity' or 'log10' options), " \
                           "otherwise a median value is computed from the data."

        defaults['wave_grid_min'] = None
        dtypes['wave_grid_min'] = [int, float]
        descr['wave_grid_min'] = "Used in case you want to specify the minimum wavelength in your wavelength grid, default=None computes from data"

        defaults['wave_grid_max'] = None
        dtypes['wave_grid_max'] = [int, float]
        descr['wave_grid_max'] = "Used in case you want to specify the maximum wavelength in your wavelength grid, default=None computes from data"

        defaults['spec_samp_fact'] = 1.0
        dtypes['spec_samp_fact'] = float
        descr['spec_samp_fact'] = "Make the wavelength grid  sampling finer (spec_samp_fact < 1.0) or coarser " \
                                  "(spec_samp_fact > 1.0) by this sampling factor. This basically multiples the 'native' " \
                                  "spectral pixels by spec_samp_fact, i.e. units spec_samp_fact are pixels."

        defaults['ref_percentile'] = 70.0
        dtypes['ref_percentile'] = [int, float]
        descr['ref_percentile'] = 'Percentile used for selecting the minimum SNR cut from a reference spectrum used to ' \
                                  'robustly determine the median ratio between spectra. This parameter is used by ' \
                                  'coadd1d.robust_median_ratio as part of the automatic rescaling procedure. Pixels ' \
                                  'above this percentile cut are deemed the "good" pixels and are used to compute the ' \
                                  'ratio of two spectra.  This must be a number between 0 and 100.'

        defaults['maxiter_scale'] = 5
        dtypes['maxiter_scale'] = int
        descr['maxiter_scale'] = 'Maximum number of iterations performed for rescaling spectra.'

        defaults['sigrej_scale'] = 3.0
        dtypes['sigrej_scale'] = [int, float]
        descr['sigrej_scale'] = 'Rejection threshold used for rejecting pixels when rescaling spectra with scale_spec.'



        defaults['scale_method'] = 'auto'
        dtypes['scale_method'] = str
        options['scale_method'] = Coadd1DPar.valid_scale_methods()
        descr['scale_method'] = "Method used to rescale the spectra prior to coadding. The options are:" \
                                " "\
                                "'auto' -- Determine the scaling method automatically based on the S/N ratio which works well.  "\
                                "'poly' -- Polynomial rescaling.  " \
                                "'median' -- Median rescaling  " \
                                "'none' -- Do not rescale.  " \
                                "'hand' -- Pass in hand scaling factors. This option is not well tested."


        defaults['sn_min_medscale'] = 0.5
        dtypes['sn_min_medscale'] = [int, float]
        descr['sn_min_medscale'] = "For scale method set to ``auto``, this sets the minimum SNR for which median scaling is attempted."

        defaults['sn_min_polyscale'] = 2.0
        dtypes['sn_min_polyscale'] = [int, float]
        descr['sn_min_polyscale'] = "For scale method set to ``auto``, this sets the minimum SNR for which polynomial scaling is attempted."

        defaults['weight_method'] = 'auto'
        options['weight_method'] = Coadd1DPar.valid_weight_methods()
        dtypes['weight_method'] = str
        descr['weight_method'] = "Method used to weight the spectra for coadding. The options are:" \
                        " " \
                        "'auto' -- Use constant weights if rms_sn < 3.0, otherwise use wavelength dependent." \
                        "'constant' -- Constant weights based on rms_sn**2" \
                        "'uniform' --  Uniform weighting" \
                        "'wave_dependent' -- Wavelength dependent weights will be used irrespective of the rms_" \
                                            "sn ratio. This option will not work well at low S/N ratio although it is useful for " \
                                            "objects where only a small fraction of the spectral coverage has high S/N ratio " \
                                            "(like high-z quasars)." \
                        "'relative' -- Apply relative weights implying one reference exposure will receive unit " \
                                            "weight at all wavelengths and all others receive relatively wavelength dependent "\
                                            "weights . Note, relative weighting will only work well " \
                                            "when there is at least one spectrum with a reasonable S/N, and a continuum. " \
                                            "This option may only be better when the object being used has a strong " \
                                            "continuum + emission lines. This is particularly useful if you " \
                                            "are dealing with highly variable spectra (e.g. emission lines) and" \
                                            "require a precision better than ~1 per cent." \
                        "'ivar' -- Use inverse variance weighting. This is not well tested and should probably be deprecated."

        defaults['maxiter_reject'] = 5
        dtypes['maxiter_reject'] = int
        descr['maxiter_reject'] = 'Maximum number of iterations for stacking and rejection. The code stops iterating ' \
                                  'either when the output mask does not change betweeen successive iterations or when ' \
                                  'maxiter_reject is reached.'
        defaults['lower'] = 3.0
        dtypes['lower'] = [int, float]
        descr['lower'] = 'Lower rejection threshold used for rejecting pixels when combining spectra in units of sigma.'

        defaults['upper'] = 3.0
        dtypes['upper'] = [int, float]
        descr['upper'] = 'Upper rejection threshold used for rejecting pixels when combining spectra in units of sigma.'

        defaults['maxrej'] = None
        dtypes['maxrej'] = int
        descr['maxrej'] = 'Coadding performs iterative rejection by comparing each exposure to a preliminary stack of ' \
                          'all the exposures. If this parameter is set then it will not reject more than maxrej pixels ' \
                          'per iteration of this rejection. The default is None, which means no maximum on rejected pixels.'

        defaults['sn_clip'] = 30.0
        dtypes['sn_clip'] = [int, float]
        descr['sn_clip'] = 'Errors are capped during rejection so that the S/N is never greater than sn_clip. This ' \
                           'prevents overly aggressive rejection in high S/N ratio spectrum which neverthless differ ' \
                           'at a level greater than the formal S/N due to systematics.'

        defaults['nbests'] = None
        dtypes['nbests'] = [list, int]
        descr['nbests'] = 'Number of orders to use for estimating the per exposure weights. Default is None, ' \
                          'which will just use one fourth of the total number of orders. This is only used for Echelle'

        # For scaling to an input filter magnitude
        defaults['filter'] = 'none'
        dtypes['filter'] = str
        descr['filter'] = 'Filter for scaling.  See flux_calib.load_fitler_file() for naming.  Ignore if none'

        defaults['mag_type'] = 'AB'
        dtypes['mag_type'] = str
        descr['mag_type'] = 'Magnitude type.  AB is the only option currently allowed'

        defaults['filter_mag'] = None
        dtypes['filter_mag'] = float
        descr['filter_mag'] = 'Magnitude of the source in the given filter'

        defaults['filter_mask'] = None
        dtypes['filter_mask'] = [str, list]
        descr['filter_mask'] = 'List of wavelength regions to mask when doing the scaling (`i.e.`, occasional junk pixels). '\
                               'Colon and comma separateed, e.g.   5552:5559,6010:6030'

        defaults['coaddfile'] = None
        dtypes['coaddfile'] = str
        descr['coaddfile'] = 'Output filename'

        # Instantiate the parameter set
        super(Coadd1DPar, self).__init__(list(pars.keys()),
                                         values=list(pars.values()),
                                         defaults=list(defaults.values()),
                                         dtypes=list(dtypes.values()),
                                         descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])
        parkeys = ['ex_value', 'flux_value', 'nmaskedge', 'sn_smooth_npix', 'sigrej_exp',
                   'wave_method', 'dv', 'dwave', 'dloglam', 'wave_grid_min', 'wave_grid_max',
                   'spec_samp_fact', 'ref_percentile', 'maxiter_scale', 'sigrej_scale', 'scale_method',
                   'sn_min_medscale', 'sn_min_polyscale', 'weight_method', 'maxiter_reject', 'lower', 'upper',
                   'maxrej', 'sn_clip', 'nbests', 'coaddfile',
                   'filter', 'mag_type', 'filter_mag', 'filter_mask']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for Coadd1DPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    def validate(self):
        """
        Check the parameters are valid for the provided method.
        """
        allowed_extensions = self.valid_ex()
        if self.data['ex_value'] not in allowed_extensions:
            raise ValueError("'ex_value' must be one of:\n" + ", ".join(allowed_extensions))

        allowed_wave_methods = self.valid_wave_methods()
        if self.data['wave_method'] not in allowed_wave_methods:
            raise ValueError("'wave_method' must be one of:\n" + ", ".join(allowed_wave_methods))

        allowed_scale_methods = self.valid_scale_methods()
        if self.data['scale_method'] not in allowed_scale_methods:
            raise ValueError("'scale_method' must be one of:\n" + ", ".join(allowed_scale_methods))

        allowed_weight_methods = self.valid_weight_methods()
        if self.data['weight_method'] not in allowed_weight_methods:
            raise ValueError("'weight_method' must be one of:\n" + ", ".join(allowed_weight_methods))



    @staticmethod
    def valid_ex():
        """
        Return the valid flat-field methods
        """
        return ['BOX', 'OPT']


    @staticmethod
    def valid_wave_methods():
        """ Return the valid options for the wavelength grid of spectra. """

        return ['iref', 'velocity', 'log10', 'linear', 'concatenate']

    @staticmethod
    def valid_scale_methods():
        """ Return the valid options for the scaling of spectra. """

        return ['auto', 'poly', 'median', 'none', 'hand']

    @staticmethod
    def valid_weight_methods():
        """ Return the valid options for the weighting of spectra. """

        return ['auto', 'constant', 'uniform', 'wave_dependent', 'relative', 'ivar']



class Coadd2DPar(ParSet):
    """
    A parameter set holding the arguments for how to perform 2D coadds

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, only_slits=None, exclude_slits=None, offsets=None, spat_toler=None, weights=None, user_obj_ids=None,
                 use_slits4wvgrid=None, manual=None, wave_method=None, spec_samp_fact=None, spat_samp_fact=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        defaults['only_slits'] = None
        dtypes['only_slits'] = [str, list]
        descr['only_slits'] = 'Restrict coaddition to one or more of slits. Example syntax -- ' \
                              'DET01:175,DET02:205 or MSC02:2234. This and ``exclude_slits`` ' \
                              'are mutually exclusive. If both are provided, ``only_slits`` takes precedence.'

        defaults['exclude_slits'] = None
        dtypes['exclude_slits'] = [str, list]
        descr['exclude_slits'] = 'Exclude one or more slits from the coaddition. Example syntax -- ' \
                                 'DET01:175,DET02:205 or MSC02:2234. This and ``only_slits`` ' \
                                 'are mutually exclusive. If both are provided, ``only_slits`` takes precedence.'

        defaults['offsets'] = 'auto'
        dtypes['offsets'] = [str, list]
        descr['offsets'] = 'Offsets for the images being combined (spat pixels). Options are: ' \
                           '``maskdef_offsets``, ``header``, ``auto``, and a list of offsets. ' \
                           'Use ``maskdef_offsets`` to use the offsets computed during the slitmask design matching ' \
                           '(currently available for these :ref:`slitmask_info_instruments` only). If equal ' \
                           'to ``header``, the dither offsets recorded in the header, when available, will be used. ' \
                           'If ``auto`` is chosen, PypeIt will try to compute the offsets using a reference object ' \
                           'with the highest S/N, or using a list of object ids selected by the user (see ``user_obj_ids``). ' \
                           'If a list of offsets is provided, PypeIt will use it.'

        defaults['spat_toler'] = 5
        dtypes['spat_toler'] = int
        descr['spat_toler'] = 'This parameter provides the desired tolerance in spatial pixel used ' \
                              'to identify slits in different exposures'

        # Offsets
        defaults['use_slits4wvgrid'] = False
        dtypes['use_slits4wvgrid'] = bool
        descr['use_slits4wvgrid'] = 'If True, use the slits to set the trace down the center'

        # Weights
        defaults['weights'] = 'auto'
        dtypes['weights'] = [str, list]
        descr['weights'] = 'Mode for the weights used to coadd images. Options are: ' \
                           '``auto``, ``uniform``, or a list of weights. ' \
                           'If a list of weights is provided, PypeIt will use it.' \
                           'if ``uniform`` is used, uniform weights will be applied.' \
                           'If ``auto`` is used, PypeIt will try to compute the weights ' \
                           'using a reference object with the highest S/N, or using a list ' \
                           'of object ids selected by the user indicating a reference object ' \
                           'in each exposure (see ``user_obj_ids``). If the reference object ' \
                           'is not found, the code will use uniform weights. '

        # object to use for weights and offsets
        defaults['user_obj_ids'] = None
        dtypes['user_obj_ids'] = list
        descr['user_obj_ids'] = 'List of unique object identifiers (integers) that the user wants to use '\
                                'to compute the weights and/or the offsets for coadding images. '\
                                'For longslit/multislit spectroscopy, provide the ``SPAT_PIXPOS_ID`` '\
                                'of the object in each of the exposures. For echelle spectroscopy, '\
                                'provide the ``ECH_FRACPOS_ID`` of the object in each exposure. ' \
                                'These unique object identifiers can be found in the spec1d*.txt ' \
                                'files for each exposure. See :doc:`out_spec1D` for more info about ' \
                                '``SPAT_PIXPOS_ID`` and ``ECH_FRACPOS_ID``. This parameter must always ' \
                                'be a list of the same length as the number of exposures being coadded. ' \
                                'If this parameter is not ``None``, it will be used to compute the offsets ' \
                                'only if ``offsets = auto``, and it will used to compute the weights ' \
                                'only if ``weights = auto``.'


        # TODO: Why is this spat:spec and not spec:spat like everything else??
        # manual extraction
        defaults['manual'] = None
        dtypes['manual'] = [str, list]
        descr['manual'] = 'Manual extraction parameters for eac aperture to extract.  For a ' \
                          'single detector, use det:spat:spec:fwhm:boxcar_radius.  For a ' \
                          'mosiac, use ``(det1,det2,...):spat:spec:fwhm:boxcar_radius``, where ' \
                          '``(det1,det2,...)`` is the list of detectors in the mosaic.  ' \
                          'Multiple manual extraction apertures are separated by semicolons; ' \
                          'e.g., ``(1,2,3):22.4:608.1:3.; (1,2,3):82.4:608.1:3.``.  Note ' \
                          '``spat,spec`` are in the pixel coordinates of the pseudo-image ' \
                          'generated by COADD2D; ``fwhm`` is in pixels, and ``boxcar_radius`` ' \
                           'is optional and **in pixels (not arcsec!)**.'

        # wave method
        defaults['wave_method'] = None
        dtypes['wave_method'] = str
        descr['wave_method'] = "Argument to :func:`~pypeit.core.wavecal.wvutils.get_wave_grid` method, which determines how " \
                               "the 2d coadd wavelength grid is constructed. The default is None, which will use a linear grid" \
                               "for longslit/multislit coadds and a log10 grid for echelle coadds. " \
                               "Currently supported options with 2d coadding are:" \
                                  "* 'iref' -- Use one of the exposures (the first) as the reference for the wavelength grid " \
                                  "* 'velocity' -- Grid is uniform in velocity" \
                                  "* 'log10'  -- Grid is uniform in log10(wave). This is the same as velocity." \
                                  "* 'linear' -- Grid is uniform in wavelength" \


        defaults['spec_samp_fact'] = 1.0
        dtypes['spec_samp_fact'] = float
        descr['spec_samp_fact'] = "Make the wavelength grid sampling finer (``spec_samp_fact`` less than 1.0)" \
                                  "or coarser (``spec_samp_fact`` greater than 1.0) by this sampling factor." \
                                  "This  multiples the 'native' spectral pixel size by ``spec_samp_fact``," \
                                  "i.e. the units of ``spec_samp_fact`` are pixels."


        defaults['spat_samp_fact'] = 1.0
        dtypes['spat_samp_fact'] = float
        descr['spat_samp_fact'] = "Make the spatial sampling finer (``spat_samp_fact`` less" \
                "than 1.0) or coarser (``spat_samp_fact`` greather than 1.0) by" \
                "this sampling factor. This basically multiples the 'native'" \
                "spatial pixel size by ``spat_samp_fact``, i.e. the units of" \
                "``spat_samp_fact`` are pixels."


        # Instantiate the parameter set
        super(Coadd2DPar, self).__init__(list(pars.keys()),
                                                 values=list(pars.values()),
                                                 defaults=list(defaults.values()),
                                                 dtypes=list(dtypes.values()),
                                                 descr=list(descr.values()))


        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])
        parkeys = ['only_slits', 'exclude_slits', 'offsets', 'spat_toler', 'weights', 'user_obj_ids',
                   'use_slits4wvgrid', 'manual', 'wave_method', 'spec_samp_fact', 'spat_samp_fact']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for Coadd2DPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)


    def validate(self):
        """
        Check the parameters are valid for the provided method.
        """
        allowed_wave_methods = ['iref', 'velocity', 'log10', 'linear']
        if self.data['wave_method'] is not None \
                and self.data['wave_method'] not in allowed_wave_methods:
            raise ValueError(f"If 'wave_method' must be one of {', '.join(allowed_wave_methods)}")

        # Check if the user defined a manual extraction aperture in a mosaic
        if self['manual'] is not None:
            self['manual'] = ';'.join(parse.fix_config_par_image_location(self['manual']))


# TODO: This needs to be broken up into parameters that are relevant to the
# basic reduction and those needed for afterburn scripts like coadding.
class CubePar(ParSet):
    """
    The parameter set used to hold arguments for functionality relevant
    to cube generation (primarily for IFU data).

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """

    def __init__(self, slit_spec=None, weight_method=None, save_native=None, save_separate=None, combine=None,
                 output_filename=None, sensfile=None, alignment_method=None, method=None, extraction=None,
                 reference_image=None, save_whitelight=None, whitelight_range=None,
                 ra_min=None, ra_max=None, dec_min=None, dec_max=None, wave_min=None, wave_max=None,
                 spatial_delta=None, wave_delta=None, astrometric=None, scale_corr=None,
                 skysub_frame=None, spat_flexure_tol=None, spec_subpixel=None, spat_subpixel=None,
                 slice_subpixel=None, correct_dar=None, weights_init_obj_pos=None,
                 sn_smooth_npix=None, subtract_second_order=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k, values[k]) for k in args[1:]])  # "1:" to skip 'self'

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set

        # Extraction of the cube
        defaults['extraction'] = CubeExtractionPar()
        dtypes['extraction'] = [ ParSet, dict ]
        descr['extraction'] = 'Parameters for cube spectral extraction algorithms'

        # Cube Parameters
        defaults['slit_spec'] = True
        dtypes['slit_spec'] = [bool]
        descr['slit_spec'] = 'If the data use slits in one spatial direction, set this to True. ' \
                             'If the data uses fibres for all spaxels, set this to False.'

        defaults['weight_method'] = 'auto'
        options['weight_method'] = Coadd1DPar.valid_weight_methods()
        dtypes['weight_method'] = str
        descr['weight_method'] = "Method used to weight the spectra for coadding. The options are:" \
                        " " \
                        "'auto' -- Use constant weights if rms_sn < 3.0, otherwise use wavelength dependent." \
                        "'constant' -- Constant weights based on rms_sn**2" \
                        "'uniform' --  Uniform weighting" \
                        "'wave_dependent' -- Wavelength dependent weights will be used irrespective of the rms_" \
                                            "sn ratio. This option will not work well at low S/N ratio although it is useful for " \
                                            "objects where only a small fraction of the spectral coverage has high S/N ratio " \
                                            "(like high-z quasars)." \
                        "'relative' -- Apply relative weights implying one reference exposure will receive unit " \
                                            "weight at all wavelengths and all others receive relatively wavelength dependent "\
                                            "weights . Note, relative weighting will only work well " \
                                            "when there is at least one spectrum with a reasonable S/N, and a continuum. " \
                                            "This option may only be better when the object being used has a strong " \
                                            "continuum + emission lines. This is particularly useful if you " \
                                            "are dealing with highly variable spectra (e.g. emission lines) and" \
                                            "require a precision better than ~1 per cent." \
                        "'ivar' -- Use inverse variance weighting. This is not well tested and should probably be deprecated."


        defaults['save_native'] = False
        dtypes['save_native'] = [bool]
        descr['save_native'] = (
            'If set to True, PypeIt will write spec3d datacube files for each of the '
            'input spec2d files, at the native sampling of the instrument. These '
            'datacubes contain the data of the spec2d files without further '
            'spatial processing: each column is one slice, and each row is one '
            'pixel along the slices. The differential atmospheric refraction is '
            'not corrected (see ``correct_dar``), and any alignment offsets are '
            'applied to the WCS.'
        )

        defaults['save_separate'] = False
        dtypes['save_separate'] = [bool]
        descr['save_separate'] = ('If set to True, PypeIt will write spec3d datacube files for each of the '
                                  'input spec2d files, at the final (combined) sampling of the instrument.')

        defaults['combine'] = False
        dtypes['combine'] = [bool]
        descr['combine'] = 'If set to True, the input frames will be combined. Otherwise, a separate ' \
                           'datacube will be generated for each input spec2d file, and will be saved as ' \
                           'a spec3d file.'

        defaults['output_filename'] = ""
        dtypes['output_filename'] = str
        descr['output_filename'] = 'If combining multiple frames, this string sets the output filename of ' \
                                   'the combined datacube. If combine=False, the output filenames will be ' \
                                   'prefixed with ``spec3d_*``'

        defaults['sensfile'] = None
        dtypes['sensfile'] = str
        descr['sensfile'] = 'Filename of a sensitivity function to use to flux calibrate your datacube. ' \
                            'The sensitivity function file will also be used to correct the relative scales ' \
                            'of the slits.'

        defaults['alignment_method'] = 'phase'
        dtypes['alignment_method'] = str
        options['alignment_method'] = CubePar.valid_alignment_methods()
        descr['alignment_method'] = (
            'Whitelight images of all input frames will be generated and spatially aligned using either a '
            'reference image (see ``reference_image``) or the whitelight '
            'image of the first spec2d listed in the coadd3d file. This parameter allows you to set the '
            'method used to spatially align the datacubes. The current allowed options include "none", "phase", '
            '"cc", "fit", and "user". Setting ``alignment_method = phase`` (the default) will use a phase '
            'cross-correlation method to determine the offsets, where the cross-correlation is always with '
            'respect to a reference image. To use an ordinary cross-correlation, set ``alignment_method = cc``. '
            'To use the phase cross-correlation, you need to install the scikit-image package; otherwise the '
            'the standard scipy cross-correlation method (i.e. ``alignment_method = cc``) will be used. '
            'Setting ``alignment_method = fit`` requires that photutils is installed. For each '
            'datacube being combined, a 2D Gaussian is fit the brightest point-like object found '
            'in each whitelight image and used to set the alignment coordinate. Setting ``alignment_method = user`` '
            'allows the user to specify the offsets (i.e. Delta RA x cos(dec) and Delta Dec, both in arcsec) '
            'in the spec2d block of the coadd3d file. See the documentation for examples of this usage. Finally,'
            'setting ``alignment_method = none`` will turn off the alignment, and use only the world coordinate '
            'system specified in the input spec2d files.')

        defaults['reference_image'] = None
        dtypes['reference_image'] = str
        descr['reference_image'] = 'White light image of a previously combined datacube. The white light ' \
                                   'image will be used as a reference when calculating the offsets of the ' \
                                   'input spec2d files. Ideally, the reference image should have the same ' \
                                   'shape as the data to be combined (i.e. set the ra_min, ra_max etc. params ' \
                                   'so they are identical to the reference image).'

        defaults['save_whitelight'] = False
        dtypes['save_whitelight'] = bool
        descr['save_whitelight'] = 'Save a white light image of the combined datacube. The output filename ' \
                                   'will be given by the "output_filename" variable with a suffix "_whitelight". ' \
                                   'Note that the white light image collapses the flux along the wavelength axis, ' \
                                   'so some spaxels in the 2D white light image may have different wavelength ' \
                                   'ranges. To set the wavelength range, use the "whitelight_range" parameter. ' \
                                   'If combine=False, the individual spec3d files will have a suffix "_whitelight".'

        defaults['whitelight_range'] = [None, None]
        dtypes['whitelight_range'] = list
        descr['whitelight_range'] = 'A two element list specifying the wavelength range over which to generate the ' \
                                    'white light image. The first (second) element is the minimum (maximum) ' \
                                    'wavelength to use. If either of these elements are None, PypeIt will ' \
                                    'automatically use a wavelength range that ensures all spaxels have the ' \
                                    'same wavelength coverage. Note, if you are using a reference_image to align ' \
                                    'all frames, it is preferable to use the same white light wavelength range ' \
                                    'for all white light images. For example, you may wish to use an emission ' \
                                    'line map to register two frames.' \

        defaults['method'] = "subpixel"
        options['method'] = ["subpixel", "ngp"]
        dtypes['method'] = str
        descr['method'] = 'What method should be used to generate the datacube. There are currently two options: ' \
                          '(1) "subpixel" (default) - this algorithm divides each pixel in the spec2d frames ' \
                          'into subpixels, and assigns each subpixel to a voxel of the datacube. Flux is conserved, ' \
                          'but voxels are correlated, and the error spectrum does not account for covariance between ' \
                          'adjacent voxels. See also, spec_subpixel and spat_subpixel. ' \
                          '(2) "ngp" (nearest grid point) - this algorithm is effectively a 3D histogram. Flux is ' \
                          'conserved, voxels are not correlated, however this option suffers the same downsides as ' \
                          'any histogram; the choice of bin sizes can change how the datacube appears. This algorithm ' \
                          'takes each pixel on the spec2d frame and puts the flux of this pixel into one voxel in the ' \
                          'datacube. Depending on the binning used, some voxels may be empty (zero flux) while a ' \
                          'neighboring voxel might contain the flux from two spec2d pixels. Note that all spec2d ' \
                          'pixels that contribute to the same voxel are inverse variance weighted (e.g. if two ' \
                          'pixels have the same variance, the voxel would be assigned the average flux of the two ' \
                          'pixels).'

        defaults['spec_subpixel'] = 5
        dtypes['spec_subpixel'] = int
        descr['spec_subpixel'] = 'When method=subpixel, spec_subpixel sets the subpixellation scale of ' \
                                 'each detector pixel in the spectral direction. The total number of subpixels ' \
                                 'in each pixel is given by spec_subpixel x spat_subpixel. The default option ' \
                                 'is to divide each spec2d pixel into 25 subpixels during datacube creation. ' \
                                 'See also, spat_subpixel and slice_subpixel.'

        defaults['spat_subpixel'] = 5
        dtypes['spat_subpixel'] = int
        descr['spat_subpixel'] = 'When method=subpixel, spat_subpixel sets the subpixellation scale of ' \
                                 'each detector pixel in the spatial direction. The total number of subpixels ' \
                                 'in each pixel is given by spec_subpixel x spat_subpixel. The default option ' \
                                 'is to divide each spec2d pixel into 25 subpixels during datacube creation. ' \
                                 'See also, spec_subpixel and slice_subpixel.'

        defaults['slice_subpixel'] = 5
        dtypes['slice_subpixel'] = int
        descr['slice_subpixel'] = 'When method=subpixel, slice_subpixel sets the subpixellation scale of ' \
                                  'each IFU slice. The default option is to divide each slice into 5 sub-slices ' \
                                  'during datacube creation. See also, spec_subpixel and spat_subpixel.'

        defaults['ra_min'] = None
        dtypes['ra_min'] = float
        descr['ra_min'] = 'Minimum RA to use when generating the WCS. If None, the default is minimum RA ' \
                          'based on the WCS of all spaxels. Units should be degrees.'

        defaults['ra_max'] = None
        dtypes['ra_max'] = float
        descr['ra_max'] = 'Maximum RA to use when generating the WCS. If None, the default is maximum RA ' \
                          'based on the WCS of all spaxels. Units should be degrees.'

        defaults['dec_min'] = None
        dtypes['dec_min'] = float
        descr['dec_min'] = 'Minimum DEC to use when generating the WCS. If None, the default is minimum DEC ' \
                           'based on the WCS of all spaxels. Units should be degrees.'

        defaults['dec_max'] = None
        dtypes['dec_max'] = float
        descr['dec_max'] = 'Maximum DEC to use when generating the WCS. If None, the default is maximum DEC ' \
                           'based on the WCS of all spaxels. Units should be degrees.'

        defaults['wave_min'] = None
        dtypes['wave_min'] = float
        descr['wave_min'] = 'Minimum wavelength to use when generating the WCS. If None, the default is ' \
                            'minimum wavelength based on the WCS of all spaxels. Units should be Angstroms.'

        defaults['wave_max'] = None
        dtypes['wave_max'] = float
        descr['wave_max'] = 'Maximum wavelength to use when generating the WCS. If None, the default is ' \
                            'maximum wavelength based on the WCS of all spaxels. Units should be Angstroms.'

        defaults['spatial_delta'] = None
        dtypes['spatial_delta'] = float
        descr['spatial_delta'] = 'The spatial size of each spaxel to use when generating the WCS (in arcsec). ' \
                                 'If None, the default is set by the spectrograph file.'

        defaults['wave_delta'] = None
        dtypes['wave_delta'] = float
        descr['wave_delta'] = 'The wavelength step to use when generating the WCS (in Angstroms). ' \
                                'If None, the default is set by the wavelength solution.'

        defaults['astrometric'] = True
        dtypes['astrometric'] = bool
        descr['astrometric'] = 'If true, an astrometric correction will be applied using the alignment frames.'

        defaults['scale_corr'] = None
        dtypes['scale_corr'] = str
        descr['scale_corr'] = 'This option performs a small correction for the relative spectral illumination ' \
                              'scale of different spec2D files. Specify the relative path+file to the spec2D ' \
                              'file that you would like to use for the relative scaling. If you want to perform ' \
                              'this correction, it is best to use the spec2d file with the highest S/N sky spectrum. ' \
                              'You should choose the same frame for both the standards and science frames.'

        defaults['correct_dar'] = True
        dtypes['correct_dar'] = bool
        descr['correct_dar'] = (
            'If True, the data will be corrected for differential atmospheric refraction '
            '(DAR). This does not apply to the datacubes at the native sampling '
            '(``save_native``).'
        )

        defaults['subtract_second_order'] = False
        dtypes['subtract_second_order'] = bool
        descr['subtract_second_order'] = (
            'If True, the second-order light is subtracted from the data.  This light comes from '
            'the target at shorter wavelengths, and is predicted from the same frame, so it can '
            'only be subtracted where these shorter wavelengths are in the data.  Currently, this '
            'is only available for GTC/MAAT, with the R300B and R1000B grisms.  If you use this '
            'option for the science frames, the sensitivity function must also account for the '
            'second-order light, which is done automatically by ``pypeit_sensfunc``.'
        )

        defaults['skysub_frame'] = 'image'
        dtypes['skysub_frame'] = str
        descr['skysub_frame'] = 'Set the sky subtraction to be implemented. The default behaviour is to subtract ' \
                                'the sky using the model that is derived from each individual image (i.e. set ' \
                                'this parameter to "image"). To turn off sky subtraction completely, set this ' \
                                'parameter to "none" (all lowercase). Finally, if you want to use a different frame ' \
                                'for the sky subtraction, specify the relative path+file to the spec2D file that you ' \
                                'would like to use for the sky subtraction. The model fit to the sky of the specified ' \
                                'frame will be used. Note, the sky and science frames do not need to have the same ' \
                                'exposure time; the sky model will be scaled to the science frame based on the ' \
                                'relative exposure time.'

        defaults['spat_flexure_tol'] = 0.2
        dtypes['spat_flexure_tol'] = [int, float]
        descr['spat_flexure_tol'] = (
            'The largest difference (in pixels) between the slit edges of a science frame and '
            'those of the frame used for its sky subtraction (``skysub_frame``) or relative '
            'scale correction (``scale_corr``), when that is a different frame.  The image of '
            'that frame is applied to the science frame pixel by pixel, so the slit edges of '
            'the two frames, including their spatial flexure, should be at the same position.  '
            'If they differ by more than this tolerance, an error is raised; if they differ by '
            'less, a warning is printed.'
        )

        # manual extraction
        defaults['weights_init_obj_pos'] = None
        dtypes['weights_init_obj_pos'] = str
        descr['weights_init_obj_pos'] = (
            'The initial guess for the object position in the image for computing the optimal '
            'weighting.  If set, this value will be input into '
            ':func:`~pypeit.core.datacube.fitGaussian2D` as the initial guess for the object '
            'position.  The 2D Gaussian fit will then be performed with the position constrained '
            'to be within +/- fwhm/3 in x and y.  If not set, the position will be determined by '
            'running DAOStarFinder on the image.  Formatting follows the manual extraction '
            'parameters convention, i.e. x:y.  The x,y values are the image coordinates read '
            'from Ginga or DS9.  In numpy terms, if the image has shape (ny, nx), a position '
            '(x, y) refers to image[y, x].'
        )

        defaults['sn_smooth_npix'] = None
        dtypes['sn_smooth_npix'] = [int, float]
        descr['sn_smooth_npix'] = 'Number of pixels to median filter by when computing S/N used to decide how to scale ' \
                                  'and weight spectra. If set to None (default), the code will determine the effective ' \
                                  'number of good pixels per spectrum in the stack that is being co-added and use 10% of ' \
                                  'this neff.'


        # Instantiate the parameter set
        super(CubePar, self).__init__(list(pars.keys()),
                                      values=list(pars.values()),
                                      defaults=list(defaults.values()),
                                      options=list(options.values()),
                                      dtypes=list(dtypes.values()),
                                      descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])

        # Basic keywords
        parkeys = ['slit_spec', 'output_filename', 'sensfile', 'save_native', 'save_separate', 'save_whitelight',
                   'reference_image', 'extraction', 'method',
                   'spec_subpixel', 'spat_subpixel', 'slice_subpixel',
                   'ra_min', 'ra_max', 'dec_min', 'dec_max',
                   'wave_min', 'wave_max', 'spatial_delta', 'wave_delta', 'weight_method', 'alignment_method', 'combine',
                   'astrometric', 'scale_corr', 'skysub_frame', 'spat_flexure_tol',
                   'whitelight_range', 'correct_dar', 'weights_init_obj_pos', 'sn_smooth_npix',
                   'subtract_second_order']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for CubePar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None

        pk = 'extraction'
        kwargs[pk] = CubeExtractionPar.from_dict(cfg[pk]) if pk in k else None

        return cls(**kwargs)

    def validate(self):
        # Check the skysub options
        allowed_skysub_options = ["none", "image", ""]  # Note, "None" is treated as None which gets assigned to the default value "image".
        if self.data['skysub_frame'] not in allowed_skysub_options:
            # Check if the supplied name exists
            if not os.path.exists(self.data['skysub_frame']):
                raise ValueError("The 'skysub_frame' must be one of:\n" + ", ".join(allowed_skysub_options) +
                                 "\nor, the relative path to a spec2d file.")
        if len(self.data['whitelight_range']) != 2:
            raise ValueError("The 'whitelight_range' must be a two element list of either NoneType or float")
        if self.data['spat_flexure_tol'] < 0:
            raise ValueError("The 'spat_flexure_tol' must not be negative.")

        allowed_weight_methods = Coadd1DPar.valid_weight_methods()
        if self.data['weight_method'] not in allowed_weight_methods:
            raise ValueError("'weight_method' must be one of:\n" + ", ".join(allowed_weight_methods))

    @staticmethod
    def valid_alignment_methods():
        """
        Return the valid method identifiers for registration
        """
        return ['none', 'user', 'phase', 'cc', 'fit']




# TODO: The `manual` parameter below currently only supports a single `x:y`
# position. `ManualCubeExtractionObj.parse()` (pypeit/manual_extract.py) already
# parses the documented `x:y:fwhm:boxcar_radius` format and semi-colon-separated
# multiple positions, but neither per-object FWHM/boxcar-radius overrides nor
# multi-object extraction is yet consumed downstream (e.g. in
# `datacube.extract_point_source()`). Add support for these elements in a future
# PR once that integration work is ready, and update `manual`'s description and
# `validate()` accordingly.
class CubeExtractionPar(ParSet):
    """
    The parameter set used to hold arguments for functionality relevant to
    extracting 1D spectra from IFU datacubes.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """

    def __init__(self, output_filename=None, whitelight_range=None, fwhm=None,
                 snr_thresh=None,  manual=None, boxcar_radius=None, opt_prof_method=None,
                 skysub_resid=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k, values[k]) for k in args[1:]])  # "1:" to skip 'self'

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set

        defaults['output_filename'] = None
        dtypes['output_filename'] = str
        descr['output_filename'] = 'basename for output files, i.e. outputs will be written to ' \
                                   'spec1d_basename.fits and spec2d_basename.fits. Default is None, which ' \
                                   'means that the basename will be taken from the input file.'

        defaults['whitelight_range'] = [None, None]
        dtypes['whitelight_range'] = list
        descr['whitelight_range'] = 'A two element list specifying the wavelength range over which to generate the ' \
                                    'white light image. The first (second) element is the minimum (maximum) ' \
                                    'wavelength to use. If either of these elements are None, PypeIt will ' \
                                    'automatically use a wavelength range that ensures all spaxels have the ' \
                                    'same wavelength coverage.'



        # Object finding parameters
        defaults['fwhm'] = 1.5
        dtypes['fwhm'] = [int, float]
        descr['fwhm'] = 'FWHM of the PSF in arcseconds. Used to determine the degree of smoothing of the ' \
                        'whitelight image, the kernel size for the initial object finding, and the bounds of ' \
                        'the parameters for the 2D Gaussian fit. Note that if the opt_prof_method is set to ' \
                        '\'user_gauss\', this parameter will also be used as the FWHM of the 2D (symmetric) ' \
                        'Gaussian spatial profile for optimal extraction. Default is 1.5 arcseconds.'

        defaults['snr_thresh'] = 5.0
        dtypes['snr_thresh'] = [int, float]
        descr['snr_thresh'] = 'The signal-to-noise ratio threshold to use when determining the initial ' \
                              'object position in the whitelight image with DAOStarFinder' \
                              ' (this is the nsigma parameter in :func:`~pypeit.core.datacube.fitGaussian2D`)'

        # manual extraction
        defaults['manual'] = None
        dtypes['manual'] = str
        descr['manual'] = (
            'Manual extraction position for pypeit_extract_datacube, in the format ``x:y``, '
            'where x,y are the image coordinates read from Ginga or DS9.  In numpy terms, if '
            'the image has shape (ny, nx), a position (x, y) refers to image[y, x].  Manual '
            'extraction is currently only possible for a single object; a semi-colon-separated '
            'list of multiple x:y positions is not supported and will raise an error.'
        )

        defaults['boxcar_radius'] = None
        dtypes['boxcar_radius'] = [int, float]
        descr['boxcar_radius'] = (
            'Radius of the circular boxcar (in arcseconds) to use for the extraction.  By '
            'default, the radius will be set to 4 times the sigma of the 2D Gaussian fit to '
            'the whitelight image.'
        )

        #Extraction parameters
        defaults['opt_prof_method'] = 'fit_gauss'
        options['opt_prof_method'] = CubeExtractionPar.valid_opt_prof_methods()
        dtypes['opt_prof_method'] = str
        descr['opt_prof_method'] = (
            'The method to be used to determine the object spatial profile for optimal '
            'extraction. Options are ``\'fit_gauss\'`` (default), ``\'user_gauss\'``, or '
            '``\'whitelight\'``: ``\'fit_gauss\'`` uses the (possibly asymmetric) 2D Gaussian '
            'fit to the whitelight image, which was used to determine the object position.  This '
            'creates a model using :func:`~pypeit.core.datacube.fitGaussian2D` but the offset is '
            'set to zero.  ``\'user_gauss\'`` uses a 2D symmetric Gaussian profile. The FWHM of '
            'the Gaussian is determined by the fwhm parameter, which was also used for '
            'the object finding.  Note that this assumes the spatial pixel (spaxel) sampling is '
            'the same in both x and y.  ``\'whitelight\'`` uses the whitelight image to determine '
            'a non-parametric spatial profile. The whitelight image is smoothed with a Gaussian '
            'kernel of width 0.5*sigma, where sigma is the standard deviation (fwhm/2.35) '
            'corresponding to the fwhm parameter.'
        )


        defaults['skysub_resid'] = True
        dtypes['skysub_resid'] = bool
        descr['skysub_resid'] = ('If True, the residual sky in the cube will be subtracted before extraction. '
                                 'The residual sky in the whitelight image will also be subtracted.')

        # Instantiate the parameter set
        super(CubeExtractionPar, self).__init__(list(pars.keys()),
                                      values=list(pars.values()),
                                      defaults=list(defaults.values()),
                                      options=list(options.values()),
                                      dtypes=list(dtypes.values()),
                                      descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])

        # Basic keywords
        parkeys = ['output_filename', 'whitelight_range', 'fwhm',
                'snr_thresh', 'manual', 'boxcar_radius', 'opt_prof_method', 'skysub_resid']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for CubePar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    def validate(self):
        # Check the skysub options
        if len(self.data['whitelight_range']) != 2:
            raise ValueError("The 'whitelight_range' must be a two element list of either NoneType or float")

        allowed_opt_prof_methods = CubeExtractionPar.valid_opt_prof_methods()
        if self.data['opt_prof_method'] not in allowed_opt_prof_methods:
            raise ValueError("'opt_prof_method' must be one of:\n" + ", ".join(allowed_opt_prof_methods))

        # Check that only x and y are provided for manual extraction, and that
        # only a single object is requested. A semi-colon-separated string
        # (e.g. '10:20;30:40') would otherwise be silently accepted here and
        # correctly parsed into multiple positions downstream by
        # ManualCubeExtractionObj.parse() -- the x,y values all cast to
        # floats without error -- but only the first position is ever used
        # (see coadd3d.py's manual_position = (spatx[0], spaty[0])), so
        # anything past the first object would be silently dropped. Allowing
        # multiple manual extraction positions is left for future
        # development; reject the semi-colon explicitly for now.
        if self.data['manual'] is not None:
            if ';' in self.data['manual']:
                raise ValueError("Manual extraction parameters must specify a single object; only "
                                 "the x:y format is currently supported, and a semi-colon-separated "
                                 "list of multiple objects is not.")
            parse = self.data['manual'].split(':')
            if len(parse) != 2:
                raise ValueError("When providing manual extraction parameters, only x and y can be "
                                 "provided, and the format must be x:y (e.g. --manual 10.0:14.0). Only "
                                 "a single object can currently be extracted at a time.")

    @staticmethod
    def valid_opt_prof_methods():
        """ Return the valid options for the weighting of spectra. """
        return ['user_gauss', 'fit_gauss', 'whitelight']




class FluxCalibratePar(ParSet):
    """
    A parameter set holding the arguments for how to perform the flux
    calibration.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, extinct_correct=None, extinct_file=None, extrap_sens=None, use_archived_sens = False):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        defaults['extrap_sens'] = False
        dtypes['extrap_sens'] = bool
        descr['extrap_sens'] = (
            "If False (default), the code will crash if one tries to use sensfunc at wavelengths "
            "outside its defined domain. By changing the par['sensfunc']['extrap_blu'] and "
            "par['sensfunc']['extrap_red'] this domain can be extended: the sensitivity function "
            "is extrapolated when it is made. If True, the code will not crash, but the data "
            "outside this domain are not flux calibrated (there is no further extrapolation): "
            "the flux and inverse variance of spectra are set to zero, and the voxels of "
            "datacubes are masked."
        )

        defaults['extinct_correct'] = None
        dtypes['extinct_correct'] = bool
        descr['extinct_correct'] = 'The default behavior for atmospheric extinction corrections is that if UVIS algorithm is used ' \
                                   '(which does not correct for telluric absorption) than an atmospheric extinction model ' \
                                   'is used to correct for extinction below 10,000A, whereas if the IR algorithm is used, then ' \
                                   'no extinction correction is applied since the atmosphere is modeled directly. To follow these ' \
                                   'defaults based on the algorithm this parameter should be set to ``extinct_correct=None``. If instead this ' \
                                   'parameter is set, this overide this default behavior. In other words, it will force an extinction correction ' \
                                   'if ``extinct_correct=True``, and will not perform an extinction correction if ``extinct_correct=False``.'

        defaults['extinct_file'] = 'closest'
        dtypes['extinct_file'] = str
        descr['extinct_file'] = 'If ``extinct_file=\'closest\'`` the code will select the PypeIt-included extinction ' \
                                'file for the closest observatory (within 5 deg, geographic coordinates) to the telescope ' \
                                'identified in ``std_file`` (see :ref:`extinction_correction` for the list of currently '\
                                'included files).  If constructing a sesitivity function for a telescope not within 5 deg ' \
                                'of a listed observatory, this parameter may be set to the name of one of the listed ' \
                                'extinction files.  Alternatively, a custom extinction file may be installed in the ' \
                                'PypeIt cache using the ``pypeit_install_extinctfile`` script; this parameter may then ' \
                                'be set to the name of the custom extinction file.'

        defaults['use_archived_sens'] = False
        dtypes['use_archived_sens'] = bool
        descr['use_archived_sens'] = 'Use an archived sensfunc to flux calibration'

        # Instantiate the parameter set
        super(FluxCalibratePar, self).__init__(list(pars.keys()),
                                                 values=list(pars.values()),
                                                 defaults=list(defaults.values()),
                                                 dtypes=list(dtypes.values()),
                                                 descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])
        parkeys = ['extinct_correct', 'extinct_file', 'extrap_sens', 'use_archived_sens']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for FluxCalibratePar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    def validate(self):
        """
        Check the parameters are valid for the provided method.
        """
        pass


class SensFuncPar(ParSet):
    """
    A parameter set holding the arguments for sensitivity function computation using the UV algorithm, see
    sensfunc.SensFuncUV

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, use_flat=None, extrap_blu=None, extrap_red=None, samp_fact=None, multi_spec_det=None,
                 trim_std_pixs=None, algorithm=None, UVIS=None,
                 IR=None, polyorder=None, star_type=None, star_mag=None, star_ra=None, extr=None,
                 star_dec=None, star_arxiv=None, mask_hydrogen_lines=None, mask_helium_lines=None, hydrogen_mask_wid=None):
        # Grab the parameter names and values from the function arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k, values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        defaults['use_flat'] = False
        dtypes['use_flat'] = bool
        descr['use_flat'] = 'If True, the flatfield spectrum will be used when computing the sensitivity function.'

        defaults['extr'] = 'OPT'
        dtypes['extr'] = str
        descr['extr'] = 'Extraction method to use for the sensitivity function.  Options are: ' \
                        '\'OPT\' (optimal extraction), \'BOX\' (boxcar extraction). Default is \'OPT\'.'

        defaults['extrap_blu'] = 0.1
        dtypes['extrap_blu'] = float
        descr['extrap_blu'] = 'Fraction of minimum wavelength coverage to grow the wavelength coverage of the ' \
                              'sensitivitity function in the blue direction (`i.e.`, if the standard star spectrum ' \
                              'cuts off at ``wave_min``) the sensfunc will be extrapolated to cover down to ' \
                              ' (1.0 - ``extrap_blu``) * ``wave_min``'


        defaults['extrap_red'] = 0.1
        dtypes['extrap_red'] = float
        descr['extrap_red'] = 'Fraction of maximum wavelength coverage to grow the wavelength coverage of the ' \
                              'sensitivitity function in the red direction (`i.e.`, if the standard star spectrum' \
                              'cuts off at ``wave_max``) the sensfunc will be extrapolated to cover up to ' \
                              ' (1.0 + ``extrap_red``) * ``wave_max``'

        defaults['samp_fact'] = 1.5
        dtypes['samp_fact'] = float
        descr['samp_fact'] = 'Sampling factor to make the wavelength grid for sensitivity function finer or coarser. ' \
                             'samp_fact > 1.0 oversamples (finer), samp_fact < 1.0 undersamples (coarser).'

        defaults['multi_spec_det'] = None
        dtypes['multi_spec_det'] = list
        descr['multi_spec_det'] = 'List of detectors (identified by their string name, like ' \
                                  'DET01) to splice together for multi-detector instruments ' \
                                  '(e.g. DEIMOS). It is assumed that there is *no* overlap in ' \
                                  'wavelength across detectors (might be ok if there is).  If ' \
                                  'entered as a list of integers, they should be converted to ' \
                                  'the detector name.  **Cannot be used with detector mosaics.**'

        defaults['trim_std_pixs'] = None
        dtypes['trim_std_pixs'] = [list, tuple]
        descr['trim_std_pixs'] = 'List or tuple of two integers specifying the number of pixels to trim' \
                                 'from the start and end of the 1D standard star spectrum. ' \
                                 'Example: [10, 5] will trim 10 pixels from the start (blue side)' \
                                 'and 5 pixels from the end (red side) of the spectrum. '

        defaults['algorithm'] = 'UVIS'
        dtypes['algorithm'] = str
        options['algorithm'] = SensFuncPar.valid_algorithms()
        descr['algorithm'] = "Specify the algorithm for computing the sensitivity function. The options are: " \
                             r" (1) UVIS = Should be used for data with :math:`\lambda < 7000` A. " \
                             "No detailed model of telluric absorption but corrects for atmospheric extinction. " \
                             r" (2) IR = Should be used for data with :math:`\lambda > 7000` A. " \
                             "Peforms joint fit for sensitivity function and telluric absorption using HITRAN models."


        defaults['UVIS'] = SensfuncUVISPar()
        dtypes['UVIS'] = [ParSet, dict ]
        descr['UVIS'] = 'Parameters for the UVIS sensfunc algorithm'

        defaults['IR'] = TelluricPar()
        dtypes['IR'] = [ ParSet, dict ]
        descr['IR'] = 'Parameters for the IR sensfunc algorithm'

        # JFH SHould the default by higher like 8?
        defaults['polyorder'] = 5
        dtypes['polyorder'] = [int, list]
        descr['polyorder'] = 'Polynomial order for sensitivity function fitting'

        defaults['star_type'] = None
        dtypes['star_type'] = str
        descr['star_type'] = 'Spectral type of the standard star (for near-IR mainly)'

        defaults['star_mag'] = None
        dtypes['star_mag'] = float
        descr['star_mag'] = 'Magnitude of the standard star (for near-IR mainly)'

        defaults['star_ra'] = None
        dtypes['star_ra'] = float
        descr['star_ra'] = 'RA of the standard star. This will override values in the header (`i.e.`, if they are wrong or absent)'

        defaults['star_dec'] = None
        dtypes['star_dec'] = float
        descr['star_dec'] = 'DEC of the standard star. This will override values in the header (`i.e.`, if they are wrong or absent)'

        defaults['star_arxiv'] = 'default'
        dtypes['star_arxiv'] = str
        descr['star_arxiv'] = (
            'Specify the name of the archive to search for the standard star flux '
            'table/spectrum.  When set to ``default``, code will search through the '
            'prioritized list set by :func:`~pypeit.core.standard.get_archive_sets`.  Note this '
            'must be a valid, single string identifying the archive to use (e.g. ``lbtmods``).'
        )

        defaults['mask_hydrogen_lines'] = True
        dtypes['mask_hydrogen_lines'] = bool
        descr['mask_hydrogen_lines'] = 'Mask hydrogen Balmer, Paschen, Brackett, and Pfund recombination lines in the sensitivity function fit. ' \
                                       'A region equal to ``hydrogen_mask_wid`` on either side of the line center is masked.'

        defaults['hydrogen_mask_wid'] = 10.0
        dtypes['hydrogen_mask_wid'] = float
        descr['hydrogen_mask_wid'] = 'Mask width from line center for hydrogen recombination lines in Angstroms (total mask width is 2x this value).'

        defaults['mask_helium_lines'] = False
        dtypes['mask_helium_lines'] = bool
        descr['mask_helium_lines'] = 'Mask certain ``HeII`` recombination lines prominent in O-type stars in the sensitivity function fit ' \
                                     'A region equal to 0.5 * ``hydrogen_mask_wid`` on either side of the line center is masked.'

        # Instantiate the parameter set
        super(SensFuncPar, self).__init__(list(pars.keys()),
                                          values=list(pars.values()),
                                          defaults=list(defaults.values()),
                                          options=list(options.values()),
                                          dtypes=list(dtypes.values()),
                                          descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])

        # Single element parameters
        parkeys = ['use_flat', 'extrap_blu', 'extrap_red', 'samp_fact', 'multi_spec_det',
                   'trim_std_pixs', 'algorithm', 'polyorder', 'star_type', 'star_mag',
                   'star_ra', 'star_dec', 'star_arxiv', 'extr',   'mask_hydrogen_lines', 'mask_helium_lines',
                   'hydrogen_mask_wid']

        # All parameters, including nested ParSets
        allkeys = parkeys + ['UVIS', 'IR']

        badkeys = np.array([pk not in allkeys for pk in k])
        if np.any(badkeys):
            raise ValueError(f"{','.join(k[badkeys])} are not recognized key(s) for SensFuncPar.")

        kwargs = {}
        # Single element parameters
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        # Parameters that are themselves ParSets
        pk = 'UVIS'
        kwargs[pk] = SensfuncUVISPar.from_dict(cfg[pk]) if pk in k else None
        pk = 'IR'
        kwargs[pk] = TelluricPar.from_dict(cfg[pk]) if pk in k else None

        return cls(**kwargs)

    def validate(self):
        """
        Check the parameters are valid for the provided method.
        """
        allowed_extractions = ['BOX', 'OPT']
        if self.data['extr'] not in allowed_extractions:
            raise PypeItError("'extr' must be one of:\n" + ", ".join(allowed_extractions))

        # check trim_std_pixs format
        if self.data['trim_std_pixs'] is not None:
            if not isinstance(self.data['trim_std_pixs'], (list, tuple)) or len(self.data['trim_std_pixs']) != 2:
                raise PypeItError("`trim_std_pixs` must be a list or tuple of two integers.")

    @staticmethod
    def valid_algorithms():
        """
        Return the valid sensitivity algorithms.
        """
        return ['UVIS', 'IR']


class SensfuncUVISPar(ParSet):
    """
    A parameter set holding the arguments for sensitivity function computation using the UV algorithm, see
    sensfunc.SensFuncUV

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, std_file=None, std_obj_id=None, sensfunc=None, extinct_correct=None,
                 extinct_file=None, telluric_correct=None, telluric=None, polycorrect=None,
                 polyfunc=None, nresln=None, resolution=None, trans_thresh=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())


        # These are the UV sensfunc parameters
        dtypes['std_file'] = str
        descr['std_file'] = 'Standard star file to generate sensfunc'

        dtypes['std_obj_id'] = [str, int]
        descr['std_obj_id'] = 'Specifies object in spec1d file to use as standard.' \
            ' The brightest object found is used otherwise.'


        dtypes['sensfunc'] = str
        descr['sensfunc'] = 'FITS file that contains or will contain the sensitivity function.'


        defaults['extinct_correct'] = True
        dtypes['extinct_correct'] = bool
        descr['extinct_correct'] = 'If ``extinct_correct=True`` the code will use an atmospheric extinction model to ' \
                                   'extinction correct the data below 10000A. Note that this correction makes no ' \
                                   'sense if one is telluric correcting and this shold be set to False'

        defaults['extinct_file'] = 'closest'
        dtypes['extinct_file'] = str
        descr['extinct_file'] = 'If ``extinct_file=\'closest\'`` the code will select the PypeIt-included extinction ' \
                                'file for the closest observatory (within 5 deg, geographic coordinates) to the telescope ' \
                                'identified in ``std_file`` (see :ref:`extinction_correction` for the list of currently '\
                                'included files).  If constructing a sesitivity function for a telescope not within 5 deg ' \
                                'of a listed observatory, this parameter may be set to the name of one of the listed ' \
                                'extinction files.  Alternatively, a custom extinction file may be installed in the ' \
                                'PypeIt cache using the ``pypeit_install_extinctfile`` script; this parameter may then ' \
                                'be set to the name of the custom extinction file.'

        defaults['telluric_correct'] = False
        dtypes['telluric_correct'] = bool
        descr['telluric_correct'] = "If ``telluric_correct=True`` the code will grab the sens_dict['telluric'] tag from the " \
                                    "sensfunc dictionary and apply it to the data."

        defaults['telluric'] = False
        dtypes['telluric'] = bool
        descr['telluric'] = 'If ``telluric=True`` the code creates a synthetic standard star spectrum using the Kurucz models, ' \
            'the sens func is created setting nresln=1.5 it contains the correction for telluric lines.'

        defaults['polycorrect'] = True
        dtypes['polycorrect'] = bool
        descr['polycorrect'] = 'Whether you want to correct the sensfunc with polynomial in the telluric and recombination line regions'

        defaults['polyfunc'] = False
        dtypes['polyfunc'] = bool
        descr['polyfunc'] = 'Whether you want to use the polynomial fit as your final SENSFUNC'


        defaults['nresln'] = 20
        dtypes['nresln'] = [int, float]
        descr['nresln'] = 'Parameter governing the spacing of the bspline breakpoints in terms of number of resolution elements.'


        defaults['resolution'] = 3000.0
        dtypes['resolution'] = [int, float]
        descr['resolution'] = 'Expected resolution of the standard star spectrum. This should be measured from the data.'

        defaults['trans_thresh'] = 0.9
        dtypes['trans_thresh'] = float
        descr['trans_thresh'] = 'Parameter for selecting telluric regions which are masked. Locations below this ' \
                                'transmission value are masked. If you have significant telluric absorption you should ' \
                                'be using telluric.sensnfunc_telluric'

        # Instantiate the parameter set
        super(SensfuncUVISPar, self).__init__(list(pars.keys()),
                                          values=list(pars.values()),
                                          defaults=list(defaults.values()),
                                          dtypes=list(dtypes.values()),
                                          descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])
        parkeys = ['sensfunc', 'extinct_correct', 'extinct_file', 'telluric_correct', 'std_file',
                   'std_obj_id', 'telluric', 'polyfunc','polycorrect', 'nresln', 'resolution', 'trans_thresh']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for SensfuncUVISPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    def validate(self):
        """
        Check the parameters are valid for the provided method.
        """
        if self.data['sensfunc'] is not None and self.data['std_file'] is None and not os.path.isfile(self.data['sensfunc']):
            raise ValueError('Provided sensitivity function does not exist: {0}.'.format(
                             self.data['sensfunc']))

class SlitMaskPar(ParSet):
    """
    A parameter set holding the arguments for fussing with
    slitmask ingestion and object assignment

    A list of these objects can be included in an instance of
    :class:`SlitMaskPar` to perform a set of user-defined
    extractions.

    Args:


    """
    def __init__(self, obj_toler=None, assign_obj=None, snr_thrshd=None,
                 slitmask_offset=None, use_dither_offset=None, bright_maskdef_id=None, extract_missing_objs=None,
                 missing_objs_fwhm=None, missing_objs_boxcar_rad=None, use_alignbox=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set

        defaults['obj_toler'] = 1.
        dtypes['obj_toler'] = [int, float]
        descr['obj_toler'] = 'If slitmask design information is provided, and slit matching is performed ' \
                             '(``use_maskdesign = True`` in ``EdgeTracePar``), this parameter provides ' \
                             'the desired tolerance (arcsec) to match sources to targeted objects'

        defaults['assign_obj'] = False
        dtypes['assign_obj'] = bool
        descr['assign_obj'] = 'If SlitMask object was generated, assign RA,DEC,name to detected objects'

        defaults['use_alignbox'] = False
        dtypes['use_alignbox'] = bool
        descr['use_alignbox'] = 'Use stars in alignment boxes to compute the slitmask offset. ' \
                                'If this is set to ``True`` PypeIt will NOT compute ' \
                                'the offset using ``snr_thrshd`` or ``bright_maskdef_id``'

        defaults['snr_thrshd'] = 50.
        dtypes['snr_thrshd'] = [int, float]
        descr['snr_thrshd'] = 'Objects detected above this S/N threshold will ' \
                               'be used to compute the slitmask offset. This is the default behaviour for DEIMOS ' \
                               ' unless ``slitmask_offset``, ``bright_maskdef_id`` or ``use_alignbox`` is set.'

        defaults['slitmask_offset'] = None
        dtypes['slitmask_offset'] = [int, float]
        descr['slitmask_offset'] = 'User-provided slitmask offset (pixels) from the position expected by ' \
                                   'the slitmask design. This is optional, and if set PypeIt will NOT compute ' \
                                   'the offset using ``snr_thrshd`` or ``bright_maskdef_id``.'

        defaults['use_dither_offset'] = False
        dtypes['use_dither_offset'] = bool
        descr['use_dither_offset'] = 'Use the dither offset recorded in the header of science frames as the value ' \
                                     'of the slitmask offset. This is currently only available for Keck MOSFIRE ' \
                                     'reduction and it is set as the default for this instrument. If set PypeIt will ' \
                                     'NOT compute the offset using ``snr_thrshd`` or ``bright_maskdef_id``. ' \
                                     'However, it is ignored if ``slitmask_offset`` is provided. '

        defaults['bright_maskdef_id'] = None
        dtypes['bright_maskdef_id'] = int
        descr['bright_maskdef_id'] = '`maskdef_id` (corresponding e.g., to `dSlitId` and `Slit_Number` ' \
                                     'in the DEIMOS/LRIS and MOSFIRE slitmask design, respectively) of a ' \
                                     'slit containing a bright object that will be used to compute the ' \
                                     'slitmask offset. This parameter is optional and is ignored ' \
                                     'if ``slitmask_offset`` is provided.'

        defaults['extract_missing_objs'] = False
        dtypes['extract_missing_objs'] = bool
        descr['extract_missing_objs'] = 'Force extraction of undetected objects at the location expected ' \
                                        'from the slitmask design.'

        defaults['missing_objs_fwhm'] = None
        dtypes['missing_objs_fwhm'] = [int, float]
        descr['missing_objs_fwhm'] = 'Indicates the FWHM in arcsec for the force extraction of undetected objects. ' \
                                     'PypeIt will try to determine the FWHM from the flux profile ' \
                                     '(by using ``missing_objs_fwhm`` as initial guess). ' \
                                     'If the FWHM cannot be determined, ``missing_objs_fwhm`` will be assumed. ' \
                                     'If you do not want PypeIt to try to determine the FWHM set the ' \
                                     'parameter ``use_user_fwhm`` in ``ExtractionPar`` to True. ' \
                                     'If ``missing_objs_fwhm`` is ``None`` (which is the default) PypeIt will use ' \
                                     'the median FWHM of all the detected objects.'

        defaults['missing_objs_boxcar_rad'] = 1.0
        dtypes['missing_objs_boxcar_rad'] = [int, float]
        descr['missing_objs_boxcar_rad'] = 'Indicates the boxcar radius in arcsec for the force ' \
                                           'extraction of undetected objects. '

        # Instantiate the parameter set
        super(SlitMaskPar, self).__init__(list(pars.keys()),
                                          values=list(pars.values()),
                                          defaults=list(defaults.values()),
                                          dtypes=list(dtypes.values()),
                                          descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])
        parkeys = ['obj_toler', 'assign_obj', 'snr_thrshd', 'slitmask_offset', 'use_dither_offset',
                   'bright_maskdef_id', 'extract_missing_objs', 'missing_objs_fwhm', 'missing_objs_boxcar_rad',
                   'use_alignbox']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for SlitMaskPar.'.format(
                                k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    def validate(self):
        pass


class TelluricPar(ParSet):
    """
    A parameter set holding the telluric correction parameters.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """

    def __init__(self, telgridfile=None, sn_clip=None, resln_guess=None, resln_frac_bounds=None,
                 pix_shift_bounds=None, delta_coeff_bounds=None, minmax_coeff_bounds=None,
                 maxiter=None, tell_npca=None, teltype=None, sticky=None, lower=None, upper=None,
                 seed=None, tol=None, popsize=None, recombination=None, polish=None, disp=None,
                 objmodel=None, redshift=None, delta_redshift=None, pca_file=None, npca=None,
                 bal_wv_min_max=None, bounds_norm=None, tell_norm_thresh=None, only_orders=None,
                 pca_lower=None, pca_upper=None, star_type=None, star_mag=None, star_ra=None,
                 star_dec=None, func=None, model=None, polyorder=None, fit_wv_min_max=None,
                 mask_lyman_a=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k, values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        defaults['telgridfile'] = None
        dtypes['telgridfile'] = str
        descr['telgridfile'] = 'File with the telluric model spectra to use.  Generally, these do ' \
                               'not need to be set; reasonable defaults are provided for each ' \
                               'spectrograph.  Due to their size, the files are not included with ' \
                               'the released pypeit package; instead the code downloads each file ' \
                               'into your cache as needed.  If this parameter is set in your pypeit ' \
                               'file, it can be the path to a local file (which must have the ' \
                               'correct format), or it can be the name of the specific cache file to ' \
                               'use (e.g., TellPCA_3000_26000_R10000.fits).'

        defaults['tell_npca'] = 5
        dtypes['tell_npca'] = int
        descr['tell_npca'] = 'Number of telluric PCA components used. Can be set to any number from 1 to 10.'

        defaults['teltype'] = 'pca'
        options['teltype'] = TelluricPar.valid_teltype()
        dtypes['teltype'] = str
        descr['teltype'] = 'Method used to evaluate telluric models.  Options are ``pca`` or ' \
                           '``grid``. The ``grid`` option uses a fixed grid of pre-computed ' \
                           'HITRAN+LBLRTM atmospheric transmission models for each observatory, ' \
                           'whereas the ``pca`` option uses principal components of a larger ' \
                           'model grid to compute an accurate pseudo-telluric model with a much ' \
                           'lighter telgridfile.'

        defaults['sn_clip'] = 30.0
        dtypes['sn_clip'] = [int, float]
        descr['sn_clip'] = 'This adds an error floor to the variance, preventing too much ' \
                           'rejection at high-S/N (i.e., standard stars, bright objects), using ' \
                           'the function :func:`~pypeit.utils.clip_ivar`. A small erorr is added ' \
                           'to the input variance so that the output variance will never give ' \
                           'S/N greater than ``sn_clip``. This prevents overly aggressive ' \
                           'rejection in high S/N ratio spectra that neverthless differ at a ' \
                           'level greater than the formal S/N due to the fact that our telluric ' \
                           'models are only good to about 3%.'

        defaults['resln_guess'] = None
        dtypes['resln_guess'] = [int, float]
        descr['resln_guess'] = 'A guess for the resolution of your spectrum expressed as ' \
                               'lambda/dlambda. The resolution is fit explicitly as part of the ' \
                               'telluric model fitting, but this guess helps determine the bounds ' \
                               'for the optimization (see ``resln_frac_bounds``). If not provided, ' \
                               'the wavelength sampling of your spectrum will be used and the ' \
                               'resolution calculated using a typical sampling of 3 spectral pixels ' \
                               'per resolution element.'


        pars['resln_frac_bounds'] = tuple_force(pars['resln_frac_bounds'])
        defaults['resln_frac_bounds'] = (0.6,1.4)
        dtypes['resln_frac_bounds'] = tuple
        descr['resln_frac_bounds'] = 'Bounds for the resolution fit optimization which is part of the ' \
                                     'telluric model.  This range is in units of ``resln_guess``, so the ' \
                                     'default would bound the spectral resolution fit to be within the ' \
                                     'range ``bounds_resln = (0.6*resln_guess, 1.4*resln_guess)``.' \

        pars['pix_shift_bounds'] = tuple_force(pars['pix_shift_bounds'])
        defaults['pix_shift_bounds'] = (-5.0,5.0)
        dtypes['pix_shift_bounds'] = tuple
        descr['pix_shift_bounds'] = 'Bounds for the pixel shift optimization in the telluric model fit in ' \
                                    'units of pixels.  The atmosphere will be allowed to shift within ' \
                                    'this range during the fit.'

        pars['delta_coeff_bounds'] = tuple_force(pars['delta_coeff_bounds'])
        defaults['delta_coeff_bounds'] = (-20.0, 20.0)
        dtypes['delta_coeff_bounds'] = tuple
        descr['delta_coeff_bounds'] = 'Parameters setting the polynomial coefficient bounds for sensfunc ' \
                                      'optimization.'

        pars['minmax_coeff_bounds'] = tuple_force(pars['minmax_coeff_bounds'])
        defaults['minmax_coeff_bounds'] = (-5.0, 5.0)
        dtypes['minmax_coeff_bounds'] = tuple
        descr['minmax_coeff_bounds'] = "Parameters setting the polynomial coefficient bounds for sensfunc " \
                                       "optimization.  Bounds are currently determined as follows.  We " \
                                       "compute an initial fit to the sensfunc in the " \
                                       ":func:`~pypeit.core.telluric.init_sensfunc_model` function. That " \
                                       "determines a set of coefficients. The bounds are then determined " \
                                       "according to: " \
                                       "``[(np.fmin(np.abs(this_coeff)*obj_params['delta_coeff_bounds'][0], " \
                                       "obj_params['minmax_coeff_bounds'][0]), " \
                                       "np.fmax(np.abs(this_coeff)*obj_params['delta_coeff_bounds'][1], " \
                                       "obj_params['minmax_coeff_bounds'][1]))]``."

        defaults['maxiter'] = 2
        dtypes['maxiter'] = int
        descr['maxiter'] = 'Maximum number of iterations for the telluric + object model ' \
                           'fitting.  The code performs multiple iterations rejecting outliers ' \
                           'at each step.  The fit is then performed anew to the remaining good ' \
                           'pixels.  For this reason if you run with the ``disp=True`` option, ' \
                           'you will see that the f(x) loss function gets progressively better ' \
                           'during the iterations.'

        defaults['sticky'] = True
        dtypes['sticky'] = bool
        descr['sticky'] = 'Sticky parameter for the :func:`~pypeit.utils.djs_reject` algorithm ' \
                          'for iterative model fit rejection.  If set to True then points ' \
                          'rejected from a previous iteration are kept rejected, in other words ' \
                          'the bad pixel mask is the OR of all previous iterations and rejected ' \
                          'pixels accumulate.  If set to False, the bad pixel mask is the mask ' \
                          'from the previous iteration, and if the model fit changes between ' \
                          'iterations, points can alternate from being rejected to not ' \
                          'rejected.  At present this code only performs optimizations with ' \
                          'differential evolution and experience shows that sticky needs to be ' \
                          'True in order for these to converge.  This is because the outliers ' \
                          'can be so large that they dominate the loss function, and one never ' \
                          'iteratively converges to a good model fit.  In other words, the ' \
                          'deformations in the model between iterations with ``sticky=False`` ' \
                          'are too small to approach a reasonable fit.'

        defaults['lower'] = 3.0
        dtypes['lower'] = [int, float]
        descr['lower'] = 'Lower rejection threshold in units of ``sigma_corr*sigma``, where ' \
                         '``sigma`` is the formal noise of the spectrum, and sigma_corr is an ' \
                         'empirically determined correction to the formal error. The ' \
                         'distribution of input chi (defined by ``chi = (data - ' \
                         'model)/sigma``) values is analyzed, and a correction factor to the ' \
                         'formal error ``sigma_corr`` is returned which is multiplied into the ' \
                         'formal errors. In this way, a rejection threshold of e.g. 3 sigma, ' \
                         'will always correspond to roughly the same percentile.  This ' \
                         'renormalization is performed with ' \
                         ':func:`~pypeit.coadd1d.renormalize_errors` function, and guarantees ' \
                         'that rejection is not too aggressive in cases where the empirical ' \
                         'errors determined from the chi-distribution differ significantly ' \
                         'from the formal noise which is used to determine chi.'

        defaults['upper'] = 3.0
        dtypes['upper'] = [int, float]
        descr['upper'] = 'Upper rejection threshold in units of ``sigma_corr*sigma``, where ' \
                         '``sigma`` is the formal noise of the spectrum, and ``sigma_corr`` is ' \
                         'an empirically determined correction to the formal error. See ' \
                         '``lower`` for additional detail.'

        defaults['seed'] = 777
        dtypes['seed'] = int
        descr['seed'] = 'An initial seed for the differential evolution optimization, which ' \
                        'is a random process.  The default is 777, which will be used to ' \
                        'generate a unique seed for every order.  A specific seed is used ' \
                        'because otherwise the random number generator will use the time for ' \
                        'the seed, and the results will not be reproducible.'

        defaults['tol'] = 1e-3
        dtypes['tol'] = float
        descr['tol'] = 'Relative tolerance for converage of the differential evolution ' \
                       'optimization. See `scipy.optimize.differential_evolution`_ for ' \
                       'details.'

        defaults['popsize'] = 30
        dtypes['popsize'] = int
        descr['popsize'] = 'A multiplier for setting the total population size for the ' \
                           'differential evolution optimization. See ' \
                           '`scipy.optimize.differential_evolution`_ for details.'

        defaults['recombination'] = 0.7
        dtypes['recombination'] = [int, float]
        descr['recombination'] = 'The recombination constant for the differential evolution ' \
                                 'optimization. This should be in the range between 0 and 1. See ' \
                                 '`scipy.optimize.differential_evolution`_ for details.'

        defaults['polish'] = True
        dtypes['polish'] = bool
        descr['polish'] = 'If True then differential evolution will perform an additional ' \
                          'optimization at the end to polish the best fit at the end, which can ' \
                          'improve the optimization slightly. See ' \
                          '`scipy.optimize.differential_evolution`_ for details.'

        defaults['disp'] = False
        dtypes['disp'] = bool
        descr['disp'] = 'Argument for `scipy.optimize.differential_evolution`_ that will ' \
                        'display status messages to the screen indicating the status of the ' \
                        'optimization.  See documentation for ' \
                        ':class:`~pypeit.core.telluric.Telluric` for a description of the ' \
                        'output and how to know if things are working well.'

        defaults['only_orders'] = None
        dtypes['only_orders'] = [int, list, np.ndarray]
        descr['only_orders'] = 'Order number, or list of order numbers if you only want to fit ' \
                               'specific orders.'

        defaults['objmodel'] = None
        dtypes['objmodel'] = str
        descr['objmodel'] = 'The object model to be used for telluric fitting. Currently the ' \
                            'options are: ``qso``, ``star``, and ``poly``.  For ``qso``, you ' \
                            'might need to set ``redshift`` and ``bal_wv_min_max``.  For ' \
                            '``star``, you must set ``star_type``, ``star_ra``, ``star_dec``, and ' \
                            '``star_mag``.  For ``poly``, you might need to set ' \
                            '``fit_wv_min_max`` and ``norder``.'

        ### Parameters for qso_telluric
        defaults['redshift'] = 0.0
        dtypes['redshift'] = [int, float]
        descr['redshift'] = 'The redshift for the object model. This is currently only used by ' \
                            'the QSO model.'

        defaults['delta_redshift'] = 0.1
        dtypes['delta_redshift'] = float
        descr['delta_redshift'] = 'Range within the redshift can be varied for telluric fitting, i.e. ' \
                                  'the code performs a bounded optimization within the redshift +- ' \
                                  'delta_redshift.'

        defaults['pca_file'] = 'qso_pca_1200_3100.fits'
        dtypes['pca_file'] = str
        descr['pca_file'] = 'Fits file containing quasar PCA model. Needed for the QSO model.  If ' \
                            'you change the default, you might need to set ``pca_lower`` and ``pca_upper``.'

        defaults['npca'] = 8
        dtypes['npca'] = int
        descr['npca'] = 'Number of pca for the objmodel=qso qso PCA fit'

        defaults['bal_wv_min_max'] = None
        dtypes['bal_wv_min_max'] = [list, np.ndarray]
        descr['bal_wv_min_max'] = 'Min/max wavelength of broad absorption features. If there are ' \
                                  'several BAL features, the format for this mask is ``[wave_min_bal1, ' \
                                  'wave_max_bal1, wave_min_bal2, wave_max_bal2,...]``. These masked ' \
                                  'pixels will be ignored during the fitting.'

        pars['bounds_norm'] = tuple_force(pars['bounds_norm'])
        defaults['bounds_norm'] = (0.1, 3.0)
        dtypes['bounds_norm'] = tuple
        descr['bounds_norm'] = "Normalization bounds for scaling the initial object model."

        defaults['tell_norm_thresh'] = 0.9
        dtypes['tell_norm_thresh'] = [int, float]
        descr['tell_norm_thresh'] = "Threshold of telluric absorption region"

        defaults['pca_lower'] = 1220.0
        dtypes['pca_lower'] = [int, float]
        descr['pca_lower'] = "Minimum wavelength for the qso pca model"

        defaults['pca_upper'] = 3100.0
        dtypes['pca_upper'] = [int, float]
        descr['pca_upper'] = "Maximum wavelength for the qso pca model"

        defaults['mask_lyman_a'] = True
        dtypes['mask_lyman_a'] = bool
        descr['mask_lyman_a'] = 'Mask the blueward of Lyman-alpha line during the fitting?'

        ### Start parameters for star_telluric
        defaults['star_type'] = None
        dtypes['star_type'] = str
        descr['star_type'] = 'stellar type'

        defaults['star_mag'] = None
        dtypes['star_mag'] = [float, int]
        descr['star_mag'] = 'AB magnitude in V band'

        defaults['star_ra'] = None
        dtypes['star_ra'] = float
        descr['star_ra'] = 'Object right-ascension in decimal deg'

        defaults['star_dec'] = None
        dtypes['star_dec'] = float
        descr['star_dec'] = 'Object declination in decimal deg'

        ### parameters for both star_telluric and poly_telluric
        defaults['func'] = 'legendre'
        dtypes['func'] = str
        descr['func'] = 'Polynomial model function'

        defaults['model'] = 'exp'
        dtypes['model'] = str
        descr['model'] = 'Types of polynomial model. Options are ``poly``, ``square``, ``exp`` ' \
                         'corresponding to normal polynomial, squared polynomial, or ' \
                         'exponentiated polynomial.'

        defaults['polyorder'] = 3
        dtypes['polyorder'] = int
        descr['polyorder'] = "Order of the polynomial model fit"

        ### Start parameters for poly_telluric
        defaults['fit_wv_min_max'] = None
        dtypes['fit_wv_min_max'] = list
        descr['fit_wv_min_max'] = 'Pixels within this mask will be used during the fitting. The format ' \
                                  'is the same with ``bal_wv_min_max``, but this mask is good pixel ' \
                                  'masks.'

        # Instantiate the parameter set
        super(TelluricPar, self).__init__(list(pars.keys()),
                                          values=list(pars.values()),
                                          defaults=list(defaults.values()),
                                          dtypes=list(dtypes.values()),
                                          descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])
        parkeys = ['telgridfile', 'teltype', 'sn_clip', 'resln_guess', 'resln_frac_bounds',
                   'tell_npca', 'pix_shift_bounds', 'delta_coeff_bounds', 'minmax_coeff_bounds',
                   'maxiter', 'sticky', 'lower', 'upper', 'seed', 'tol', 'popsize',
                   'recombination', 'polish', 'disp', 'objmodel','redshift', 'delta_redshift',
                   'pca_file', 'npca', 'bal_wv_min_max', 'bounds_norm', 'tell_norm_thresh',
                   'only_orders', 'pca_lower', 'pca_upper', 'star_type', 'star_mag', 'star_ra',
                   'star_dec', 'func', 'model', 'polyorder', 'fit_wv_min_max', 'mask_lyman_a']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for TelluricPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    @staticmethod
    def valid_teltype():
        """
        Return the valid telluric methods.
        """
        return ['pca', 'grid']

    def validate(self):
        """
        Check the parameters are valid for the provided method.
        """
        if self.data['tell_npca'] < 1 or self.data['tell_npca'] > 10:
            raise ValueError('Invalid value {:d} for tell_npca '.format(self.data['tell_npca'])+
                             '(must be between 1 and 10).')

        self.data['teltype'] = self.data['teltype'].lower()
        if self.data['teltype'] not in TelluricPar.valid_teltype():
            raise ValueError('Invalid teltype "{}"'.format(self.data['teltype'])+
                             ', valid options are: {}.'.format(TelluricPar.valid_teltype()))

        # JFH add something in here which checks that the recombination value provided is between 0 and 1, although
        # scipy.optimize.differential_evoluiton probalby checks this.


class ReduxPar(ParSet):
    """
    The parameter set used to hold arguments for functionality relevant
    to the overal reduction of the the data.

    Critically, this parameter set defines the spectrograph that was
    used to collect the data and the overall pipeline used in the
    reductions.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, spectrograph=None, detnum=None, sortroot=None, calwin=None, scidir=None,
                 qadir=None, redux_path=None, ignore_bad_headers=None, slitspatnum=None,
                 maskIDs=None, quicklook=None, chk_version=None, ncpu=None,
                 ramp_fit_chunk_rows=None, rampfit_dir=None, fit2d_chunk=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])      # "1:" to skip 'self'

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set

        # NOTE: The validity of the spectrograph is checked by
        # load_spectrograph, so the specification of the viable options here is
        # not really necessary.
#        options['spectrograph'] = ReduxPar.valid_spectrographs()
        dtypes['spectrograph'] = str
        descr['spectrograph'] = 'Spectrograph that provided the data to be reduced.  ' \
                                'See :ref:`instruments` for valid options.'
#                                'Options are: {0}'.format(', '.join(options['spectrograph']))

        defaults['quicklook'] = False
        dtypes['quicklook'] = bool
        descr['quicklook'] = 'Run a quick look reduction? This is usually good if you want to quickly ' \
                             'reduce the data (usually at the telescope in real time) to get an initial ' \
                             'estimate of the data quality.'

        defaults['ncpu'] = 1
        dtypes['ncpu'] = int
        descr['ncpu'] = 'Number of CPUs PypeIt may use.  The default, 1, runs the code ' \
                        'fully serially.  With ncpu > 1, detectors (or mosaics) are ' \
                        'reduced concurrently, one worker process per detector, for ' \
                        'the calibrations, the science-image processing and the ' \
                        'extraction (object finding and global sky subtraction remain ' \
                        'serial); ncpu also sets the number of threads used to write ' \
                        'the QA figures (capped at 8) and, for up-the-ramp ' \
                        'spectrographs (currently MMT/MMIRS), the threads used for ' \
                        'ramp fitting.  Peak memory grows with the number of detectors ' \
                        'reduced at once.  Note that MMIRS ' \
                        'ramp fitting keeps a parallel default of min(6, os.cpu_count()) ' \
                        'even at ncpu=1, since threading does not change the fitted ' \
                        'result; set ncpu explicitly to use more (or fewer) threads.  ' \
                        'Values less than 1 are reset to 1.  This is used by any script ' \
                        'that runs the main reduction (e.g., ``run_pypeit``, ' \
                        '``pypeit_ql``), and ``run_pypeit --ncpu`` overrides it.'

        dtypes['detnum'] = [int, list]
        descr['detnum'] = 'Restrict reduction to a list of detector indices. ' \
                          'In case of mosaic reduction (currently only available for ' \
                          'Gemini/GMOS and Keck/DEIMOS) ``detnum`` should be a list of ' \
                          'tuples of the detector indices that are mosaiced together. ' \
                          'E.g., for Gemini/GMOS ``detnum`` would be ``[(1,2,3)]`` and for ' \
                          'Keck/DEIMOS it would be ``[(1, 5), (2, 6), (3, 7), (4, 8)]``'

        dtypes['slitspatnum'] = [str, list]
        descr['slitspatnum'] = 'Restrict reduction to a set of slit DET:SPAT values (closest slit is used). ' \
                               'Example syntax -- slitspatnum = DET01:175,DET01:205 or MSC02:2234  If you are re-running the code, ' \
                               '(i.e. modifying one slit) you *must* have the precise SPAT_ID index.'

        dtypes['maskIDs'] = [str, int, list]
        descr['maskIDs'] = 'Restrict reduction to a set of slitmask IDs ' \
                               'Example syntax -- ``maskIDs = 818006,818015`` ' \
                               'This must be used with detnum (for now).'

        dtypes['sortroot'] = str
        descr['sortroot'] = 'A filename given to output the details of the sorted files.  If ' \
                            'None, the default is the root name of the pypeit file.  If off, ' \
                            'no output is produced.'

        # TODO: Allow this to apply to each calibration frame type
        defaults['calwin'] = 0
        dtypes['calwin']   = [int, float]
        descr['calwin'] = 'The window of time in hours to search for calibration frames for a ' \
                          'science frame'

        # TODO: Explain what this actually does in the description.
        defaults['ignore_bad_headers'] = False
        dtypes['ignore_bad_headers'] = bool
        descr['ignore_bad_headers'] = 'Ignore bad headers (NOT recommended unless you know it is safe).'

        defaults['scidir'] = 'Science'
        dtypes['scidir'] = str
        descr['scidir'] = 'Directory relative to calling directory to write science files.'

        defaults['qadir'] = 'QA'
        dtypes['qadir'] = str
        descr['qadir'] = 'Directory relative to calling directory to write quality ' \
                         'assessment files.'

        defaults['redux_path'] = os.getcwd()
        dtypes['redux_path'] = str
        descr['redux_path'] = 'Path to folder for performing reductions.  Default is the ' \
                              'current working directory.'

        # Version checking
        defaults['chk_version'] = True
        dtypes['chk_version'] = bool
        descr['chk_version'] = 'If True enforce strict PypeIt version checking to ensure that ' \
                               'all files were created with the current version of PypeIt.  If ' \
                               'set to False, the code will attempt to read out-of-date files ' \
                               'and keep going.  Beware (!!) that this can lead to unforeseen ' \
                               'bugs that either cause the code to crash or lead to erroneous ' \
                               'results. I.e., you really need to know what you are doing if ' \
                               'you set this to False!'

        # Up-the-ramp fitting performance (currently only used by MMT/MMIRS).
        # The worker-thread count is driven by the general ncpu parameter above;
        # only the per-call chunk size is a dedicated (expert) knob here.
        dtypes['ramp_fit_chunk_rows'] = int
        descr['ramp_fit_chunk_rows'] = 'Number of detector rows fit per up-the-ramp fitting ' \
                                       'call (currently only MMT/MMIRS).  If None, defaults to ' \
                                       '16, which keeps each thread\'s working set cache-' \
                                       'resident (empirically near-optimal and largely machine-' \
                                       'independent).  This is an expert knob; larger values ' \
                                       'raise peak memory and usually reduce throughput.'

        defaults['rampfit_dir'] = 'RampFit'
        dtypes['rampfit_dir'] = str
        descr['rampfit_dir'] = 'Directory, relative to the reduction directory, where ' \
                               'preprocessed up-the-ramp count-rate images are written and ' \
                               'then reused by the reduction (currently only MMT/MMIRS).'

        defaults['fit2d_chunk'] = DEFAULT_POLYFIT2D_CHUNK
        dtypes['fit2d_chunk'] = int
        descr['fit2d_chunk'] = 'Maximum number of data points for which 2D polynomial ' \
                               '(Legendre, Chebyshev, or power-series) fits build their full ' \
                               'design matrix; larger fits, and evaluations of 2D fits, are ' \
                               'processed in chunks of this many points to limit peak memory.  ' \
                               'The results are the same to within round-off for any value.  ' \
                               'This is an expert knob: larger values use more memory for ' \
                               'large fits, and much smaller values are slower.'

        # Instantiate the parameter set
        super(ReduxPar, self).__init__(list(pars.keys()),
                                        values=list(pars.values()),
                                        defaults=list(defaults.values()),
                                        options=list(options.values()),
                                        dtypes=list(dtypes.values()),
                                        descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])

        # Basic keywords
        parkeys = [ 'spectrograph', 'quicklook', 'detnum', 'sortroot', 'calwin', 'scidir', 'qadir',
                    'redux_path', 'ignore_bad_headers', 'slitspatnum', 'maskIDs', 'chk_version',
                    'ncpu', 'ramp_fit_chunk_rows', 'rampfit_dir', 'fit2d_chunk']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for ReduxPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        # Finish
        return cls(**kwargs)

    def validate(self):
        if self.data['ncpu'] is not None and self.data['ncpu'] < 1:
            log.warning(f"ncpu must be a positive integer; changing {self.data['ncpu']} to 1.")
            self.data['ncpu'] = 1
        if self.data['fit2d_chunk'] is not None and self.data['fit2d_chunk'] < 1:
            raise ValueError(f"fit2d_chunk must be a positive integer, not "
                             f"{self.data['fit2d_chunk']}.")
        if self.data['slitspatnum'] is not None:
            if self.data['maskIDs'] is not None:
                raise ValueError("You cannot assign both splitspatnum and maskIDs")
        if self.data['maskIDs'] is not None:
            if self.data['detnum'] is None:
                raise ValueError("You must assign detnum with maskIDs (for now)")
            # Recast as a list
            if not isinstance(self.data['maskIDs'], list):
                self.data['maskIDs'] = [self.data['maskIDs']]



class WavelengthSolutionPar(ParSet):
    """
    The parameter set used to hold arguments for the determination of
    wavelength solution.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, reference=None, method=None, echelle=None, ech_nspec_coeff=None, ech_norder_coeff=None,
                 ech_sigrej=None, lamps=None, lamps_wvrng=None, bad_orders_maxfrac=None, frac_rms_thresh=None,
                 sigdetect=None, fwhm=None, fwhm_fromlines=None, fwhm_spat_order=None, fwhm_spec_order=None,
                 reid_arxiv=None, nreid_min=None, reid_cont_sub=None, cc_shift_range=None, cc_thresh=None,
                 cc_local_thresh=None, nlocal_cc=None, rms_thresh_frac_fwhm=None, match_toler=None, func=None,
                 n_first=None, n_final=None, sigrej_first=None, sigrej_final=None, numsearch=None,
                 nfitpix=None, boxcar_radius=None, refframe=None,
                 nsnippet=None, use_instr_flag=None, wvrng_arxiv=None,
                 ech_2dfit=None, ech_separate_2d=None, redo_slits=None, reference_slit=None,
                 stack_slits=None, mask_bad_rms=None, qa_log=None, cc_percent_ceil=None, cc_synth_arc=None, echelle_pad=None, ech_angle_fits_file=None,
                 ech_composite_arc_file=None, cc_offset_minmax=None, stretch_func=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set

        # TODO JFH Does sky actually do anything?
        # TODO: Only test for 'pixel' is ever used. I.e. 'arc' or 'sky'
        # does not make a difference.
        defaults['reference'] = 'arc'
        options['reference'] = WavelengthSolutionPar.valid_reference()
        dtypes['reference'] = str
        descr['reference'] = 'Perform wavelength calibration with an arc, sky frame.  Use ' \
                             '\'pixel\' for no wavelength solution.'

        defaults['method'] = 'holy-grail'
        options['method'] = WavelengthSolutionPar.valid_methods()
        dtypes['method'] = str
        descr['method'] = 'Method to use to fit the individual arc lines.  Note that some of ' \
                          'the available methods should not be used; they are unstable and ' \
                          'require significant parameter tweaking to succeed.  You should use ' \
                          'one of \'holy-grail\', \'reidentify\', or \'full_template\'.  ' \
                          '\'holy-grail\' attempts to get a first guess at line IDs by looking ' \
                          'for patterns in the line locations.  It is fully automated.  When ' \
                          'it works, it works well; however, it can fail catastrophically.  ' \
                          'Instead, \'reidentify\' and \'full_template\' are the preferred ' \
                          'methods.  They require an archived wavelength solution for your ' \
                          'specific instrument/grating combination as a reference.  ' \
                          'This is used to anchor the wavelength solution for the data being ' \
                          f"reduced.  All options are: {', '.join(options['method'])}."

        # Echelle wavelength calibration stuff
        # TODO: Is this needed? I.e., where do we need this parameter
        # when we don't have access to spectrograph.pypeline?
        defaults['echelle'] = False
        dtypes['echelle'] = bool
        descr['echelle'] = 'Is this an echelle spectrograph? If yes an additional 2-d fit ' \
                           'wavelength fit will be performed as a function of spectral pixel ' \
                           'and order number to improve the wavelength solution'
        defaults['ech_2dfit'] = True
        dtypes['ech_2dfit'] = bool
        descr['ech_2dfit'] = 'By default, a 2D fit to the echelle orders will be performed. If set to False, then even if ' \
                             'this is an echelle spectrograph, the 2-d fit will not be generated. ' \
                             'Set this to False if you wish to use the arxiv solution exactly as it ' \
                             'was saved with pypeit_identify.'

        defaults['ech_separate_2d'] = False
        dtypes['ech_separate_2d'] = bool
        descr['ech_separate_2d'] = 'For echelle spectrographs, fit the 2D solutions on separate detectors separately'

        defaults['ech_nspec_coeff'] = 4
        dtypes['ech_nspec_coeff'] = int
        descr['ech_nspec_coeff'] = 'For echelle spectrographs, this is the order of the final ' \
                                   '2d fit to the spectral dimension.  You should choose this ' \
                                   'to be the n_final of the fits to the individual orders.'

        defaults['ech_norder_coeff'] = 4
        dtypes['ech_norder_coeff'] = int
        descr['ech_norder_coeff'] = 'For echelle spectrographs, this is the order of the final ' \
                                    '2d fit to the order dimension.'

        defaults['ech_sigrej'] = 2.0
        dtypes['ech_sigrej'] = [int,float]
        descr['ech_sigrej'] = 'For echelle spectrographs, this is the sigma-clipping rejection ' \
                              'threshold in the 2d fit to spectral and order dimensions'

        defaults['bad_orders_maxfrac'] = 0.25
        dtypes['bad_orders_maxfrac'] = float
        descr['bad_orders_maxfrac'] = 'For echelle spectrographs (i.e., ``echelle=True``), ' \
                                      'this is the maximum fraction of orders (per detector) with failed 1D fit, ' \
                                      'for PypeIt to attempt a refit.'

        defaults['frac_rms_thresh'] = 1.5
        dtypes['frac_rms_thresh'] = float
        descr['frac_rms_thresh'] = 'For echelle spectrographs (i.e., ``echelle=True``), ' \
                                   'this is the fractional change in the RMS threshold used ' \
                                   'when a 1D fit is re-attempted for failed orders.' \

        # TODO: These needs to be tidied up so we can check for valid
        # lamps. Right now I'm not checking.

        # Force lamps to be a list
        if pars['lamps'] is not None and not isinstance(pars['lamps'], list):
            pars['lamps'] = [pars['lamps']]
        options['lamps'] = None
        #options['lamps'] = WavelengthSolutionPar.valid_lamps()
        dtypes['lamps'] = list
        descr['lamps'] = 'Name of one or more ions used for the wavelength calibration.  Use ' \
                         '``None`` for no calibration. Choose ``use_header`` to use the list of lamps ' \
                         'recorded in the header of the arc frames (this is currently ' \
                         'available only for Keck DEIMOS, Keck LRIS, MMT Blue Channel, and LDT DeVeny).' # \
#                         'Options are: {0}'.format(', '.join(WavelengthSolutionPar.valid_lamps()))

        if pars['lamps_wvrng'] is not None and not isinstance(pars['lamps_wvrng'], list):
            pars['lamps_wvrng'] = [pars['lamps_wvrng']]
        defaults['lamps_wvrng'] = None
        dtypes['lamps_wvrng'] = list
        descr['lamps_wvrng'] = 'Wavelength range of the lines to use from each lamp in ``lamps``, ' \
            'allowing a subset of a shipped line list to be used without copying it.  Must be ' \
            'the same length as ``lamps``.  Each element is ``min:max`` in Angstroms, where ' \
            'either bound may be ``None``; an element of ``None`` uses the full list.  E.g., ' \
            '``3400:None`` drops all lines below 3400 angstroms from the corresponding lamp.'

        defaults['use_instr_flag'] = False
        dtypes['use_instr_flag'] = bool
        descr['use_instr_flag'] = 'If True, restrict to lines matching the instrument.  WARNING: This ' \
            'is only implemented for shane_kast_red + HolyGrail.  Do not use it unless you really know what you are doing.'

        # ToDo Should this be in counts or ADU? Currently the arcs are in ADU (which actually sort of makes sense here) but the
        # name of the parameter is counts. Perhaps we should just change this to nonlinear_adu or something to avoid confusion.

        # These are the parameters used for arc line detection
        # TODO: Why is this not always defined by the detectors of the
        # spectrograph?
        #defaults['nonlinear_counts'] = None
        #dtypes['nonlinear_counts'] = float
        #descr['nonlinear_counts'] = 'Arc lines above this saturation threshold are not used in wavelength solution fits because they cannot' \
        #                            'be accurately centroided'

        defaults['sigdetect'] = 5.
        dtypes['sigdetect'] = [int, float, list, np.ndarray]
        descr['sigdetect'] = 'Sigma threshold above fluctuations for arc-line detection.  Arcs ' \
                             'are continuum subtracted and the fluctuations are computed after ' \
                             'continuum subtraction.  This can be a single number or a vector ' \
                             '(list or numpy array) that provides the detection threshold for ' \
                             'each slit.'

        defaults['fwhm'] = 4.
        dtypes['fwhm'] = [int, float]
        descr['fwhm'] = 'Spectral sampling of the arc lines. This is the FWHM of an arcline in ' \
                        'binned pixels of the input arc image. Note that this is used also in the ' \
                        'wave tilts calibration.'

        defaults['fwhm_fromlines'] = True
        dtypes['fwhm_fromlines'] = bool
        descr['fwhm_fromlines'] = 'Estimate spectral resolution in each slit using the arc lines. '\
                                  'If True, the estimated FWHM will override ``fwhm`` in '\
                                  'the determination of the wavelength solution (including the ' \
                                  'calculation of the threshold for the solution RMS, see ' \
                                  '``rms_thresh_frac_fwhm``), and ALSO for the wave tilts calibration.' \

        defaults['fwhm_spat_order'] = 0
        dtypes['fwhm_spat_order'] = int
        descr['fwhm_spat_order'] = 'This parameter determines the spatial polynomial order to use in the ' \
                                   '2D polynomial fit to the FWHM of the arc lines. See also, fwhm_spec_order.'

        defaults['fwhm_spec_order'] = 1
        dtypes['fwhm_spec_order'] = int
        descr['fwhm_spec_order'] = 'This parameter determines the spectral polynomial order to use in the ' \
                                   '2D polynomial fit to the FWHM of the arc lines. See also, fwhm_spat_order.'

        # These are the parameters used for reidentification
        defaults['reid_arxiv'] = None
        dtypes['reid_arxiv'] = str
        descr['reid_arxiv'] = 'Name of the archival wavelength solution file that will be used ' \
                              'for the wavelength reidentification.  Only used if ``method`` is ' \
                              '\'reidentify\' or \'full_template\'.'

        defaults['nreid_min'] = 1
        dtypes['nreid_min'] = int
        descr['nreid_min'] = 'Minimum number of times that a given candidate reidentified line ' \
                             'must be properly matched with a line in the arxiv to be ' \
                             'considered a good reidentification. If there is a lot of ' \
                             'duplication in the arxiv of the spectra in question (i.e. ' \
                             'multislit) set this to a number like 1-4. For echelle this ' \
                             'depends on the number of solutions in the arxiv.  Set this to 1 ' \
                             'for fixed format echelle spectrographs.  For an echelle with a ' \
                             'tiltable grating, this will depend on the number of solutions in ' \
                             'the arxiv.'

        defaults['reid_cont_sub'] = True
        dtypes['reid_cont_sub'] = bool
        descr['reid_cont_sub'] = 'If True, continuum subtract the arc and arxiv spectrum before ' \
                                 'the wavelength reidentification. ' \

        defaults['wvrng_arxiv'] = None
        dtypes['wvrng_arxiv'] = list
        descr['wvrng_arxiv'] = 'Cut the arxiv template down to this specified wavelength range [min,max]'

        defaults['nsnippet'] = 2
        dtypes['nsnippet'] = int
        descr['nsnippet'] = 'Number of spectra to chop the arc spectrum into when ``method`` is ' \
                            '\'full_template\''

        pars['cc_shift_range'] = tuple_force(pars['cc_shift_range'])
        defaults['cc_shift_range'] = None
        dtypes['cc_shift_range'] = tuple
        descr['cc_shift_range'] = 'Range of pixel shifts allowed when cross-correlating the ' \
                                  'input arc spectrum with the archive spectrum.  If None, ' \
                                  '``cc_offset_minmax`` will be used to determine this range.'

        defaults['cc_thresh'] = 0.70
        dtypes['cc_thresh'] = [float, list, np.ndarray]
        descr['cc_thresh'] = 'Threshold for the *global* cross-correlation coefficient between ' \
                             'an input spectrum and member of the archive required to attempt ' \
                             'reidentification.  Spectra from the archive with a lower ' \
                             'cross-correlation are not used for reidentification. This can be ' \
                             'a single number or a list/array providing the value for each slit.'

        defaults['cc_local_thresh'] = 0.70
        dtypes['cc_local_thresh'] = float
        descr['cc_local_thresh'] = 'Threshold for the *local* cross-correlation coefficient, ' \
                                   'evaluated at each reidentified line,  between an input ' \
                                   'spectrum and the shifted and stretched archive spectrum ' \
                                   'above which a line must be to be considered a good line ' \
                                   'for reidentification. The local cross-correlation is ' \
                                   'evaluated at each candidate reidentified line (using a ' \
                                   'window of nlocal_cc), and is then used to score the the ' \
                                   'reidentified lines to arrive at the final set of good ' \
                                   'reidentifications.'

        defaults['cc_synth_arc'] = True
        dtypes['cc_synth_arc'] = bool
        descr['cc_synth_arc'] = 'If True, peak finding will be performed and a synthetic arc will be created ' \
                                'to be used for the cross-correlations. If False, the raw arc will be ' \
                                'cross-correlated with the archive spectrum.'

        defaults['nlocal_cc'] = 11
        dtypes['nlocal_cc'] = int
        descr['nlocal_cc'] = 'Size of pixel window used for local cross-correlation ' \
                             'computation for each arc line. If not an odd number one will ' \
                             'be added to it to make it odd.'

        # These are the parameters used for the iterative fitting of the arc lines
        defaults['rms_thresh_frac_fwhm'] = 0.15
        dtypes['rms_thresh_frac_fwhm'] = float
        descr['rms_thresh_frac_fwhm'] = 'Maximum RMS (expressed as fraction of the FWHM) for keeping ' \
                                        'a slit/order solution. If ``fwhm_fromlines`` is True, ' \
                                        'FWHM will be computed from the arc lines in each slits, otherwise ``fwhm`` ' \
                                        'will be used. This parameter is used for the \'holy-grail\', ' \
                                        '\'reidentify\', and \'echelle\' methods, when re-analyzing ' \
                                        'a slit using the ``redo_slits`` parameter, and for the ' \
                                        '\'full_template\' method if ``mask_bad_rms`` is True. '

        defaults['match_toler'] = 2.0
        dtypes['match_toler'] = float
        descr['match_toler'] = 'Matching tolerance in pixels when searching for new lines. This ' \
                               'is the difference in pixels between the wavlength assigned to ' \
                               'an arc line by an iteration of the wavelength solution to the ' \
                               'wavelength in the line list.  This parameter is also used as ' \
                               'the matching tolerance in pixels for a line reidentification.  ' \
                               'A good line match must match within this tolerance to the ' \
                               'shifted and stretched archive spectrum, and the archive ' \
                               'wavelength solution at this match must be within match_toler ' \
                               'dispersion elements from the line in line list.'

        defaults['func'] = 'legendre'
        dtypes['func'] = str
        descr['func'] = 'Function used for wavelength solution fits'

        defaults['n_first'] = 2
        dtypes['n_first'] = int
        descr['n_first'] = 'Order of first guess fit to the wavelength solution.'

        defaults['sigrej_first'] = 2.0
        dtypes['sigrej_first'] = float
        descr['sigrej_first'] = 'Number of sigma for rejection for the first guess to the ' \
                                'wavelength solution.'

        defaults['n_final'] = 4
        dtypes['n_final'] = [int, float, list, np.ndarray]
        descr['n_final'] = 'Order of final fit to the wavelength solution (there are n_final+1 ' \
                           'parameters in the fit). This can be a single number or a ' \
                           'list/array providing the value for each slit.  If n_first is ' \
                           'larger, the final fit has order n_first.'

        defaults['sigrej_final'] = 3.0
        dtypes['sigrej_final'] = float
        descr['sigrej_final'] = 'Number of sigma for rejection for the final guess to the ' \
                                'wavelength solution.'

        defaults['numsearch'] = 20
        dtypes['numsearch'] = int
        descr['numsearch'] = 'Number of brightest arc lines to search for in preliminary ' \
                             'identification'

        defaults['nfitpix'] = 5
        dtypes['nfitpix'] = int
        descr['nfitpix'] = 'Number of pixels to fit when deriving the centroid of the arc ' \
                           'lines (an odd number is best)'

        defaults['boxcar_radius'] = 3
        dtypes['boxcar_radius'] = int
        descr['boxcar_radius'] = 'Boxcar radius when extracting the arc spectrum'

        # TODO: What should the default be?  None or 'heliocentric'?
        defaults['refframe'] = 'heliocentric'
        options['refframe'] = WavelengthSolutionPar.valid_reference_frames()
        dtypes['refframe'] = str
        descr['refframe'] = 'Frame of reference for the wavelength calibration.  ' \
                         'Options are: {0}'.format(', '.join(options['refframe']))

        dtypes['redo_slits'] = [int, list]
        descr['redo_slits'] = 'Redo the input slit(s) [multislit] or order(s) [echelle]'

        dtypes['reference_slit'] = int
        descr['reference_slit'] = 'Primarily for multi-object or IFU data where all slits cover a very similar ' \
                                  'wavelength range. If the wavelength calibration does not work for some slits, you ' \
                                  'can attempt to repeat the wavelength calibration for all slits using the slit ' \
                                  'that has the best wavelength calibration. An excellent choice for a ``reference_slit`` is ' \
                                  'one that has: ' \
                                  '(1) the correct wavelength solution; ' \
                                  '(2) the greatest wavelength overlap with all slits; ' \
                                  '(3) the most lines correctly identified; and ' \
                                  '(4) the lowest RMS. ' \
                                  'in that order of priority. ' \
                                  'This parameter is the spatial ID of the slit to use ' \
                                  'as a reference for this process.  If ``stack_slits`` is True, this slit is ' \
                                  'used as the reference when aligning the arc spectra of all slits.'

        defaults['stack_slits'] = False
        dtypes['stack_slits'] = bool
        descr['stack_slits'] = 'Only used with the ``full_template`` method for multi-slit, IFU, or fiber ' \
                               'data, where all slits cover a similar wavelength range.  If True, the arc ' \
                               'spectra of all slits are aligned (with a shift and stretch) to the arc ' \
                               'spectrum of a reference slit and combined into a single arc spectrum with a ' \
                               'higher S/N.  The combined spectrum is wavelength calibrated with the template ' \
                               'given by ``reid_arxiv``.  The arc lines of each slit are then identified using ' \
                               'the wavelength solution of the combined spectrum and the alignment of the slit ' \
                               'to the reference slit.  Slits whose cross-correlation with the reference slit ' \
                               'is below ``cc_thresh`` are not included in the combined spectrum; these are ' \
                               'calibrated using the combined spectrum as the template.  The reference slit ' \
                               'is set by ``reference_slit``; if that is not set, the slit with the most ' \
                               'detected arc lines is used.  This is useful when the arc spectrum of each ' \
                               'slit has too few lines to be calibrated reliably on its own.  If the ' \
                               'combined spectrum cannot be calibrated, each slit is calibrated ' \
                               'independently (i.e. as if ``stack_slits`` were False).'

        defaults['mask_bad_rms'] = False
        dtypes['mask_bad_rms'] = bool
        descr['mask_bad_rms'] = 'Only used with the ``full_template`` method, unless a 2D echelle ' \
                                'solution is fit.  If True, slits whose wavelength solution has an RMS ' \
                                'above the threshold set by ``rms_thresh_frac_fwhm`` are masked.  ' \
                                'Note that the default ``rms_thresh_frac_fwhm`` of most spectrographs ' \
                                'has not been tuned for the ``full_template`` method.'

        defaults['qa_log'] = True
        dtypes['qa_log'] = bool
        descr['qa_log'] = 'Governs whether the wavelength solution arc line QA plots will have log or linear scaling'\
                          'If True, the scaling will be log, if False linear'

        defaults['cc_percent_ceil'] = 50.0
        dtypes['cc_percent_ceil'] = float
        descr['cc_percent_ceil'] = 'Determines the percentile at which to cap lines used in cross correlation, '  \
                                   'to prevent large lines from dominating. If 100, all lines are allowed at their '  \
                                   'maximum heights. May produce spurious peaks in xcorr'

        defaults['echelle_pad'] = 3
        dtypes['echelle_pad'] = int
        descr['echelle_pad'] = 'Number of orders by which to pad the echellogram reference in the echelle '  \
                                'method. Values > 0 allow for some error in the reddest order guess, '  \
                                'but require sufficient reference orders.'

        dtypes['ech_angle_fits_file'] = str
        descr['ech_angle_fits_file'] = 'For the ``echelle`` method, the archive file with the fits '  \
                                       'of the per-order wavelength solutions vs the echelle and '  \
                                       'cross-disperser angles (e.g., ``keck_hires_angle_fits.fits``). '  \
                                       'If None, the file is taken from the spectrograph class '  \
                                       '(``get_echelle_angle_files``).  Must be set together with '  \
                                       '``ech_composite_arc_file``.'

        dtypes['ech_composite_arc_file'] = str
        descr['ech_composite_arc_file'] = 'For the ``echelle`` method, the archive file with the '  \
                                          'composite arc spectrum of each order (e.g., '  \
                                          '``keck_hires_composite_arc.fits``).  If None, the file is '  \
                                          'taken from the spectrograph class '  \
                                          '(``get_echelle_angle_files``).  Must be set together with '  \
                                          '``ech_angle_fits_file``.'

        defaults['cc_offset_minmax'] = 1.0
        dtypes['cc_offset_minmax'] = float
        descr['cc_offset_minmax'] = 'Fraction of the total spectral pixels used to determine the range of '  \
                                     'pixel shifts allowed when cross-correlating the input arc spectrum with '  \
                                     'the archive spectrum. Restricting this can be crucial if there are few '  \
                                     'reference lines and the cross correlation can get confused. '  \
                                     'This parameter is only used if ``cc_shift_range`` is None.'

        defaults['stretch_func'] = 'quadratic'
        dtypes['stretch_func'] = str
        options['stretch_func'] = WavelengthSolutionPar.valid_stretch_func_methods()
        descr['stretch_func'] = 'Whether to use a linear (linear) or quadratic (quad) function to stretch '  \
                                'the extracted arcs when identifying emission lines with reidentify. For NIRSPEC, ' \
                                'the quadratic mode tends to do better because the wavelength solution ' \
                                'is typically at least 2nd or 3rd order.'





        # Instantiate the parameter set
        super(WavelengthSolutionPar, self).__init__(list(pars.keys()),
                                                    values=list(pars.values()),
                                                    defaults=list(defaults.values()),
                                                    options=list(options.values()),
                                                    dtypes=list(dtypes.values()),
                                                    descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])
        parkeys = ['reference', 'method', 'echelle', 'ech_nspec_coeff', 'ech_2dfit',
                   'ech_norder_coeff', 'ech_sigrej', 'ech_separate_2d', 'bad_orders_maxfrac', 'frac_rms_thresh',
                   'lamps', 'lamps_wvrng', 'sigdetect', 'fwhm', 'fwhm_fromlines', 'fwhm_spat_order', 'fwhm_spec_order',
                   'reid_arxiv', 'nreid_min', 'reid_cont_sub', 'cc_shift_range', 'cc_thresh', 'cc_local_thresh',
                   'nlocal_cc', 'rms_thresh_frac_fwhm', 'match_toler', 'func', 'n_first','n_final',
                   'sigrej_first', 'sigrej_final', 'numsearch', 'nfitpix', 'boxcar_radius',
                   'refframe', 'nsnippet', 'use_instr_flag', 'wvrng_arxiv', 'reference_slit',
                   'stack_slits', 'mask_bad_rms', 'redo_slits', 'qa_log', 'cc_percent_ceil', 'cc_synth_arc', 'echelle_pad', 'ech_angle_fits_file',
                   'ech_composite_arc_file', 'cc_offset_minmax', 'stretch_func']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for WavelengthSolutionPar.'.format(
                             k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    @staticmethod
    def valid_reference():
        """
        Return the valid wavelength solution methods.
        """
        return ['arc', 'sky', 'pixel']

    @staticmethod
    def valid_methods():
        """
        Return the valid wavelength solution methods.
        """
        return ['holy-grail', 'identify', 'reidentify', 'echelle', 'full_template']

    @staticmethod
    def valid_lamps():
        """
        Return the valid lamp ions
        """
        return ['ArI', 'CdI', 'HgI', 'HeI', 'KrI', 'NeI', 'XeI', 'ZnI', 'ThAr', 'FeAr']

    @staticmethod
    def valid_media():
        """
        Return the valid media for the wavelength calibration.
        """
        return ['vacuum', 'air']

    @staticmethod
    def valid_reference_frames():
        """
        Return the valid reference frames for the wavelength calibration
        """
        return ['observed', 'heliocentric', 'barycentric']

    @staticmethod
    def valid_stretch_func_methods():
        """ Return the valid options for the stretch_func methods.
        """
        return ['linear', 'quadratic']

    def validate(self):
        pass


class EdgeTracePar(ParSet):
    """
    Parameters used for slit edge tracing.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    prefix = 'ETP'  # Prefix for writing parameters to a header is a class attribute
    def __init__(self, filt_iter=None, sobel_mode=None, edge_thresh=None, sobel_enhance=None,
                 exclude_regions=None, follow_span=None, det_min_spec_length=None, trim_spec=None,
                 max_shift_abs=None, max_shift_adj=None, max_spat_error=None, match_tol=None,
                 fit_function=None, fit_order=None, fit_maxdev=None, fit_maxiter=None,
                 fit_niter=None, fit_min_spec_length=None, auto_pca=None, left_right_pca=None,
                 pca_min_edges=None, pca_n=None, pca_var_percent=None, pca_function=None,
                 pca_order=None, pca_sigrej=None, pca_maxrej=None, pca_maxiter=None,
                 smash_range=None, edge_detect_clip=None, trace_median_frac=None, trace_thresh=None,
                 trace_rms_tol=None, fwhm_uniform=None, niter_uniform=None, fwhm_gaussian=None,
                 niter_gaussian=None, min_edge_side_sep=None, det_buffer=None, max_nudge=None,
                 sync_predict=None, sync_center=None, gap_offset=None, sync_to_edge=None,
                 refine_edges=None, bound_detector=None, minimum_slit_dlength=None, dlength_range=None,
                 minimum_slit_length=None, minimum_slit_length_sci=None, length_range=None,
                 minimum_slit_gap=None, clip=None, order_match=None, order_offset=None,
                 add_missed_orders=None, order_width_poly=None, order_gap_poly=None,
                 order_fitrej=None, order_outlier=None, order_spat_range=None, overlap=None,
                 max_overlap=None, use_maskdesign=None, maskdesign_maxsep=None,
                 maskdesign_step=None, maskdesign_sigrej=None, maskdesign_trim=None,
                 maskdesign_trim_shift=None, pad=None, add_slits=None,
                 add_predict=None, rm_slits=None, maskdesign_filename=None, mask_off_detector=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])      # "1:" to skip 'self'

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set
        defaults['filt_iter'] = 0
        dtypes['filt_iter'] = int
        descr['filt_iter'] = 'Number of median-filtering iterations to perform on sqrt(trace) ' \
                             'image before applying to Sobel filter to detect slit/order edges.'

        defaults['sobel_mode'] = 'nearest'
        options['sobel_mode'] = EdgeTracePar.valid_sobel_modes()
        dtypes['sobel_mode'] = str
        descr['sobel_mode'] = 'Mode for Sobel filtering.  Default is \'nearest\'; note we find' \
                              '\'constant\' works best for DEIMOS.'

        defaults['edge_thresh'] = 20.
        dtypes['edge_thresh'] = [int, float]
        descr['edge_thresh'] = 'Threshold for finding edges in the Sobel-filtered significance image.'

        defaults['sobel_enhance'] = 0
        dtypes['sobel_enhance'] = int
        descr['sobel_enhance'] = 'Enhance the sobel filtering? A value of 0 will not enhance the sobel filtering. ' \
                                 'Any other value > 0 will sum the sobel values. For example, a value of 3 will ' \
                                 'combine the sobel values for the 3 nearest pixels. This is useful when a slit ' \
                                 'edge is poorly defined (e.g. vignetted).'

        defaults['exclude_regions'] = None
        dtypes['exclude_regions'] = [list, str]
        descr['exclude_regions'] = 'User-defined regions to exclude from the slit tracing. To set this parameter, ' \
                                   'the text should be a comma separated list of pixel ranges (in the x direction) ' \
                                   'to be excluded and the detector number. For example, the following string ' \
                                   '1:0:20,1:300:400  would select two regions in det=1 between pixels 0 and 20 ' \
                                   'and between 300 and 400. If only a single range is provided, do not forget the commas, i.e. ' \
                                   '1:0:20, is the correct format.'

        defaults['follow_span'] = 20
        dtypes['follow_span'] = int
        descr['follow_span'] = 'In the initial connection of spectrally adjacent edge ' \
                               'detections, this sets the number of previous spectral rows ' \
                               'to consider when following slits forward.'

        # TODO: Allow this to be a list so that it can be detector specific?
        defaults['det_min_spec_length'] = 0.33
        dtypes['det_min_spec_length'] = [int, float]
        descr['det_min_spec_length'] = 'The minimum spectral length (as a fraction of the ' \
                                       'detector size) of a trace determined by direct ' \
                                       'measurements of the detector data (as opposed to what ' \
                                       'should be included in any modeling approach; see ' \
                                       'fit_min_spec_length).'

        defaults['trim_spec'] = None
        dtypes['trim_spec'] = list
        descr['trim_spec'] = 'User-defined truncation of all slits in the spectral direction.' \
                             'Should be two integers, e.g. 100,150 trims 100 pixels from the ' \
                             'short wavelength end and 150 pixels from the long wavelength ' \
                             'end of the spectral axis of the detector.'

        defaults['mask_off_detector'] = False
        dtypes['mask_off_detector'] = bool
        descr['mask_off_detector'] =  'Mask spectral regions in each slit/order where more than ' \
                                        '50% of the slit spatial coverage falls off the detector. ' \

        defaults['max_shift_abs'] = 0.5
        dtypes['max_shift_abs'] = [int, float]
        descr['max_shift_abs'] = 'Maximum spatial shift in pixels between an input edge ' \
                                 'location and the recentroided value.'

        defaults['max_shift_adj'] = 0.15
        dtypes['max_shift_adj'] = [int, float]
        descr['max_shift_adj'] = 'Maximum spatial shift in pixels between the edges in ' \
                                 'adjacent spectral positions.'

#        defaults['max_spat_error'] = 0.2
        dtypes['max_spat_error'] = [int, float]
        descr['max_spat_error'] = 'Maximum error in the spatial position of edges in pixels.'

        defaults['match_tol'] = 3.
        dtypes['match_tol'] = [int, float]
        descr['match_tol'] = 'Same-side slit edges below this separation in pixels are ' \
                             'considered part of the same edge.'

        defaults['fit_function'] = 'legendre'
        options['fit_function'] = EdgeTracePar.valid_functions()
        dtypes['fit_function'] = str
        descr['fit_function'] = 'Function fit to edge measurements.  ' \
                                'Options are: {0}'.format(', '.join(options['fit_function']))

        defaults['fit_order'] = 5
        dtypes['fit_order'] = int
        descr['fit_order'] = 'Order of the function fit to edge measurements.'

        defaults['fit_maxdev'] = 5.0
        dtypes['fit_maxdev'] = [int, float]
        descr['fit_maxdev'] = 'Maximum deviation between the fitted and measured edge position ' \
                              'for rejection in spatial pixels.'

        defaults['fit_maxiter'] = 25
        dtypes['fit_maxiter'] = int
        descr['fit_maxiter'] = 'Maximum number of rejection iterations during edge fitting.'

        defaults['fit_niter'] = 1
        dtypes['fit_niter'] = int
        descr['fit_niter'] = 'Number of iterations of re-measuring and re-fitting the edge ' \
                             'data; see :func:`~pypeit.core.trace.fit_trace`.'

        # TODO: Allow this to be a list so that it can be detector specific?
        defaults['fit_min_spec_length'] = 0.6
        dtypes['fit_min_spec_length'] = float
        descr['fit_min_spec_length'] = 'Minimum unmasked spectral length of a traced slit edge ' \
                                       'to use in any modeling procedure (polynomial fitting ' \
                                       'or PCA decomposition).'

        defaults['auto_pca'] = True
        dtypes['auto_pca'] = bool
        descr['auto_pca'] = 'During automated tracing, attempt to construct a PCA decomposition ' \
                            'of the traces. When True, the edge traces resulting from the ' \
                            'initial detection, centroid refinement, and polynomial fitting ' \
                            'must meet a set of criteria for performing the pca; see ' \
                            ':func:`pypeit.edgetrace.EdgeTraceSet.can_pca`.  If False, the ' \
                            '``sync_predict`` parameter *cannot* be set to ``pca``; if it is ' \
                            'not, the value is set to ``nearest`` and a warning is issued when ' \
                            'validating the parameter set.'

        defaults['left_right_pca'] = False
        dtypes['left_right_pca'] = bool
        descr['left_right_pca'] = 'Construct a PCA decomposition for the left and right traces ' \
                                  'separately.  This can be important for cross-dispersed ' \
                                  'echelle spectrographs (e.g., Keck-NIRES)'

        defaults['pca_min_edges'] = 4
        dtypes['pca_min_edges'] = int
        descr['pca_min_edges'] = 'Minimum number of edge traces required to perform a PCA ' \
                                 'decomposition of the trace form.  If left_right_pca is True, ' \
                                 'this minimum applies to the number of left and right traces ' \
                                 'separately.'

        dtypes['pca_n'] = int
        descr['pca_n'] = 'The number of PCA components to keep, which must be less than the ' \
                         'number of detected traces.  If not provided, determined by ' \
                         'calculating the minimum number of components required to explain a ' \
                         'given percentage of variance in the edge data; see `pca_var_percent`.'

        defaults['pca_var_percent'] = 99.8
        dtypes['pca_var_percent'] = [int, float]
        descr['pca_var_percent'] = 'The percentage (i.e., not the fraction) of the variance in ' \
                                   'the edge data accounted for by the PCA used to truncate ' \
                                   'the number of PCA coefficients to keep (see `pca_n`).  ' \
                                   'Ignored if `pca_n` is provided directly.'

        defaults['pca_function'] = 'polynomial'
        dtypes['pca_function'] = str
        options['pca_function'] = EdgeTracePar.valid_functions()
        descr['pca_function'] = 'Type of function fit to the PCA coefficients for each ' \
                                'component.  Options are: {0}'.format(
                                    ', '.join(options['pca_function']))

        defaults['pca_order'] = 2
        dtypes['pca_order'] = int
        descr['pca_order'] = 'Order of the function fit to the PCA coefficients.'

        defaults['pca_sigrej'] = [2., 2.]
        dtypes['pca_sigrej'] = [int, float, list]
        descr['pca_sigrej'] = 'Sigma rejection threshold for fitting PCA components. Individual ' \
                              'numbers are used for both lower and upper rejection. A list of ' \
                              'two numbers sets these explicitly (e.g., [2., 3.]).'

        defaults['pca_maxrej'] = 1
        dtypes['pca_maxrej'] = int
        descr['pca_maxrej'] = 'Maximum number of PCA coefficients rejected during a given fit ' \
                              'iteration.'

        defaults['pca_maxiter'] = 25
        dtypes['pca_maxiter'] = int
        descr['pca_maxiter'] = 'Maximum number of rejection iterations when fitting the PCA ' \
                               'coefficients.'

        defaults['smash_range'] = [0., 1.]
        dtypes['smash_range'] = list
        descr['smash_range'] = 'Range of the slit in the spectral direction (in fractional ' \
                               'units) to smash when searching for slit edges.  If the ' \
                               'spectrum covers only a portion of the image, use that range.'

        # TODO: Does this still need to be different from `edge_thresh`?
        dtypes['edge_detect_clip'] = [int, float]
        descr['edge_detect_clip'] = 'Sigma clipping level for peaks detected in the collapsed, ' \
                                    'Sobel-filtered significance image.'

        dtypes['trace_median_frac'] = [int, float]
        descr['trace_median_frac'] = 'After detection of peaks in the rectified Sobel-filtered ' \
                                     'image and before refitting the edge traces, the rectified ' \
                                     'image is median filtered with a kernel width of ' \
                                     '`trace_median_frac*nspec` along the spectral dimension.'

        dtypes['trace_thresh'] = [int, float]
        descr['trace_thresh'] = 'After rectification and median filtering of the Sobel-filtered ' \
                                'image (see `trace_median_frac`), values in the median-filtered ' \
                                'image *below* this threshold are masked in the refitting of ' \
                                'the edge trace data.  If None, no masking applied.'

        dtypes['trace_rms_tol'] = [int, float]
        descr['trace_rms_tol'] = 'After retracing edges using peaks detected in the rectified ' \
                                 'and collapsed image, the RMS difference (in pixels) between ' \
                                 'the original and refit traces are calculated.  This sets the ' \
                                 'upper limit of the RMS for traces that will be removed.  If ' \
                                 'None, no limit is set and all new traces are kept.'

        defaults['fwhm_uniform'] = 3.0
        dtypes['fwhm_uniform'] = [int, float]
        descr['fwhm_uniform'] = 'The `fwhm` parameter to use when using uniform weighting in ' \
                                ':func:`~pypeit.core.trace.fit_trace` when refining the PCA ' \
                                'predictions of edges.  See description of ' \
                                ':func:`~pypeit.core.trace.peak_trace`.'

        defaults['niter_uniform'] = 9
        dtypes['niter_uniform'] = int
        descr['niter_uniform'] = 'The number of iterations of ' \
                                 ':func:`~pypeit.core.trace.fit_trace` to use when using ' \
                                 'uniform weighting.'

        defaults['fwhm_gaussian'] = 3.0
        dtypes['fwhm_gaussian'] = [int, float]
        descr['fwhm_gaussian'] = 'The `fwhm` parameter to use when using Gaussian weighting in ' \
                                 ':func:`~pypeit.core.trace.fit_trace` when refining the PCA ' \
                                 'predictions of edges.  See description of ' \
                                 ':func:`~pypeit.core.trace.peak_trace`.'

        defaults['niter_gaussian'] = 6
        dtypes['niter_gaussian'] = int
        descr['niter_gaussian'] = 'The number of iterations of ' \
                                  ':func:`~pypeit.core.trace.fit_trace` to use when using ' \
                                  'Gaussian weighting.'

        defaults['min_edge_side_sep'] = 5.0
        dtypes['min_edge_side_sep'] = [int, float]
        descr['min_edge_side_sep'] = 'Minimum separation between same-side edges (e.g., the ' \
                                     'minimum separation between two subsequent right-edge ' \
                                     'detections) in units of ``fwhm_gaussian``.  For example, ' \
                                     'if ``fwhm_gaussian = 3.0`` and ``min_edge_sid_sep = 5.``, ' \
                                     'the separation between subsequent right edges must be at ' \
                                     'least 15 pixels.'

        defaults['det_buffer'] = 5
        dtypes['det_buffer'] = int
        descr['det_buffer'] = 'The minimum separation between the detector edges and a slit ' \
                              'edge for any added edge traces.  Must be positive.'

#        defaults['max_nudge'] = 100
        dtypes['max_nudge'] = [int, float]
        descr['max_nudge'] = 'If parts of any (predicted) trace fall off the detector edge, ' \
                             'allow them to be nudged away from the detector edge up to and ' \
                             'including this maximum number of pixels.  If None, no limit is ' \
                             'set; otherwise should be 0 or larger.'

        defaults['sync_predict'] = 'pca'
        options['sync_predict'] = EdgeTracePar.valid_predict_modes()
        dtypes['sync_predict'] = str
        descr['sync_predict'] = 'Mode to use when predicting the form of the trace to insert.  ' \
                                'Use `pca` to use the PCA decomposition, `nearest` to ' \
                                'reproduce the shape of the nearest trace, or `auto` to let PypeIt ' \
                                'decide which mode to use between `pca` and `nearest`. In general, ' \
                                'it will first try `pca`, and if that is not possible, it will use `nearest`.'

        defaults['sync_center'] = 'median'
        options['sync_center'] = EdgeTracePar.valid_center_modes()
        dtypes['sync_center'] = str
        descr['sync_center'] = 'Mode to use for determining the location of traces to insert.  ' \
                               'Use `median` to use the median of the matched left and right ' \
                               'edge pairs, `nearest` to use the length of the nearest slit, ' \
                               'or `gap` to offset by a fixed gap width from the next slit edge.'

        defaults['gap_offset'] = 5.
        dtypes['gap_offset'] = [int, float]
        descr['gap_offset'] = 'Offset (pixels) used for the slit edge gap width when inserting ' \
                              'slit edges (see `sync_center`) or when nudging predicted slit ' \
                              'edges to avoid slit overlaps.  This should be larger than ' \
                              '`minimum_slit_gap` when converted to arcseconds.'

        defaults['sync_to_edge'] = True
        dtypes['sync_to_edge'] = bool
        descr['sync_to_edge'] = 'If adding a first left edge or a last right edge, ignore ' \
                                '`center_mode` for these edges and place them at the edge of ' \
                                'the detector (with the relevant shape).'

        defaults['refine_edges'] = False
        dtypes['refine_edges'] = bool
        descr['refine_edges'] = 'If True, a spatial shift will be applied to each traced edge to ' \
                                'ensure the edge is located at the position of steepest flux ' \
                                'gradient (the traced edges are typically a fraction of a pixel ' \
                                'to a pixel outside the steepest gradient).  The light of the ' \
                                'neighbouring slits is accounted for.  If an edge cannot be ' \
                                'refined, the traced edge is kept.  This should be True if the ' \
                                'spatial flexure is measured with an edge-based method (edge, ' \
                                'leftedge or rightedge; see spat_flexure_method), since the ' \
                                'flexure of each edge is measured relative to the steepest ' \
                                'flux gradient.  This is True by default for all SlicerIFU ' \
                                'spectrographs.'

        defaults['bound_detector'] = False
        dtypes['bound_detector'] = bool
        descr['bound_detector'] = 'When the code is ready to synchronize the left/right trace ' \
                                  'edges, the traces should have been constructed, vetted, and ' \
                                  'cleaned. This can sometimes lead to *no* valid traces. This ' \
                                  'parameter dictates what to do next. If ``bound_detector`` is ' \
                                  'True, the code will artificially add left and right edges ' \
                                  'that bound the detector; if False, the code identifies the ' \
                                  'slit-edge tracing as being unsuccessful, warns the user, and ' \
                                  'ends gracefully. Note that setting ``bound_detector`` to ' \
                                  'True is needed for some long-slit data where the slit ' \
                                  'edges are, in fact, beyond the edges of the detector.'

        dtypes['minimum_slit_dlength'] = [int, float]
        descr['minimum_slit_dlength'] = 'Minimum *change* in the slit length (arcsec) as a ' \
                                        'function of wavelength in arcsec.  This is mostly ' \
                                        'meant to catch cases when the polynomial fit to the ' \
                                        'detected edges becomes ill-conditioned (e.g., when ' \
                                        'the slits run off the edge of the detector) and leads ' \
                                        'to wild traces.  If reducing the order of the ' \
                                        'polynomial (``fit_order``) does not help, try using ' \
                                        'this to remove poorly constrained slits.'

        dtypes['dlength_range'] = [int, float]
        descr['dlength_range'] = 'Similar to ``minimum_slit_dlength``, but constrains the ' \
                                 '*fractional* change in the slit length as a function of ' \
                                 'wavelength.  For example, a value of 0.2 means that slit ' \
                                 'length should not vary more than 20%' \
                                 'as a function of wavelength.  '

#        defaults['minimum_slit_length'] = 6.
        dtypes['minimum_slit_length'] = [int, float]
        descr['minimum_slit_length'] = 'Minimum slit length in arcsec.  Slit lengths are ' \
                                       'determined by the median difference between the left ' \
                                       'and right edge locations for the unmasked trace ' \
                                       'locations.  This is used to identify traces that are ' \
                                       '*erroneously* matched together to form slits.  Short ' \
                                       'slits are expected to be ignored or removed (see ' \
                                       ' ``clip``).  If None, no minimum slit length applied.'

        dtypes['minimum_slit_length_sci'] = [int, float]
        descr['minimum_slit_length_sci'] = 'Minimum slit length in arcsec for a science slit.  ' \
                                       'Slit lengths are determined by the median difference ' \
                                       'between the left and right edge locations for the ' \
                                       'unmasked trace locations.  Used in combination with ' \
                                       '``minimum_slit_length``, this parameter is used to ' \
                                       'identify box or alignment slits; i.e., those slits ' \
                                       'that are shorter than ``minimum_slit_length_sci`` but ' \
                                       'larger than ``minimum_slit_length`` are box/alignment ' \
                                       'slits.  Box slits are *never* removed (see ``clip``), ' \
                                       'but no spectra are extracted from them.  If None, no ' \
                                       'minimum science slit length is applied.'

#        defaults['length_range'] = 0.3
        dtypes['length_range'] = [int, float]
        descr['length_range'] = 'Allowed range in slit length compared to the median slit ' \
                                'length.  For example, a value of 0.3 means that slit lengths ' \
                                'should not vary more than 30%.  Relatively shorter or longer ' \
                                'slits are masked or clipped.  Most useful for echelle or ' \
                                'multi-slit data where the slits should have similar or ' \
                                'identical lengths.'

        # TODO: Define this in pixels instead of arcsec?
        dtypes['minimum_slit_gap'] = [int, float]
        descr['minimum_slit_gap'] = 'Minimum slit gap in arcsec.  Gaps between slits are ' \
                                    'determined by the median difference between the right ' \
                                    'and left edge locations of adjacent slits.  Slits with ' \
                                    'small gaps are merged by removing the intervening traces.' \
                                    'If None, no minimum slit gap is applied.  This should be ' \
                                    'smaller than `gap_offset` when converted to pixels.'

        defaults['clip'] = True
        dtypes['clip'] = bool
        descr['clip'] = 'Remove traces flagged as bad, instead of only masking them.  This ' \
                        'is currently only used by ' \
                        ':func:`~pypeit.edgetrace.EdgeTraceSet.centroid_refine`.'

        dtypes['order_match'] = [int, float]
        descr['order_match'] = 'Orders for *fixed-format* echelle spectrographs are always ' \
                               'matched to a predefined expectation for the number of orders ' \
                               'found and their relative placement in the detector.  This sets ' \
                               'the tolerance allowed for matching identified "slits" to ' \
                               'echelle orders. Must be relative to the fraction of the ' \
                               'detector spatial scale (i.e., a value of 0.05 means that the ' \
                               'order locations must be within 5% of the expected value).  If ' \
                               'None, no limit is used.'

        dtypes['order_offset'] = [int, float]
        descr['order_offset'] = 'Orders for *fixed-format* echelle spectrographs are always ' \
                                'matched to a predefined expectation for the number of orders ' \
                                'found and their relative placement in the detector.  This sets ' \
                                'the offset to introduce to the expected order positions to ' \
                                'improve the match for this specific data. This is an additive ' \
                                'offset to the measured slit positions; i.e., this should ' \
                                'minimize the difference between the expected order positions ' \
                                'and ``self.slit_spatial_center() + offset``. Must be in the ' \
                                'fraction of the detector spatial scale. If None, no offset ' \
                                'is applied.'

        defaults['add_missed_orders'] = False
        dtypes['add_missed_orders'] = bool
        descr['add_missed_orders'] = 'For any Echelle spectrograph (fixed-format or otherwise), ' \
                                     'attempt to add orders that have been missed by the ' \
                                     'automated edge tracing algorithm.  For *fixed-format* ' \
                                     'echelles, this is based on the expected positions on ' \
                                     'on the detector.  Otherwise, the detected orders are ' \
                                     'modeled and used to predict the locations of missed ' \
                                     'orders; see additional parameters ' \
                                     '``order_width_poly``, ``order_gap_poly``, ' \
                                     '``order_fitrej``, ``order_outlier``, and ' \
                                     '``order_spat_range``.'

        defaults['order_width_poly'] = 2
        dtypes['order_width_poly'] = int
        descr['order_width_poly'] = 'Order of the Legendre polynomial used to model the ' \
                                    'spatial width of each order as a function of spatial ' \
                                    'pixel position.  See ``add_missed_orders``.'

        defaults['order_gap_poly'] = 3
        dtypes['order_gap_poly'] = int
        descr['order_gap_poly'] = 'Order of the Legendre polynomial used to model the spatial ' \
                                  'gap between orders as a function of the order spatial ' \
                                  'position.  See ``add_missed_orders``.'

        defaults['order_fitrej'] = 3.
        dtypes['order_fitrej'] = [int, float]
        descr['order_fitrej'] = 'When fitting the width of and gap beteween echelle orders with ' \
                                'Legendre polynomials, this is the sigma-clipping threshold ' \
                                'when excluding data from the fit.  See ``add_missed_orders``.'

        defaults['order_outlier'] = None
        dtypes['order_outlier'] = [int, float]
        descr['order_outlier'] = 'When fitting the width of echelle orders with Legendre ' \
                                 'polynomials, this is the sigma-clipping threshold used to ' \
                                 'identify outliers.  Orders clipped by this threshold are ' \
                                 '*removed* from further consideration, whereas orders clipped ' \
                                 'by ``order_fitrej`` are excluded from the polynomial fit ' \
                                 'but are not removed.  Note this is *only applied to the order ' \
                                 'widths*, not the order gaps.  If None, no "outliers" are ' \
                                 'identified/removed.  Should be larger or equal to ' \
                                 '``order_fitrej``.'

        dtypes['order_spat_range'] = list
        descr['order_spat_range'] = 'The spatial range of the detector/mosaic over which to ' \
                                    'predict order locations.  If None, the full ' \
                                    'detector/mosaic range is used.  See ``add_missed_orders``.'

        defaults['overlap'] = False
        dtypes['overlap'] = bool
        descr['overlap'] = 'Assume slits identified as abnormally short are actually due to ' \
                           'overlaps between adjacent slits/orders.  If set to True, you *must* ' \
                           'have also used ``length_range`` to identify left-right edge pairs ' \
                           'that have an abnormally short separation.  For those short slits, ' \
                           'the code attempts to convert the short slits into slit gaps.  This ' \
                           'is particularly useful for blue orders in Keck-HIRES data.'

        defaults['max_overlap'] = None
        dtypes['max_overlap'] = float
        descr['max_overlap'] = 'When adding missing echelle orders based on where existing ' \
                               'orders are found, the prediction can yield overlapping orders.  ' \
                               'The edges of these orders are adjusted to eliminate the ' \
                               'overlap, and orders can be added up over the spatial range of ' \
                               'the detector set by ``order_spate_range``.  If this value is ' \
                               'None, orders are added regardless of how much they overlap.  ' \
                               'If not None, this defines the maximum fraction of an order ' \
                               'spatial width that can overlap with other orders.  For example, ' \
                               'if ``max_overlap=0.5``, any order that overlaps its neighboring ' \
                               'orders by more than 50% will not be added as a missing order.'

        defaults['use_maskdesign'] = False
        dtypes['use_maskdesign'] = bool
        descr['use_maskdesign'] = 'Use slit-mask designs to identify slits.'

        defaults['maskdesign_filename'] = None
        dtypes['maskdesign_filename'] = [str, list]
        descr['maskdesign_filename'] = 'Mask design info contained in this file or files (comma separated)'

        defaults['maskdesign_maxsep'] = 50
        dtypes['maskdesign_maxsep'] = [int, float]
        descr['maskdesign_maxsep'] = 'Maximum allowed offset in pixels between the slit edges ' \
                                     'defined by the slit-mask design and the traced edges.'

        defaults['maskdesign_step'] = 1
        dtypes['maskdesign_step'] = [int, float]
        descr['maskdesign_step'] = 'Step in pixels used to generate a list of possible offsets ' \
                                   '(within +/- `maskdesign_maxsep`) between the slit edges defined ' \
                                   'by the mask design and the traced edges.'

        defaults['maskdesign_sigrej'] = 3
        dtypes['maskdesign_sigrej'] = [int, float]
        descr['maskdesign_sigrej'] = 'Number of sigma for sigma-clipping rejection during slit-mask ' \
                                     'design matching.'

        defaults['maskdesign_trim'] = False
        dtypes['maskdesign_trim'] = bool
        descr['maskdesign_trim'] = 'If True, the mask design information is used to trim each ' \
                                   'slit in the spectral direction. This functionality is ' \
                                   'only used for spectrographs with slit-mask designs that ' \
                                   'have information on the spectral extent of each slit (currently, ' \
                                   'only Gemini GMOS N/S).'
        defaults['maskdesign_trim_shift'] = 0
        dtypes['maskdesign_trim_shift'] = [int, float]
        descr['maskdesign_trim_shift'] = 'Shift in pixels to apply to the mask design information ' \
                                         'when trimming the slits in the spectral direction.  This ' \
                                         'is useful for cases where the mask design information ' \
                                         'is not perfectly aligned with the detector.  This ' \
                                         'functionality is only used for spectrographs with ' \
                                         'slit-mask designs that have information on the spectral ' \
                                        'extent of each slit (currently, only Gemini GMOS N/S).'

#        # Force trim to be a tuple
#        if pars['trim'] is not None and not isinstance(pars['trim'], tuple):
#            try:
#                pars['trim'] = tuple(pars['trim'])
#            except:
#                raise TypeError('Could not convert provided trim to a tuple.')
#        defaults['trim'] = (0,0)
#        dtypes['trim'] = tuple
#        descr['trim'] = 'How much to trim off each edge of each slit.  Each number should be 0 ' \
#                        'or positive'

        defaults['pad'] = 0.0
        dtypes['pad'] = [int, float, list, np.ndarray]
        descr['pad'] = 'Number of pixels to consider beyond the slit edges when ' \
                       'generating a slitmask from the slit edges. Note that this parameter ' \
                       'is *not* used to extend the slit edges themselves, but only to ' \
                       'define the slitmask used for subsequent processing (e.g., flat-fielding).  A ' \
                       'positive value is used to extend the slit edges, while a negative value is ' \
                       'used to shrink the slit edges. Another use of this parameter is for echelle data ' \
                       'where some of the slits are overlapping (and therefore you ' \
                       'are unable to trace the slit edges from the flatfield data) you might be able to trace the ' \
                       'slits using a standard star frame or a pinhole decker, and then use the `pad` parameter to ' \
                       'extend the slit edges to the correct location (avoiding any parts of the slits that overlap). '\
                       'You can also provide a list of two numbers to define the padding for the left and right edges '\
                       'separately.  For example, ' \
                       '10,20 will extend the left edge by 10 pixels and the right edge by 20 pixels. ' \
                       'If you provide a list with a single number, it will be used for both edges.'

#        defaults['single'] = []
#        dtypes['single'] = list
#        descr['single'] = 'Add a single, user-defined slit based on its location on each ' \
#                          'detector.  Syntax is a list of values, 2 per detector, that define ' \
#                          'the slit according to column values.  The second value (for the ' \
#                          'right edge) must be greater than 0 to be applied.  LRISr example: ' \
#                          'setting single = -1, -1, 7, 295 means the code will skip the ' \
#                          'user-definition for the first detector but adds one for the second. ' \
#                          ' None means no user-level slits defined.'

        dtypes['add_slits'] = [str, list]
        descr['add_slits'] = 'Add one or more user-defined slits.  The syntax to define a ' \
                             'slit to add is: \'det:spec:spat_left:spat_right\' where ' \
                             'det=detector, spec=spectral pixel, spat_left=spatial pixel of ' \
                             'left slit boundary, and spat_righ=spatial pixel of right slit ' \
                             'boundary.  **Multiple entries must be separated by a semi-colon.** '\
                             'For example, \'2:2000:2121:2322; 3:2000:1201:1500\' will add a ' \
                             'slit to detector 2 passing through spec=2000 extending spatially ' \
                             'from 2121 to 2322 and another on detector 3 at spec=2000 ' \
                             'extending from 1201 to 1500.  For mosaics, use the tuple ' \
                             'definition of the mosaic.  For example, '\
                             '\'(1,2,3):1537:297.2:353.5\', adds a slit that passes through ' \
                             '(1537,297.2) on the left and (1537,353.5) on the right in the ' \
                             'mosaic made up of detectors 1, 2, and 3.'

        defaults['add_predict'] = 'nearest'
        dtypes['add_predict'] = str
        descr['add_predict'] = 'Sets the method used to predict the shape of the left and right ' \
                               'traces for a user-defined slit inserted.  Options are (1) ' \
                               '``straight`` inserts traces with a constant spatial pixels ' \
                               'position, (2) ``nearest`` inserts traces with a form identical ' \
                               'to the automatically identified trace at the nearest spatial ' \
                               'position to the inserted slit, or (3) ``pca`` uses the PCA ' \
                               'decomposition to predict the shape of the traces.'

        dtypes['rm_slits'] = [str, list]
        descr['rm_slits'] = 'Remove one or more user-specified slits.  The syntax used to ' \
                            'define a slit to remove is: \'det:spec:spat\' where det=detector, ' \
                            'spec=spectral pixel, spat=spatial pixel.  **Multiple entries must ' \
                            'be separated by a semi-colon.**  For example, ' \
                            '\'2:2000:2121; 3:2000:1500\' will remove the slit on detector 2 ' \
                            'that contains pixel (spec,spat)=(2000,2121) and on detector 3 ' \
                            'that contains pixel (2000,1500).  For mosaics, use the tuple ' \
                            'definition of the mosaic.  For example \'(1,2,3):1500:331\', ' \
                            'removes the slit that contains pixel (1500,331) in the mosaic made ' \
                            'up of detectors 1, 2, and 3.'

        # Instantiate the parameter set
        super(EdgeTracePar, self).__init__(list(pars.keys()), values=list(pars.values()),
                                           defaults=list(defaults.values()),
                                           options=list(options.values()),
                                           dtypes=list(dtypes.values()),
                                           descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        """
        Construct the parameter set from a dictionary.

        Args:
            cfg (:obj:`dict`):
                A dictionary with the list of parameter values to use.  This
                does not have to provide the values for *all* keywords; any
                parameter that is not set by this dictionary uses the default
                value.  However, the dictionary *cannot* contain parameters that
                are not among the allowed set.  If it contains invalid
                parameters, the function throws a ``ValueError`` and lists the
                invalid keywords.

        Raises:
            ValueError:
                Raised if ``cfg`` contains invalid keywords.
        """
        # Get the list of provided keys
        k = np.array([*cfg.keys()])

        # Create the list of valid keywords.  Items in this list *cannot* be
        # parameter sets themselves.
        # TODO: May be more efficient to get the full list of keyword arguments
        # for the __init__ function and then remove the parameters that are
        # parameter sets themselves.
        parkeys = ['filt_iter', 'sobel_mode', 'edge_thresh', 'sobel_enhance', 'exclude_regions',
                   'follow_span', 'det_min_spec_length', 'max_shift_abs', 'max_shift_adj',
                   'max_spat_error', 'match_tol', 'fit_function', 'fit_order', 'fit_maxdev',
                   'fit_maxiter', 'fit_niter', 'fit_min_spec_length', 'trim_spec', 'auto_pca',
                   'left_right_pca', 'pca_min_edges', 'pca_n', 'pca_var_percent', 'pca_function',
                   'pca_order', 'pca_sigrej', 'pca_maxrej', 'pca_maxiter', 'smash_range',
                   'edge_detect_clip', 'trace_median_frac', 'trace_thresh', 'trace_rms_tol',
                   'fwhm_uniform', 'niter_uniform', 'fwhm_gaussian', 'niter_gaussian',
                   'min_edge_side_sep', 'det_buffer', 'max_nudge', 'sync_predict', 'sync_center',
                   'gap_offset', 'sync_to_edge', 'refine_edges', 'bound_detector', 'minimum_slit_dlength',
                   'dlength_range', 'minimum_slit_length', 'minimum_slit_length_sci',
                   'length_range', 'minimum_slit_gap', 'clip', 'order_match', 'order_offset',
                   'add_missed_orders', 'order_width_poly', 'order_gap_poly', 'order_fitrej',
                   'order_outlier', 'order_spat_range','overlap', 'max_overlap', 'use_maskdesign',
                   'maskdesign_maxsep', 'maskdesign_step', 'maskdesign_sigrej',
                   'maskdesign_filename', 'maskdesign_trim', 'maskdesign_trim_shift',
                   'pad', 'add_slits', 'add_predict', 'rm_slits', 'mask_off_detector']

        # Find the list of keywords provded in `cfg` that are *not* valid
        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for EdgeTracePar.'.format(k[badkeys]))

        # Set the keywords for the instantiation
        # NOTE: In this case, this bit of code is overkill because
        # `EdgeTracePar` has no parameters that are themselves ParSets.
        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    @staticmethod
    def valid_functions():
        """
        Return the list of valid functions to use for slit tracing.
        """
        return ['polynomial', 'legendre', 'chebyshev']

    @staticmethod
    def valid_sobel_modes():
        """Return the valid sobel modes."""
        return ['nearest', 'constant']

    @staticmethod
    def valid_predict_modes():
        """Return the valid trace prediction modes."""
        return ['pca', 'nearest', 'auto']

    @staticmethod
    def valid_center_modes():
        """Return the valid center prediction modes."""
        return ['median', 'nearest', 'gap']

    def validate(self):
        """Validate the parameter set."""

        # Check if the user defined a slit to remove in a mosaic
        for k in ['rm_slits', 'add_slits']:
            if self[k] is None:
                continue
            self[k] = parse.fix_config_par_image_location(self[k])

        if not self['auto_pca'] and self['sync_predict'] == 'pca':
            warnings.warn('sync_predict cannot be pca if auto_pca is False.  Setting to nearest.')
            self['sync_predict'] = 'nearest'

        if self['max_overlap'] is not None and (self['max_overlap'] < 0 or self['max_overlap'] > 1):
            raise PypeItError('If defined, max_overlap must be in the range [0,1].')

        if self['order_outlier'] is not None and self['order_outlier'] < self['order_fitrej']:
            log.warning('Order outlier threshold should not be less than the rejection threshold.')

        # Ensure pad is a two element list.  NOTE: This is deliberately kept as a
        # plain Python list (not a numpy array) because this parameter is written
        # to a FITS header (see ParSet.to_header), and header cards cannot hold
        # numpy arrays.
        if isinstance(self['pad'], (int, float)):
            self['pad'] = [float(self['pad']), float(self['pad'])]
        elif isinstance(self['pad'], (list, np.ndarray)):
            _pad = np.asarray(self['pad']).ravel()
            if _pad.size == 1:
                self['pad'] = [float(_pad[0]), float(_pad[0])]
            elif _pad.size == 2:
                self['pad'] = [float(_pad[0]), float(_pad[1])]
            else:
                raise PypeItError('If pad is a list or array, it must have length 1 or 2.')
        else:
            raise PypeItError('Pad must be an int, float, list, or array.')


class WaveTiltsPar(ParSet):
    """
    The parameter set used to hold arguments for tracing the
    monochromatic tilt along the slit.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.

    .. todo::
        Changed to reflect wavetilts.py settings.  Was `yorder`
        previously `disporder`?  If so, I think I prefer the generality
        of `disporder`...
    """
    def __init__(self, idsonly=None, tracethresh=None, sig_neigh=None, nfwhm_neigh=None,
                 maxdev_tracefit=None, sigrej_trace=None, spat_order=None, spec_order=None,
                 func2d=None, maxdev2d=None, sigrej2d=None, rm_continuum=None, cont_rej=None,
                 minmax_extrap=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])      # "1:" to skip 'self'

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set

        #maxdev_tracefit = 1.0,
        #sigrej_trace = 3.0, max_badpix_frac = 0.20, tcrude_nave = 5,
        #npca = 1, coeff_npoly_pca = 1, sigrej_pca = 2.0,

        defaults['idsonly'] = False
        dtypes['idsonly'] = bool
        descr['idsonly'] = 'Only use the arc lines that have an identified wavelength to trace ' \
                           'tilts (CURRENTLY NOT USED!)'

        defaults['tracethresh'] = 20.
        dtypes['tracethresh'] = [int, float, list, np.ndarray]
        descr['tracethresh'] = 'Significance threshold for arcs to be used in tracing wavelength tilts. ' \
                               'This can be a single number or a list/array providing the value for each slit/order.'


        defaults['sig_neigh'] = 10.
        dtypes['sig_neigh'] = [int, float]
        descr['sig_neigh'] = 'Significance threshold for arcs to be used in line identification for the purpose of identifying neighboring lines. ' \
                             'The tracethresh parameter above determines the significance threshold of lines that will be traced, but these lines ' \
                             ' must be at least nfwhm_neigh fwhm away from neighboring lines. This parameter determines the significance above which ' \
                             ' a line must be to be considered a possible colliding neighbor. A low value of sig_neigh will result in an overall ' \
                             ' larger number of lines, which will result in more lines above tracethresh getting rejected'

        defaults['nfwhm_neigh'] = 3.0
        dtypes['nfwhm_neigh'] = [int, float]
        descr['nfwhm_neigh'] = 'Required separation between neighboring arc lines for them to be considered for tilt tracing in units of the ' \
                               'the spectral fwhm (see wavelength parset where fwhm is defined)'

        defaults['maxdev_tracefit'] = 0.2
        dtypes['maxdev_tracefit'] = [int, float]
        descr['maxdev_tracefit'] = 'Maximum absolute deviation (in units of fwhm) for the legendre polynomial fits to individual ' \
                                   'arc line tilt fits during iterative trace fitting (flux weighted, then gaussian weighted)'

        defaults['sigrej_trace'] = 3.0
        dtypes['sigrej_trace'] = [int, float]
        descr['sigrej_trace'] = 'Outlier rejection significance to determine which traced arc lines should be included in the global fit'

        defaults['spat_order'] = 3
        dtypes['spat_order'] = [int, float, list, np.ndarray]
        descr['spat_order'] = 'Order of the legendre polynomial to be fit to the tilt of an arc line. This parameter determines ' \
                              'both the order of the *individual* arc line tilts, as well as the order of the spatial direction of the ' \
                              '2d legendre polynomial (spatial, spectral) that is fit to obtain a global solution for the tilts across the ' \
                              'slit/order. This can be a single number or a list/array providing the value for each slit'

        defaults['spec_order'] = 4
        dtypes['spec_order'] = [int, float, list, np.ndarray]
        descr['spec_order'] = 'Order of the spectral direction of the 2d legendre polynomial (spatial, spectral) that is ' \
                              'fit to obtain a global solution for the tilts across the slit/order. ' \
                              'This can be a single number or a list/array providing the value for each slit'


        defaults['minmax_extrap'] = [150., 1000.]
        dtypes['minmax_extrap'] = [list, np.ndarray]
        descr['minmax_extrap'] = 'Sets how far below the last measured tilt line is extrapolated in tracewave.fit_tilts()'

        defaults['func2d'] = 'legendre2d'
        dtypes['func2d'] = str
        descr['func2d'] = 'Type of function for 2D fit'

        defaults['maxdev2d'] = 0.25
        dtypes['maxdev2d'] = [int, float]
        descr['maxdev2d'] = 'Maximum absolute deviation (in units of fwhm) rejection threshold used to determines which pixels in global 2d fits to ' \
                            'arc line tilts are rejected because they deviate from the model by more than this value'

        defaults['sigrej2d'] = 3.0
        dtypes['sigrej2d'] = [int, float]
        descr['sigrej2d'] = 'Outlier rejection significance determining which pixels on a fit to an arc line tilt ' \
                            'are rejected by the global 2D fit'

        defaults['rm_continuum'] = False
        dtypes['rm_continuum'] = bool
        descr['rm_continuum'] = 'Before tracing the line center at each spatial position, ' \
                                'remove any low-order continuum in the 2D spectra.'

        # TODO: Replace these with relevant parameters from
        # arc.iter_continuum
#        defaults['cont_function'] = 'legendre'
#        dtypes['cont_function'] = str
#        descr['cont_function'] = 'Function type used to fit the continuum to be removed.'
#
#        defaults['cont_order'] = 3
#        dtypes['cont_order'] = int
#        descr['cont_order'] = 'Order of the function used to fit the continuum to be removed.'

        defaults['cont_rej'] = [3, 1.5]
        dtypes['cont_rej'] = [int, float, list, np.ndarray]
        descr['cont_rej'] = 'The sigma threshold for rejection.  Can be a single number or two ' \
                            'numbers that give the low and high sigma rejection, respectively.'

        # Right now this is not used the fits are hard wired to be legendre for the individual fits.
        #defaults['function'] = 'legendre'
        # TODO: Allowed values?
        #dtypes['function'] = str
        #descr['function'] = 'Type of function for arc line fits'

        #defaults['yorder'] = 4
        #dtypes['yorder'] = int
        #descr['yorder'] = 'Order of the polynomial function to be used to fit the tilts ' \
        #                  'along the y direction.'


        #defaults['method'] = 'spca'
        #options['method'] = WaveTiltsPar.valid_methods()
        #dtypes['method'] = str
        #descr['method'] = 'Method used to trace the tilt of the slit along an order.  ' \
        #                  'Options are: {0}'.format(', '.join(options['method']))

        # TODO: Need to add checks that check params against method
        #defaults['params'] = [ 1, 1, 0 ]
        #dtypes['params'] = [ int, list ]
        #descr['params'] = 'Parameters to use for the provided method.  TODO: Need more explanation'

        # Instantiate the parameter set
        super(WaveTiltsPar, self).__init__(list(pars.keys()),
                                           values=list(pars.values()),
                                           defaults=list(defaults.values()),
                                           options=list(options.values()),
                                           dtypes=list(dtypes.values()),
                                           descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])
        parkeys = ['idsonly', 'tracethresh', 'sig_neigh', 'maxdev_tracefit', 'sigrej_trace',
                   'nfwhm_neigh', 'spat_order', 'spec_order', 'func2d', 'maxdev2d', 'sigrej2d',
                   'rm_continuum', 'cont_rej', 'minmax_extrap'] #'cont_function', 'cont_order',

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for WaveTiltsPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)


    def validate(self):
        if hasattr(self.data['cont_rej'], '__len__'):
            if len(self.data['cont_rej']) != 2:
                raise ValueError('Continuum rejection threshold must be a single number or a '
                                 'two-element list/array.')


class ReducePar(ParSet):
    """
    The parameter set used to hold arguments for sky subtraction, object
    finding and extraction in the Reduce class

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """

    def __init__(self, findobj=None, skysub=None, extraction=None,
                 cube=None, trim_edge=None, slitmask=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k, values[k]) for k in args[1:]])  # "1:" to skip 'self'

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set
        defaults['findobj'] = FindObjPar()
        dtypes['findobj'] = [ ParSet, dict ]
        descr['findobj'] = 'Parameters for the find object and tracing algorithms'

        defaults['skysub'] = SkySubPar()
        dtypes['skysub'] = [ ParSet, dict ]
        descr['skysub'] = 'Parameters for sky subtraction algorithms'

        defaults['extraction'] = ExtractionPar()
        dtypes['extraction'] = [ ParSet, dict ]
        descr['extraction'] = 'Parameters for extraction algorithms'

        defaults['slitmask'] = SlitMaskPar()
        dtypes['slitmask'] = [ ParSet, dict ]
        descr['slitmask'] = 'Parameters for slitmask'

        defaults['cube'] = CubePar()
        dtypes['cube'] = [ ParSet, dict ]
        descr['cube'] = 'Parameters for cube generation algorithms'

        defaults['trim_edge'] = [3, 3]
        dtypes['trim_edge'] = list
        descr['trim_edge'] = 'Trim the slit by this number of pixels left/right when performing sky subtraction'

        # Instantiate the parameter set
        super(ReducePar, self).__init__(list(pars.keys()),
                                             values=list(pars.values()),
                                             defaults=list(defaults.values()),
                                             options=list(options.values()),
                                             dtypes=list(dtypes.values()),
                                             descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])

        allkeys = ['findobj', 'skysub', 'extraction', 'cube', 'trim_edge', 'slitmask']
        badkeys = np.array([pk not in allkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for ReducePar.'.format(k[badkeys]))

        kwargs = {}
        # Keywords that are ParSets
        pk = 'findobj'
        kwargs[pk] = FindObjPar.from_dict(cfg[pk]) if pk in k else None
        pk = 'skysub'
        kwargs[pk] = SkySubPar.from_dict(cfg[pk]) if pk in k else None
        pk = 'extraction'
        kwargs[pk] = ExtractionPar.from_dict(cfg[pk]) if pk in k else None
        pk = 'cube'
        kwargs[pk] = CubePar.from_dict(cfg[pk]) if pk in k else None
        pk = 'slitmask'
        kwargs[pk] = SlitMaskPar.from_dict(cfg[pk]) if pk in k else None
        kwargs['trim_edge'] = cfg['trim_edge'] if 'trim_edge' in k else None

        return cls(**kwargs)

    def validate(self):
        if self['findobj']['skip_objfind'] and not self['extraction']['skip_extraction']:
            raise PypeItError('Object finding can only be skipped (skip_objfind = True) if '
                              'extraction is also skipped (skip_extraction = True).')


class FindObjPar(ParSet):
    """
    The parameter set used to hold arguments for functionality relevant
    to finding and tracing objects.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """

    def __init__(self, trace_npoly=None, snr_thresh=None, find_trim_edge=None, trace_maxshift=None,
                 trace_maxdev=None, trace_extrap_npoly=None, maxnumber_sci=None, maxnumber_std=None,
                 find_fwhm=None, ech_find_max_snr=None, ech_find_min_snr=None, find_numiterfit=None,
                 ech_find_nabove_min_snr=None, skip_second_find=None, skip_final_global=None,
                 skip_skysub=None, skip_objfind=None, find_negative=None, find_min_max=None,
                 trace_min_max=None, std_spec1d=None, use_std_trace=None, fof_link = None,
                 force_center_obj=None):
        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k, values[k]) for k in args[1:]])  # "1:" to skip 'self'

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set
        defaults['trace_npoly'] = 5
        dtypes['trace_npoly'] = int
        descr['trace_npoly'] = 'Order of legendre polynomial fits to object traces.'

        defaults['maxnumber_sci'] = 10
        dtypes['maxnumber_sci'] = int
        descr['maxnumber_sci'] = 'Maximum number of objects to extract in a science frame.  Use ' \
                             'None for no limit. This parameter can be useful in situations where systematics lead to ' \
                             'spurious extra objects. Setting this parameter means they will be trimmed. ' \
                             'For mulitslit maxnumber applies per slit, for echelle observations this ' \
                             'applies per order. Note that objects on a slit/order impact the sky-modeling and so ' \
                             'maxnumber should never be lower than the true number of detectable objects on your slit. ' \
                             'For image differenced observations with positive and negative object traces, maxnumber applies ' \
                             'to the number of positive (or negative) traces individually. In other words, if you had two positive objects and ' \
                             'one negative object, then you would set maxnumber to be equal to two (not three). Note that if manually ' \
                             'extracted apertures are explicitly requested, they do not count against this maxnumber. If more than ' \
                             'maxnumber objects are detected, then highest S/N ratio objects will be the ones that are kept. ' \
                             'For multislit observations the choice here depends on the slit length. For echelle observations ' \
                             'with short slits we set the default to be 1'

        defaults['maxnumber_std'] = 5
        dtypes['maxnumber_std'] = int
        descr['maxnumber_std'] = 'Maximum number of objects to extract in a standard star frame.  Same functionality as ' \
                                 'maxnumber_sci documented above. For multislit observations the default here is 5, for echelle ' \
                                 'observations the default is 1'

        defaults['snr_thresh'] = 10.0
        dtypes['snr_thresh'] = [int, float]
        descr['snr_thresh'] = 'S/N threshold for object finding in wavelength direction smashed image.'

        defaults['find_trim_edge'] = [5,5]
        dtypes['find_trim_edge'] = list
        descr['find_trim_edge'] = 'Trim the slit by this number of pixels left/right before finding objects'

        defaults['trace_extrap_npoly'] = 3
        dtypes['trace_extrap_npoly'] = int
        descr['trace_extrap_npoly'] = 'Polynomial order used for trace extrapolation.  NOTE: Not consumed by the code at present. (For ``pypeit<=1.18.x``, this ' \
                                      'parameter was called ``find_extrap_npoly``.)'

        defaults['trace_maxdev'] = 2.0
        dtypes['trace_maxdev'] = [int, float]
        descr['trace_maxdev'] = 'Maximum deviation of pixels from polynomial fit to trace used to reject bad pixels in trace fitting.  (For ``pypeit<=1.18.x``, this ' \
                                      'parameter was called ``find_maxdev``.)'

        defaults['trace_maxshift'] = 1.0
        dtypes['trace_maxshift'] = [int, float]
        descr['trace_maxshift'] = 'Maximum shift allowed between the input and recalculated centroid in trace fitting.  This parameter may be increased to ' \
                                 'allow the fiter to follow curved traces (*e.g.*, for wide spectral ranges at high airmass).'

        defaults['trace_min_max'] = None
        dtypes['trace_min_max'] = list
        descr['trace_min_max'] = 'It defines the minimum and maximum pixel in the spectral direction with useable data for this slit/order. ' \
                                'This parameter limits the range over which the trace is fit, and may be useful if the selected slit/order ' \
                                'would include regions without expected signal (*e.g.* bluer than the atmospheric cutoff or redder than the ' \
                                'silicon cutoff).'

        defaults['find_numiterfit'] = 9
        dtypes['find_numiterfit'] = int
        descr['find_numiterfit'] = 'Number of iterations to perform on the trace fitting.'

        defaults['find_fwhm'] = 5.0
        dtypes['find_fwhm'] = [int, float]
        descr['find_fwhm'] = 'Indicates roughly the fwhm of objects in pixels for object finding'

        defaults['fof_link'] = 1.5
        dtypes['fof_link'] = [int, float]
        descr['fof_link'] = 'The linking distance, in arcseconds, for the Friends of Friends algorithm to link objects across traces in Echelle spectrographs. '

        defaults['ech_find_max_snr'] = 1.0
        dtypes['ech_find_max_snr'] = [int, float]
        descr['ech_find_max_snr'] = 'Criteria for keeping echelle objects. They must either have a maximum S/N across all the orders greater than this value ' \
                                    ' or satisfy the min_snr criteria described by the min_snr parameters. If maxnumber is set (see above) then these criteria ' \
                                    'will be applied but only the maxnumber highest (median) S/N ratio objects will be kept. '

        defaults['ech_find_min_snr'] = 0.3
        dtypes['ech_find_min_snr'] = [int, float]
        descr['ech_find_min_snr'] = 'Criteria for keeping echelle objects. They must either have a maximum S/N across all the orders greater than ech_find_max_snr,  value ' \
                                    ' or they must have S/N > ech_find_min_snr on >= ech_find_nabove_min_snr orders. If maxnumber is set (see above) then these criteria ' \
                                    'will be applied but only the maxnumber highest (median) S/N ratio objects will be kept. '

        defaults['ech_find_nabove_min_snr'] = 2
        dtypes['ech_find_nabove_min_snr'] = int
        descr['ech_find_nabove_min_snr'] = 'Criteria for keeping echelle objects. They must either have a maximum S/N across ' \
                                           'all the orders greater than ech_find_max_snr,  value ' \
                                           ' or they must have S/N > ech_find_min_snr on >= ech_find_nabove_min_snr orders. ' \
                                           'If maxnumber is set (see above) then these criteria ' \
                                           'will be applied but only the maxnumber highest (median) S/N ratio objects will be kept.'


        defaults['skip_second_find'] = False
        dtypes['skip_second_find'] = bool
        descr['skip_second_find'] = 'Only perform one round of object finding (mainly for quick_look)'

        defaults['skip_final_global'] = False
        dtypes['skip_final_global'] = bool
        descr['skip_final_global'] = 'If True, do not update initial sky to get global sky using updated noise model. This ' \
                                     'should be True for quicklook to save time. This should also be True for near-IR ' \
                                     'reductions which perform difference imaging, since there we fit sky-residuals rather ' \
                                     'than the sky itself, so there is no noise model to update. '

        defaults['skip_skysub'] = False
        dtypes['skip_skysub'] = bool
        descr['skip_skysub'] = 'If True, do not sky subtract when performing object finding. This should be set to ' \
                               'True for example when running on data that is already sky-subtracted. ' \
                               'Note that for near-IR difference imaging one still wants to remove sky-residuals via ' \
                               'sky-subtraction, and so this is typically set to False'

        defaults['skip_objfind'] = False
        dtypes['skip_objfind'] = bool
        descr['skip_objfind'] = 'If True, do not search for objects, and do not compute the ' \
                                'chi-squared statistics of the sky-subtraction residuals that ' \
                                'are saved in the spec2d file.  If the sky is subtracted, it is ' \
                                'fit without masking any objects, as when no objects are found.  ' \
                                'This saves time when the objects are not needed, e.g. when ' \
                                'building datacubes from IFU data.  It can only be used if ' \
                                'extraction is skipped (see ``skip_extraction``), and cannot be ' \
                                'used with fiber spectrographs.'


        defaults['find_negative'] = None
        dtypes['find_negative'] = bool
        descr['find_negative'] = 'Identify negative objects in object finding for spectra that are differenced. This is used to manually ' \
                                 'override the default behavior in PypeIt for object finding by setting this parameter to something other than None ' \
                                 'The default behavior is that PypeIt will search for negative object traces if background frames ' \
                                 'are present in the PypeIt file that are classified as "science" ' \
                                 '(i.e. via pypeit_setup -b, and setting bkg_id in the PypeIt file). If background frames are present ' \
                                 'that are classified as "sky", then PypeIt will NOT search for negative object traces. If one wishes ' \
                                 'to explicitly override this default behavior, set this parameter to True to find negative objects or False to ignore ' \
                                 'them.'

        defaults['force_center_obj'] = False
        dtypes['force_center_obj'] = bool
        descr['force_center_obj'] = 'If True, skip automated (peak-detection) object finding and ' \
                                    'instead force a single object at the center of each slit/order, ' \
                                    'with the FWHM and boxcar radius set by the slit width. Use this ' \
                                    'for spectrographs where the target always fills the slit (e.g., ' \
                                    'Shane/Hamspec), so the smashed spatial profile has no peak for ' \
                                    'the object finder to detect. Currently only implemented for ' \
                                    'Echelle reductions; it is ignored by the other pipelines.'

        defaults['find_min_max'] = None
        dtypes['find_min_max'] = list
        descr['find_min_max'] = 'It defines the minimum and maximum of your object in pixels in the spectral direction on the ' \
                                'detector. It only used for object finding. This parameter is helpful if your object only ' \
                                'has emission lines or at high redshift and the trace only shows in part of the detector.'

        defaults['use_std_trace'] = True
        dtypes['use_std_trace'] = bool
        descr['use_std_trace'] = 'If True, the trace of the standard star spectrum is used as a crutch for ' \
                                 'tracing the object spectra. This is useful when a direct trace is not possible ' \
                                 '(i.e., faint sources). Note that a standard star exposure must be included in your ' \
                                 'pypeit file, or the ``std_spec1d`` parameter must be set for this to work. '


        defaults['std_spec1d'] = None
        dtypes['std_spec1d'] = str
        descr['std_spec1d'] = 'A PypeIt spec1d file of a previously reduced standard star. ' \
                               'This can be used to trace the object spectra, but the ``use_std_trace`` ' \
                               'parameter must be set to True. If provided, this overrides use of ' \
                               'any standards included in your pypeit file; the standard exposures ' \
                               'will still be reduced.'

        # Instantiate the parameter set
        super(FindObjPar, self).__init__(list(pars.keys()),
                                        values=list(pars.values()),
                                        defaults=list(defaults.values()),
                                        options=list(options.values()),
                                        dtypes=list(dtypes.values()),
                                        descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])

        # Basic keywords
        parkeys = ['trace_npoly', 'snr_thresh', 'find_trim_edge',
                   'trace_extrap_npoly', 'maxnumber_sci', 'maxnumber_std', 'trace_maxshift',
                   'trace_maxdev', 'find_numiterfit', 'find_fwhm', 'ech_find_max_snr',
                   'ech_find_min_snr', 'ech_find_nabove_min_snr', 'skip_second_find',
                   'skip_final_global', 'skip_skysub', 'skip_objfind', 'find_negative',
                   'find_min_max', 'trace_min_max', 'std_spec1d', 'use_std_trace', 'fof_link',
                   'force_center_obj']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for FindObjPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    def validate(self):
        if self.data['std_spec1d'] is not None:
            if not self.data['use_std_trace']:
                raise PypeItError('If you provide a standard star spectrum for tracing, you must set use_std_trace=True.')
            elif not Path(self.data['std_spec1d']).absolute().exists():
                raise PypeItError(f'{self.data["std_spec1d"]} does not exist!')


class SkySubPar(ParSet):
    """
    The parameter set used to hold arguments for functionality relevant
    to sky subtraction.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """

    def __init__(self, bspline_spacing=None, sky_sigrej=None, global_sky_std=None, no_poly=None,
                 user_regions=None, joint_fit=None, mask_by_boxcar=None,
                 no_local_sky=None, max_mask_frac=None, local_maskwidth=None,
                 joint_fit_use_sci=None, sci_exclude_radius=None):
        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k, values[k]) for k in args[1:]])  # "1:" to skip 'self'

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set
        defaults['bspline_spacing'] = 0.6
        dtypes['bspline_spacing'] = [int, float]
        descr['bspline_spacing'] = 'Break-point spacing for the bspline sky subtraction fits.'

        defaults['sky_sigrej'] = 3.0
        dtypes['sky_sigrej'] = float
        descr['sky_sigrej'] = 'Rejection parameter for local sky subtraction'



        defaults['global_sky_std'] = True
        dtypes['global_sky_std'] = bool
        descr['global_sky_std'] = 'Global sky subtraction will be performed on standard stars. This should be turned ' \
                                  'off for example for near-IR reductions with narrow slits, since bright standards can ' \
                                  'fill the slit causing global sky-subtraction to fail. In these situations we go ' \
                                  'straight to local sky-subtraction since it is designed to deal with such situations'

        defaults['no_poly'] = False
        dtypes['no_poly'] = bool
        descr['no_poly'] = 'Turn off polynomial basis (Legendre) in global sky subtraction'

        defaults['no_local_sky'] = False
        dtypes['no_local_sky'] = bool
        descr['no_local_sky'] = 'If True, turn off local sky model evaluation, but do fit object profile and perform optimal extraction'

        # Masking
        defaults['user_regions'] = None
        dtypes['user_regions'] = [str, list]
        descr['user_regions'] = 'Provides a user-defined mask defining sky regions.  By ' \
                                'default, the sky regions are identified automatically.  To ' \
                                'specify sky regions for *all* slits, provide a comma separated ' \
                                'list of percentages.  For example, setting user_regions = ' \
                                ':10,35:65,80: selects the first 10%, the inner 30%, and the ' \
                                'final 20% of *all* slits as containing sky.  Setting ' \
                                'user_regions = user will attempt to load any SkyRegions ' \
                                'files generated by the user via the pypeit_skysub_regions tool.'

        defaults['mask_by_boxcar'] = False
        dtypes['mask_by_boxcar'] = bool
        descr['mask_by_boxcar'] = 'In global sky evaluation, mask the sky region around the object by the boxcar radius (set in ExtractionPar).'

        defaults['joint_fit'] = False
        dtypes['joint_fit'] = bool
        descr['joint_fit'] = 'Perform a simultaneous joint fit to sky regions using all available slits. ' \
                             'Currently, this parameter is only used for IFU data reduction. Note that the ' \
                             'current implementation does not account for variations in the instrument FWHM ' \
                             'in different slits. This will be addressed by Issue #1660.'

        defaults['max_mask_frac'] = 0.80
        dtypes['max_mask_frac'] = float
        descr['max_mask_frac'] = 'Maximum fraction of total pixels on a slit that can be masked by the input masks. ' \
                                 'If more than this threshold is masked the code will return zeros and throw a warning.'

        defaults['local_maskwidth'] = 4.0
        dtypes['local_maskwidth'] = float
        descr['local_maskwidth'] = 'Initial width of the region in units of FWHM that will be used for local sky subtraction'

        defaults['joint_fit_use_sci'] = True
        dtypes['joint_fit_use_sci'] = bool
        descr['joint_fit_use_sci'] = 'Fiber pypeline only. When True, the global sky bspline is fit ' \
                                     'jointly to dedicated sky fibers and science fibers, using the ' \
                                     'standard iterative sigma rejection to down-weight pixels that ' \
                                     'contain real source flux. When False, only fibers whose ' \
                                     'MASKDEF_OBJNAME starts with "SKY" are used.'

        defaults['sci_exclude_radius'] = None
        dtypes['sci_exclude_radius'] = [int, float]
        descr['sci_exclude_radius'] = 'Fiber pypeline only. When set and joint_fit_use_sci is True, ' \
                                      'exclude from the joint sky fit any science fiber whose on-sky ' \
                                      'position lies within this radius (in arcsec) of the instrument ' \
                                      'geometric center. Use this to exclude inner science fibers most ' \
                                      'likely to contain source flux while retaining fibers away from ' \
                                      'the source for additional sky background information.'


        # Instantiate the parameter set
        super(SkySubPar, self).__init__(list(pars.keys()),
                                        values=list(pars.values()),
                                        defaults=list(defaults.values()),
                                        options=list(options.values()),
                                        dtypes=list(dtypes.values()),
                                        descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])

        # Basic keywords
        parkeys = ['bspline_spacing', 'sky_sigrej', 'global_sky_std', 'no_poly',
                   'user_regions', 'joint_fit', 'mask_by_boxcar',
                   'no_local_sky', 'max_mask_frac', 'local_maskwidth',
                   'joint_fit_use_sci', 'sci_exclude_radius']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for SkySubPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    def validate(self):
        pass


class ExtractionPar(ParSet):
    """
    The parameter set used to hold arguments for functionality relevant
    to extraction.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """

    def __init__(self, boxcar_radius=None, std_prof_nsigma=None, min_frac_prof=None, sn_gauss=None,
                 model_full_slit=None, skip_extraction=None, skip_optimal=None,
                 use_2dmodel_mask=None, use_user_fwhm=None, return_negative=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k, values[k]) for k in args[1:]])  # "1:" to skip 'self'

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set

        # Boxcar Parameters
        defaults['boxcar_radius'] = 1.5
        dtypes['boxcar_radius'] = [int, float]
        descr['boxcar_radius'] = 'Boxcar radius in arcseconds used for boxcar extraction'

        defaults['skip_extraction'] = False
        dtypes['skip_extraction'] = bool
        descr['skip_extraction'] = 'Do not perform an object extraction'

        defaults['skip_optimal'] = False
        dtypes['skip_optimal'] = bool
        descr['skip_optimal'] = 'Perform boxcar extraction only (i.e. skip Optimal and local skysub)'

        defaults['std_prof_nsigma'] = 30.
        dtypes['std_prof_nsigma'] = float
        descr['std_prof_nsigma'] = 'prof_nsigma parameter for Standard star extraction.  Prevents undesired rejection. ' \
                                   'NOTE: Not consumed by the code at present.'

        defaults['min_frac_prof'] = 0.05
        dtypes['min_frac_prof'] = float
        descr['min_frac_prof'] = 'For each spectral pixel, if the sum of the normalized object profile' \
                                 ' across the spatial direction is less than this value,' \
                                 ' the optimal extraction will also be masked. '

        defaults['sn_gauss'] = 4.0
        dtypes['sn_gauss'] = [int, float]
        descr['sn_gauss'] = 'S/N threshold for performing the more sophisticated optimal extraction which performs a ' \
                            'b-spline fit to the object profile. For S/N < sn_gauss the code will simply optimal extract' \
                            'with a Gaussian with FWHM determined from the object finding.'

        defaults['model_full_slit'] = False
        dtypes['model_full_slit'] = bool
        descr['model_full_slit'] = 'If True local sky subtraction will be performed on the entire slit. If False, local sky subtraction will ' \
                                   'be applied to only a restricted region around each object. This should be set to True for either multislit ' \
                                   'observations using narrow slits or echelle observations with narrow slits'

        defaults['use_2dmodel_mask'] = True
        dtypes['use_2dmodel_mask'] = bool
        descr['use_2dmodel_mask'] = 'Mask pixels rejected during profile fitting when extracting.' \
                             'Turning this off may help with bright emission lines.'

        defaults['use_user_fwhm'] = False
        dtypes['use_user_fwhm'] = bool
        descr['use_user_fwhm'] = 'Boolean indicating if PypeIt should use the FWHM provided by the user ' \
                                 '(``find_fwhm`` in `FindObjPar`) for the optimal extraction. ' \
                                 'If this parameter is ``False`` (default), PypeIt estimates the FWHM for each ' \
                                 'detected object, and uses ``find_fwhm`` as initial guess.'
        defaults['return_negative'] = False
        dtypes['return_negative'] = bool
        descr['return_negative'] = 'If ``True`` the negative traces will be extracted and saved to disk'

        # Instantiate the parameter set
        super(ExtractionPar, self).__init__(list(pars.keys()),
                                        values=list(pars.values()),
                                        defaults=list(defaults.values()),
                                        options=list(options.values()),
                                        dtypes=list(dtypes.values()),
                                        descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])

        # Basic keywords
        parkeys = ['boxcar_radius', 'std_prof_nsigma', 'min_frac_prof', 'sn_gauss', 'model_full_slit',
                   'skip_extraction', 'skip_optimal', 'use_2dmodel_mask', 'use_user_fwhm', 'return_negative']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for ExtractionPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None

        return cls(**kwargs)

    def validate(self):
        pass


class CalibrationsPar(ParSet):
    """
    The superset of parameters used to calibrate the science data.

    Note that there are specific defaults for each frame group that are
    different from the defaults of the abstracted :class:`FrameGroupPar`
    class.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, calib_dir=None, bpm_usebias=None, biasframe=None, darkframe=None,
                 arcframe=None, tiltframe=None, pixelflatframe=None, pinholeframe=None,
                 alignframe=None, alignment=None, traceframe=None, illumflatframe=None,
                 lampoffflatsframe=None, slitless_pixflatframe=None, scattlightframe=None,
                 skyframe=None, standardframe=None, scattlight_pad=None, flatfield=None,
                 wavelengths=None, slitedges=None, tilts=None, raise_chk_error=None):


        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])      # "1:" to skip 'self'

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set
        defaults['calib_dir'] = 'Calibrations'
        dtypes['calib_dir'] = str
        descr['calib_dir'] = 'The name of the directory for the processed calibration frames.  ' \
                             'The host path for the directory is set by the redux_path (see ' \
                             ':class:`~pypeit.par.pypeitpar.ReduxPar`).  Beware that success ' \
                             'when changing the default value is not well tested!'

        defaults['raise_chk_error'] = True
        dtypes['raise_chk_error'] = bool
        descr['raise_chk_error'] = 'Raise an error if the calibration check fails'

        defaults['bpm_usebias'] = False
        dtypes['bpm_usebias'] = bool
        descr['bpm_usebias'] = 'Make a bad pixel mask from bias frames? Bias frames must be provided.'

        # Calibration Frames
        defaults['biasframe'] = FrameGroupPar(frametype='bias',
                                              process=ProcessImagesPar(use_biasimage=False,
                                                                       shot_noise=False,
                                                                       use_pixelflat=False,
                                                                       use_illumflat=False,
                                                                       use_specillum=False,
                                                                       combine='median'))
        dtypes['biasframe'] = [ ParSet, dict ]
        descr['biasframe'] = 'The frames and combination rules for the bias correction'

        defaults['darkframe'] = FrameGroupPar(frametype='dark',
                                              process=ProcessImagesPar(use_pixelflat=False,
                                                                       use_illumflat=False,
                                                                       use_specillum=False,
                                                                       mask_cr=True))
        dtypes['darkframe'] = [ ParSet, dict ]
        descr['darkframe'] = 'The frames and combination rules for the dark-current correction'

        defaults['scattlightframe'] = FrameGroupPar(frametype='scattlight',
                                                    process=ProcessImagesPar(satpix='nothing',
                                                                             use_pixelflat=False,
                                                                             use_illumflat=False,
                                                                             use_specillum=False))
        dtypes['scattlightframe'] = [ ParSet, dict ]
        descr['scattlightframe'] = 'The frames and combination rules for the scattered light frames'

        # JFH Turning off masking of saturated pixels which causes headaches
        # becauase it was being done unintelligently
        defaults['pixelflatframe'] = FrameGroupPar(frametype='pixelflat',
                                                   process=ProcessImagesPar(satpix='nothing',
                                                                            use_pixelflat=False,
                                                                            use_illumflat=False,
                                                                            use_specillum=False))
        dtypes['pixelflatframe'] = [ ParSet, dict ]
        descr['pixelflatframe'] = 'The frames and combination rules for the pixel flat'

        defaults['illumflatframe'] = FrameGroupPar(frametype='illumflat',
                                                   process=ProcessImagesPar(satpix='nothing',
                                                                            use_pixelflat=False,
                                                                            use_illumflat=False,
                                                                            use_specillum=False))
        dtypes['illumflatframe'] = [ ParSet, dict ]
        descr['illumflatframe'] = 'The frames and combination rules for the illumination flat'

        defaults['lampoffflatsframe'] = FrameGroupPar(frametype='lampoffflats',
                                                     process=ProcessImagesPar(satpix='nothing',
                                                                              use_pixelflat=False,
                                                                              use_illumflat=False,
                                                                              use_specillum=False))
        dtypes['lampoffflatsframe'] = [ ParSet, dict ]
        descr['lampoffflatsframe'] = 'The frames and combination rules for the lamp off flats'

        defaults['slitless_pixflatframe'] = FrameGroupPar(frametype='slitless_pixflat',
                                                          process=ProcessImagesPar(satpix='nothing',
                                                                                   use_pixelflat=False,
                                                                                   use_illumflat=False,
                                                                                   use_specillum=False,
                                                                                   combine='median'))
        dtypes['slitless_pixflatframe'] = [ ParSet, dict ]
        descr['slitless_pixflatframe'] = 'The frames and combination rules for the slitless pixel flat'

        defaults['pinholeframe'] = FrameGroupPar(frametype='pinhole')
        dtypes['pinholeframe'] = [ ParSet, dict ]
        descr['pinholeframe'] = 'The frames and combination rules for the pinholes'

        # NOTE: The spatial flexure of the alignment frames is difficult to
        # determine, so it is not determined by default (spat_flexure_method =
        # skip).  It can be requested by the user, if needed.
        defaults['alignframe'] = FrameGroupPar(frametype='align',
                                               process=ProcessImagesPar(satpix='nothing',
                                                                        use_pixelflat=False,
                                                                        use_illumflat=False,
                                                                        use_specillum=False))
        dtypes['alignframe'] = [ ParSet, dict ]
        descr['alignframe'] = 'The frames and combination rules for the align frames'

        defaults['arcframe'] = FrameGroupPar(frametype='arc',
                                             process=ProcessImagesPar(use_pixelflat=False,
                                                                      use_illumflat=False,
                                                                      use_specillum=False))
        dtypes['arcframe'] = [ ParSet, dict ]
        descr['arcframe'] = 'The frames and combination rules for the wavelength calibration'

        defaults['tiltframe'] = FrameGroupPar(frametype='tilt',
                                              process=ProcessImagesPar(use_pixelflat=False,
                                                                       use_illumflat=False,
                                                                       use_specillum=False))
        dtypes['tiltframe'] = [ ParSet, dict ]
        descr['tiltframe'] = 'The frames and combination rules for the wavelength tilts'

        defaults['traceframe'] = FrameGroupPar(frametype='trace',
                                               # Note that CR masking is found to be too problematic!!
                                               process=ProcessImagesPar(use_pixelflat=False,
                                                                        use_illumflat=False,
                                                                        use_specillum=False))

        dtypes['traceframe'] = [ ParSet, dict ]
        descr['traceframe'] = 'The frames and combination rules for images used for slit tracing'

        defaults['standardframe'] = FrameGroupPar(frametype='standard',
                                                  process=ProcessImagesPar(noise_floor=0.01,
                                                                           mask_cr=True))
        dtypes['standardframe'] = [ ParSet, dict ]
        descr['standardframe'] = 'The frames and combination rules for the spectrophotometric ' \
                                 'standard observations'


        defaults['skyframe'] = FrameGroupPar(frametype='sky',
                                                  process=ProcessImagesPar(noise_floor=0.01,
                                                                           mask_cr=True))
        dtypes['skyframe'] = [ ParSet, dict ]
        descr['skyframe'] = 'The frames and combination rules for the sky background ' \
                                 'observations'

        defaults['alignment'] = AlignPar()
        dtypes['alignment'] = [ ParSet, dict ]
        descr['alignment'] = 'Define the procedure for the alignment of traces'

        defaults['scattlight_pad'] = 5
        dtypes['scattlight_pad'] = int
        descr['scattlight_pad'] = 'Number of unbinned pixels to extend the slit edges by when masking the slits.'

        defaults['flatfield'] = FlatFieldPar()
        dtypes['flatfield'] = [ ParSet, dict ]
        descr['flatfield'] = 'Parameters used to set the flat-field procedure'

        defaults['wavelengths'] = WavelengthSolutionPar()
        dtypes['wavelengths'] = [ ParSet, dict ]
        descr['wavelengths'] = 'Parameters used to derive the wavelength solution'

        defaults['slitedges'] = EdgeTracePar()
        dtypes['slitedges'] = [ ParSet, dict ]
        descr['slitedges'] = 'Slit-edge tracing parameters'

        defaults['tilts'] = WaveTiltsPar()
        dtypes['tilts'] = [ ParSet, dict ]
        descr['tilts'] = 'Define how to trace the slit tilts using the trace frames'

        # Instantiate the parameter set
        super(CalibrationsPar, self).__init__(list(pars.keys()),
                                              values=list(pars.values()),
                                              defaults=list(defaults.values()),
                                              options=list(options.values()),
                                              dtypes=list(dtypes.values()),
                                              descr=list(descr.values()))
        #self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])

        # Basic keywords
        parkeys = [ 'calib_dir', 'bpm_usebias', 'raise_chk_error']

        allkeys = parkeys + ['biasframe', 'darkframe', 'arcframe', 'tiltframe', 'pixelflatframe',
                             'illumflatframe', 'lampoffflatsframe', 'slitless_pixflatframe',
                             'scattlightframe', 'pinholeframe', 'alignframe', 'alignment',
                             'traceframe', 'standardframe', 'skyframe', 'scattlight_pad',
                             'flatfield', 'wavelengths', 'slitedges', 'tilts']
        badkeys = np.array([pk not in allkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for CalibrationsPar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None

        # Keywords that are ParSets
        pk = 'biasframe'
        kwargs[pk] = FrameGroupPar.from_dict('bias', cfg[pk]) if pk in k else None
        pk = 'darkframe'
        kwargs[pk] = FrameGroupPar.from_dict('dark', cfg[pk]) if pk in k else None
        pk = 'arcframe'
        kwargs[pk] = FrameGroupPar.from_dict('arc', cfg[pk]) if pk in k else None
        pk = 'tiltframe'
        kwargs[pk] = FrameGroupPar.from_dict('tilt', cfg[pk]) if pk in k else None
        pk = 'pixelflatframe'
        kwargs[pk] = FrameGroupPar.from_dict('pixelflat', cfg[pk]) if pk in k else None
        pk = 'illumflatframe'
        kwargs[pk] = FrameGroupPar.from_dict('illumflat', cfg[pk]) if pk in k else None
        pk = 'lampoffflatsframe'
        kwargs[pk] = FrameGroupPar.from_dict('lampoffflats', cfg[pk]) if pk in k else None
        pk = 'slitless_pixflatframe'
        kwargs[pk] = FrameGroupPar.from_dict('slitless_pixflat', cfg[pk]) if pk in k else None
        pk = 'pinholeframe'
        kwargs[pk] = FrameGroupPar.from_dict('pinhole', cfg[pk]) if pk in k else None
        pk = 'scattlightframe'
        kwargs[pk] = FrameGroupPar.from_dict('scattlight', cfg[pk]) if pk in k else None
        pk = 'alignframe'
        kwargs[pk] = FrameGroupPar.from_dict('align', cfg[pk]) if pk in k else None
        pk = 'alignment'
        kwargs[pk] = AlignPar.from_dict(cfg[pk]) if pk in k else None
        pk = 'traceframe'
        kwargs[pk] = FrameGroupPar.from_dict('trace', cfg[pk]) if pk in k else None
        pk = 'standardframe'
        kwargs[pk] = FrameGroupPar.from_dict('standard', cfg[pk]) if pk in k else None
        pk = 'skyframe'
        kwargs[pk] = FrameGroupPar.from_dict('sky', cfg[pk]) if pk in k else None
        pk = 'flatfield'
        kwargs[pk] = FlatFieldPar.from_dict(cfg[pk]) if pk in k else None
        pk = 'wavelengths'
        kwargs[pk] = WavelengthSolutionPar.from_dict(cfg[pk]) if pk in k else None
        pk = 'slitedges'
        kwargs[pk] = EdgeTracePar.from_dict(cfg[pk]) if pk in k else None
        pk = 'tilts'
        kwargs[pk] = WaveTiltsPar.from_dict(cfg[pk]) if pk in k else None

        return cls(**kwargs)

    # TODO: Perform extensive checking that the parameters are valid for
    # the Calibrations class.  May not be necessary because validate will
    # be called for all the sub parameter sets, but this can do higher
    # level checks, if necessary.

#-----------------------------------------------------------------------------
# Parameters superset
class PypeItPar(ParSet):
    """
    The superset of parameters used by PypeIt.

    This is a single object used as a container for all the
    user-specified arguments used by PypeIt.

    To get the default parameters for a given spectrograph, e.g.::

        from pypeit.spectrographs.util import load_spectrograph

        spectrograph = load_spectrograph('shane_kast_blue')
        par = spectrograph.default_pypeit_par()

    If the user has a set of configuration alterations to be read from a
    pypeit file, e.g.::

        from pypeit.par.util import parse_pypeit_file
        from pypeit.spectrographs.util import load_spectrograph
        from pypeit.par import PypeItPar

        spectrograph = load_spectrograph('shane_kast_blue')
        spec_cfg_lines = spectrograph.default_pypeit_par().to_config()
        user_cfg_lines = parse_pypeit_file('myrdx.pypeit')[0]
        par = PypeItPar.from_cfg_lines(cfg_lines=spec_cfg_lines,
                                      merge_with=user_cfg_lines)

    To write the configuration of a given instance of :class:`PypeItPar`,
    use the :func:`~pypeit.par.parset.ParSet.to_config` function::

        par.to_config('mypypeitpar.cfg')

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, rdx=None, calibrations=None, scienceframe=None, reduce=None,
                 flexure=None, fluxcalib=None, coadd1d=None, coadd2d=None, sensfunc=None,
                 telluric=None, collate1d=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])      # "1:" to skip 'self'

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set
        defaults['rdx'] = ReduxPar()
        dtypes['rdx'] = [ ParSet, dict ]
        descr['rdx'] = 'PypeIt reduction rules.'

        defaults['calibrations'] = CalibrationsPar()
        dtypes['calibrations'] = [ ParSet, dict ]
        descr['calibrations'] = 'Parameters for the calibration algorithms'

        defaults['scienceframe'] = FrameGroupPar(frametype='science',
                                                 process=ProcessImagesPar(noise_floor=0.01,
                                                                          mask_cr=True))
        dtypes['scienceframe'] = [ ParSet, dict ]
        descr['scienceframe'] = 'The frames and combination rules for the science observations'

        defaults['reduce'] = ReducePar()
        dtypes['reduce'] = [ParSet, dict]
        descr['reduce'] = 'Parameters determining sky-subtraction, object finding, and ' \
                                'extraction'

        # Flexure is turned OFF by default
        defaults['flexure'] = FlexurePar()
        dtypes['flexure'] = [ParSet, dict]
        descr['flexure'] = 'Parameters used by the flexure-correction procedure.  Flexure ' \
                           'corrections are not performed by default.  To turn on, either ' \
                           'set the parameters in the \'flexure\' parameter group or set ' \
                           '\'flexure = True\' in the \'rdx\' parameter group to use the ' \
                           'default flexure-correction parameters.'

        # Flux calibration is turned OFF by default
        defaults['fluxcalib'] = FluxCalibratePar()
        dtypes['fluxcalib'] = [ParSet, dict]
        descr['fluxcalib'] = 'Parameters used by the flux-calibration procedure.  Flux ' \
                             'calibration is not performed by default.  To turn on, either ' \
                             'set the parameters in the \'fluxcalib\' parameter group or set ' \
                             '\'fluxcalib = True\' in the \'rdx\' parameter group to use the ' \
                             'default flux-calibration parameters.'

        # Coadd1D
        defaults['coadd1d'] = Coadd1DPar()
        dtypes['coadd1d'] = [ParSet, dict]
        descr['coadd1d'] = 'Par set to control 1D coadds.  Only used in the after-burner script.'

        # Coadd2D
        defaults['coadd2d'] = Coadd2DPar()
        dtypes['coadd2d'] = [ParSet, dict]
        descr['coadd2d'] = 'Par set to control 2D coadds.  Only used in the after-burner script.'

        # Sensfunc
        defaults['sensfunc'] = SensFuncPar()
        dtypes['sensfunc'] = [ParSet, dict]
        descr['sensfunc'] = 'Par set to control sensitivity function computation.  Only used in ' \
                            'the after-burner script.'

        # Telluric Fit
        defaults['telluric'] = TelluricPar()
        dtypes['telluric'] = [ParSet, dict]
        descr['telluric'] = 'Par set to control telluric fitting.  Only used in the ' \
                            'pypeit_sensfunc and pypeit_telluric after-burner scripts.'

        # Collate 1D Fit
        defaults['collate1d'] = Collate1DPar()
        dtypes['collate1d'] = [ParSet, dict]
        descr['collate1d'] = 'Par set to control collating 1d spectra.  Only used in the ' \
                             'after-burner script.'

        # Instantiate the parameter set
        super(PypeItPar, self).__init__(list(pars.keys()),
                                       values=list(pars.values()),
                                       defaults=list(defaults.values()),
                                       dtypes=list(dtypes.values()),
                                       descr=list(descr.values()))

        self.validate()

    @classmethod
    def from_cfg_file(cls, cfg_file=None, merge_with=None, evaluate=True):
        """
        Construct the parameter set using a configuration file.

        Note that::

            default = PypeItPar()
            nofile = PypeItPar.from_cfg_file()
            assert default.data == nofile.data, 'This should always pass.'

        Args:
            cfg_file (:obj:`str`, optional):
                The name of the configuration file that defines the
                default parameters.  This can be used to load a pypeit
                config file from a previous run that was constructed and
                output by pypeit.  This has to contain the full set of
                parameters, not just the subset you want to change.  For
                the latter, use `merge_with` to provide one or more
                config files to merge with the defaults to construct the
                full parameter set.
            merge_with (:obj:`str`, :obj:`list`, optional):
                One or more config files with the modifications to
                either default parameters (`cfg_file` is None) or
                the parameters provided by `cfg_file`.  The
                modifications are performed in series so the list order
                of the config files is important.
            evaluate (:obj:`bool`, optional):
                Evaluate the values in the config object before
                assigning them in the subsequent parameter sets.  The
                parameters in the config file are *always* read as
                strings, so this should almost always be true; however,
                see the warning below.

        .. warning::

            When `evaluate` is true, the function runs `eval()` on
            all the entries in the `ConfigObj` dictionary, done using
            :func:`~pypeit.par.util.recursive_dict_evaluate`.  This has the potential to
            go haywire if the name of a parameter unintentionally
            happens to be identical to an imported or system-level
            function.  Of course, this can be useful by allowing one to
            define the function to use as a parameter, but it also means
            one has to be careful with the values that the parameters
            should be allowed to have.  The current way around this is
            to provide a list of strings that should be ignored during
            the evaluation, done using :func:`~pypeit.par.util._eval_ignore`.

        .. todo::
            Allow the user to add to the ignored strings.

        Returns:
            :class:`~pypeit.par.pypeitpar.PypeItPar`: The instance of the
            parameter set.
        """
        # Get the base parameters in a ConfigObj instance
        cfg = ConfigObj(PypeItPar().to_config() if cfg_file is None else cfg_file)

        # Get the list of other configuration parameters to merge it with
        _merge_with = [] if merge_with is None else \
                        ([merge_with] if isinstance(merge_with, str) else merge_with)
        merge_cfg = ConfigObj()
        for f in _merge_with:
            merge_cfg.merge(ConfigObj(f))

        # Merge with the defaults
        cfg.merge(merge_cfg)

        # Evaluate the strings if requested
        if evaluate:
            cfg = util.recursive_dict_evaluate(cfg)

        # Instantiate the object based on the configuration dictionary
        return cls.from_dict(cfg)

    @classmethod
    def from_cfg_lines(cls, cfg_lines=None, merge_with=None, evaluate=True):
        """
        Construct the parameter set using the list of string lines read
        from a config file.

        Note that::

            default = PypeItPar()
            nofile = PypeItPar.from_cfg_lines()
            assert default.data == nofile.data, 'This should always pass.'

        Args:
            cfg_lines (:obj:`list`, optional):
                A list of strings with lines read, or made to look like
                they are, from a configuration file.  This can be used
                to load lines from a previous run of pypeit that was
                constructed and output by pypeit.  This has to contain
                the full set of parameters, not just the subset to
                change.  For the latter, leave this as the default value
                (None) and use `merge_with` to provide a set of
                lines to merge with the defaults to construct the full
                parameter set.
            merge_with (:obj:`tuple` or :obj:`list`, optional):
                A tuple containing one more lists
                of strings with lines read, or made to look like
                they are, from a configuration file that should be
                merged with the lines provided by `cfg_lines`, or the
                default parameters.
                The order of the lists in the tuple is important, as
                it sets the order in which the lines are merged.
                Last in line has *highest* priority.
                Or the input may be a list which will be taken
                as a single item described above.
            evaluate (:obj:`bool`, optional):
                Evaluate the values in the config object before
                assigning them in the subsequent parameter sets.  The
                parameters in the config file are *always* read as
                strings, so this should almost always be true; however,
                see the warning below.

        .. warning::

            When `evaluate` is true, the function runs `eval()` on
            all the entries in the `ConfigObj` dictionary, done using
            :func:`~pypeit.par.util.recursive_dict_evaluate`.  This has the potential to
            go haywire if the name of a parameter unintentionally
            happens to be identical to an imported or system-level
            function.  Of course, this can be useful by allowing one to
            define the function to use as a parameter, but it also means
            one has to be careful with the values that the parameters
            should be allowed to have.  The current way around this is
            to provide a list of strings that should be ignored during
            the evaluation, done using :func:`~pypeit.par.util._eval_ignore`.

        .. todo::
            Allow the user to add to the ignored strings.

        Returns:
            :class:`~pypeit.par.pypeitpar.PypeItPar`: The instance of the
            parameter set.
        """
        # Get the base parameters in a ConfigObj instance
        cfg = ConfigObj(PypeItPar().to_config() if cfg_lines is None else cfg_lines)

        # Merge in additional parameters
        if merge_with is not None:
            # Check it is a tuple
            if isinstance(merge_with, list):
                merge_with = (merge_with,)
            if not isinstance(merge_with, tuple):
                raise PypeItError('Input merge_with must be a tuple.')
            # Proceed
            for f in merge_with:
                cfg.merge(ConfigObj(f))

        # Evaluate the strings if requested
        if evaluate:
            cfg = util.recursive_dict_evaluate(cfg)

        # Instantiate the object based on the configuration dictionary
        return cls.from_dict(cfg)


    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])

        allkeys = ['rdx', 'calibrations', 'scienceframe', 'reduce', 'flexure', 'fluxcalib',
                   'coadd1d', 'coadd2d', 'sensfunc', 'baseprocess', 'telluric', 'collate1d']
        badkeys = np.array([pk not in allkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for PypeItPar.'.format(k[badkeys]))

        kwargs = {}

        pk = 'rdx'
        kwargs[pk] = ReduxPar.from_dict(cfg[pk]) if pk in k else None

        pk = 'calibrations'
        kwargs[pk] = CalibrationsPar.from_dict(cfg[pk]) if pk in k else None

        pk = 'scienceframe'
        kwargs[pk] = FrameGroupPar.from_dict('science', cfg[pk]) if pk in k else None

        pk = 'reduce'
        kwargs[pk] = ReducePar.from_dict(cfg[pk]) if pk in k else None

        # Allow flexure to be turned on using cfg['rdx']
        pk = 'flexure'
        default = FlexurePar()
        kwargs[pk] = FlexurePar.from_dict(cfg[pk]) if pk in k else default

        # Allow flux calibration to be turned on using cfg['rdx']
        pk = 'fluxcalib'
        default = FluxCalibratePar() \
                        if pk in cfg['rdx'].keys() and cfg['rdx']['fluxcalib'] else None
        kwargs[pk] = FluxCalibratePar.from_dict(cfg[pk]) if pk in k else default

        # Allow coadd1d  to be turned on using cfg['rdx']
        pk = 'coadd1d'
        default = Coadd1DPar() \
                        if pk in cfg['rdx'].keys() and cfg['rdx']['coadd1d'] else None
        kwargs[pk] = Coadd1DPar.from_dict(cfg[pk]) if pk in k else default

        # Allow coadd2d  to be turned on using cfg['rdx']
        pk = 'coadd2d'
        default = Coadd2DPar() \
                        if pk in cfg['rdx'].keys() and cfg['rdx']['coadd2d'] else None
        kwargs[pk] = Coadd2DPar.from_dict(cfg[pk]) if pk in k else default

        # Allow coadd2d  to be turned on using cfg['rdx']
        pk = 'sensfunc'
        default = SensFuncPar() \
                        if pk in cfg['rdx'].keys() and cfg['rdx']['sensfunc'] else None
        kwargs[pk] = SensFuncPar.from_dict(cfg[pk]) if pk in k else default

        # Allow telluric to be turned on using cfg['rdx']
        pk = 'telluric'
        default = TelluricPar() \
                        if pk in cfg['rdx'].keys() and cfg['rdx']['telluric'] else None
        kwargs[pk] = TelluricPar.from_dict(cfg[pk]) if pk in k else default

        # collate1d
        pk = 'collate1d'
        default = Collate1DPar()
        kwargs[pk] = Collate1DPar.from_dict(cfg[pk]) if pk in k else default

        if 'baseprocess' not in k:
            return cls(**kwargs)

        # Include any alterations to the basic processing of *all*
        # images
        self = cls(**kwargs)
        baseproc = ProcessImagesPar.from_dict(cfg['baseprocess'])
        self.sync_processing(baseproc)
        return self

    def reset_all_processimages_par(self, **kwargs):
        """
        Change image processing parameter for *all* frame types.

        This function iteratively changes the value of all image processing
        parameters for all frame types in the :class:`CalibrationsPar`, as well
        as the science frames.

        Args:
            **kwargs:
                The list of keywords and values to change for all image
                processing parameters.

        Examples:
            To turn off the slit-illumination correction for all frames:

            >>> from pypeit.spectrographs.util import load_spectrograph
            >>> spec = load_spectrograph('shane_kast_blue')
            >>> par = spec.default_pypeit_par()
            >>> par.reset_all_processimages_par(use_illumflat=False)

        """
        # Calibrations
        for _key in self['calibrations'].keys():
            if isinstance(self['calibrations'][_key], ParSet) \
                    and 'process' in self['calibrations'][_key].keys():
                for key,value in kwargs.items():
                    self['calibrations'][_key]['process'][key] = value
        # Science frame
        for _key in self.keys():
            if isinstance(self[_key], ParSet) and 'process' in self[_key].keys():
                for key,value in kwargs.items():
                    self[_key]['process'][key] = value

    def edge_spat_flexure_frames(self):
        """
        Return the frame types whose spatial flexure is measured with an
        edge-based method (``edge``, ``leftedge`` or ``rightedge``).

        These methods measure the spatial flexure of each slit edge relative
        to the traced slit edges, so the traced edges should be at the steepest
        flux gradient (see the ``refine_edges`` parameter of
        :class:`EdgeTracePar`).

        Returns:
            :obj:`list`: The names of the parameter sets of the frame types
            (e.g. ``'arcframe'``, ``'scienceframe'``).
        """
        edge_methods = ['edge', 'leftedge', 'rightedge']
        frames = []
        # Calibrations
        for key in self['calibrations'].keys():
            if isinstance(self['calibrations'][key], ParSet) \
                    and 'process' in self['calibrations'][key].keys() \
                    and self['calibrations'][key]['process']['spat_flexure_method'] in edge_methods:
                frames.append(key)
        # Science frame
        for key in self.keys():
            if isinstance(self[key], ParSet) and 'process' in self[key].keys() \
                    and self[key]['process']['spat_flexure_method'] in edge_methods:
                frames.append(key)
        return frames

    def sync_processing(self, proc_par):
        """
        Sync the processing of all the frame types based on the input
        ProcessImagesPar parameters.

        The parameters are merged in sequence starting from the
        parameter defaults, then including global adjustments provided
        by ``process``, and ending with the parameters that may have
        already been changed for each frame.

        This function can be used at anytime, but is most useful with
        the from_dict method where a ``baseprocess`` group can be
        supplied to change the processing parameters for all frames away
        from the defaults.

        Args:
            proc_par (:class:`ProcessImagesPar`):
                Effectively a new set of default image processing
                parameters for all frames.

        Raises:
            TypeError:
                Raised if the provided parameter set is not an instance
                of :class:`ProcessImagesPar`.
        """
        # Checks
        if not isinstance(proc_par, ProcessImagesPar):
            raise TypeError('Must provide an instance of ProcessImagesPar')

        # All the relevant ParSets are already ProcessImagesPar objects,
        # so we can work directly with the internal dictionaries.

        # Find the keys in the input that are different from the default
        default = ProcessImagesPar()
        base_diff = [ k for k in proc_par.keys() if default[k] != proc_par[k] ]

        # Calibration frames
        frames = [ f for f in self['calibrations'].keys() if 'frame' in f ]
        for f in frames:
            # Find the keys in self that are the same as the default
            frame_same = [ k for k in proc_par.keys()
                            if self['calibrations'][f]['process'].data[k] == default[k] ]
            to_change = list(set(base_diff) & set(frame_same))
            for k in to_change:
                self['calibrations'][f]['process'].data[k] = proc_par[k]

        # Science frames
        frame_same = [ k for k in proc_par.keys()
                            if self['scienceframe']['process'].data[k] == default[k] ]
        to_change = list(set(base_diff) & set(frame_same))
        for k in to_change:
            self['scienceframe']['process'].data[k] = proc_par[k]

    # TODO: Perform extensive checking that the parameters are valid for
    # a full run of PypeIt.  May not be necessary because validate will
    # be called for all the sub parameter sets, but this can do higher
    # level checks, if necessary.
    def validate(self):
        pass

#-----------------------------------------------------------------------------
# Instrument parameters

# TODO: This should get moved to telescopes.py
class TelescopePar(ParSet):
    """
    The parameters used to define the salient properties of a telescope.

    These parameters should be *independent* of any specific use of the
    telescope.  They and are used by the :mod:`pypeit.telescopes` module
    to define the telescopes served by PypeIt, and kept as part of the
    :class:`pypeit.spectrographs.spectrograph.Spectrograph` definition of
    the instruments served by PypeIt.

    To see the list of instruments served, a table with the the current
    keywords, defaults, and descriptions for the :class:`TelescopePar`
    class, and an explanation of how to define a new instrument, see
    :ref:`instruments`.
    """
    def __init__(self, name=None, longitude=None, latitude=None, elevation=None, fratio=None,
                 diameter=None, eff_aperture=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Fill out parameter specifications.  Only the values that are
        # *not* None (i.e., the ones that are defined) need to be set
        defaults['name'] = 'KECK'
        options['name'] = TelescopePar.valid_telescopes()
        dtypes['name'] = str
        descr['name'] = 'Name of the telescope used to obtain the observations.  ' \
                        'Options are: {0}'.format(', '.join(options['name']))

        dtypes['longitude'] = [int, float]
        descr['longitude'] = 'Longitude of the telescope on Earth in degrees.'

        dtypes['latitude'] = [int, float]
        descr['latitude'] = 'Latitude of the telescope on Earth in degrees.'

        dtypes['elevation'] = [int, float]
        descr['elevation'] = 'Elevation of the telescope in m'

        dtypes['fratio'] = [int, float]
        descr['fratio'] = 'f-ratio of the telescope'

        dtypes['diameter'] = [int, float]
        descr['diameter'] = 'Diameter of the telescope in m'

        dtypes['eff_aperture'] = [int, float]
        descr['eff_aperture'] = 'Effective aperture of the telescope in m^2'


        # Instantiate the parameter set
        super(TelescopePar, self).__init__(list(pars.keys()),
                                           values=list(pars.values()),
                                           defaults=list(defaults.values()),
                                           options=list(options.values()),
                                           dtypes=list(dtypes.values()),
                                           descr=list(descr.values()))

        # Check the parameters match the method requirements
        self.validate()


    @classmethod
    def from_dict(cls, cfg):
        k = np.array([*cfg.keys()])
        parkeys = [ 'name', 'longitude', 'latitude', 'elevation', 'fratio', 'diameter', 'aperture' ]

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for TelescopePar.'.format(k[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    @staticmethod
    def valid_telescopes():
        """
        Return the valid telescopes.
        """
        return ['AAT', 'GEMINI-N','GEMINI-S', 'KECK', 'SHANE', 'WHT', 'APF', 'TNG', 'VLT',
                'MAGELLAN', 'LBT', 'MMT', 'KPNO', 'NOT', 'P200', 'BOK', 'GTC', 'SOAR', 'NTT',
                'LDT', 'JWST', 'HILTNER', 'SUBARU', 'APO', 'INT']

    def validate(self):
        pass

    def platescale(self):
        r"""
        Return the platescale of the telescope in arcsec per mm.

        Calculated as

        .. math::
            p = \frac{206265}{f D},

        where :math:`f` is the f-ratio and :math:`D` is the diameter.
        If either of these is not available, the function returns
        `None`.
        """
        return None if self['fratio'] is None or self['diameter'] is None \
                else 206265/self['fratio']/self['diameter']/1e3

    # TODO This method is a place holder until we can get effective apertures
    # for all of the telescopes. I did my best but could not find them all
    # online.
    def eff_aperture(self):
        return np.pi*self['diameter']**2/4.0 if self['eff_aperture'] is None \
                else self['eff_aperture']


class Collate1DPar(ParSet):
    """
    A parameter set holding the arguments for collating, coadding, and archving 1d spectra.

    For a table with the current keywords, defaults, and descriptions,
    see :ref:`parameters`.
    """
    def __init__(self, tolerance=None, dry_run=None, ignore_flux=None, flux=None, match_using=None,
                 exclude_slit_trace_bm=[], exclude_serendip=False, wv_rms_thresh=None, outdir=None,
                 spec1d_outdir=None, refframe=None, outfile_from=None):

        # Grab the parameter names and values from the function
        # arguments
        args, values = utils.init_arg_values()
        pars = OrderedDict([(k,values[k]) for k in args[1:]])

        # Initialize the other used specifications for this parameter
        # set
        defaults = OrderedDict.fromkeys(pars.keys())
        options = OrderedDict.fromkeys(pars.keys())
        dtypes = OrderedDict.fromkeys(pars.keys())
        descr = OrderedDict.fromkeys(pars.keys())

        # Threshold for grouping by object
        defaults['tolerance'] = 1.0
        dtypes['tolerance'] = [str, float, int]
        descr['tolerance'] = "The tolerance used when comparing the coordinates of objects. If two " \
                             "objects are within this distance from each other, they " \
                             "are considered the same object. If match_using is 'ra/dec' (the default) " \
                             "this is an angular distance. The defaults units are arcseconds but " \
                             "other units supported by astropy.coordinates.Angle can be used " \
                             "(`e.g.`, '0.003d' or '0h1m30s'). If match_using is 'pixel' this is a float."


        # Enables a dry_run in which no coadding is done
        defaults['dry_run'] = False
        dtypes['dry_run'] = bool
        descr['dry_run'] = "If set, the script will display the matching File and Object Ids " \
                           "but will not flux, coadd or archive."

        # Forces coadding using counts instead of flux
        defaults['ignore_flux'] = False
        dtypes['ignore_flux'] = bool
        descr['ignore_flux'] = "If set, the script will only coadd non-fluxed spectra even if flux data is present. " \
                               "Otherwise fluxed spectra are coadded if all spec1ds have been fluxed calibrated."

        # Enables a flux calibration after coadding
        defaults['flux'] = False
        dtypes['flux'] = bool
        descr['flux'] = "If set, the script will flux calibrate using archived sensfuncs before coadding."

        # Directory for output files
        defaults['outdir'] = os.getcwd()
        dtypes['outdir'] = str
        descr['outdir'] = "The path where all coadded output files and report files will be placed."

        # Directory for modified spec1d files
        defaults['spec1d_outdir'] = None
        dtypes['spec1d_outdir'] = str
        descr['spec1d_outdir'] = "The path where all modified spec1d files are placed. These are only created if flux calibration or refframe correction are asked for."

        # What slit flags to exclude
        defaults['exclude_slit_trace_bm'] = []
        dtypes['exclude_slit_trace_bm'] = [list,str]
        descr['exclude_slit_trace_bm'] = "A list of slit trace bitmask bits that should be excluded."

        # What slit flags to exclude
        defaults['exclude_serendip'] = False
        dtypes['exclude_serendip'] = bool
        descr['exclude_serendip'] = "Whether to exclude SERENDIP objects from collating."

        # Wavelength RMS threshold to exclude spectra by.
        defaults['wv_rms_thresh'] = None
        dtypes['wv_rms_thresh'] = float
        descr['wv_rms_thresh'] = "If set, any objects with a wavelength RMS > this value are skipped, else all wavelength RMS values are accepted."

        # How to match objects
        defaults['match_using'] = 'ra/dec'
        options['match_using'] = [ 'pixel', 'ra/dec']
        dtypes['match_using'] = str
        descr['match_using'] = "Determines how 1D spectra are matched as being the same object. Must be either 'pixel' or 'ra/dec'."

        defaults['refframe'] = None
        options['refframe'] = WavelengthSolutionPar.valid_reference_frames()
        dtypes['refframe'] = str
        descr['refframe'] = 'Perform reference frame correction prior to coadding. ' \
                         'Options are: {0}'.format(', '.join(options['refframe']))

        # How to name the coadded output files
        defaults['outfile_from'] = 'coord'
        options['outfile_from'] = ['coord', 'maskdef_objname']
        dtypes['outfile_from'] = str
        descr['outfile_from'] = "Determines how the coadded output files are named. 'coord' " \
                                "(the default) names each file after the sky coordinate of the " \
                                "source (when match_using is 'ra/dec') or its spatial pixel " \
                                "position (when match_using is 'pixel'). 'maskdef_objname' names " \
                                "each file after the slitmask-design object name (MASKDEF_OBJNAME); " \
                                "sources without a mask-design name (e.g. serendips) fall back to " \
                                "the 'coord' naming."

        # Instantiate the parameter set
        super(Collate1DPar, self).__init__(list(pars.keys()),
                                           values=list(pars.values()),
                                           defaults=list(defaults.values()),
                                           dtypes=list(dtypes.values()),
                                           descr=list(descr.values()))
        self.validate()

    @classmethod
    def from_dict(cls, cfg):
        k = [*cfg.keys()]
        parkeys = ['tolerance', 'dry_run', 'ignore_flux', 'flux', 'match_using',
                   'exclude_slit_trace_bm', 'exclude_serendip', 'outdir', 'spec1d_outdir',
                   'wv_rms_thresh', 'refframe', 'outfile_from']

        badkeys = np.array([pk not in parkeys for pk in k])
        if np.any(badkeys):
            raise ValueError('{0} not recognized key(s) for Collate1DPar.'.format(np.array(k)[badkeys]))

        kwargs = {}
        for pk in parkeys:
            kwargs[pk] = cfg[pk] if pk in k else None
        return cls(**kwargs)

    def validate(self):
        """
        Check the parameters are valid for the provided method.
        """
        pass
