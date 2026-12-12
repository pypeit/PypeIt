""" Module for image mask related items """
from IPython import embed

import numpy as np

from pypeit.core.bitmask import BitMask
from pypeit.images.bitmaskarray import BitMaskArray


class ImageBitMask(BitMask):
    """
    Define a bitmask used to set the reasons why each pixel in a science
    image was masked.
    """

    version = '1.1.0'
    """
    Bitmask key version.
    """

    def __init__(self):
        # TODO:
        #   - Can IVAR0 and IVAR_NAN be consolidated into a single bit?
        #   - Is EXTRACT ever set?
        mask_bits = dict(BPM='Component of the instrument-specific bad pixel mask',
                         CR='Cosmic ray detected',
                         SATURATION='Saturated pixel',
                         MINCOUNTS='Pixel below the instrument-specific minimum counts',
                         OFFSLITS='Pixel does not belong to any slit',
                         IS_NAN='Pixel value is undefined',
                         IVAR0='Inverse variance is undefined',
                         IVAR_NAN='Inverse variance is NaN',
                         EXTRACT='Pixel masked during local skysub and extraction',
                         BADSCALE='Bad image rescaling operation (e.g., flat-field value <= 0)',
                         STCKMASK='All pixels masked in image stack',
                         USER='Pixel masked by user')
        super(ImageBitMask, self).__init__(list(mask_bits.keys()), descr=list(mask_bits.values()))


class ImageBitMaskArray(BitMaskArray):
    version = ImageBitMask.version
    bitmask = ImageBitMask()


class JWSTDQBitMask(BitMask):
    """
    Bitmask of the flags in the ``DQ`` extension of the JWST data products.

    The bits are those of the JWST pipeline (see the `JWST data quality flags
    <https://jwst-pipeline.readthedocs.io/en/latest/jwst/references_general/references_general.html#data-quality-flags>`__),
    where bit ``i`` has the value ``2**i`` (pixels without flags, ``GOOD``,
    have the value 0).
    """
    def __init__(self):
        mask_bits = dict(
            DO_NOT_USE='Bad pixel; do not use',
            SATURATED='Pixel saturated during the exposure',
            JUMP_DET='Jump detected during the exposure',
            DROPOUT='Data lost in transmission',
            OUTLIER='Flagged by the outlier detection',
            PERSISTENCE='High persistence',
            AD_FLOOR='Below the A/D floor',
            CHARGELOSS='Charge migration',
            RESERVED='Reserved',
            NON_SCIENCE='Pixel not on the science portion of the detector',
            DEAD='Dead pixel',
            HOT='Hot pixel',
            WARM='Warm pixel',
            LOW_QE='Low quantum efficiency',
            RC='RC pixel',
            TELEGRAPH='Telegraph pixel',
            NONLINEAR='Pixel highly nonlinear',
            BAD_REF_PIXEL='Reference pixel cannot be used',
            NO_FLAT_FIELD='Flat field cannot be measured',
            NO_GAIN_VALUE='Gain cannot be measured',
            NO_LIN_CORR='Linearity correction not available',
            NO_SAT_CHECK='Saturation check not available',
            UNRELIABLE_BIAS='Bias variance large',
            UNRELIABLE_DARK='Dark variance large',
            UNRELIABLE_SLOPE='Slope variance large (i.e., noisy pixel)',
            UNRELIABLE_FLAT='Flat variance large',
            OPEN='Open pixel (counts move to adjacent pixels)',
            ADJ_OPEN='Adjacent to an open pixel',
            FLUX_ESTIMATED='Pixel flux estimated due to missing or bad data',
            MSA_FAILED_OPEN='Pixel sees light from a failed-open MSA shutter',
            OTHER_BAD_PIXEL='A catch-all flag',
            REFERENCE_PIXEL='Pixel is a reference pixel'
        )
        super().__init__(list(mask_bits.keys()), descr=list(mask_bits.values()))


