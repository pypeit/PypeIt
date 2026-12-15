================ ========== ============= ================================================
        Bit Name Bit Number Decimal Value                                      Description
================ ========== ============= ================================================
      DO_NOT_USE          0             1                            Bad pixel; do not use
       SATURATED          1             2              Pixel saturated during the exposure
        JUMP_DET          2             4                Jump detected during the exposure
         DROPOUT          3             8                        Data lost in transmission
         OUTLIER          4            16                 Flagged by the outlier detection
     PERSISTENCE          5            32                                 High persistence
        AD_FLOOR          6            64                              Below the A/D floor
      CHARGELOSS          7           128                                 Charge migration
        RESERVED          8           256                                         Reserved
     NON_SCIENCE          9           512 Pixel not on the science portion of the detector
            DEAD         10          1024                                       Dead pixel
             HOT         11          2048                                        Hot pixel
            WARM         12          4096                                       Warm pixel
          LOW_QE         13          8192                           Low quantum efficiency
              RC         14         16384                                         RC pixel
       TELEGRAPH         15         32768                                  Telegraph pixel
       NONLINEAR         16         65536                           Pixel highly nonlinear
   BAD_REF_PIXEL         17        131072                   Reference pixel cannot be used
   NO_FLAT_FIELD         18        262144                    Flat field cannot be measured
   NO_GAIN_VALUE         19        524288                          Gain cannot be measured
     NO_LIN_CORR         20       1048576               Linearity correction not available
    NO_SAT_CHECK         21       2097152                   Saturation check not available
 UNRELIABLE_BIAS         22       4194304                              Bias variance large
 UNRELIABLE_DARK         23       8388608                              Dark variance large
UNRELIABLE_SLOPE         24      16777216         Slope variance large (i.e., noisy pixel)
 UNRELIABLE_FLAT         25      33554432                              Flat variance large
            OPEN         26      67108864      Open pixel (counts move to adjacent pixels)
        ADJ_OPEN         27     134217728                        Adjacent to an open pixel
  FLUX_ESTIMATED         28     268435456  Pixel flux estimated due to missing or bad data
 MSA_FAILED_OPEN         29     536870912  Pixel sees light from a failed-open MSA shutter
 OTHER_BAD_PIXEL         30    1073741824                                 A catch-all flag
 REFERENCE_PIXEL         31    2147483648                       Pixel is a reference pixel
================ ========== ============= ================================================
