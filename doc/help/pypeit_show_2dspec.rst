.. code-block:: console

    $ pypeit_show_2dspec -h
    usage: pypeit_show_2dspec [-h] [-v VERBOSITY] [--log_file LOG_FILE]
                              [--log_level LOG_LEVEL] [--no_clear]
                              [--timeout TIMEOUT] [--port PORT] [--list] [--det DET]
                              [--spat_id SPAT_ID] [--maskID MASKID]
                              [--showmask [SHOWMASK ...]] [--removetrace]
                              [--ignore_extract_mask] [--show_wave_rms]
                              [--channels CHANNELS] [--prefix PREFIX] [--try_old]
                              file
    
    Display sky subtracted, spec2d image in the PypeIt viewer (see pypeit_ginga).
    
    positional arguments:
      file                  Path to a PypeIt spec2d file
    
    options:
      -h, --help            show this help message and exit
      -v, --verbosity VERBOSITY
                            Verbosity level, which must be 0, 1, or 2. Level 0
                            includes warning and error messages, level 1 adds
                            informational messages, and level 2 adds debugging
                            messages and the calling sequence. (default: 2)
      --log_file LOG_FILE   Name for the log file. If set to "default", a default
                            name is used. If None, a log file is not produced.
                            (default: default)
      --log_level LOG_LEVEL
                            Verbosity level for the log file. If a log file is
                            produce and this is None, the file log will match the
                            console stream log. (default: None)
      --no_clear            Do *not* clear the existing channels of the PypeIt
                            viewer; the data are shown in addition to what the
                            viewer already shows. Showing the same file again reuses
                            its channels. If channels with the same names show
                            another file, a suffix is added to the new channel
                            names. (default: True)
      --timeout TIMEOUT     Number of seconds to wait for the PypeIt viewer to
                            display the data. If the display is not done by then,
                            the script stops waiting, but the viewer finishes the
                            display. (default: 120.0)
      --port PORT           Local port of the PypeIt viewer to use, preferably
                            between 9919 and 9928; a new viewer is started if there
                            is none on this port. Only needed to use more than one
                            viewer. If not provided, use the first viewer found on
                            these ports, or start one. (default: None)
      --list                List the extensions only? (default: False)
      --det DET             Detector name or number. If a number, the name is
                            constructed assuming the reduction is for a single
                            detector. If a string, it must match the name of the
                            detector object (e.g., DET01 for a detector, MSC01 for a
                            mosaic). If not set, the first available detectorin the
                            spec2d file will be shown (default: None)
      --spat_id SPAT_ID     Restrict plotting to this slit (PypeIt ID notation)
                            (default: None)
      --maskID MASKID       Restrict plotting to this maskID (default: None)
      --showmask [SHOWMASK ...]
                            Include a channel showing the mask. If no arguments are
                            provided, the mask bit values are provided directly. You
                            can also specify one or more mask flags used to
                            construct an image identifying which pixels are flagged
                            by any of these issues. E.g., to show pixels flagged by
                            the instrument specific bad-pixel mask or cosmic arrays,
                            use --showmask BPM CR . See
                            https://pypeit.readthedocs.io/en/release/out_masks.html
                            for the list of flags. (default: None)
      --removetrace         Do not overplot traces in the skysub, sky_resid, and
                            resid channels (default: False)
      --ignore_extract_mask
                            Ignore the extraction mask (default: False)
      --show_wave_rms       Show the RMS (in pixels) of the wavelength solution for
                            the slit under the cursor in the ginga readout. Use of
                            this option on many-slit frames may take a long time
                            (default: False)
      --channels CHANNELS   Only show a subset of the channels (0-indexed), e.g. 1,3
                            (default: None)
      --prefix PREFIX       Channel name prefix [lets you display more than one set]
                            (default: )
      --try_old             Attempt to load old datamodel versions. A crash may
                            ensue.. (default: False)
    