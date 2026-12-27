.. code-block:: console

    $ pypeit_show_calib -h
    usage: pypeit_show_calib [-h] [-v VERBOSITY] [--log_file LOG_FILE]
                             [--log_level LOG_LEVEL] [--no_clear]
                             [--timeout TIMEOUT] [--port PORT] [--det DET] [--ivar]
                             [--mask] [--slits] [--try_old]
                             file
    
    Display a single-image calibration file (e.g. Bias, Arc, Dark, Tiltimg or
    Alignment) in the PypeIt viewer (see pypeit_ginga), optionally with its slits.
    Use pypeit_chk_edges, pypeit_chk_flats, and pypeit_chk_tilts for Edges, Flat,
    and Tilts files.
    
    positional arguments:
      file                  PypeIt calibration file [e.g. Arc_A_0_DET01.fits]
    
    options:
      -h, --help            show this help message and exit
      -v, --verbosity VERBOSITY
                            Verbosity level, which must be 0, 1, or 2. Level 0
                            includes warning and error messages, level 1 adds
                            informational messages, and level 2 adds debugging
                            messages and the calling sequence. (default: 2)
      --log_file LOG_FILE   Name for the log file. If set to "default", a default
                            name is used. If None, a log file is not produced.
                            (default: None)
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
      --det DET             Detector name or number (e.g., DET02 or 2) to show, if
                            the file has separate images for each detector of a
                            mosaic (e.g., Bias files). If not set, the first
                            detector is shown. The detector can also be changed in
                            the viewer. (default: None)
      --ivar                Add a channel with the inverse variance image (default:
                            False)
      --mask                Add a channel with the mask bits (default: False)
      --slits               Overlay the slit edges. The Slits file is looked for in
                            the calibration directory recorded in the file, and then
                            in the directory of the file. (default: False)
      --try_old             Attempt to load old datamodel versions. If the file
                            cannot be parsed, its first image is shown. (default:
                            False)
    