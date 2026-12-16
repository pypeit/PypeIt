.. code-block:: console

    $ pypeit_chk_tilts -h
    usage: pypeit_chk_tilts [-h] [-v VERBOSITY] [--log_file LOG_FILE]
                            [--log_level LOG_LEVEL] [--no_clear] [--timeout TIMEOUT]
                            [--port PORT] [--show_traces] [--try_old]
                            file
    
    Display Tiltimg image and 2D fitted tilts in Ginga viewer. Tiltimg file must be
    in the same directory as Tilts.
    
    positional arguments:
      file                  PypeIt Tilts file [e.g. Tilt_A_1_01.fits]
    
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
      --show_traces         Show the traced tilts. This slows down the plotting. If
                            not set, only the fitted, masked and rejected in the fit
                            tilts are shown. (default: False)
      --try_old             Attempt to load old datamodel versions. A crash may
                            ensue.. (default: False)
    