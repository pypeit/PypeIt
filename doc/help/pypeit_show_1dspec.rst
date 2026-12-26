.. code-block:: console

    $ pypeit_show_1dspec -h
    usage: pypeit_show_1dspec [-h] [-v VERBOSITY] [--log_file LOG_FILE]
                              [--log_level LOG_LEVEL] [--no_clear]
                              [--timeout TIMEOUT] [--port PORT] [--list]
                              [--exten EXTEN | --obj OBJ] [--extract {BOX,OPT}]
                              [--flux] [-m] [--chname CHNAME]
                              file
    
    Show a 1D spectrum
    
    positional arguments:
      file                  PypeIt spec1d file, or a file with a single spectrum
                            (OneSpec), e.g. from pypeit_coadd_1dspec. For OneSpec
                            files, the extension, object, and extraction options are
                            ignored.
    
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
      --list                Instead of plotting any spectra, simply list the
                            extensions with spectra (default: False)
      --exten EXTEN         Number of the extension to plot (default: 1)
      --obj OBJ             Extension (object) name to plot, e.g.
                            SPAT0424-SLIT0000-DET01 (default: None)
      --extract {BOX,OPT}   Method used to extract the spectrum (default: OPT)
      --flux                Show the flux-calibrated spectrum (if available)
                            (default: False)
      -m, --unmasked        Only show the unmasked data. (default: True)
      --chname CHNAME       Name of the ginga channel (tab). By default, the name of
                            the file is used, and showing the same file again reuses
                            its channel. (default: None)
    