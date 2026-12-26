.. code-block:: console

    $ pypeit_ginga -h
    usage: pypeit_ginga [-h] [-v VERBOSITY] [--log_file LOG_FILE]
                        [--log_level LOG_LEVEL] [--port PORT]
    
    Start the PypeIt viewer: a ginga viewer that shows the displays of the PypeIt
    scripts (e.g., pypeit_show_2dspec, pypeit_chk_edges) and the debugging displays
    of the reduction, until its window is closed. The scripts start a viewer
    themselves if none is running; use this script to start one by hand, e.g. to
    open another one with a different port.
    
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
      --port PORT           Local port on which the viewer accepts displays from the
                            PypeIt scripts, preferably between 9919 and 9928. Only
                            needed to open more than one viewer; use the same --port
                            in the display scripts to show their data in this
                            viewer. If not provided, use the first of these ports
                            that is free. (default: None)
    