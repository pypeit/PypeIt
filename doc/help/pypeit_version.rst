.. code-block:: console

    $ pypeit_version -h
    usage: pypeit_version [-h] [-v VERBOSITY] [--log_file LOG_FILE]
                          [--log_level LOG_LEVEL] [--dependencies]
                          [--environment ENVIRONMENT]
    
    Print the version of PypeIt, and optionally its dependencies or the full
    software environment.
    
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
      --dependencies        Also print the Python version, the platform, and the
                            installed version of each dependency PypeIt declares.
                            (default: False)
      --environment ENVIRONMENT
                            Write the full software environment (every installed
                            package, with its version) to this JSON file, e.g. to
                            attach to a bug report. (default: None)
    