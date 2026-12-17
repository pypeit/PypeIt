
.. include:: include/links.rst

.. _environment-recording:

==================================
Recording the software environment
==================================

PypeIt records the software it runs with, so that any reduction can be matched to the
versions of PypeIt, Python, and the packages that produced it.  This is what to attach
to a bug report, and what to compare when two reductions of the same data differ.

Two levels of detail are recorded:

- **The explicit dependencies**: the Python version, the platform, PypeIt's version,
  and the installed version of each package PypeIt declares as a dependency.  Every
  script logs these once, when it starts.
- **The full environment**: every package installed in the Python environment, with
  its version, and the source and commit of any package installed in editable mode or
  directly from a ``git`` repository.  A script that writes a log file writes the full
  environment to a file next to it.

The formats below are stable, so that other tools can rely on them.

The log line
============

When a script starts, it logs one line, at the ``INFO`` level, that starts with the
marker ``PYPEIT_DEPENDENCIES v1``, followed by a space and the dependencies as JSON on
the same line.  For example (shortened):

.. code-block:: console

    [INFO]    :: scriptbase.py 270 record_environment() - PYPEIT_DEPENDENCIES v1 {"python": "3.13.1", "platform": "macOS-15.6-arm64-arm-64bit", "pypeit": "3.1.0", "dependencies": {"numpy": "2.4.1", "astropy": "7.1.0", ...}, "optional": {"specutils": {"version": "2.5.0", "groups": ["dev", "specutils"]}, ...}}

The line appears in the console output and in the log file unless the verbosity is set
to 0 (warnings and errors only).  To read it, find the marker anywhere in the line and
parse the rest of the line as JSON; :func:`~pypeit.pkg.environment.parse_dependencies_line`
does this.  The JSON object holds:

``python``, ``platform``, ``pypeit``
    The versions of Python and PypeIt, and the platform (from
    :func:`platform.platform`).

``dependencies``
    Every core dependency declared by PypeIt, mapped to its installed version, or to
    ``null`` if it isn't installed.

``optional``
    Every installed dependency from PypeIt's optional groups (e.g., ``specutils`` or
    ``dev``), mapped to its ``version`` and the ``groups`` that declare it.  An optional
    dependency that isn't installed is left out.

The ``v1`` in the marker changes only if the JSON changes in a way that would break a
reader; new keys may be added without changing it.

The environment file
====================

A script that writes a log file also writes the full environment, as JSON, to a file
named after the log file: ``<log file stem>.env.json``, in the same directory.  For
example, ``run_pypeit`` writes ``keck_deimos_A.env.json`` next to ``keck_deimos_A.log``.
A script that writes no log file writes no environment file.

The JSON object holds:

``format``
    The version of the file's format, currently 1.

``created``
    When the file was written, as an ISO 8601 time in UTC.

``python``, ``platform``, ``pypeit``, ``dependencies``, ``optional``
    As in the log line.

``executable``
    The Python interpreter that ran the script.

``packages``
    Every installed package, sorted by name, each with its ``name`` and ``version``.
    A package installed from a URL or a local directory also has its ``url``; one
    installed from version control also has its ``vcs`` and ``commit``; and one
    installed in editable mode has ``"editable": true``.

Recording the environment never stops a script: if it fails, the script logs a warning
and carries on.

Recording it yourself
=====================

``pypeit_version`` prints the version of PypeIt.  With ``--dependencies`` it also
prints the explicit dependencies, and with ``--environment <file>`` it writes the full
environment to a file, e.g., to attach to a bug report:

.. code-block:: console

    pypeit_version --dependencies --environment pypeit_environment.json

Its full usage is given with the other installation scripts, under :ref:`install_scripts`.
