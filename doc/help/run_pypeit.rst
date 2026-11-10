.. code-block:: console

    $ run_pypeit -h
    usage: run_pypeit [-h] [-v VERBOSITY] [--log_file LOG_FILE]
                      [--log_level LOG_LEVEL] [-r REDUX_PATH] [-m] [-s] [-o] [-c]
                      [--calib_groups GROUPS] [--ncpu NCPU]
                      pypeit_file
    
    PypeIt: The Python Spectroscopic Data Reduction Pipeline
    Version 2.0.2.dev1663+g586cc0966.d20261104
    
    Available spectrographs include:
        aat_uhrf, apf_levy, arc_arces, arc_kosmos, arc_tspec, bok_bc,
        gemini_flamingos1, gemini_flamingos2, gemini_gmos_north_e2v,
        gemini_gmos_north_ham, gemini_gmos_north_ham_ns,
        gemini_gmos_south_ham, gemini_gnirs_echelle, gemini_gnirs_ifu,
        gtc_maat, gtc_osiris, gtc_osiris_plus, int_ids_eev10,
        int_ids_redplus2, jwst_nircam, jwst_nirspec, keck_deimos, keck_esi,
        keck_hires, keck_hires_orig, keck_kcrm, keck_kcwi, keck_lris_blue,
        keck_lris_blue_orig, keck_lris_red, keck_lris_red_mark4,
        keck_lris_red_orig, keck_mosfire, keck_nires, keck_nirspec_high,
        keck_nirspec_high_old, keck_nirspec_low, lbt_luci1, lbt_luci2,
        lbt_mods1b, lbt_mods1b_proc, lbt_mods1r, lbt_mods1r_proc, lbt_mods2b,
        lbt_mods2b_proc, lbt_mods2r, lbt_mods2r_proc, ldt_deveny,
        magellan_fire, magellan_fire_long, magellan_ldss3, magellan_mage,
        mdm_modspec, mdm_osmos_mdm4k, mdm_osmos_r4k, mmt_binospec,
        mmt_binospec_ifu, mmt_bluechannel, mmt_mmirs, not_alfosc,
        not_alfosc_vert, ntt_efosc2, p200_dbsp_blue, p200_dbsp_red,
        p200_ngps_g, p200_ngps_i, p200_ngps_r, p200_ngps_u, p200_tspec,
        shane_hamspec, shane_kast_blue, shane_kast_red, shane_kast_red_ret,
        soar_goodman_blue, soar_goodman_red, soar_tspec, subaru_focas,
        tng_dolores, vlt_fors2, vlt_sinfoni, vlt_uves_blue, vlt_uves_red,
        vlt_xshooter_nir, vlt_xshooter_uvb, vlt_xshooter_vis, wht_isis_blue,
        wht_isis_red
    
    positional arguments:
      pypeit_file           PypeIt reduction file (must have .pypeit extension)
    
    options:
      -h, --help            show this help message and exit
      -v, --verbosity VERBOSITY
                            Verbosity level, which must be 0, 1, or 2. Level 0
                            includes warning and error messages, level 1 adds
                            informational messages, and level 2 adds debugging
                            messages and the calling sequence.
      --log_file LOG_FILE   Name for the log file. If set to "default", a default
                            name is used. If None, a log file is not produced.
      --log_level LOG_LEVEL
                            Verbosity level for the log file. If a log file is
                            produce and this is None, the file log will match the
                            console stream log.
      -r, --redux_path REDUX_PATH
                            Path to directory for the reduction. Only advised for
                            testing
      -m, --do_not_reuse_calibs
                            Do not load previously generated calibrations, even ones
                            made during the run.
      -s, --show            Show reduction steps via plots (which will block further
                            execution until clicked on) and outputs to ginga.
                            Requires remote control ginga session via "ginga
                            --modules=RC,SlitWavelength &"
      -o, --overwrite       Overwrite any existing files/directories
      -c, --calib_only      Only run on calibrations
      --calib_groups GROUPS, --calib-groups GROUPS
                            Run only these calibration groups. Use comma-separated
                            IDs and inclusive ranges, e.g. 8-10,13 runs groups
                            8, 9, 10, and 13. Applies to calibration-only and
                            full reductions.
      --ncpu NCPU           Number of CPUs to use. Overrides the [rdx] ncpu
                            parameter. The default (None) uses the parameter value,
                            which itself defaults to 1 (fully serial). With ncpu >
                            1, detectors (or mosaics) are reduced concurrently, one
                            worker process per detector, and the QA figures are
                            written by a pool of threads.

For example, run calibrations only for groups 8, 9, and 10 with::

    run_pypeit -c --calib_groups 8-10 setup.pypeit

In a full reduction, only standard frames from the selected groups are
considered for object tracing. If no selected group contains a standard,
science frames are reduced without a standard trace unless ``std_spec1d``
explicitly names one.
