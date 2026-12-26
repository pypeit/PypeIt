.. code-block:: console

    $ pypeit_view_fits -h
    usage: pypeit_view_fits [-h] [-v VERBOSITY] [--log_file LOG_FILE]
                            [--log_level LOG_LEVEL] [--no_clear] [--timeout TIMEOUT]
                            [--port PORT] [--list] [--proc] [--bkg_file BKG_FILE]
                            [--inter] [--exten EXTEN] [--det [DET ...]]
                            [--chname CHNAME] [--showmask]
                            spectrograph file
    
    View FITS files with ginga
    
    positional arguments:
      spectrograph          A valid spectrograph identifier: aat_uhrf, apf_levy,
                            arc_arces, arc_kosmos, arc_tspec, bok_bc,
                            gemini_flamingos1, gemini_flamingos2,
                            gemini_gmos_north_e2v, gemini_gmos_north_ham,
                            gemini_gmos_north_ham_ns, gemini_gmos_south_ham,
                            gemini_gnirs_echelle, gemini_gnirs_ifu, gtc_maat,
                            gtc_osiris, gtc_osiris_plus, int_ids_eev10,
                            int_ids_redplus2, jwst_nircam, jwst_nirspec,
                            keck_deimos, keck_esi, keck_hires, keck_hires_orig,
                            keck_kcrm, keck_kcwi, keck_lris_blue,
                            keck_lris_blue_orig, keck_lris_red, keck_lris_red_mark4,
                            keck_lris_red_orig, keck_mosfire, keck_nires,
                            keck_nirspec_high, keck_nirspec_high_old,
                            keck_nirspec_low, lbt_luci1, lbt_luci2, lbt_mods1b,
                            lbt_mods1b_proc, lbt_mods1r, lbt_mods1r_proc,
                            lbt_mods2b, lbt_mods2b_proc, lbt_mods2r,
                            lbt_mods2r_proc, ldt_deveny, magellan_fire,
                            magellan_fire_long, magellan_ldss3, magellan_mage,
                            mdm_modspec, mdm_osmos_mdm4k, mdm_osmos_r4k,
                            mmt_binospec, mmt_binospec_ifu, mmt_bluechannel,
                            mmt_mmirs, not_alfosc, not_alfosc_vert, ntt_efosc2,
                            p200_dbsp_blue, p200_dbsp_red, p200_ngps_g, p200_ngps_i,
                            p200_ngps_r, p200_ngps_u, p200_tspec, shane_hamspec,
                            shane_kast_blue, shane_kast_red, shane_kast_red_ret,
                            soar_goodman_blue, soar_goodman_red, soar_tspec,
                            subaru_focas, tng_dolores, vlt_fors2, vlt_sinfoni,
                            vlt_uves_blue, vlt_uves_red, vlt_xshooter_nir,
                            vlt_xshooter_uvb, vlt_xshooter_vis, wht_isis_blue,
                            wht_isis_red
      file                  FITS file. Either a Raw file or an Intermediate PypeIt
                            file
    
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
      --list                List the extensions only? (default: False)
      --proc                Process the image (i.e. orient, overscan subtract,
                            multiply by gain) using pypeit.images.buildimage.
                            (default: False)
      --bkg_file BKG_FILE   FITS file to be subtracted from the image in file.--proc
                            must be set in order for this option to work. (default:
                            None)
      --inter               Input file is an Intermediate SciImage file (default:
                            False)
      --exten EXTEN         Show a FITS extension in the raw file. Note --proc and
                            --mosaic will not work with this option. (default: None)
      --det [DET ...]       Detector(s) to show. If more than one, the list of
                            detectors, i.e. --det 4 8 to show detectors 4 and 8.
                            This combination must be one of the allowed mosaics
                            hard-coded for the selected spectrograph. Using "mosaic"
                            for gemini_gmos, keck_deimos, or keck_lris will show the
                            mosaic of all detectors. (default: ['1'])
      --chname CHNAME       Name of Ginga tab (default: Image)
      --showmask            Overplot masked pixels (default: False)
    