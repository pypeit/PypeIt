``det1_config.json``:

.. code-block:: json

    {
        "clean_flicker_noise": {
            "skip": false,
            "fit_method": "fft",
            "n_sigma": 2,
            "mask_science_regions": false,
            "background_method": null
        }
    }

``spec2_config.json``:

.. code-block:: json

    {
        "assign_wcs": {
            "save_results": true
        },
        "extract_2d": {
            "save_results": true
        },
        "bkg_subtract": {
            "skip": true
        },
        "imprint_subtract": {
            "save_results": true
        },
        "master_background_mos": {
            "skip": true
        },
        "srctype": {
            "source_type": "EXTENDED"
        },
        "resample_spec": {
            "skip": true
        },
        "extract_1d": {
            "skip": true
        },
        "flat_field": {
            "save_interpolated_flat": true
        },
        "barshadow": {
            "source_type": "EXTENDED"
        },
        "clean_flicker_noise": {
            "skip": true
        }
    }
