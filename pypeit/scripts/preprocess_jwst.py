"""
Script to preprocess JWST data through the JWST pipeline (Stage 1 and Stage 2)
prior to ingestion by PypeIt.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from pypeit.scripts import scriptbase


class PreprocessJWST(scriptbase.ScriptBase):

    @classmethod
    def get_parser(cls, width=None):
        # Light module: the JWST packages are only imported when the pipeline
        # runs
        from pypeit.jwst_preprocess import JWST_CRDS_SERVER

        parser = super().get_parser(
            description='Preprocess JWST data through the JWST Detector1Pipeline (Stage 1) and '
                        'Spec2Pipeline (Stage 2) prior to ingestion by PypeIt.',
            width=width, formatter=scriptbase.SmartFormatter, default_log_file=True
        )
        parser.add_argument('raw_dir', type=str,
                            help='Directory containing the raw uncalibrated JWST files '
                                 '(*_uncal.fits)')
        parser.add_argument('-o', '--output_dir', type=str, default='jwst_output',
                            help='Directory for the JWST pipeline output files.  '
                                 'Default is jwst_output in the current working directory.')
        parser.add_argument('--crds_context', type=str, default=None,
                            help='CRDS context used to select the reference files of the JWST '
                                 'pipeline.  It can be a specific context (e.g., '
                                 'jwst_1413.pmap) or a symbolic one (e.g., jwst-latest).  It '
                                 'is set as the CRDS_CONTEXT environment variable only for the '
                                 'duration of this run.  If not provided, CRDS uses the '
                                 'CRDS_CONTEXT environment variable, if set, or the context '
                                 'that matches the installed version of the JWST pipeline.')
        parser.add_argument('--crds_path', type=str, default=None,
                            help='Path to the CRDS cache directory, set as the CRDS_PATH '
                                 'environment variable only for the duration of this run.  If '
                                 'not provided, the CRDS_PATH environment variable must be set.')
        parser.add_argument('--crds_offline', default=False, action='store_true',
                            help='Do not contact the CRDS server: use only the reference files '
                                 'in the local CRDS cache (see --crds_path), which is not '
                                 'modified.  The cache must contain the CRDS configuration and '
                                 'all the files needed by the CRDS context used (see '
                                 '--crds_context).  Without this option, the CRDS server is '
                                 'given by the CRDS_SERVER_URL environment variable or, if not '
                                 f'set, it is {JWST_CRDS_SERVER}, and the missing reference '
                                 'files are downloaded to the local cache.')
        parser.add_argument('--pid', type=str, nargs='+', default=None,
                            help='Select only files matching these JWST program ID number(s) '
                                 '(e.g., 01234 01235).  Based on the JWST file naming convention: '
                                 'jw<ppppp><ooo><vvv>_...  If not provided, files are not '
                                 'filtered by program ID.')
        parser.add_argument('--obs', type=str, nargs='+', default=None,
                            help='Select only files matching these JWST observation number(s) '
                                 '(e.g., 003 004).  Based on the JWST file naming convention: '
                                 'jw<ppppp><ooo><vvv>_...  If not provided, files are not '
                                 'filtered by observation number.')
        parser.add_argument('--vis', type=str, nargs='+', default=None,
                            help='Select only files matching these JWST visit number(s) '
                                 '(e.g., 001 002).  Based on the JWST file naming convention: '
                                 'jw<ppppp><ooo><vvv>_...  If not provided, files are not '
                                 'filtered by visit number.')
        parser.add_argument('--vg', type=str, nargs='+', default=None,
                            help='Select only files matching these JWST visit group number(s) '
                                 '(e.g., 01 02).  Based on the JWST file naming convention: '
                                 'jw<ppppp><ooo><vvv>_<gg><s><aa>_...  If not provided, files '
                                 'are not filtered by visit group.')
        parser.add_argument('--s', type=str, nargs='+', default=None,
                            help='Select only files matching these JWST parallel sequence ID(s) '
                                 '(e.g., 1 2).  1 = prime, 2-5 = parallel.  Based on the JWST '
                                 'file naming convention: '
                                 'jw<ppppp><ooo><vvv>_<gg><s><aa>_...  If not provided, files '
                                 'are not filtered by parallel sequence.')
        parser.add_argument('--a', type=str, nargs='+', default=None,
                            help='Select only files matching these JWST activity number(s) '
                                 '(base-36, e.g., 01 02).  Based on the JWST file naming '
                                 'convention: jw<ppppp><ooo><vvv>_<gg><s><aa>_...  If not '
                                 'provided, files are not filtered by activity number.')
        parser.add_argument('--exp', type=str, nargs='+', default=None,
                            help='Select only files matching these JWST exposure number(s) '
                                 '(e.g., 00001 00002).  Based on the JWST file naming '
                                 'convention: jw<ppppp><ooo><vvv>_<gg><s><aa>_<eeeee>_...  '
                                 'If not provided, files are not filtered by exposure number.')

        parser.add_argument('-l', '--list', default=False, action='store_true',
                            help='List the files that would be processed and exit.  No '
                                 'preprocessing is performed.')
        parser.add_argument('--source_type', type=str, default='EXTENDED',
                            choices=['POINT', 'EXTENDED'],
                            help='Source type for the JWST Spec2Pipeline srctype step.'
                                 ' Default is EXTENDED.')
        parser.add_argument('--det1_config', type=str, default=None,
                            help='R|JSON file with parameters for the JWST Detector1Pipeline '
                                 '(Stage 1).  Parameters provided in this file are merged with '
                                 'the defaults, overriding any matching keys.  If not provided, '
                                 'the built-in defaults are used.  Use --save_config to generate '
                                 'template files with the default parameters.  Example JSON '
                                 'format:\n\n'
                                 'F|    {\n'
                                 'F|        "clean_flicker_noise": {\n'
                                 'F|            "skip": false,\n'
                                 'F|            "fit_method": "fft",\n'
                                 'F|            "n_sigma": 2\n'
                                 'F|        }\n'
                                 'F|    }\n')
        parser.add_argument('--spec2_config', type=str, default=None,
                            help='R|JSON file with parameters for the JWST Spec2Pipeline '
                                 '(Stage 2).  Parameters provided in this file are merged with '
                                 'the defaults, overriding any matching keys, except that the '
                                 '_assign_wcs.fits and _interpolatedflat.fits files needed by '
                                 'PypeIt are always saved.  If not provided, '
                                 'the built-in defaults are used.  Use --save_config to generate '
                                 'template files with the default parameters.  Example JSON '
                                 'format:\n\n'
                                 'F|    {\n'
                                 'F|        "extract_1d": {"skip": false},\n'
                                 'F|        "bkg_subtract": {"skip": false}\n'
                                 'F|    }\n')
        parser.add_argument('--save_config', default=False, action='store_true',
                            help='Save the default Detector1Pipeline and Spec2Pipeline '
                                 'parameter dictionaries to JSON files '
                                 '(det1_config.json, spec2_config.json) in the output '
                                 'directory and exit.  No preprocessing is performed when '
                                 'this flag is set.  These files can then be edited and '
                                 'passed back via --det1_config and --spec2_config.  Note '
                                 'that even without this flag, the parameters used for each '
                                 'run are always saved to the output directory.')
        parser.add_argument('--overwrite_stage1', default=False, action='store_true',
                            help='Overwrite existing Stage 1 output files.  Without this '
                                 'flag, Stage 1 is skipped for the files that already have '
                                 'a *_rate.fits file in the output directory.')
        parser.add_argument('--overwrite_stage2', default=False, action='store_true',
                            help='Overwrite existing Stage 2 output files.  Without this '
                                 'flag, Stage 2 is skipped for the files that already have '
                                 'a *_cal.fits file in the output directory.')
        return parser

    @classmethod
    def main(cls, args):
        from pypeit import jwst_preprocess

        cls.init_log(args)
        # --save_config: write the default parameters and exit
        if args.save_config:
            jwst_preprocess.save_default_params(args.output_dir, source_type=args.source_type)
            return
        filters = {
            'program': args.pid, 'observation': args.obs, 'visit': args.vis,
            'visit_group': args.vg, 'parallel_seq': args.s, 'activity': args.a,
            'exposure': args.exp
        }
        jwst_preprocess.preprocess(
            args.raw_dir, output_dir=args.output_dir, crds_path=args.crds_path,
            crds_context=args.crds_context, crds_offline=args.crds_offline,
            filters=None if all(v is None for v in filters.values()) else filters,
            list_only=args.list, source_type=args.source_type, det1_config=args.det1_config,
            spec2_config=args.spec2_config, overwrite_stage1=args.overwrite_stage1,
            overwrite_stage2=args.overwrite_stage2
        )
