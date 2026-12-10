"""
Script for preparing a 2d-coadd configuration file.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""

from pypeit.scripts import scriptbase


class SetupCoAdd2D(scriptbase.ScriptBase):

    @classmethod
    def get_parser(cls, width=None):
        parser = super().get_parser(
                description='Prepare a configuration file for performing 2D coadds', width=width)

        input_group = parser.add_mutually_exclusive_group(required=True)
        input_group.add_argument('-f', '--pypeit_file', type=str, default=None,
                                 help='PypeIt reduction file')
        input_group.add_argument('-d', '--science_dir', type=str, nargs='+', default=None,
                                 help='One or more directories with spec2d files to stack '
                                      '(use wildcard to specify multiple directories).')

        parser.add_argument('--keep_par', dest='clean_par', default=True, action='store_false',
                            help='Propagate all parameters from the pypeit file to the coadd2d '
                                 'file(s).  If not set, only the required parameters and their '
                                 'default values are included in the output file(s).')
        parser.add_argument('--obj', type=str, nargs='+',
                            help='Limit the coadd2d files created to observations of the '
                                 'specified target.  If not provided, a coadd2D file is written '
                                 'for each target found in the science directory.  The target '
                                 'names are included in the PypeIt spec2d file names.'
                                 'For example, the target for spec2d file '
                                 '"spec2d_cN20170331S0216-pisco_GNIRS_20170331T085412.181.fits" '
                                 'is "pisco".')
        parser.add_argument('--det', type=str, nargs='+',
                            help='A space-separated set of detectors or detector mosaics to '
                                 'coadd.  By default, *all* detectors or default mosaics for '
                                 'this instrument will be coadded.  Detectors in a mosaic must '
                                 'be a mosaic "allowed" by PypeIt and should be provided as '
                                 'comma-separated integers (with no spaces).  For example, to '
                                 'separately coadd detectors 1 and 5 for Keck/DEIMOS, you would '
                                 'use --det 1 5; to coadd mosaics made up of detectors 1,5 and '
                                 '3,7, you would use --det 1,5 3,7.  If not provided and '
                                 '--slitname is provided, the coadd2d file of each slit uses '
                                 'the detector (or mosaic) on which the slit was reduced, read '
                                 'from its spec2d files.')
        parser.add_argument('--only_slits', type=str, nargs='+',
                            help='A space-separated set of slits to coadd. Example syntax for '
                                 'argument is DET01:175,DET02:205 or MSC02:2234.  If not '
                                 'provided, all slits are coadded.  If both --det and '
                                 '--only_slits are provided, --det will be ignored. This and '
                                 '--exclude_slits are mutually exclusive. If both are provided, '
                                 '--only_slits takes precedence.')
        parser.add_argument('--exclude_slits', type=str, nargs='+',
                            help='A space-separated set of slits to exclude in the coaddition. '
                                 'This and --only_slits are mutually exclusive. '
                                 'If both are provided, --only_slits takes precedence.')
        parser.add_argument('--slitname', type=str, nargs='+', default=None,
                            help='One or more slit names used to select the spec2d files for '
                                 'spectrographs reduced one slit at a time (e.g., JWST/NIRSpec), '
                                 'where the slit name follows "_slit" at the end of the '
                                 'spec2d file name.  For example, the slit for spec2d file '
                                 '"spec2d_jw01967012001_03102_00001-J2255+0251_NIRSPEC_'
                                 '20221028T062125.115_slitS200A2.fits" is "S200A2".  A separate '
                                 'coadd2d file is written for each target and slit.  If not '
                                 'provided, spec2d files are not selected by slit name.')
        parser.add_argument('--spat_toler', type=int, default=None,
                            help='Desired tolerance in spatial pixel used to identify '
                                 'slits in different exposures. If not provided, the default '
                                 'value for the specific instrument/configuration is used.')
        parser.add_argument('--offsets', type=str, default=None,
                            help='Spatial offsets to apply to each image; see the '
                                 '[coadd2d][offsets] parameter.  Options are restricted here to '
                                 'either maskdef_offsets or auto.  If not specified, the '
                                 '(spectrograph-specific) default is used.  Other options exist '
                                 'but must be entered by directly editing the coadd2d file.')
        parser.add_argument('--weights', type=str, default=None,
                            help='Weights used to coadd images; see the [coadd2d][weights] '
                                 'parameter.  Options are restricted here to '
                                 'either uniform or auto.  If not specified, the '
                                 '(spectrograph-specific) default is used.  Other options exist '
                                 'but must be entered by directly editing the coadd2d file.')
        parser.add_argument('--spec_samp_fact', default=1.0, type=float,
                            help="Make the wavelength grid finer (spec_samp_fact < 1.0) or "
                                 "coarser (spec_samp_fact > 1.0) by this sampling factor, i.e. "
                                 "units of spec_samp_fact are pixels.")
        parser.add_argument('--spat_samp_fact', default=1.0, type=float,
                            help="Make the spatial grid finer (spat_samp_fact < 1.0) or coarser "
                                 "(spat_samp_fact > 1.0) by this sampling factor, i.e. units of "
                                 "spat_samp_fact are pixels.")

        return parser

    @classmethod
    def main(cls, args):

        import copy
        from pathlib import Path

        from IPython import embed

        import numpy as np

        from astropy.table import Table

        from pypeit import log
        from pypeit import PypeItError
        from pypeit import io
        from pypeit import utils
        from pypeit import inputfiles
        from pypeit.spectrographs.util import load_spectrograph
        from pypeit.coadd2d import CoAdd2D, slit_detector

        # Initialize the log
        cls.init_log(args)

        if args.pypeit_file is None:
            pypeitFile = None
            par = None
            spec_name = None
            sci_dirs = [Path(sc).absolute() for sc in args.science_dir]
        else:
            # Read the pypeit file
            pypeitFile = inputfiles.PypeItFile.from_file(args.pypeit_file)
            # Get the spectrograph instance and the parameters used
            spec, par, _ = pypeitFile.get_pypeitpar()
            spec_name = spec.name
            # Get the Science directory used.
            # NOTE: When [rdx][redux_path] isn't defined, the get_pypeitpar()
            # function will use the current working directory.  If the pypeit_file
            # being source is in a different directory, this means that the Science
            # directory won't be found.  So first try to set the science directory
            # based on the parameter value, then try to base it on the parent
            # directory of the provided pypeit file.  The latter is critical to the
            # vet_test in the dev-suite.
            sci_dirs = [Path(par['rdx']['redux_path']).absolute() / par['rdx']['scidir']]
            if not sci_dirs[0].exists():
                sci_dirs = [Path(args.pypeit_file).absolute().parent / par['rdx']['scidir']]

        sci_dirs_exist = [sc.exists() for sc in sci_dirs]
        if not np.all(sci_dirs_exist):
            log_string = 'The following science directories do not exist:\n'
            for s in np.array(sci_dirs)[np.logical_not(sci_dirs_exist)]:
                log_string += f'{s}\n'
            raise PypeItError(log_string)

        # Find all the spec2d files:
        spec2d_files = np.concatenate([sorted(sci_dir.glob('spec2d*')) for sci_dir in sci_dirs]).tolist()

        if len(spec2d_files) == 0:
            raise PypeItError(f'No spec2d files.')

        if spec_name is None:
            with io.fits_open(spec2d_files[0]) as hdu:
                spec_name = hdu[0].header['PYP_SPEC']

        # Get the set of objects
        # TODO: Direct parsing of the filenames will be wrong if any of the
        # reduced files have dashes in them or if the objects have underscores.
        if pypeitFile is not None and 'target' in pypeitFile.data.keys():
            objects = np.unique([row['target'] for row in pypeitFile.data 
                                 if any(ft in row['frametype'] for ft in ['science','standard'])])
        else:
            objects = np.unique([f.name.split('-')[1].split('_')[0] for f in spec2d_files])

        if args.obj is not None:
            # Limit to the selected objects
            _objects = [o for o in objects if o in args.obj]
            # Check some were found
            if len(_objects) == 0:
                raise PypeItError('Unable to find relevant objects.  Unique objects are '
                           f'{objects.tolist()}; you requested {args.obj}.')
            objects = _objects

        # Match spec2d files to objects; remove any spaces in the object names
        object_spec2d_files = {}
        for obj in (o.replace(" ","") for o in objects):
            object_spec2d_files[obj] = [f for f in spec2d_files if obj.strip() in f.name]
            if len(object_spec2d_files[obj]) == 0:
                log.warning(f'No spec2d files found for target={obj}.')
                del object_spec2d_files[obj]

        # Limit to the selected slits, writing a separate coadd2d file for each
        # target and slit.  Spaces are removed from slit names in the spec2d
        # file names; see outputfiles.construct_basename.
        if args.slitname is not None:
            slit_spec2d_files = {}
            for obj, files in object_spec2d_files.items():
                for slit in (s.replace(' ', '') for s in args.slitname):
                    _files = [f for f in files if f.name.endswith(f'_slit{slit}.fits')]
                    if len(_files) == 0:
                        log.warning(f'No spec2d files found for target={obj} and slit={slit}.')
                        continue
                    slit_spec2d_files[f'{obj}_slit{slit}'] = _files
            object_spec2d_files = slit_spec2d_files

        # If not provided, the detector (or mosaic) of each slit is the one on
        # which it was reduced
        slit_det = {}
        if args.slitname is not None and args.det is None and args.only_slits is None:
            spectrograph = load_spectrograph(spec_name)
            slit_det = {obj: slit_detector(files, spectrograph)
                        for obj, files in object_spec2d_files.items()}

        # Check spec2d files exist for the selected objects
        if len(object_spec2d_files.keys()) == 0:
            raise PypeItError('Unable to match any spec2d files to objects'
                              + ('.' if args.slitname is None else ' and slits.'))

        # Add the paths to make sure they match the pypeit file.
        # NOTE: cfg does *not* need to include the spectrograph parameter in
        # rdx.  This is added by `CoAdd2D.default_par`.
        cfg = {} if args.clean_par or pypeitFile is None else dict(pypeitFile.config)
        if par is None:
            # This is only used to get the default offsets and weights (see below)
            par = load_spectrograph(spec_name).config_specific_par(spec2d_files[0])
        utils.add_sub_dict(cfg, 'rdx')
        cfg['rdx']['redux_path'] = par['rdx']['redux_path']
        cfg['rdx']['scidir'] = par['rdx']['scidir']
        cfg['rdx']['qadir'] = par['rdx']['qadir']
        utils.add_sub_dict(cfg, 'calibrations')
        cfg['calibrations']['calib_dir'] = par['calibrations']['calib_dir']
        utils.add_sub_dict(cfg, 'coadd2d')
        cfg['coadd2d']['offsets'] = par['coadd2d']['offsets'] \
                if args.offsets is None else args.offsets
        cfg['coadd2d']['weights'] = par['coadd2d']['weights'] \
                if args.weights is None else args.weights
        cfg['coadd2d']['spat_toler'] = par['coadd2d']['spat_toler'] \
                if args.spat_toler is None else args.spat_toler
        cfg['coadd2d']['spec_samp_fact'] = par['coadd2d']['spec_samp_fact'] \
                if args.spec_samp_fact is None else args.spec_samp_fact
        cfg['coadd2d']['spat_samp_fact'] = par['coadd2d']['spat_samp_fact'] \
                if args.spat_samp_fact is None else args.spat_samp_fact
        
        # TODO JFH Why are exclude_slits and only_slits set here when they are parameters in the parset?
        # Build the default parameters
        cfg = CoAdd2D.default_par(spec_name, inp_cfg=cfg, det=args.det, only_slits=args.only_slits,
                                  exclude_slits=args.exclude_slits)

        # Create a coadd2D file for each object
        for obj, files in object_spec2d_files.items():
            tbl = Table()
            tbl['filename'] = [f.name for f in files]
            ofile_name = f'{spec_name}_{obj}.coadd2d' if args.pypeit_file is None \
                else Path(args.pypeit_file).name.replace('.pypeit', f'_{obj}.coadd2d')
            ofile = str(Path(cfg['rdx']['redux_path']) / ofile_name)
            _cfg = cfg
            if obj in slit_det:
                _cfg = copy.deepcopy(cfg)
                _cfg['rdx']['detnum'] = [slit_det[obj]]
                log.info(f'{obj}: using detector {slit_det[obj]}, read from the spec2d files.')

            inputfiles.Coadd2DFile(config=_cfg, file_paths=[str(sc) for sc in sci_dirs],
                                   data_table=tbl).write(ofile)

