"""
Wrapper for 1D spectrum viewer in ginga.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from IPython import embed

from pypeit.scripts import scriptbase


class Show1DSpec(scriptbase.ScriptBase):

    @classmethod
    def get_parser(cls, width=None):
        parser = super().get_parser(description='Show a 1D spectrum', width=width)
        parser.add_argument(
            'file', type=str,
            help='PypeIt spec1d file, or a file with a single spectrum (OneSpec), e.g. from '
                 'pypeit_coadd_1dspec.  For OneSpec files, the extension, object, and '
                 'extraction options are ignored.'
        )
        parser.add_argument(
            '--list', default=False, action='store_true',
            help='Instead of plotting any spectra, simply list the extensions with spectra'
        )
        grp = parser.add_mutually_exclusive_group()
        grp.add_argument(
            '--exten', type=int, default=1, help='Number of the extension to plot'
        )
        grp.add_argument(
            '--obj', type=str, help='Extension (object) name to plot, e.g. SPAT0424-SLIT0000-DET01'
        )
        parser.add_argument(
            '--extract', type=str, default='OPT', choices=['BOX', 'OPT'],
            help='Method used to extract the spectrum'
        )
        parser.add_argument(
            '--flux', default=False, action='store_true',
            help='Show the flux-calibrated spectrum (if available)'
        )
        parser.add_argument(
            '-m', '--unmasked', dest='masked', default=True, action='store_false',
            help='Only show the unmasked data.'
        )
        parser.add_argument(
            '--chname', type=str, default=None,
            help='Name of the ginga channel (tab).  By default, the name of the file is used, '
                 'and showing the same file again reuses its channel.'
        )
        parser.add_argument(
            '--no_clear', dest='clear', default=True, action='store_false',
            help='Do *not* clear all existing channels of the PypeIt viewer; the spectrum is '
                 'shown in a new channel, in addition to what the viewer already shows.'
        )
        scriptbase.add_ginga_timeout_argument(parser)
#        parser.add_argument('--jdaviz', default=False, action='store_true',
#                            help='Open the spectrum in jdaviz (requires specutils and jdaviz '
#                                 'to be installed)')
        return parser

    @classmethod
    def main(cls, args):
        """
        Show the spectrum in the PypeIt viewer, or list the spectra in the file.
        """
        from pathlib import Path

        from pypeit import PypeItError
        from pypeit import specobjs
        from pypeit import onespec

        # Initialize the log
        cls.init_log(args)

        if not Path(args.file).is_file():
            raise PypeItError(f'{args.file} does not exist!')

        # A single spectrum (e.g., from pypeit_coadd_1dspec)?
        if onespec.is_onespec_file(args.file):
            if args.list:
                spec = onespec.OneSpec.from_file(args.file, chk_version=False)
                print(f'{args.file} contains a single spectrum (OneSpec): '
                      f'extraction={spec.ext_mode}, fluxed={spec.fluxed}, npix={spec.npix}')
                return
            cls.show(args)
            return

        if not args.list:
            cls.show(args)
            return

        # List only
        sobjs = specobjs.SpecObjs.from_fitsfile(args.file, chk_version=False)
        print("Showing object names for input file...")
        for ii in range(len(sobjs)):
            line = "EXT{:07d} = {}".format(ii + 1, sobjs[ii].NAME)
            if sobjs[ii].RA is not None:
                line += " {:0.5f} {:0.5f} {:s}".format(
                    sobjs[ii].RA,
                    sobjs[ii].DEC,
                    sobjs[ii].MASKDEF_OBJNAME)
            if sobjs[ii].MASKDEF_EXTRACT is not None and sobjs[ii].MASKDEF_EXTRACT is True:
                line += " maskdef_extract"
            if sobjs[ii].hand_extract_flag is True:
                line += " manual_extract"
            #
            print(line)
        return

        # TODO: Keep this for now, assuming jdaviz ever allows users to
        # instantiate from within a python script.
#        if args.jdaviz:
#            from pypeit.specutils import Spectrum1D, SpectrumList
#            if Spectrum1D is None:
#                raise PypeItError('specutils package must be installed.')
#            try:
#                from jdaviz import Specviz
#            except ModuleNotFoundError:
#                raise PypeItError('jdaviz package must be installed.')
#
#            # First try reading it as a list
#            try:
#                spec = SpectrumList.read(args.file, extract=args.extract, fluxed=args.flux)
#            except:
#                pass
#            else:
#                specviz = Specviz()
#                specviz.load_spectrum(spec)
#                specviz.show()
#                return
#
#            # Maybe it's a OneSpec?
#            try:
#                # TODO: add "grid" as a command-line argument
#                spec = Spectrum1D.read(args.file)
#            except:
#                pass
#            else:
#                specviz = Specviz()
#                specviz.load_spectrum(spec)
#                specviz.show()
#                return
#
#            # If we get here, the file couldn't be parsed
#            raise PypeItError(f'Could not parse input file: {args.file}')


    @classmethod
    def show(cls, args):
        """
        Show the spectrum in the PypeIt viewer.

        Parameters
        ----------
        args : `argparse.Namespace`_
            The parsed command-line arguments.
        """
        from pypeit.display import remote
        remote.send_command('show_1dspec', args, path_args=['file'], replace=args.clear,
                            timeout=args.timeout)
