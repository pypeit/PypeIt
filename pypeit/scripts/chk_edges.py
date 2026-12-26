"""
This script displays the trace image and the edge traces in the PypeIt viewer.

The data are read and displayed inside the PypeIt viewer by the
``PypeItRemote`` plugin; see :mod:`pypeit.display.remote`.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""

from pypeit.scripts import scriptbase


class ChkEdges(scriptbase.PypeItDisplayScript):

    @classmethod
    def get_parser(cls, width=None):
        parser = super().get_parser(description='Display trace image and edge traces',
                                    width=width)

        parser.add_argument('trace_file', type=str, default=None,
                            help='PypeIt Edges file [e.g. Edges_A_0_DET01.fits.gz]')
        parser.add_argument('--slits_file', type=str, default=None,
                            help='PypeIt Slits file [e.g. Slits_A_1_01.fits]. If this file does '
                                 'not exist or is not provided, PypeIt will attempt to read the '
                                 'default file name (in the calibration directory recorded in '
                                 'the Edges file, or else in the directory of the Edges file).')
        parser.add_argument('--try_old', default=False, action='store_true',
                            help='Attempt to load old datamodel versions.  A crash may ensue..')
        return parser

    @classmethod
    def main(cls, args):

        from pypeit.display import remote

        # Initialize the log
        cls.init_log(args)

        # Read and show the edges in the PypeIt viewer
        remote.send_command(
            'chk_edges', args, path_args=['trace_file', 'slits_file'], replace=args.clear,
            timeout=args.timeout, port=args.port
        )
