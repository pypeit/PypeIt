"""
This script displays the Tiltimg image with the traced and fitted arc-line
tilts in the PypeIt viewer.

The data are read and displayed inside the PypeIt viewer by the
``PypeItRemote`` plugin; see :mod:`pypeit.display.remote`.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""

from pypeit.scripts import scriptbase


class ChkTilts(scriptbase.PypeItDisplayScript):

    @classmethod
    def get_parser(cls, width=None):
        parser = super().get_parser(description='Display Tiltimg image and 2D fitted tilts in Ginga '
                                                'viewer. Tiltimg file must be in the same '
                                                'directory as Tilts.',
                                    width=width)

        parser.add_argument('file', type=str, default=None,
                            help='PypeIt Tilts file [e.g. Tilt_A_1_01.fits]')
        parser.add_argument('--show_traces', default=False, action='store_true',
                            help='Show the traced tilts. This slows down the plotting. If not set, '
                                 'only the fitted, masked and rejected in the fit tilts are shown.')
        parser.add_argument('--try_old', default=False, action='store_true',
                            help='Attempt to load old datamodel versions.  A crash may ensue..')
        return parser

    @classmethod
    def main(cls, args):
        from pypeit.display import remote

        # Initialize the log
        cls.init_log(args)

        # Read and show the tilts in the PypeIt viewer
        remote.send_command(
            'chk_tilts', args, path_args=['file'], replace=args.clear, timeout=args.timeout,
            port=args.port
        )
