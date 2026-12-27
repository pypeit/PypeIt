"""
This script displays the alignment image and the alignment traces in the
PypeIt viewer.

The file is read and displayed inside the PypeIt viewer by the ``PypeItRemote``
plugin; see :mod:`pypeit.display.remote`.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""

from pypeit.scripts import scriptbase


class ChkAlignments(scriptbase.PypeItDisplayScript):

    @classmethod
    def get_parser(cls, width=None):
        parser = super().get_parser(description='Display Alignment image and the trace data',
                                    width=width)

        parser.add_argument('file', type=str, default = None,
                            help='PypeIt Alignment file [e.g. Alignment_A_1_DET01.fits]')
        parser.add_argument('--chname', default='Alignments', type=str,
                            help='Name of the channel (tab) of the PypeIt viewer with the image')
        parser.add_argument('--try_old', default=False, action='store_true',
                            help='Attempt to load old datamodel versions.  A crash may ensue..')
        return parser

    @classmethod
    def main(cls, args):
        from pypeit.display import remote

        # Initialize the log
        cls.init_log(args)

        # The PypeIt viewer reads and shows the alignment file
        remote.send_command(
            'chk_alignments', args, path_args=['file'], replace=args.clear, timeout=args.timeout,
            port=args.port
        )
