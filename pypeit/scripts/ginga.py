"""
Start the PypeIt viewer, a ginga viewer that shows the displays of the PypeIt
scripts.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from pypeit.scripts import scriptbase


class PypeItGinga(scriptbase.ScriptBase):

    @classmethod
    def get_parser(cls, width=None):
        parser = super().get_parser(
            description='Start the PypeIt viewer: a ginga viewer that shows the displays of the '
                        'PypeIt scripts (e.g., pypeit_show_2dspec, pypeit_chk_edges) and the '
                        'debugging displays of the reduction, until its window is closed.  The '
                        'scripts start a viewer themselves if none is running; use this script '
                        'to start one by hand, e.g. to open another one with a different port.',
            width=width
        )
        parser.add_argument(
            '--port', type=int, default=None,
            help='Local port on which the viewer accepts displays from the PypeIt scripts, '
                 'preferably between 9919 and 9928.  Only needed to open more than one viewer; '
                 'use the same --port in the display scripts to show their data in this viewer.  '
                 'If not provided, use the first of these ports that is free.'
        )
        return parser

    @classmethod
    def main(cls, args):
        from pypeit.display import viewer

        # Initialize the log
        cls.init_log(args)

        viewer.run_server(port=args.port)
