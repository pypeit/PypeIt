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
                        'to start one by hand, e.g. with a different port.',
            width=width
        )
        parser.add_argument(
            '--port', type=int, default=None,
            help='Local port on which the viewer accepts displays from the PypeIt scripts.  '
                 'If not provided, use the PYPEIT_GINGA_PORT environment variable, or 9919 if '
                 'it is not defined.  The scripts use the same environment variable to find '
                 'the viewer.'
        )
        parser.add_argument(
            '--background', default=False, action='store_true',
            help='Start the viewer in a separate process and return immediately.'
        )
        return parser

    @classmethod
    def main(cls, args):
        from pypeit import log
        from pypeit.display import remote

        # Initialize the log
        cls.init_log(args)

        port = remote.get_port() if args.port is None else args.port
        if args.background:
            reply = remote.ping(port=port)
            if reply is not None:
                log.info(f'A PypeIt viewer (process {reply.get("pid")}) is already running on '
                         f'port {port}.')
                return
            reply = remote.connect(port=port)
            log.info(f'Started the PypeIt viewer (process {reply.get("pid")}) on port {port}.')
            return

        from pypeit.display import viewer
        viewer.run_server(port=port)
