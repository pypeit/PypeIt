"""
Launch the PypeIt interactive quicklook viewer.

Opens Ginga with the QLView local plugin, which provides a self-contained
file browser, slit-overlay renderer, and one-click quicklook reduction
interface.  Configuration (initial raw/reduced paths, file filters, etc.) is
read from ``~/.pypeit/quicklook.cfg`` at startup, or from the file given with
``--config``.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""

from pypeit.scripts import scriptbase


class QLViewer(scriptbase.ScriptBase):

    @classmethod
    def get_parser(cls, width=None):
        parser = super().get_parser(
            description='Launch the PypeIt quicklook viewer (QLView) in Ginga.',
            width=width,
        )
        parser.add_argument(
            '--config', type=str, default=None,
            help='Config file to read instead of ~/.pypeit/quicklook.cfg.  "Save Default '
                 'Config" then writes to this file.'
        )
        return parser

    @classmethod
    def main(cls, args):
        """Launch Ginga and open the QLView plugin on the QuickLook channel."""
        from pathlib import Path

        from pypeit import PypeItError
        from pypeit.display.display import launch_qlview

        cls.init_log(args)
        config = None
        if args.config is not None:
            # Check the file before Ginga is started
            config = Path(args.config).expanduser().absolute()
            if not config.is_file():
                raise PypeItError(f'Config file not found: {config}')
        launch_qlview(config=config)
