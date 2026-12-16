"""
Launch the PypeIt interactive quicklook viewer.

Opens Ginga with the QLView local plugin, which provides a self-contained
file browser, slit-overlay renderer, and one-click quicklook reduction
interface.  Configuration (initial raw/reduced paths, instrument,
reduction backend, etc.) is read from ``~/.pypeit/quicklook.cfg`` at startup.

The quicklook viewer always opens its own ginga window, and the script runs
until this window is closed.  Unlike the PypeIt viewer (see ``pypeit_ginga``),
this window does not serve the PypeIt display scripts.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""

from pypeit.scripts import scriptbase


class QLViewer(scriptbase.ScriptBase):

    @classmethod
    def get_parser(cls, width=None):
        parser = super().get_parser(
            description='Open the PypeIt quicklook viewer (QLView) in a new window of its own.  '
                        'The window is not used by the other PypeIt display scripts, which use '
                        'the PypeIt viewer (see pypeit_ginga).',
            width=width,
        )
        return parser

    @classmethod
    def main(cls, args):
        """
        Open the quicklook viewer and run it until its window is closed.
        """
        from pypeit.display import display
        from pypeit.display import viewer

        cls.init_log(args)
        viewer.run_window(display.launch_qlview, title='PypeIt QuickLook')
