"""
Launch the PypeIt interactive quicklook viewer.

Opens Ginga with the QLView local plugin, which provides a self-contained
file browser, slit-overlay renderer, and one-click quicklook reduction
interface.  Configuration (initial raw/reduced paths, instrument,
reduction backend, etc.) is read from ``~/.pypeit/quicklook.cfg`` at startup.

The quicklook viewer always opens its own ginga window, in a separate process,
and the script returns immediately.  Unlike the PypeIt viewer (see
``pypeit_ginga``), this window does not serve the PypeIt display scripts.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""

from pypeit.scripts import scriptbase


class QLViewer(scriptbase.ScriptBase):

    @classmethod
    def get_parser(cls, width=None):
        parser = super().get_parser(
            description='Open the PypeIt quicklook viewer (QLView) in a new window of its own, '
                        'and return.  The window is not used by the other PypeIt display '
                        'scripts, which use the PypeIt viewer (see pypeit_ginga).',
            width=width,
        )
        return parser

    @classmethod
    def main(cls, args):
        """Start the quicklook viewer in a separate process and return."""
        import subprocess
        import sys

        from pypeit import log

        cls.init_log(args)
        # The viewer keeps running after this script returns; its output goes
        # to the terminal of this script
        subprocess.Popen(
            [sys.executable, '-c',
             'from pypeit.scripts.qlview import QLViewer; QLViewer.run_viewer()'],
            start_new_session=True
        )
        log.info('Started the PypeIt quicklook viewer in a separate process.')

    @staticmethod
    def run_viewer():
        """
        Open a viewer with QLView in this process and run it until its window
        is closed.

        This is run by :meth:`main` in a separate process.
        """
        from pypeit.display import display
        from pypeit.display import viewer

        viewer.run_window(display.launch_qlview, title='PypeIt QuickLook')
