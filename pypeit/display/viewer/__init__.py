"""
The PypeIt viewer.

The modules in this package are only meant to be imported by the process that
runs the viewer.  They import ginga's GUI modules, which requires ginga to have
chosen its Qt toolkit; importing this package makes ginga choose it, if it has
not done so already.

The scripts and the reduction code use :mod:`pypeit.display.remote` and
:mod:`pypeit.display.display` instead, which do not import this package.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from ginga import toolkit

if toolkit.toolkit == 'choose':
    toolkit.choose()
