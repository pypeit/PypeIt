"""
Copy the data files hosted on GitHub from the source tree to the PypeIt cache.

Many of the files in ``pypeit/data`` are not included in the package, and are
downloaded from GitHub when they are needed.  Each CI job tests an installed
package with an empty cache, and downloading the files in all of the jobs at once
often fails.  The source tree of the job has the same files, so use those instead.

This runs in the ``tox`` environments (see ``tox.ini``), and does nothing outside
of CI, to not fill the developer's cache.

Usage: python cache_repo_data.py <source tree>
"""
import os
from pathlib import Path
import sys

from pypeit import dataPaths
from pypeit.pkg import cache


def main():
    """
    Copy the files.
    """
    if 'CI' not in os.environ:
        print('Not running in CI; the data files are not added to the cache.')
        return

    nfiles = 0
    for name, meta in dataPaths.github_paths().items():
        root = Path(sys.argv[1]) / 'pypeit' / 'data' / meta['path']
        installed = getattr(dataPaths, name).path
        for file in sorted(root.rglob('*')):
            relative = file.relative_to(root)
            # Files that are included in the package are never downloaded
            if not file.is_file() or (installed / relative).is_file():
                continue
            cache.write_file_to_cache(str(file), relative.as_posix(), meta['path'])
            nfiles += 1
    print(f'Added {nfiles} data files to the PypeIt cache.')


if __name__ == '__main__':
    main()
