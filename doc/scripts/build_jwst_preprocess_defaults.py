"""
Construct an rst file with the JWST pipeline step parameters set by
``pypeit_preprocess_jwst``, in the JSON format of its configuration files.
"""
from importlib import resources
import json
import textwrap

from pypeit import jwst_preprocess


def write_jwst_preprocess_defaults(ofile):
    """
    Write the default JWST pipeline step parameters set by
    ``pypeit_preprocess_jwst`` (see
    :func:`~pypeit.jwst_preprocess.default_det1_params` and
    :func:`~pypeit.jwst_preprocess.default_spec2_params`), as the JSON files
    written by its ``--save_config`` option.

    Args:
        ofile (`Path`_):
            Output rst file.
    """
    lines = []
    for fname, params in [
        ('det1_config.json', jwst_preprocess.default_det1_params()),
        ('spec2_config.json', jwst_preprocess.default_spec2_params())
    ]:
        lines += [
            f'``{fname}``:', '', '.. code-block:: json', '',
            textwrap.indent(json.dumps(params, indent=4), '    '), ''
        ]
    ofile.write_text('\n'.join(lines))
    print(f'Wrote: {ofile}')


def main():
    output_root = resources.files('pypeit').parent / 'doc' / 'include'
    if not output_root.is_dir():
        raise NotADirectoryError(f'{output_root} does not exist!')
    write_jwst_preprocess_defaults(output_root / 'jwst_preprocess_defaults.rst')


if __name__ == '__main__':
    main()
