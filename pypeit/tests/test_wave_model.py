"""
Module to run tests on pypeit.core.wave_model
"""

import numpy as np
import pytest

from pypeit import PypeItError
from pypeit.core import wave_model

# Nine header lines, the 'features' line, then one row per feature
# (pixel, fitted wavelength, user wavelength, ...), as written by IRAF identify.
IRAF_HEADER = '\n' * 9


def write_iraf_file(path, features_line):
    path.write_text(
        IRAF_HEADER + features_line + '100.0 5000.0 5000.1 4 1 1\n'
        + '200.0 6000.0 6000.1 4 1 1\n'
    )


def test_iraf_datareader_dir_without_trailing_slash(tmp_path):
    write_iraf_file(tmp_path / 'idarc', '\tfeatures\t2\n')
    pixel, line_id = wave_model.iraf_datareader(str(tmp_path), 'idarc')
    assert np.allclose(pixel, [99., 199.]), \
        'Pixels should be read from column 1 and shifted from 1-based to 0-based'
    assert np.allclose(line_id, [5000.1, 6000.1]), \
        'Line IDs should be the user wavelengths in column 3'


def test_iraf_datareader_features_separated_by_spaces(tmp_path):
    write_iraf_file(tmp_path / 'idarc', '  features  2\n')
    pixel, line_id = wave_model.iraf_datareader(str(tmp_path), 'idarc')
    assert np.allclose(pixel, [99., 199.]), \
        "A 'features' line separated by spaces should be read like one separated by a tab"


def test_iraf_datareader_missing_features_line(tmp_path):
    write_iraf_file(tmp_path / 'idarc', '\n')
    with pytest.raises(PypeItError, match='features'):
        wave_model.iraf_datareader(str(tmp_path), 'idarc')
