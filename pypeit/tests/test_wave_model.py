"""
Module to run tests on pypeit.core.wave_model
"""

import numpy as np
import pytest

from pypeit.core import wave_model

# Nine header lines, the 'features' line, then one row per feature
# (pixel, fitted wavelength, user wavelength, ...), as written by IRAF identify.
IRAF_HEADER = '\n' * 9


def write_iraf_file(path, features_line):
    path.write_text(IRAF_HEADER + features_line
                    + '100.0 5000.0 5000.1 4 1 1\n'
                    + '200.0 6000.0 6000.1 4 1 1\n')


def test_iraf_datareader_dir_without_trailing_slash(tmp_path):
    write_iraf_file(tmp_path / 'idarc', '\tfeatures\t2\n')
    pixel, line_id = wave_model.iraf_datareader(str(tmp_path), 'idarc')
    assert np.allclose(pixel, [99., 199.])
    assert np.allclose(line_id, [5000.1, 6000.1])


def test_iraf_datareader_features_separated_by_spaces(tmp_path):
    write_iraf_file(tmp_path / 'idarc', '  features  2\n')
    pixel, line_id = wave_model.iraf_datareader(str(tmp_path), 'idarc')
    assert np.allclose(pixel, [99., 199.])


def test_iraf_datareader_missing_features_line(tmp_path):
    write_iraf_file(tmp_path / 'idarc', '\n')
    with pytest.raises(ValueError, match='features'):
        wave_model.iraf_datareader(str(tmp_path), 'idarc')
