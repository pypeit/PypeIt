"""
IRSensFunc must pass ``hydrogen_mask_wid`` on to ``telluric.sensfunc_telluric``.

Before this fix the IR algorithm passed ``mask_hydrogen_lines`` but not the width, so every IR
sensitivity function masked +-10 A around the hydrogen lines whatever the parameter said.
"""
import pytest

from pypeit import sensfunc
from pypeit.core import telluric
from pypeit.par.pypeitpar import SensFuncPar


class _Captured(Exception):
    pass


@pytest.mark.parametrize('width', [10.0, 30.0])
def test_ir_sensfunc_passes_hydrogen_mask_wid(monkeypatch, width):
    def fake_sensfunc_telluric(*args, **kwargs):
        raise _Captured(kwargs)

    monkeypatch.setattr(telluric, 'sensfunc_telluric', fake_sensfunc_telluric)

    # Bypass the constructor (it reads a spec1d file); set only what compute_zeropoint uses
    sf = object.__new__(sensfunc.IRSensFunc)
    sf.par = SensFuncPar.from_dict({'algorithm': 'IR', 'hydrogen_mask_wid': width})
    sf.wave_cnts = sf.counts = sf.counts_ivar = sf.counts_mask = None
    sf.meta_spec = {'EXPTIME': 1.0, 'AIRMASS': 1.0, 'ECH_ORDERS': None}
    sf.std_spec = None
    sf.log10_blaze_function = None
    sf.debug = False

    with pytest.raises(_Captured) as exc:
        sf.compute_zeropoint()
    kwargs = exc.value.args[0]
    assert kwargs['hydrogen_mask_wid'] == width
    assert kwargs['mask_hydrogen_lines'] == sf.par['mask_hydrogen_lines']
