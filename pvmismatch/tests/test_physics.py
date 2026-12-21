"""Numerical and circuit invariants for mismatch calculations."""
import numpy as np
import pytest

from pvmismatch import PVcell, PVmodule, PVsystem, pvmodule
from pvmismatch.pvmismatch_lib.pvcell_from_data import PVcell as MeasuredCell


def test_measured_sweep_order():
    cell = MeasuredCell()
    reverse = MeasuredCell(cell.Voltages[::-1], cell.Currents[::-1])
    np.testing.assert_allclose(reverse.Pcell, cell.Pcell)
    with pytest.raises(ValueError):
        MeasuredCell([0, 0, 1], [2, 1, 0])
