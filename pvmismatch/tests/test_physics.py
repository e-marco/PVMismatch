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


def test_measured_temperature_and_resistance():
    cold = MeasuredCell(Tcell=273.15, beta_Voc=-0.003)
    assert cold.Voc == pytest.approx(cold.VocSTC * 1.075)
    assert np.all(np.diff(cold.Icell.ravel()) <= 0)
    shaded = MeasuredCell(Ee=0.25, internal_series_resistance=0.002)
    reference = MeasuredCell(Ee=0.25, internal_series_resistance=0.)
    assert shaded.Pcell.max() > reference.Pcell.max()
    dim = MeasuredCell(Ee=0.001)
    assert dim.Vcell.min() > dim.VRBD - 0.1


@pytest.mark.parametrize("bridge", [1, 2])
def test_uniform_partial_tie_preserves_all_columns(bridge):
    layout = pvmodule.crosstied_cellpos_pat([4], 4, partial=True)
    layout[0][0][bridge]["crosstie"] = True
    module = PVmodule(cell_pos=layout)
    system = PVsystem(numberStrs=1, numberMods=1, pvmods=module)
    cell = module.pvcells[0]
    assert system.Voc_str[0] == pytest.approx(4 * cell.Voc, rel=1e-4)
    assert system.Isc == pytest.approx(4 * cell.Isc, rel=1e-4)
    assert system.Pmp == pytest.approx(16 * cell.Pcell.max(), rel=1e-4)


def test_reverse_breakdown_round_trip():
    cell = PVcell(Ee=0.2)
    voltage = cell.calcVcell(5.6)
    assert voltage == pytest.approx(-5.365, abs=0.001)
    assert cell.calcIcell(voltage) == pytest.approx(5.6)


@pytest.mark.parametrize("measured", [False, True])
def test_dark_system(measured):
    system = PVsystem(numberStrs=1, numberMods=1, from_iv_data=measured)
    system.setSuns({0: {0: {"cells": [0], "Ee": 0.}}})
    assert system.Pmp >= system.Psys.max() > 0
    system.setSuns(0.)
    assert system.Pmp == system.Vmp == system.Imp == 0
    assert np.isnan(system.eff) and np.isnan(system.FF)


def test_fitted_equations_match_hot_cell():
    from pvmismatch.contrib.gen_coeffs import residual_two_diode
    cell = PVcell(Tcell=323.15)
    x = np.array([np.log(cell.Isat1_T0), np.log(cell.Isat2_T0),
                  np.sqrt(cell.Rs), np.sqrt(cell.Rsh)])
    residual, jac = residual_two_diode(x, cell.Isc, cell.Voc, 5., 0.5, 50.)
    assert abs(residual[0]) < 1e-8
    assert jac[0, 2] > 0  # Rs affects the inferred photocurrent


def test_update_rebuilds_nested_curves():
    module = PVmodule()
    system = PVsystem(numberStrs=1, numberMods=1, pvmods=module)
    module.setSuns(0.5)
    system.update()
    assert system.Pmp == pytest.approx(module.Pmod.max(), rel=1e-4)
    cell = module.pvcells[0]
    old = cell.VocSTC
    cell.Isat1_T0 *= 2
    assert cell.VocSTC < old


def test_bypass_requires_a_diode_at_its_trigger_voltage():
    module = PVmodule(Vbypass=[None, -0.5, -0.5])
    # A slightly negative voltage alone does not indicate conduction.
    current = np.interp(-0.1, module.Vsubstr[1], module.Isubstr[1])
    assert not any(module.bypassed_substrings(current))
    assert module.bypassed_substrings(8.) == [False, True, True]
    assert all(PVmodule(Vbypass=[-0.5]).bypassed_substrings(8.))


@pytest.mark.parametrize("suns", [0.001, 0.1, 0.5, 1.])
def test_translated_sweep_is_invertible(suns):
    cell = MeasuredCell(Ee=suns)
    assert np.all(np.diff(cell.Vcell.ravel()) > 0)
    assert np.all(np.diff(cell.Icell.ravel()) <= 0)
    voc = np.interp(0., cell.Icell[::-1, 0], cell.Vcell[::-1, 0])
    assert voc == pytest.approx(cell.Voc, abs=1e-4)


def test_reverse_sweep_ends_at_terminal_breakdown():
    cell = PVcell()
    assert cell.Vcell[0, 0] == pytest.approx(cell.VRBD)
    assert cell.Icell[0, 0] == pytest.approx(cell.calcIcell(cell.VRBD))
    assert np.isfinite(PVcell(Rs=0.).Icell).all()
