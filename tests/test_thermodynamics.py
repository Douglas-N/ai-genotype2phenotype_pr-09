from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.model_thermodynamics import (
    unfolded_fraction,
    chemical_unfolding,
    pressure_unfolding
)

ROOT = Path(__file__).resolve().parents[1]


def test_thermodynamic_equilibrium():
    assert unfolded_fraction(0) == pytest.approx(0.5)


def test_free_energy_dependence():
    values = unfolded_fraction(np.array([-5, 0, 5]))

    assert np.all(np.diff(values) < 0)
    assert np.all((values >= 0) & (values <= 1))


def test_chemical_unfolding_midpoint():
    assert chemical_unfolding(
        1.03, 4.60, 1.03
    ) == pytest.approx(0.5)


def test_chemical_unfolding_monotonicity():
    values = chemical_unfolding(
        np.linspace(0, 3, 100), 4.60, 1.03
    )

    assert np.all(np.diff(values) >= 0)


def test_pressure_unfolding_midpoint():
    values = pressure_unfolding(
        2.98857, 4.60, -64.4
    )

    assert values == pytest.approx(0.5, abs=1e-4)


def test_kinetic_mass_conservation():
    df = pd.read_csv(
        ROOT / "results/conformational_kinetics.csv"
    )

    assert (
        df["max_mass_balance_error"] < 1e-8
    ).all()


def test_kinetic_half_times():
    df = pd.read_csv(
        ROOT / "results/conformational_kinetics.csv"
    )

    times = df["simulated_t50_min"].to_numpy()

    assert np.all(times > 0)
    assert np.all(np.diff(times) < 0)
