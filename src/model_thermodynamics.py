from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.integrate import solve_ivp

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = 0.001987204
T = 298.0

# kbar * mL/mol converted to kcal/mol
PV_CONVERSION = 100.0 / 4184.0

SOURCE = "10.1074/jbc.RA118.003285"


def unfolded_fraction(delta_g, temperature=T):
    return expit(
        -np.asarray(delta_g) / (R * temperature)
    )


def chemical_unfolding(concentration, dg0, midpoint):
    m = dg0 / midpoint
    dg = dg0 - m * np.asarray(concentration)
    return unfolded_fraction(dg)


def pressure_unfolding(pressure, dg0, delta_v):
    dg = (
        dg0
        + np.asarray(pressure)
        * delta_v
        * PV_CONVERSION
    )
    return unfolded_fraction(dg)


def sequential_kinetics(time, k1, k2):

    def equations(t, state):
        n, intermediate, final = state

        return [
            -k1 * n,
            k1 * n - k2 * intermediate,
            k2 * intermediate
        ]

    solution = solve_ivp(
        equations,
        (float(time[0]), float(time[-1])),
        [1.0, 0.0, 0.0],
        t_eval=time,
        rtol=1e-9,
        atol=1e-11
    )

    if not solution.success:
        raise RuntimeError(solution.message)

    return solution.y


def main():

    Path("results").mkdir(exist_ok=True)
    Path("figures").mkdir(exist_ok=True)

    # Table 1: chemical unfolding parameters
    constructs = {
        "p53C": (4.60, 1.03),
        "p53C_QM": (5.95, 1.49),
        "p63C": (7.00, 1.88),
        "p73C": (2.40, 0.92)
    }

    # Table 2: signed unfolding volume changes
    # Zero GuHCl; extrapolated reported magnitudes
    volumes = {
        "p53C": -64.4,
        "p53C_QM": -61.2
    }

    chemical_grid = np.linspace(0, 3.5, 400)
    pressure_grid = np.linspace(0, 4.0, 400)

    rows = []

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    for name, (dg0, g50) in constructs.items():

        fraction = chemical_unfolding(
            chemical_grid, dg0, g50
        )

        axes[0].plot(
            chemical_grid, fraction, label=name
        )

        row = {
            "construct": name,
            "delta_g0_kcal_mol": dg0,
            "chemical_midpoint_M": g50,
            "unfolded_fraction_zero_denaturant":
                float(unfolded_fraction(dg0)),
            "derived_m_kcal_mol_M": dg0 / g50
        }

        if name in volumes:
            dv = volumes[name]

            pressure_fraction = pressure_unfolding(
                pressure_grid, dg0, dv
            )

            axes[1].plot(
                pressure_grid,
                pressure_fraction,
                label=name
            )

            row["delta_v_ml_mol"] = dv
            row["predicted_pressure_midpoint_kbar"] = (
                -dg0 / (dv * PV_CONVERSION)
            )

        rows.append(row)

    axes[0].set_xlabel("GuHCl concentration (M)")
    axes[0].set_ylabel("Apparent unfolded fraction")
    axes[0].set_title("Chemical unfolding")
    axes[0].legend()

    axes[1].set_xlabel("Pressure increment (kbar)")
    axes[1].set_ylabel("Apparent unfolded fraction")
    axes[1].set_title("Pressure-unfolding approximation")
    axes[1].legend()

    fig.tight_layout()
    fig.savefig(
        "figures/thermodynamic_unfolding.png",
        dpi=250
    )
    plt.close(fig)

    thermo = pd.DataFrame(rows)
    thermo["source_doi"] = SOURCE

    thermo.to_csv(
        "results/thermodynamic_parameters.csv",
        index=False
    )

    print("\n--- THERMODYNAMIC MODEL ---")
    print(thermo.round(5).to_string(index=False))

    # Table 3: apparent kinetic rate constants
    rates = {
        "0 M": (0.025, 0.35),
        "0.5 M": (0.033, 0.72),
        "0.8 M": (0.25, 2.22)
    }

    time = np.linspace(0, 180, 1000)
    kinetics_rows = []

    fig, axes = plt.subplots(1, 3, figsize=(13, 4))

    for ax, (condition, (k1, k2)) in zip(
        axes, rates.items()
    ):

        n, intermediate, final = sequential_kinetics(
            time, k1, k2
        )

        t50 = np.interp(0.5, final, time)

        kinetics_rows.append({
            "GuHCl": condition,
            "k1_min_inverse": k1,
            "k2_min_inverse": k2,
            "simulated_t50_min": t50,
            "max_mass_balance_error":
                np.max(np.abs(n + intermediate + final - 1))
        })

        ax.plot(time, n, label="Initial")
        ax.plot(time, intermediate, label="Intermediate")
        ax.plot(time, final, label="Final")

        ax.set_title(condition)
        ax.set_xlabel("Time (min)")
        ax.set_ylabel("Fraction")
        ax.legend()

    fig.tight_layout()
    fig.savefig(
        "figures/conformational_kinetics.png",
        dpi=250
    )
    plt.close(fig)

    kinetics = pd.DataFrame(kinetics_rows)
    kinetics["source_doi"] = SOURCE

    kinetics.to_csv(
        "results/conformational_kinetics.csv",
        index=False
    )

    print("\n--- KINETIC MODEL ---")
    print(kinetics.to_string(index=False))

    print("\nThermodynamic modeling completed.")


if __name__ == "__main__":
    main()
