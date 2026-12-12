"""Year-by-year capacity and resistance projection for a lithium-ion battery.

Calendar ageing follows a square-root-of-time law with Arrhenius temperature dependence
and a state-of-charge factor. It is accumulated state-based (q^2 grows by k^2 * dt), so a
change of temperature or SoC part-way through life is handled correctly. Cycle ageing is
linear in equivalent full cycles with its own Arrhenius term. Resistance grows with both.
"""
from dataclasses import dataclass
import numpy as np

R_GAS = 8.314
T_REF = 298.15


@dataclass
class AgeingModel:
    a_cal: float = 1.4e-3      # calendar loss coefficient (fraction / sqrt(day)) at 25 C, 100 % SoC
    ea_cal: float = 55_000.0   # J/mol
    soc_floor: float = 0.45    # SoC factor = soc_floor + (1 - soc_floor) * SoC
    b_cyc: float = 2.6e-5      # cycle loss per equivalent full cycle at 25 C
    ea_cyc: float = 25_000.0   # J/mol
    kr_cal: float = 1.5        # resistance growth per unit calendar loss
    kr_cyc: float = 3.0        # resistance growth per unit cycle loss

    def arrhenius(self, ea, temp_c):
        return np.exp(-ea / R_GAS * (1.0 / (temp_c + 273.15) - 1.0 / T_REF))

    def k_cal(self, temp_c, soc):
        return self.a_cal * self.arrhenius(self.ea_cal, temp_c) * (
            self.soc_floor + (1 - self.soc_floor) * soc)


def project(model, monthly_temp_c, mean_soc, efc_per_day, years=10, q_cal0=0.0, q_cyc0=0.0):
    """Return a table of yearly values: capacity fraction, q_cal, q_cyc, resistance factor."""
    q_cal, q_cyc = q_cal0, q_cyc0
    days = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    rows = [(0, 1 - q_cal - q_cyc, q_cal, q_cyc, 1 + model.kr_cal * q_cal + model.kr_cyc * q_cyc)]
    for year in range(1, years + 1):
        for m in range(12):
            k = model.k_cal(monthly_temp_c[m], mean_soc)
            q_cal = np.sqrt(q_cal ** 2 + k ** 2 * days[m])
            q_cyc += model.b_cyc * model.arrhenius(model.ea_cyc, monthly_temp_c[m]) * efc_per_day * days[m]
        rows.append((year, 1 - q_cal - q_cyc, q_cal, q_cyc,
                     1 + model.kr_cal * q_cal + model.kr_cyc * q_cyc))
    return np.array(rows)


if __name__ == "__main__":
    import os
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs("figures", exist_ok=True)
    model = AgeingModel()
    climates = {
        "cool cabinet (12-24 C)": [12, 12, 14, 16, 19, 22, 24, 24, 21, 17, 14, 12],
        "warm cabinet (20-34 C)": [20, 20, 22, 26, 30, 33, 34, 34, 31, 26, 22, 20],
    }
    fig, ax = plt.subplots(figsize=(7, 4))
    for name, temps in climates.items():
        tab = project(model, temps, mean_soc=0.85, efc_per_day=0.5)
        print(f"{name}: capacity after 10 years {100 * tab[-1, 1]:.1f} %, "
              f"resistance factor {tab[-1, 4]:.2f}")
        ax.plot(tab[:, 0], 100 * tab[:, 1], marker="o", label=name)
    ax.set_xlabel("year")
    ax.set_ylabel("capacity (% of initial)")
    ax.set_title("Projected capacity, 85 % mean SoC, 0.5 cycles per day")
    ax.legend()
    fig.tight_layout()
    fig.savefig("figures/capacity_projection.png", dpi=130)
