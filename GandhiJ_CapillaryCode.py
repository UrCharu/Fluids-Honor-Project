# Imports: dataclass for the input container, numpy for the math.
from dataclasses import dataclass

import numpy as np


# Holds the inputs for the capillary analysis, with a method that warns about invalid geometry or angles.
@dataclass
class CapillaryInputs:
    gamma: float = 0.070
    Do: float = 2.38e-3
    theta_air_deg: float = 70.0
    theta_leak_deg: float = 120.0

    def validate(self):
        if self.Do <= 0:
            raise ValueError("Do must be > 0 m.")
        if self.gamma <= 0:
            raise ValueError("gamma must be > 0 N/m.")
        for name in ("theta_air_deg", "theta_leak_deg"):
            if not (0.0 <= getattr(self, name) <= 180.0):
                raise ValueError(f"{name} must be within [0, 180] deg.")


# Computes the capillary pressure -4*gamma*cos(theta)/Do for a given contact angle.
def capillary_pressure(gamma, Do, theta_deg):
    return -4.0 * gamma * np.cos(np.radians(theta_deg)) / Do


# Returns the limiting gauge pressures (P_air, P_leak); the safe opening pressure is P_air < P < P_leak.
def capillary_limits(p: CapillaryInputs):
    p.validate()
    P_air = capillary_pressure(p.gamma, p.Do, p.theta_air_deg)
    P_leak = capillary_pressure(p.gamma, p.Do, p.theta_leak_deg)
    if P_air >= P_leak:
        raise ValueError("No safe window: P_air >= P_leak. Check that theta_air < theta_leak.")
    return P_air, P_leak


# Returns an (N, 3) array per time step: [state, P - P_air, P_leak - P]; state is -1 (air aspiration), 0 (safe), +1 (leakage).
def check_opening_pressure(P_open, p: CapillaryInputs):
    P_air, P_leak = capillary_limits(p)
    P_open = np.asarray(P_open, dtype=float)
    out = np.empty((P_open.size, 3))
    out[:, 0] = (P_open >= P_leak).astype(float) - (P_open <= P_air)
    out[:, 1] = P_open - P_air
    out[:, 2] = P_leak - P_open
    return out


# Returns warning strings for predicted leakage and predicted air aspiration.
def capillary_warnings(t, P_open, p: CapillaryInputs):
    t = np.asarray(t, dtype=float)
    P_open = np.asarray(P_open, dtype=float)
    P_air, P_leak = capillary_limits(p)
    warnings = []
    leak = P_open >= P_leak
    air = P_open <= P_air
    if leak.any():
        warnings.append(f"LEAKAGE predicted: P_opening >= P_leak = {P_leak:.1f} Pa first at t = {t[leak.argmax()]:.3g} s "
                        f"(max P = {P_open.max():.1f} Pa).")
    if air.any():
        warnings.append(f"AIR ASPIRATION predicted: P_opening <= P_air = {P_air:.1f} Pa first at t = {t[air.argmax()]:.3g} s "
                        f"(min P = {P_open.min():.1f} Pa).")
    return warnings


# Draws Plot 4: opening pressure and the leakage/air-entry thresholds versus time, with safe, leakage, and air-aspiration regions.
def plot_operating_window(t, P_open, p: CapillaryInputs, title="", ax=None):
    import matplotlib.pyplot as plt

    P_air, P_leak = capillary_limits(p)
    t = np.asarray(t, dtype=float)
    P_open = np.asarray(P_open, dtype=float)

    if ax is None:
        _, ax = plt.subplots(figsize=(7, 4.2))

    pad = 0.25 * (P_leak - P_air)
    lo = min(P_open.min(), P_air) - pad
    hi = max(P_open.max(), P_leak) + pad

    ax.axhspan(P_air, P_leak, color="tab:green", alpha=0.15, label="Safe window")
    ax.axhspan(P_leak, hi, color="tab:red", alpha=0.15, label="Leakage region")
    ax.axhspan(lo, P_air, color="tab:blue", alpha=0.15, label="Air-aspiration region")
    ax.axhline(P_leak, color="tab:red", ls="--", lw=1.2, label=f"P_leak = {P_leak:.1f} Pa")
    ax.axhline(P_air, color="tab:blue", ls="--", lw=1.2, label=f"P_air = {P_air:.1f} Pa")
    ax.plot(t, P_open, color="k", lw=1.8, label="Opening gauge pressure")

    ax.set_xlim(t[0], t[-1])
    ax.set_ylim(lo, hi)
    ax.set_xlabel("Time, t (s)")
    ax.set_ylabel("Opening gauge pressure (Pa)")
    if title:
        ax.set_title(title, fontsize=10)
    ax.legend(fontsize=8, loc="best")
    ax.grid(alpha=0.3)
    return ax


# Draws Plot 5 (capillary part): how the limits change with opening diameter Do (geometric) and surface tension gamma.
def plot_window_sensitivity(p: CapillaryInputs, Do_range=(1e-3, 5e-3), gamma_range=(0.04, 0.08), n=100):
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4))

    Do = np.linspace(*Do_range, n)
    ax1.fill_between(Do * 1e3, capillary_pressure(p.gamma, Do, p.theta_air_deg),
                     capillary_pressure(p.gamma, Do, p.theta_leak_deg),
                     color="tab:green", alpha=0.2, label="Safe window")
    ax1.plot(Do * 1e3, capillary_pressure(p.gamma, Do, p.theta_leak_deg), "r--", label="P_leak")
    ax1.plot(Do * 1e3, capillary_pressure(p.gamma, Do, p.theta_air_deg), "b--", label="P_air")
    ax1.axvline(p.Do * 1e3, color="gray", ls=":", label=f"Baseline Do = {p.Do*1e3:.2f} mm")
    ax1.set_xlabel("Opening diameter, Do (mm)")
    ax1.set_ylabel("Limiting gauge pressure (Pa)")
    ax1.legend(fontsize=8)
    ax1.grid(alpha=0.3)

    g = np.linspace(*gamma_range, n)
    ax2.fill_between(g, capillary_pressure(g, p.Do, p.theta_air_deg),
                     capillary_pressure(g, p.Do, p.theta_leak_deg),
                     color="tab:green", alpha=0.2, label="Safe window")
    ax2.plot(g, capillary_pressure(g, p.Do, p.theta_leak_deg), "r--", label="P_leak")
    ax2.plot(g, capillary_pressure(g, p.Do, p.theta_air_deg), "b--", label="P_air")
    ax2.axvline(p.gamma, color="gray", ls=":", label=f"Baseline gamma = {p.gamma:g} N/m")
    ax2.set_xlabel("Surface tension, gamma (N/m)")
    ax2.set_ylabel("Limiting gauge pressure (Pa)")
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.3)

    fig.tight_layout()
    return fig
