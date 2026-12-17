"""Minimal conceptual example inspired by Kim & Lee (2019).

Paper: Kyeongmin Kim and Young Sam Lee, "Implementation of
Mass-Independent Impedance Control for RFSEA Using a Linkage Arm,"
IEEE Access 7, 104823-104832 (2019). DOI: 10.1109/ACCESS.2019.2932091

This is NOT a reproduction of the paper's hardware or experimental
parameters. It is a small, illustrative 1-DOF simulation of the core idea:
when the load mass changes, a controller that keeps using the nominal mass
renders the wrong impedance, while online estimation of the load mass
(and a constant disturbance) restores the desired impedance response.

Components mirrored from the paper's approach:
  * recursive least squares (RLS) estimation of the load mass,
  * Kalman filtering of the noisy acceleration measurement,
  * disturbance-observer-style compensation of an unknown constant force
    (estimated jointly with the mass in the RLS regression).

Run:  python3 simulate_mass_independent_impedance.py
Outputs: prints RMS impedance-tracking errors and writes
         mass_independent_impedance.png next to this file.
"""

from pathlib import Path

import numpy as np

# ----------------------------- simulation setup -----------------------------
DT = 0.001            # s
T_END = 6.0           # s
M_NOMINAL = 8.0       # kg, mass the fixed controller assumes
M_BEFORE = 8.0        # kg, true load mass before the change
M_AFTER = 16.0        # kg, true load mass after t = 2 s
MASS_CHANGE_T = 2.0
DISTURBANCE = 12.0    # N, unknown constant force from t = 3 s
DISTURBANCE_T = 3.0

# Desired impedance:  M_D * x'' + B_D * x' + K_D * x = F_ext
M_D, B_D, K_D = 5.0, 40.0, 200.0
# Plant parasitic damping / stiffness the controller feed-forward cancels
C_PLANT, K_PLANT = 5.0, 50.0

ACCEL_NOISE_SIGMA = 0.08  # m/s^2, measurement noise fed to the Kalman filter
RNG = np.random.default_rng(7)


def external_force(t: float) -> float:
    return 40.0 * np.sin(2.0 * np.pi * 0.5 * t)


def true_mass(t: float) -> float:
    return M_BEFORE if t < MASS_CHANGE_T else M_AFTER


def true_disturbance(t: float) -> float:
    return 0.0 if t < DISTURBANCE_T else DISTURBANCE


class ScalarKalman:
    """Random-walk Kalman filter for the acceleration measurement."""

    def __init__(self, process_var: float = 0.02, meas_var: float = ACCEL_NOISE_SIGMA**2):
        self.x = 0.0
        self.p = 1.0
        self.q = process_var
        self.r = meas_var

    def update(self, z: float) -> float:
        self.p += self.q
        gain = self.p / (self.p + self.r)
        self.x += gain * (z - self.x)
        self.p *= 1.0 - gain
        return self.x


class RLSMassDisturbance:
    """Jointly estimate theta = [mass, -disturbance].

    Regression: known_force = mass * accel - disturbance,
    where known_force = u + F_ext - c*v - k*x.
    """

    def __init__(self, forgetting: float = 0.995):
        self.theta = np.array([M_NOMINAL, 0.0])
        self.P = np.diag([200.0, 200.0])
        self.lam = forgetting

    def update(self, accel: float, known_force: float) -> tuple[float, float]:
        phi = np.array([accel, 1.0])
        denom = self.lam + phi @ self.P @ phi
        gain = (self.P @ phi) / denom
        error = known_force - phi @ self.theta
        self.theta = self.theta + gain * error
        self.P = (self.P - np.outer(gain, phi) @ self.P) / self.lam
        # Keep estimates in a physically sane range.
        self.theta[0] = float(np.clip(self.theta[0], 1.0, 60.0))
        self.theta[1] = float(np.clip(self.theta[1], -80.0, 80.0))
        return float(self.theta[0]), float(-self.theta[1])


def simulate(adaptive: bool) -> dict:
    n = int(T_END / DT)
    t = np.arange(n) * DT
    x = np.zeros(n)
    v = np.zeros(n)
    # Reference: exact desired-impedance response to F_ext.
    x_ref = np.zeros(n)
    v_ref = np.zeros(n)
    mass_hat_log = np.full(n, M_NOMINAL)
    disturbance_hat_log = np.zeros(n)

    kalman = ScalarKalman()
    rls = RLSMassDisturbance()
    mass_hat, disturbance_hat = M_NOMINAL, 0.0
    accel_prev = 0.0

    for i in range(n - 1):
        f_ext = external_force(t[i])
        m_true = true_mass(t[i])
        d_true = true_disturbance(t[i])

        # Desired impedance acceleration.
        a_cmd = (f_ext - B_D * v[i] - K_D * x[i]) / M_D
        # Control force: scale by (estimated) mass, cancel plant terms,
        # the external force, and the estimated disturbance.
        u = (
            mass_hat * a_cmd
            - f_ext
            + C_PLANT * v[i]
            + K_PLANT * x[i]
            - disturbance_hat
        )
        accel = (u + f_ext - C_PLANT * v[i] - K_PLANT * x[i] + d_true) / m_true

        # Estimator update from the noisy acceleration measurement.
        if adaptive:
            accel_meas = accel_prev + RNG.normal(0.0, ACCEL_NOISE_SIGMA)
            accel_filt = kalman.update(accel_meas)
            known_force = u + f_ext - C_PLANT * v[i] - K_PLANT * x[i]
            mass_hat, disturbance_hat = rls.update(accel_filt, known_force)
        accel_prev = accel

        v[i + 1] = v[i] + accel * DT
        x[i + 1] = x[i] + v[i + 1] * DT
        mass_hat_log[i + 1] = mass_hat
        disturbance_hat_log[i + 1] = disturbance_hat

        a_ref = (f_ext - B_D * v_ref[i] - K_D * x_ref[i]) / M_D
        v_ref[i + 1] = v_ref[i] + a_ref * DT
        x_ref[i + 1] = x_ref[i] + v_ref[i + 1] * DT

    # Score only after the mass change, where the two controllers differ.
    mask = t >= MASS_CHANGE_T + 0.5
    rms = float(np.sqrt(np.mean((x[mask] - x_ref[mask]) ** 2)))
    return {
        "t": t, "x": x, "x_ref": x_ref, "rms_m": rms,
        "mass_hat": mass_hat_log, "disturbance_hat": disturbance_hat_log,
    }


def main() -> None:
    fixed = simulate(adaptive=False)
    adaptive = simulate(adaptive=True)

    print("RMS impedance-tracking error after the load-mass change")
    print(f"  fixed nominal mass ({M_NOMINAL:.0f} kg) : {fixed['rms_m'] * 1000:.1f} mm")
    print(f"  RLS-adaptive mass estimate          : {adaptive['rms_m'] * 1000:.1f} mm")
    print(f"  final mass estimate                 : {adaptive['mass_hat'][-1]:.2f} kg "
          f"(true {M_AFTER:.0f} kg)")
    print(f"  final disturbance estimate          : {adaptive['disturbance_hat'][-1]:.2f} N "
          f"(true {DISTURBANCE:.0f} N)")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
    axes[0].plot(fixed["t"], fixed["x_ref"] * 1000, label="desired impedance", lw=2)
    axes[0].plot(fixed["t"], fixed["x"] * 1000, label="fixed nominal mass", alpha=0.8)
    axes[0].plot(adaptive["t"], adaptive["x"] * 1000, label="RLS-adaptive", alpha=0.8)
    axes[0].axvline(MASS_CHANGE_T, color="gray", ls="--", lw=1)
    axes[0].axvline(DISTURBANCE_T, color="gray", ls=":", lw=1)
    axes[0].set_ylabel("position (mm)")
    axes[0].legend(loc="upper right", fontsize=8)
    axes[0].set_title("Mass-independent impedance control (conceptual 1-DOF example)\n"
                      "load mass 8 -> 16 kg at 2 s, 12 N disturbance at 3 s")

    axes[1].plot(adaptive["t"], adaptive["mass_hat"], label="estimated mass (kg)")
    axes[1].plot(adaptive["t"], [true_mass(tt) for tt in adaptive["t"]],
                 label="true mass (kg)", ls="--")
    axes[1].plot(adaptive["t"], adaptive["disturbance_hat"],
                 label="estimated disturbance (N)")
    axes[1].set_xlabel("time (s)")
    axes[1].legend(loc="center right", fontsize=8)
    for ax in axes:
        ax.grid(alpha=0.3)
    fig.tight_layout()
    out = Path(__file__).with_name("mass_independent_impedance.png")
    fig.savefig(out, dpi=160)
    print(f"figure written to {out}")


if __name__ == "__main__":
    main()
