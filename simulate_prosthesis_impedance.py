"""Powered-prosthesis impedance-control simulation.

Structure and parameters follow the STM32 prosthesis firmware
(250 Hz control loop):

  gait state machine (heel/toe phases)
    -> analytic first-order impedance reference angle
    -> linkage kinematics (L1, L2, alpha0) / moment arm
    -> motor position PID -> disturbance observer (Q-filter approximations)
    -> force P control + feedforward -> current limit (5.06 A, 897 N)
    -> SEA spring (Ks = 194489 N/m) -> knee torque
  RLS estimates [inertia, damping, load mass] online; the estimate feeds
  gravity/inertia feedforward so the impedance response stays nearly
  unchanged when the load mass changes (Kim & Lee, IEEE Access 2019).

Firmware values used: dt = 4 ms; impedance (k, b, equilibrium) per gait
state at 2.2 km/h; position PID (3.3, 10, 0.22), force P gain 0.02,
feedforward Ref*5.06/897.24; DOB Q-filter corners 5/30/60 Hz.

Not in the firmware, assumed here and marked ASSUMED: shank COM distance
and base inertia, motor-drive velocity response, external gait torque
profile, sensor noise. The firmware copy left the RLS forgetting factor
unset and overwrote the impedance reference with a test sine; this
simulation implements the intended structure, not those test leftovers.
It is a structural simulation, not a reproduction of hardware data.
"""
import numpy as np

DT = 0.004
T_END = 10.0
KS = 194489.0
L1, L2, ALPHA0 = 0.3033562, 0.0993448, 0.4789
NM = 9425.0
I_RATED, F_MAX = 5.06, 897.0
G = 9.8
R_SHANK = 0.25       # ASSUMED m, shank COM distance (firmware r unset)
J_BASE = 0.02        # ASSUMED kg m^2, knee inertia excluding load term
B_PLANT = 0.05       # ASSUMED Nm s/rad
MOTOR_VMAX = 0.35    # ASSUMED m/s, linear drive speed at rated current

# gait states: 0 stance, 1 pre-swing, 2 swing flexion,
#              3 swing extension, 4 pre-landing
# (k [Nm/deg], b [Nm/(deg/s)], equilibrium [deg]) from firmware, 2.2 km/h
IMP = {0: (5.0, 0.1, 15.0), 1: (1.0, 0.05, 25.0), 2: (0.3, 0.01, 55.0),
       3: (0.1, 0.007, 15.0), 4: (5.0, 0.1, 10.0)}


def linkage_x(theta_deg):
    a = ALPHA0 + np.deg2rad(theta_deg)
    return np.sqrt(L1**2 + L2**2 - 2 * L1 * L2 * np.cos(a))


def moment_arm(theta_deg):
    a = ALPHA0 + np.deg2rad(theta_deg)
    return L1 * L2 * np.sin(a) / linkage_x(theta_deg)


def gait(t):
    """1 s gait cycle: (state, external knee torque [Nm], ASSUMED profile).

    Positive torque flexes the knee. Stance load resists flexion
    (negative); swing is unloaded.
    """
    ph = t % 1.0
    if ph < 0.45:
        return 0, -14.0 * np.sin(np.pi * ph / 0.45)
    if ph < 0.60:
        return 1, -4.0 * np.sin(np.pi * (ph - 0.45) / 0.15)
    if ph < 0.80:
        return 2, 0.0
    if ph < 0.95:
        return 3, 0.0
    return 4, 0.0


class LPF:
    def __init__(self, fc):
        self.a = 1 - np.exp(-2 * np.pi * fc * DT)
        self.y = 0.0

    def __call__(self, x):
        self.y += self.a * (x - self.y)
        return self.y


class PID:
    def __init__(self, kp, ki, kd, lim, ka=20.0):
        self.kp, self.ki, self.kd, self.lim, self.ka = kp, ki, kd, lim, ka
        self.i = 0.0
        self.e_prev = 0.0

    def __call__(self, e):
        d = (e - self.e_prev) / DT
        self.e_prev = e
        u = self.kp * e + self.i + self.kd * d
        u_sat = np.clip(u, -self.lim, self.lim)
        self.i += DT * (self.ki * e + self.ka * (u_sat - u))
        return u_sat


class RLS:
    """Estimate h = [Ja, Ba, m]; phi = [theta_ddot, theta_dot, g*r*sin(theta)].

    Standard form with forgetting factor in the denominator (the firmware
    copy divided by an unset Gamma). Covariance kept symmetric.
    """
    def __init__(self, lam=0.998):
        self.h = np.array([J_BASE + 2.0 * R_SHANK**2, B_PLANT, 2.0])
        self.P = np.eye(3) * 5.0
        self.lam = lam

    def update(self, phi, y):
        denom = self.lam + phi @ self.P @ phi
        K = self.P @ phi / denom
        self.h = self.h + K * (y - phi @ self.h)
        self.P = (self.P - np.outer(K, phi) @ self.P) / self.lam
        self.P = 0.5 * (self.P + self.P.T)
        self.h[2] = np.clip(self.h[2], 0.1, 30.0)
        return self.h


def simulate(mass_true=4.0, adaptive=True, seed=7):
    rng = np.random.default_rng(seed)
    n = int(T_END / DT)
    t = np.arange(n) * DT
    theta = np.full(n, 15.0)      # knee angle, deg
    omega = np.zeros(n)           # deg/s
    s_motor = linkage_x(15.0)     # motor-side linear position, m
    force_pid = PID(0.02, 0.0, 0.0, 500.0)
    force_lpf = LPF(10.0)
    qff, qtd, qptd = LPF(5.0), LPF(60.0), LPF(30.0)   # DOB Q approximations
    dob2_prev = 0.0
    rls = RLS()
    state_prev, t_entry, theta0, ref_prev = 4, 0.0, 15.0, 15.0
    log = {k: np.zeros(n) for k in
           ("ref", "torque", "force", "current", "m_hat", "state")}
    J = J_BASE + mass_true * R_SHANK**2
    for i in range(n - 1):
        state, tau_ext = gait(t[i])
        if state != state_prev:
            state_prev, t_entry, theta0 = state, t[i], theta[i]
        k, b, eq = IMP[state]
        # Analytic impedance response to the external gait torque. (Using
        # actuator torque here, as a literal reading of the firmware
        # variable suggests, makes T/k explode in swing where k = 0.3.)
        # State 3 is a pure damper in the firmware (equilibrium unused),
        # which never brings the reference back for landing; the analytic
        # form with its equilibrium angle is used for every state here.
        # Reference is the impedance equilibrium trajectory only. The
        # external torque acts on the plant; putting T/k in the reference
        # as well would count it twice and halve the effective stiffness.
        theta_ref = eq + (theta0 - eq) * np.exp(-k / b * (t[i] - t_entry))
        theta_ref = float(np.clip(theta_ref, 8.0, 80.0))
        ref_prev = theta_ref

        # Feedforward: cancel gravity + inertia of the (estimated) load so
        # the impedance loop sees the same plant at any mass. Fixed mode
        # keeps the nominal 2 kg value, as a non-adaptive controller would.
        m_ff = rls.h[2] if adaptive else 2.0
        tau_ff = m_ff * G * R_SHANK * np.sin(np.deg2rad(theta[i]))

        # Cascade: impedance torque -> desired spring force -> DOB ->
        # force P + feedforward (firmware gains) -> current limit ->
        # motor drive velocity. (The firmware motor-position PID acted on
        # raw motor-angle error and saturated on any reference step; the
        # impedance torque loop here is its intended outer loop.)
        tau_des = k * (theta_ref - theta[i]) - b * omega[i] + tau_ff
        force_des = tau_des / moment_arm(theta[i])
        dob1 = 0.4 * (qptd(force_lpf(log["force"][i])) - qtd(dob2_prev))
        dob2 = qff(force_des) - dob1
        dob2_prev = dob2
        i_cmd = force_pid(dob2 - log["force"][i]) + dob2 * 5.06 / 897.24
        i_cmd = float(np.clip(i_cmd, -I_RATED, I_RATED))
        # Drive: motor moves toward the deflection that produces dob2,
        # speed-limited (ASSUMED response; firmware drives an external
        # BLDC driver with PWM + direction only).
        v_motor = (i_cmd / I_RATED) * MOTOR_VMAX
        s_motor += v_motor * DT
        deflection = s_motor - linkage_x(theta[i])
        force = float(np.clip(KS * deflection, -F_MAX, F_MAX))
        tau_act = force * moment_arm(theta[i])

        # Plant: knee dynamics; gravity extends the knee (toward 0 deg).
        tau_grav = -mass_true * G * R_SHANK * np.sin(np.deg2rad(theta[i]))
        alpha = np.rad2deg(
            (tau_act + tau_grav + tau_ext
             - B_PLANT * np.deg2rad(omega[i])) / J)
        omega[i + 1] = omega[i] + alpha * DT
        theta[i + 1] = theta[i] + omega[i + 1] * DT

        if adaptive:
            phi = np.array([
                np.deg2rad(alpha) + rng.normal(0, 2.0),
                np.deg2rad(omega[i]) + rng.normal(0, 0.02),
                G * R_SHANK * np.sin(np.deg2rad(theta[i]))])
            # y = measured spring-force torque only. External gait torque
            # is unknown, so estimation runs in swing/pre-landing where it
            # is small; ASSUMED torque-sensing noise included.
            rls.update(phi, tau_act + rng.normal(0, 0.3)) if state in (2,3,4) else None

        log["ref"][i + 1] = theta_ref
        log["torque"][i + 1] = tau_act
        log["force"][i + 1] = force
        log["current"][i + 1] = i_cmd
        log["m_hat"][i + 1] = rls.h[2]
        log["state"][i + 1] = state
    return t, theta, log


def main():
    print("Peak swing flexion (steady gait cycles) and mass estimate")
    for adaptive in (False, True):
        label = "adaptive (RLS)" if adaptive else "fixed nominal 2 kg"
        peaks = []
        for m in (2.0, 4.0, 6.0):
            t, th, log = simulate(mass_true=m, adaptive=adaptive)
            steady = t >= T_END - 2.0
            peaks.append(th[steady].max())
            print(f"{label:20s} load {m:.0f} kg: peak flexion "
                  f"{th[steady].max():5.1f} deg, mass est "
                  f"{log['m_hat'][-1]:.2f} kg, max |force| "
                  f"{np.abs(log['force']).max():.0f} N")
        print(f"{label:20s} peak-flexion spread across loads: "
              f"{max(peaks)-min(peaks):.1f} deg")
    plot()



def plot(path="prosthesis_impedance.png"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    for ax, adaptive in zip(axes, (False, True)):
        for m in (2.0, 4.0, 6.0):
            t, th, log = simulate(mass_true=m, adaptive=adaptive)
            sel = (t >= 8.0) & (t < 9.0)
            ax.plot(t[sel] - 8.0, th[sel], label=f"load {m:.0f} kg")
        ax.set_xlabel("gait cycle [s]")
        ax.set_title("RLS-adaptive" if adaptive else "Fixed nominal 2 kg")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("knee angle [deg]")
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    return path


if __name__ == "__main__":
    main()
