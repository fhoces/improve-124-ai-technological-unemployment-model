"""Full model of Wang and Wong, "Artificial Intelligence and Technological Unemployment"
(NBER Working Paper 33867, May 2025), section 3.3, equations (34) to (38), solved as stated in
section 5.2. Our own code: the authors published none.

State x = (H, A, s): employment, AI capability, surplus ratio.
  A-dot = (mu*H - delta)*A                                                  (35)
  H-dot = alpha(s)*(1 - H) - sigma*H - rho*mu*A*H*I,  I = 1 iff s < pi_A    (36)
  s-dot = [r + sigma + (1-theta)*alpha(s) - eps_y*(mu*H - delta)]*s
          - (1 - b) - rho*mu*A*(pi_A - s)_+                                  (37)
  alpha(s) = (theta*s/kappa)^(xi/(1-xi))                                    (page 29)
  pi_A = (1 - phi)/(r + delta)                                               (page 25)
"""
import csv
import math
import sys

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq


def load_parameters(path):
    """Read the parameter table (name, value, ...) typed from Table 4 of the paper."""
    try:
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
    except FileNotFoundError:
        sys.exit(f"Input missing: {path}. Expected the parameter table parameters.tsv.")
    p = {row["name"]: float(row["value"]) for row in rows}
    need = ["eps_y", "A0", "rho", "phi", "mu", "delta", "r", "sigma", "xi", "theta", "b", "H0", "alpha0"]
    missing = [k for k in need if k not in p]
    if missing:
        sys.exit(f"Parameter table lacks: {', '.join(missing)}")
    p["pi_A"] = (1.0 - p["phi"]) / (p["r"] + p["delta"])
    return p


class Model:
    """The full model at given parameters p and vacancy cost kappa.

    variant: None for the model as printed; 'no_H_in_replacement' and 'inverted_matching' are
    planted errors used only by the tests in test/.
    """

    def __init__(self, p, kappa, variant=None):
        self.p = dict(p)
        self.kappa = kappa
        self.variant = variant

    def alpha(self, s):
        p = self.p
        e = p["xi"] / (1.0 - p["xi"])
        s = np.maximum(s, 1e-12)
        if self.variant == "inverted_matching":
            return (self.kappa / (p["theta"] * s)) ** e
        return (p["theta"] * s / self.kappa) ** e

    def rhs(self, t, x):
        p = self.p
        H, A, s = x
        a = self.alpha(s)
        adopt = (s < p["pi_A"]).astype(float) if np.ndim(s) else float(s < p["pi_A"])
        repl = p["rho"] * p["mu"] * A * (1.0 if self.variant == "no_H_in_replacement" else H) * adopt
        dA = (p["mu"] * H - p["delta"]) * A
        dH = a * (1.0 - H) - p["sigma"] * H - repl
        gap = np.maximum(p["pi_A"] - s, 0.0)
        ds = (p["r"] + p["sigma"] + (1.0 - p["theta"]) * a - p["eps_y"] * (p["mu"] * H - p["delta"])) * s \
            - (1.0 - p["b"]) - p["rho"] * p["mu"] * A * gap
        return np.array([dH, dA, ds])

    # ----- some-AI steady state (page 29) -----
    def steady_state(self):
        p = self.p
        H = p["delta"] / p["mu"]

        def A_of(s):
            a = self.alpha(s)
            if self.variant == "no_H_in_replacement":
                return (a * (1.0 - H) - p["sigma"] * H) / (p["rho"] * p["mu"])
            return (a * (1.0 / H - 1.0) - p["sigma"]) / (p["rho"] * p["mu"])

        def resid(s):
            return self.rhs(0.0, np.array([H, A_of(s), s]))[2]

        grid = np.linspace(1e-4, p["pi_A"] - 1e-9, 4000)
        vals = [resid(s) for s in grid]
        roots = []
        for i in range(len(grid) - 1):
            if np.sign(vals[i]) != np.sign(vals[i + 1]):
                roots.append(brentq(resid, grid[i], grid[i + 1], xtol=1e-14))
        # keep roots with A > 0 (an AI steady state needs positive capability)
        roots = [s for s in roots if A_of(s) > 0]
        if len(roots) != 1:
            raise RuntimeError(f"some-AI steady state: {len(roots)} roots with A > 0")
        s = roots[0]
        return np.array([H, A_of(s), s])

    def jacobian(self, x, h=1e-7):
        J = np.zeros((3, 3))
        for j in range(3):
            e = np.zeros(3)
            e[j] = h * max(1.0, abs(x[j]))
            J[:, j] = (self.rhs(0.0, x + e) - self.rhs(0.0, x - e)) / (2 * e[j])
        return J

    # ----- saddle path from (H0, A0) -----
    def saddle_path(self, T=400.0, guess=None, tol=1e-8):
        p = self.p
        xs = self.steady_state()
        J = self.jacobian(xs)
        lam, V = np.linalg.eig(J)
        if np.any(np.abs(lam.imag) > 1e-10):
            raise RuntimeError(f"complex eigenvalues {lam}")
        lam, V = lam.real, V.real
        n_pos = int(np.sum(lam > 0))
        if n_pos != 1:
            raise RuntimeError(f"{n_pos} positive eigenvalues {lam}: no unique saddle path")
        lamL, W = np.linalg.eig(J.T)
        lamL, W = lamL.real, W.real
        w_u = W[:, int(np.argmax(lamL))]  # left eigenvector of the unstable root

        def bc(xa, xb):
            return np.array([xa[0] - p["H0"], xa[1] - p["A0"], w_u @ (xb - xs)])

        if guess is None:
            stable = [i for i in range(3) if lam[i] < 0]
            M = V[:2, stable]
            c = np.linalg.solve(M, np.array([p["H0"], p["A0"]]) - xs[:2])
            # dense mesh early, where the fast root acts
            t = np.unique(np.concatenate([np.linspace(0, 5, 400), np.linspace(5, T, 400)]))
            y = xs[:, None] + sum(c[k] * V[:, stable[k]][:, None] * np.exp(lam[stable[k]] * t)[None, :]
                                  for k in range(2))
        else:
            t, y = guess
        sol = solve_bvp(self.rhs, bc, t, y, tol=tol, max_nodes=200000)
        if not sol.success:
            raise RuntimeError("solve_bvp failed: " + sol.message)
        return sol, xs, lam


def calibrate(p, T=400.0, variant=None):
    """Find kappa such that alpha(s0) = alpha0 on the saddle path (page 30)."""
    cache = {}

    def f(kappa):
        m = Model(p, kappa, variant)
        sol, xs, lam = m.saddle_path(T=T, guess=cache.get("g"))
        cache["g"] = (sol.x, sol.y)
        return float(m.alpha(sol.y[2, 0]) - p["alpha0"])

    # bracket on kappa
    lo, hi = 0.03, 0.20
    kappa = brentq(f, lo, hi, xtol=1e-12)
    m = Model(p, kappa, variant)
    sol, xs, lam = m.saddle_path(T=T)
    return m, sol, xs, lam


def summarize(m, sol, xs, lam):
    """Numbers the paper prints, from the solved model."""
    p = m.p
    H = lambda t: float(sol.sol(t)[0])
    A = lambda t: float(sol.sol(t)[1])
    y = lambda a: a ** p["eps_y"]
    T = sol.x[-1]
    s0 = float(sol.y[2, 0])
    out = {}
    out["H_inf_path"] = H(T)
    out["H_inf_fixed_point"] = xs[0]
    out["long_run_employment_change_pct"] = 100 * (H(T) - p["H0"]) / p["H0"]
    out["kappa"] = m.kappa
    out["s0"] = s0
    out["alpha0_check"] = float(m.alpha(s0))
    out["pi_A"] = p["pi_A"]
    out["alpha_AI"] = float(m.alpha(xs[2]))
    out["s_AI"] = xs[2]
    out["A_AI"] = xs[1]
    ev = np.sort(lam)
    out["eig_1"], out["eig_2"], out["eig_3"] = ev
    out["A_gain_long_run_pct"] = 100 * (xs[1] / p["A0"] - 1)
    out["y_gain_long_run_pct"] = 100 * (y(xs[1]) / y(p["A0"]) - 1)
    out["employment_loss_5y_pp"] = 100 * (p["H0"] - H(5.0))
    out["A_gain_5y_pct"] = 100 * (A(5.0) / p["A0"] - 1)
    out["y_gain_5y_pct"] = 100 * (y(A(5.0)) / y(p["A0"]) - 1)
    out["A_gain_10y_pct"] = 100 * (A(10.0) / p["A0"] - 1)
    out["y_gain_10y_pct"] = 100 * (y(A(10.0)) / y(p["A0"]) - 1)
    out["y_avg_growth_10y_pct"] = 100 * math.log(y(A(10.0)) / y(p["A0"])) / 10.0
    out["share_of_loss_in_5y"] = (p["H0"] - H(5.0)) / (p["H0"] - H(T))
    a0 = p["alpha0"]
    out["pi_L_benchmark"] = (1 - p["b"]) / (p["r"] + p["sigma"] + a0 * (1 - p["theta"]))
    out["pi_H_benchmark"] = (1 - p["b"]) / (p["r"] + p["sigma"] + a0 * (1 - p["theta"])
                                            - p["eps_y"] * (p["mu"] * p["H0"] - p["delta"]))
    out["pi_A_exceeds_s_AI"] = float(p["pi_A"] > xs[2])
    # largest relative residual of the collocation solution (solve_bvp, per mesh interval)
    out["max_ode_residual"] = float(np.max(sol.rms_residuals))
    out["max_ss_residual"] = float(np.max(np.abs(m.rhs(0.0, xs))))
    return out
