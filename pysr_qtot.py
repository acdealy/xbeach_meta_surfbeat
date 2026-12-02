#!/usr/bin/env python
"""
First pass at a symbolic formula q_tot = f(Hm0, Tp, wave angle) with PySR.

Stages
  0. angle check   - fits where q_tot changes sign, to confirm the shore-normal direction
  1. templates     - CERC-like and Kamphuis-like formulas
  2. PySR, dimensionless:  Q* = q_tot / (sqrt(g) Hm0^2.5)  as a function of (s0, theta)
  3. PySR, dimensional:    q_tot as a function of (Hm0, Tp, theta)

Every candidate PySR finds is scored on held-out cases (20%), in terms of q_tot, so the
PySR results and the baselines are directly comparable.

Run on a compute node (PySR is CPU-heavy), e.g.
  sbatch --mail-type=END,FAIL --mail-user=acd99@duke.edu \
       --cpus-per-task=16 --mem=16G --time=06:00:00 --output=logs/pysr_%j.out \
       --wrap="export PYTHON_JULIAPKG_PROJECT=/hpc/home/acd99/.conda/envs/pysr/julia_env PYTHON_JULIACALL_THREADS=16 && /hpc/home/acd99/.conda/envs/pysr/bin/python -u pysr_qtot.py"
"""
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

CSV = "q_tot_summary_5000_surfbeat.csv"
G = 9.81
NITERATIONS = 200             # PySR search length
TIMEOUT_S = 2 * 3600          # cap per PySR stage
rng = np.random.default_rng(0)


def r2(y, yhat):
    y, yhat = np.asarray(y), np.asarray(yhat)
    return 1 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2)


# ----------------------------------------------------------------------------- data
df = pd.read_csv(CSV).dropna(subset=["q_tot"])
print(f"{len(df)} cases from {CSV}")
H, T, s0, ang, q = (df[c].to_numpy(float) for c in ["hm0", "tp", "s0", "mainang", "q_tot"])

test = rng.random(len(df)) < 0.2          # hold out 20% of cases for scoring
train = ~test
print(f"train {train.sum()}, test {test.sum()}")

# ----------------------------------------------------------------------------- 0. angle check
# CERC-like with the shore-normal direction as a free parameter: q = K H^2.5 sin(2(ang - th_n))
def cerc(X, K, th_n):
    H_, _, ang_ = X
    return K * H_ ** 2.5 * np.sin(2 * np.deg2rad(ang_ - th_n))

K0 = np.linalg.lstsq((H ** 2.5 * np.sin(2 * np.deg2rad(ang - 270)))[train, None], q[train], rcond=None)[0][0]
(p_cerc, _) = curve_fit(cerc, (H[train], T[train], ang[train]), q[train], p0=[K0, 270.0])
K_cerc, th_n = p_cerc
print(f"\n[0] Fitted shore-normal direction: {th_n:.1f} deg (nautical)")
if abs(th_n - 270) > 5:
    print("    NOTE: not 270 deg -- check the grid orientation before trusting the angle below.")
theta = np.deg2rad(ang - th_n)            # radians, 0 = shore-normal incidence
agree = np.mean(np.sign(q) == np.sign(np.sin(2 * theta)))
print(f"    sign(q_tot) == sign(sin 2theta) in {agree:.0%} of cases "
      "(near 100% or 0% = consistent; near 50% = something is off)")

# ----------------------------------------------------------------------------- 1. baselines
print("\n[1] Physics baselines (fit on train, R^2 on test)")
print(f"    CERC-like     q = K H^2.5 sin(2theta)                   R2_test = "
      f"{r2(q[test], cerc((H[test], T[test], ang[test]), *p_cerc)):.3f}   K = {K_cerc:.4g}")

def kamphuis(X, K, a, b, c):
    H_, T_, th_ = X
    s = np.sin(2 * th_)
    return K * H_ ** a * T_ ** b * np.sign(s) * np.abs(s) ** c

p_k, _ = curve_fit(kamphuis, (H[train], T[train], theta[train]), q[train],
                   p0=[K_cerc, 2.0, 0.5, 0.6], maxfev=20000)
print(f"    Kamphuis-like q = K H^a T^b sgn(s)|s|^c, s = sin(2theta) R2_test = "
      f"{r2(q[test], kamphuis((H[test], T[test], theta[test]), *p_k)):.3f}   "
      f"K={p_k[0]:.4g} a={p_k[1]:.2f} b={p_k[2]:.2f} c={p_k[3]:.2f}")


# ----------------------------------------------------------------------------- 2-3. PySR
def run_pysr(tag, X, y, names, to_q):
    """Fit PySR on train; score every Pareto-front equation on test in terms of q_tot."""
    from pysr import PySRRegressor

    model = PySRRegressor(
        niterations=NITERATIONS,
        binary_operators=["+", "-", "*", "/", "^"],
        unary_operators=["sin", "cos", "sqrt", "log"],
        constraints={"^": (-1, 1)},       # exponents must be a constant or single variable
        nested_constraints={
            "sin": {"sin": 0, "cos": 0}, "cos": {"sin": 0, "cos": 0},
            "log": {"log": 0}, "sqrt": {"sqrt": 0},
        },
        maxsize=25,
        model_selection="best",
        timeout_in_seconds=TIMEOUT_S,
        random_state=0,
    )
    model.fit(X[train], y[train], variable_names=names)

    eqs = model.equations_.copy()
    eqs["R2_test_q"] = [r2(q[test], to_q(model.predict(X[test], index=i))) for i in range(len(eqs))]
    eqs[["complexity", "loss", "R2_test_q", "equation"]].to_csv(f"pysr_{tag}_equations.csv", index=False)

    print(f"\n[{tag}] Pareto front (simplest to most complex). Pick the simplest one near the best R2:")
    with pd.option_context("display.max_colwidth", 90, "display.width", 160):
        print(eqs[["complexity", "loss", "R2_test_q", "equation"]].to_string(index=False))
    print(f"    selected: {model.sympy()}")
    return model


# 2. dimensionless target: Q* = q / (sqrt(g) H^2.5), inputs s0 and theta
scale = np.sqrt(G) * H ** 2.5
XA = np.column_stack([s0, theta])
run_pysr("2_dimensionless", XA, q / scale, ["s0", "theta"],
         to_q=lambda yhat: yhat * scale[test])

# 3. dimensional target: q_tot, inputs Hm0, Tp, theta
XB = np.column_stack([H, T, theta])
run_pysr("3_dimensional", XB, q, ["Hs", "Tp", "theta"], to_q=lambda yhat: yhat)
