"""15-tap FFE and TDECQ for eye_app.pyw; run with the ADS Python (no ADS licence).

    python eye_tdecq.py in.npz out.npz        in: t (s), popt (mW), gbd (GBaud)

tdecq.py (next to this file) gives OMA, ER, levels and a least-squares FFE; the
15 taps are then searched for the lowest TDECQ, with 2 or 3 pre-cursors and
thresholds within 1 % of OMA of their nominal value. No RIN or receiver noise.
"""
import runpy
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from keysight.ads import dataset
from scipy import optimize

TDECQ_PY = Path(__file__).resolve().parent / "tdecq.py"
SRC, OUT = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
with np.load(SRC) as z:
    t, popt, GBD = z["t"], z["popt"], float(z["gbd"])
popt_ds = OUT.with_name("popt.ds")
with dataset.create_dataset(str(popt_ds)) as ds:
    ds.create_varblock_from_dataframe("tran", pd.DataFrame(
        {"Popt": popt}, index=pd.Index(t, name="time")))

# ---- step 1: tdecq.py --------------------------------------------------------
sys.argv = [str(TDECQ_PY), str(popt_ds), "node=Popt", f"GBd={GBD:g}", "fast=1"]
g = runpy.run_path(str(TDECQ_PY))
y, s, N, pb, spui, Q, ceq = (g[k] for k in ("y", "s", "N", "pb", "spui", "Q", "ceq"))
lev, OMA = g["rc"]["lev"], g["rc"]["OMA"]
SER_t, Qt = g["CFG"]["SER_t"], g["Qt"]

# ---- step 2: taps chosen for minimum TDECQ -----------------------------------
NT = 15
nn = np.arange(20, N - 20)
lab = s[nn]
th0 = (lev[0] + lev[3]) / 2 + np.array([-1, 0, 1]) * OMA / 3
TH_BOUNDS = [(v - 0.01 * OMA, v + 0.01 * OMA) for v in th0]
HW = 0.04 * spui / 2
WINDOWS = [[p for p in range(-spui // 2, spui // 2) if abs(p - c) <= HW]
           for c in (-0.05 * spui, 0.05 * spui)]


def samples(pc, ph, npre):
    off = (pc - pb + spui // 2) % spui - spui // 2
    idx = nn * spui + pb + off + ph
    return np.stack([y[idx - (i - npre) * spui] for i in range(NT)], 1)


def widest_opening(W):
    """Linear programme: the taps with the largest worst-case eye margin."""
    rows = []
    for win in W:
        for X in win:
            for k in range(4):
                Xk = X[lab == k]
                one = np.ones(len(Xk))
                if k > 0:
                    rows.append(np.c_[-Xk, np.tile(np.eye(3)[k - 1], (len(Xk), 1)), one])
                if k < 3:
                    rows.append(np.c_[Xk, -np.tile(np.eye(3)[k], (len(Xk), 1)), one])
    A = np.vstack(rows)
    obj = np.zeros(NT + 4)
    obj[-1] = -1
    r = optimize.linprog(obj, A_ub=A, b_ub=np.zeros(len(A)),
                         A_eq=[[1] * NT + [0] * 4], b_eq=[1],
                         bounds=[(None, None)] * NT + TH_BOUNDS + [(None, None)],
                         method="highs")
    return r.x if r.status == 0 else None


def ser(c, th, sig, win):
    tot = 0
    for X in win:
        v = X @ c
        lo = np.where(lab > 0, Q((v - th[np.clip(lab - 1, 0, 2)]) / sig), 0)
        hi = np.where(lab < 3, Q((th[np.clip(lab, 0, 2)] - v) / sig), 0)
        tot += (lo + hi).mean()
    return tot / len(win)


def noise_limit(c, th, W):
    lo, hi = 1e-6 * OMA, OMA
    for _ in range(40):
        m = np.sqrt(lo * hi)
        if max(ser(c, th, m, w) for w in W) > SER_t:
            hi = m
        else:
            lo = m
    return lo


def score(c, th, W):                     # noise tolerated at the FFE input
    return noise_limit(c, th, W) / np.sqrt(ceq(c))


starts = []
for npre in (2, 3):
    for pc in range(0, spui, 2):
        W = [[samples(pc, p, npre) for p in win] for win in WINDOWS]
        x = widest_opening(W)
        if x is not None and x[-1] > 0:
            c, th = x[:NT], x[NT:NT + 3]
            starts.append((score(c, th, W), pc, npre, c, th, W))
best = None
for sc, pc, npre, c, th, W in sorted(starts, key=lambda z: -z[0])[:6]:
    u = OMA / 100                        # scale the sigma variable to ~1

    def cons(z):
        return [np.log(SER_t) - np.log(ser(z[:NT], z[NT:NT + 3], z[-1] * u, w) + 1e-300)
                for w in W]

    z0 = np.r_[c, th, max(noise_limit(c, th, W), 1e-4 * OMA) / u]
    r = optimize.minimize(
        lambda z: -np.log(z[-1]) + 0.5 * np.log(ceq(z[:NT])), z0, method="SLSQP",
        bounds=[(None, None)] * NT + TH_BOUNDS + [(1e-3, 100)],
        constraints=[{"type": "ineq", "fun": cons},
                     {"type": "eq", "fun": lambda z: z[:NT].sum() - 1}],
        options={"maxiter": 300})
    for cc, tt in ((c, th), (r.x[:NT] / r.x[:NT].sum(), r.x[NT:NT + 3])):
        val = score(cc, tt, W)
        if best is None or val > best[0]:
            best = (val, pc, npre, cc, tt, W)

if best is None:                         # no FFE opens the eye: show the least-squares one
    pc, npre, c, th = g["pcross"], 3, g["rc"]["c"], th0
    val, tdecq = 0.0, np.inf
else:
    val, pc, npre, c, th, W = best
    tdecq = 10 * np.log10(OMA / (6 * Qt) / val)
ER = 10 * np.log10(lev[3] / lev[0])
print("\n---- FFE taps optimised for minimum TDECQ ----")
print(f"TDECQ {tdecq:.1f} dB   Ceq {ceq(c):.2f}   pre-cursors {npre}")
print(f"OMAouter {OMA:.3f} mW ({10 * np.log10(OMA):.2f} dBm)   ER {ER:.2f} dB")
print("taps:", " ".join(f"{v:+.3f}" for v in c))
print(f"noise tolerated at FFE input: {1e3 * val:.1f} uW rms "
      f"(ideal eye: {1e3 * OMA / (6 * Qt):.0f} uW)")

# ---- the same figures without the FFE, and ER / OMA after it -------------------
def unit(i):
    e = np.zeros(NT)
    e[i] = 1
    return e


raw = (0.0, pc)                          # (noise tolerated, eye centre) with no FFE
for p0 in range(spui):
    W0 = [[samples(p0, p, npre) for p in win] for win in WINDOWS]
    if max(ser(unit(npre), th0, 1e-5 * OMA, w) for w in W0) > SER_t:
        continue
    v0 = score(unit(npre), th0, W0)
    if v0 > raw[0]:
        raw = (v0, p0)
tdecq_raw = 10 * np.log10(OMA / (6 * Qt) / raw[0]) if raw[0] > 0 else np.inf
centre = samples(pc, 0, npre) @ c
lev_eq = np.array([centre[lab == k].mean() for k in range(4)])
OMA_eq, ER_eq = lev_eq[3] - lev_eq[0], 10 * np.log10(lev_eq[3] / lev_eq[0])
print(f"without FFE: TDECQ {tdecq_raw:.1f} dB   |  after FFE: OMA {OMA_eq:.3f} mW  ER {ER_eq:.2f} dB")

# ---- eye before and after ----------------------------------------------------
span = np.arange(-spui, spui)
after = np.stack([samples(pc, p, npre) @ c for p in span])
pick = raw[1] if raw[0] > 0 else pc
np.savez_compressed(
    OUT, span=span / spui,
    before=np.stack([samples(pick, p, npre)[:, npre] for p in span]).astype("f4"),
    after=after.astype("f4"), th=th, taps=c, npre=npre,
    tdecq_raw=tdecq_raw, er_raw=ER, oma_raw=OMA,
    tdecq_eq=tdecq, er_eq=ER_eq, oma_eq=OMA_eq)
