"""TDECQ (IEEE 802.3dj style, PAM4) from an ADS transient dataset.

usage:  python tdecq.py <in.ds> [out.ds] [node=N__22] [GBd=106.25] [dfe=0|1] [ser=4.8e-4] [png=file]

Reference receiver : 4th-order Bessel-Thomson, f3dB = 53.125 GHz (0.5 x 106.25 GBd)
Reference equalizer: 15-tap T-spaced FFE, max 3 pre-cursors, taps sum = 1, MMSE-optimised
                     (+ optional 1-tap DFE, as in later 802.3dj drafts)
Histogram windows  : 0.04 UI wide at eye-centre +/- 0.05 UI
Thresholds         : Pmid=(P0+P3)/2, Pmid +/- OMAouter/3  (= Pave for a balanced pattern)
TDECQ = 10*log10( sigma_ideal / sigma_G ),  sigma_ideal = OMAouter/(6*Qt), 1.5*Q(Qt) = SER_target
sigma_G = noise (at the equaliser input, BT-filtered white) that brings the worse window to SER_target.
"""
import sys, glob, numpy as np, pandas as pd
from scipy import signal, special
from keysight.ads import dataset

args = [a for a in sys.argv[1:] if '=' not in a]
kw = dict(a.split('=', 1) for a in sys.argv[1:] if '=' in a)
CFG = dict(node=kw.get('node', 'N__22'), GBd=float(kw.get('GBd', 106.25)) * 1e9,
           ntaps=int(kw.get('ntaps', 15)), npre=int(kw.get('npre', 3)), dfe=int(kw.get('dfe', 0)), SER_t=float(kw.get('ser', 4.8e-4)),
           win_off=0.05, win_w=0.04, skip_ns=3.0, spui=64)
CFG['fbt'] = float(kw['fbt']) * 1e9 if 'fbt' in kw else CFG['GBd'] / 2

def Q(x):    return 0.5 * special.erfc(x / np.sqrt(2))
def Qinv(p): return np.sqrt(2) * special.erfcinv(2 * p)

def load(path, node, pt=None):
    with dataset.open(path) as ds:
        for name, vb in ds.items():
            df = vb.to_dataframe()
            if node in df.columns and 'time' in df.index.names:
                sw = [n for n in df.index.names if n != 'time']
                df = df.reset_index()
                if sw:                                   # parameter sweep: pick point pt
                    groups = list(df.groupby(sw, sort=False))
                    if pt is None:
                        raise SystemExit(f'{len(groups)} sweep points over {sw}; pass pt=<0..{len(groups)-1}>')
                    key, df = groups[pt]
                    key = key if isinstance(key, tuple) else (key,)
                    print('SWEEP ' + ' '.join(f'{n}={v:g}' for n, v in zip(sw, key)))
                return df['time'].values.astype(float), np.real(df[node].values).astype(float)
    raise SystemExit(f'{node} vs time not found in {path}')

# ---------------------------------------------------------------- waveform prep
t, p = load(args[0], CFG['node'], int(kw['pt']) if 'pt' in kw else None)
T = 1 / CFG['GBd']; spui = CFG['spui']; dt = T / spui
tu = np.arange(t[0], t[-1], dt); x = np.interp(tu, t, p)
f = np.fft.rfftfreq(len(x), dt)
b, a = signal.bessel(4, 2 * np.pi * CFG['fbt'], 'low', analog=True, norm='mag')
H = signal.freqs(b, a, 2 * np.pi * f)[1]
y = np.fft.irfft(np.fft.rfft(x - x.mean()) * H, len(x)) + x.mean()
k0 = int(CFG['skip_ns'] * 1e-9 / dt); k1 = len(y) - int(0.5e-9 / dt)
y = y[k0:k1]; tu = tu[k0:k1]
N = len(y) // spui - 2
Pave = y.mean()

# ---------------------------------------------------------------- symbol recovery
def decide(v, th): return np.searchsorted(th, v)
def phase_quality(pc):
    v = y[pc + spui * np.arange(N)]
    lo, hi = np.percentile(v, [3, 97]); th = Pave + np.array([-1, 0, 1]) * (hi - lo) / 3
    s = decide(v, th); m = np.array([v[s == k].mean() if np.any(s == k) else 0 for k in range(4)])
    return np.var(m) / (np.mean([v[s == k].var() for k in range(4) if np.sum(s == k) > 1]) + 1e-30), s
qual = [phase_quality(pc)[0] for pc in range(spui)]
pb = int(np.argmax(qual)); s = phase_quality(pb)[1]
per = None
for P in range(20, min(2000, N // 2)):
    if np.mean(s[:-P] == s[P:]) > 0.97: per = P; break
if per:   # majority vote across pattern periods -> error-free reference symbols
    reps = N // per; blk = s[:reps * per].reshape(reps, per)
    ref = np.array([np.bincount(c, minlength=4).argmax() for c in blk.T])
    s = np.resize(ref, N); nerr = int(np.sum(blk != ref))
else:
    nerr = -1

if 'ref' in kw:   # true symbols from a clean drive-signal node, aligned to Popt by cross-correlation
    trf, prf = load(args[0], kw['ref'], int(kw['pt']) if 'pt' in kw else None)
    r = np.interp(tu, trf, prf); rm_ = r.mean()
    def qual_r(pc):
        v = r[pc + spui * np.arange(N)]
        lo, hi = np.percentile(v, [3, 97]); th = rm_ + np.array([-1, 0, 1]) * (hi - lo) / 3
        sr = decide(v, th); m = np.array([v[sr == k].mean() if np.any(sr == k) else 0 for k in range(4)])
        return np.var(m) / (np.mean([v[sr == k].var() for k in range(4) if np.sum(sr == k) > 1]) + 1e-30), sr
    pref = int(np.argmax([qual_r(pc)[0] for pc in range(spui)])); sr = qual_r(pref)[1]
    M = N - 25; L = sr[:M] - 1.5
    best = (0, 0)
    for d in range(0, 20 * spui):
        c = np.corrcoef(y[pref + d + spui * np.arange(M)], L)[0, 1]
        if abs(c) > abs(best[1]): best = (d, c)
    d, cbest = best
    k = (pref + d) // spui; pb = (pref + d) % spui
    s = np.roll(sr, k)
    if cbest < 0: s = 3 - s
    sold = decide(y[pb + spui * np.arange(N)], Pave + np.array([-1, 0, 1]) * (np.percentile(y, 97) - np.percentile(y, 3)) / 3)
    nerr = int(np.sum(sold[k + 2:N - 2] != s[k + 2:N - 2]))
    print(f"reference symbols from node {kw['ref']}: delay {(d) / spui:.2f} UI, corr {cbest:+.3f}, raw slicer disagreements {nerr}")

# crossing-based eye centre (middle-threshold crossings of 0<->3 and 1<->2 transitions)
sv = y[pb + spui * np.arange(N)]
cr = []
for n in range(1, N - 1):
    if {s[n - 1], s[n]} in ({0, 3}, {1, 2}):
        seg = y[pb + spui * (n - 1): pb + spui * n + 1] - Pave
        i = np.where(np.diff(np.sign(seg)) != 0)[0]
        if len(i): cr.append((pb + spui * (n - 1) + i[0]) % spui)
ang = np.angle(np.mean(np.exp(2j * np.pi * np.array(cr) / spui)))
pcross = int(round((ang / (2 * np.pi) * spui + spui / 2))) % spui

# ---------------------------------------------------------------- noise enhancement
th_ = np.arange(0, 40 * T, dt)
hbt = signal.impulse((b, a), T=th_)[1]
Rr = np.correlate(hbt, hbt, 'full')[len(hbt) - 1:]
Rk = np.array([Rr[k * spui] if k * spui < len(Rr) else 0 for k in range(CFG['ntaps'])])
def ceq(c):
    n = len(c); M = np.array([[Rk[abs(i - j)] for j in range(n)] for i in range(n)])
    return float(c @ M @ c / Rk[0])

# ---------------------------------------------------------------- TDECQ at one eye centre
Qt = Qinv(CFG['SER_t'] / 1.5)
nt, npre = CFG['ntaps'], CFG['npre']
nn = np.arange(max(nt, 16) + 2, N - max(nt, 16) - 2)                     # usable symbol indices
def tdecq_at(pc):
    # centre-phase samples of unequalised signal, label reference: symbol n at index n*spui+pb
    off = pc - pb
    if off > spui // 2: off -= spui
    if off < -spui // 2: off += spui
    idx0 = nn * spui + pb + off
    v0 = y[idx0]
    # steady-state levels (OMAouter definition): centre of runs of identical symbols
    def run_mask(k, r):
        m = np.ones(len(nn), bool)
        for j in range(-r, r + 1): m &= s[nn + j] == k
        return m
    # linear ISI fit v[n] = sum_j h_j u[n-j] + c, then remove neighbour ISI -> steady levels
    u = s.astype(float) - 1.5
    J = range(-5, 16)
    Xi = np.stack([u[nn - j] for j in J] + [np.ones(len(nn))], 1)
    h = np.linalg.lstsq(Xi, v0, rcond=None)[0]
    isi = sum(h[q] * u[nn - j] for q, j in enumerate(J) if j != 0)
    hsum = h[:-1].sum(); hmain = h[list(J).index(0)]
    # steady state of symbol k = (isolated main response) + all other taps also at symbol k
    lev = np.array([np.mean((v0 - isi)[s[nn] == k]) + (hsum - hmain) * (k - 1.5) for k in range(4)])
    OMA = lev[3] - lev[0]
    X = np.stack([y[idx0 - (i - npre) * spui] for i in range(nt)], 1)
    d = lev[s[nn]]
    if CFG['dfe']:
        X = np.hstack([X, -(lev[s[nn - 1]] - (lev[0] + lev[3]) / 2)[:, None]])
    A = X.T @ X; m = X.shape[1]
    K = np.zeros((m + 1, m + 1)); K[:m, :m] = A; K[:m, m] = K[m, :m] = np.r_[np.ones(nt), np.zeros(m - nt)]
    sol = np.linalg.solve(K, np.r_[X.T @ d, 1.0]); c = sol[:nt]; bdfe = sol[nt] if CFG['dfe'] else 0.0
    def eq(ph):   # equalised samples at phase offset ph (samples) from centre
        idx = idx0 + ph
        e = sum(c[i] * y[idx - (i - npre) * spui] for i in range(nt))
        return e - bdfe * (lev[s[nn - 1]] - (lev[0] + lev[3]) / 2)
    th = (lev[0] + lev[3]) / 2 + np.array([-1, 0, 1]) * OMA / 3
    lab = s[nn]
    def ser_win(center, sig):
        hw = CFG['win_w'] * spui / 2
        phs = [ph for ph in range(-spui // 2, spui // 2) if abs(ph - center) <= hw]
        tot = 0
        for ph in phs:
            v = eq(ph)
            e = np.where(lab > 0, Q((v - th[np.clip(lab - 1, 0, 2)]) / sig), 0) + \
                np.where(lab < 3, Q((th[np.clip(lab, 0, 2)] - v) / sig), 0)
            tot += e.mean()
        return tot / len(phs)
    cL, cR = -CFG['win_off'] * spui, CFG['win_off'] * spui
    lo, hi = 1e-6 * OMA, OMA
    if kw.get('thr') == 'opt':
        # thresholds optimised (each one between its two levels) to minimise the SER in the windows
        hw = CFG['win_w'] * spui / 2
        VW = [np.concatenate([eq(q) for q in range(-spui // 2, spui // 2) if abs(q - cw) <= hw]) for cw in (cL, cR)]
        LW = [np.tile(lab, len(v) // len(lab)) for v in VW]
        def ser_opt(sig):
            tot = np.zeros(2)
            for j in range(3):
                cand = np.linspace(lev[j], lev[j + 1], 81)[1:-1]
                e = np.array([(Q((cand[None, :] - v[l == j][:, None]) / sig).sum(0) +
                               Q((v[l == j + 1][:, None] - cand[None, :]) / sig).sum(0)) / len(v)
                              for v, l in zip(VW, LW)])
                tot += e[:, np.argmin(e.sum(0))]
            return tot.max()
        for _ in range(40):
            sig = np.sqrt(lo * hi)
            if ser_opt(sig) > CFG['SER_t']: hi = sig
            else: lo = sig
    else:
     for _ in range(60):                                  # bisection on post-EQ sigma
        sig = np.sqrt(lo * hi)
        if max(ser_win(cL, sig), ser_win(cR, sig)) > CFG['SER_t']: hi = sig
        else: lo = sig
    sig_post = np.sqrt(lo * hi); C = ceq(c)
    sig_G = sig_post / np.sqrt(C); sig_ideal = OMA / (6 * Qt)
    closed = sig_post < 1e-5 * OMA                       # SER target unreachable even without noise
    # graded metric: worst inner-eye opening (0.1% / 99.9% of each level) in the two windows, / (OMA/3)
    eo = np.inf
    for cw in (cL, cR):
        for ph in [q for q in range(-spui // 2, spui // 2) if abs(q - cw) <= CFG['win_w'] * spui / 2]:
            v = eq(ph)
            for j in range(3):
                eo = min(eo, np.quantile(v[lab == j + 1], 1e-3) - np.quantile(v[lab == j], 1 - 1e-3))
    return dict(TDECQ=np.inf if closed else 10 * np.log10(sig_ideal / sig_G), OMA=OMA, lev=lev, c=c,
                bdfe=bdfe, Ceq=C, sigG=sig_G, eq=eq, idx0=idx0, EO=eo / (OMA / 3))

rc = tdecq_at(pcross)
if kw.get('fast'):
    sweep = [(pcross, rc['TDECQ'])]; pmin, rm = pcross, rc
else:
    sweep = [(pc, tdecq_at(pc)['TDECQ']) for pc in range(spui)]
    pmin, _ = min(sweep, key=lambda z: z[1]); rm = tdecq_at(pmin)

lev = rc['lev']
ER = 10 * np.log10(lev[3] / lev[0]) if lev[0] > 0 else np.nan
RLM = min(3 * (lev[1] - lev[0]), 3 * (lev[2] - lev[1]), 3 * (lev[3] - lev[2])) / (lev[3] - lev[0])
uip = lambda pc: ((pc - pcross + spui // 2) % spui - spui // 2) / spui
print(f"node {CFG['node']}  {CFG['GBd']/1e9:g} GBd  BT {CFG['fbt']/1e9:g} GHz  FFE {nt} taps ({npre} pre)"
      f"{' + 1-tap DFE' if CFG['dfe'] else ''}  SER_t {CFG['SER_t']:g} (Qt {Qt:.3f})")
print(f"symbols {N}  pattern period {per}  slicer errors vs majority {nerr}")
print(f"Pave {Pave:.4f} mW ({10*np.log10(Pave):.2f} dBm)  OMAouter {rc['OMA']:.4f} mW ({10*np.log10(rc['OMA']):.2f} dBm)"
      f"  ER {ER:.2f} dB  RLM {RLM:.3f}")
print(f"levels mW {np.round(lev, 4)}")
print(f"TDECQ @ crossing-centre  = {rc['TDECQ']:.2f} dB   Ceq {rc['Ceq']:.3f}")
print(f"TDECQ min over centre    = {rm['TDECQ']:.2f} dB at {uip(pmin):+.3f} UI")
print("FFE taps:", np.round(rc['c'], 4), f" DFE b={rc['bdfe']:.4f}" if CFG['dfe'] else '')
print(f"eye opening (worst inner eye, 0.1%..99.9%, /(OMA/3)) = {rc['EO']:.3f}   (1 = ideal, <0 = closed)")
print(f"RESULT TDECQ={rc['TDECQ']:.3f} TDECQmin={rm['TDECQ']:.3f} EO={rc['EO']:.4f} OMA_dBm={10*np.log10(rc['OMA']):.3f}"
      f" ER_dB={ER:.3f} RLM={RLM:.4f} Pave_dBm={10*np.log10(Pave):.3f}")

# ---------------------------------------------------------------- outputs
if len(args) > 1:
    eqw = np.full_like(y, np.nan)
    for ph in range(-spui // 2, spui // 2):
        eqw[rc['idx0'] + ph] = rc['eq'](ph)
    ok = ~np.isnan(eqw)
    with dataset.create_dataset(args[1]) as ds:
        ds.create_varblock_from_dataframe('TDECQ', pd.DataFrame({
            'TDECQ_dB': [rc['TDECQ']], 'TDECQ_min_dB': [rm['TDECQ']], 'OMAouter_mW': [rc['OMA']],
            'OMAouter_dBm': [10 * np.log10(rc['OMA'])], 'Pave_dBm': [10 * np.log10(Pave)], 'ER_dB': [ER],
            'RLM': [RLM], 'Ceq': [rc['Ceq']], 'P0_mW': [lev[0]], 'P1_mW': [lev[1]], 'P2_mW': [lev[2]],
            'P3_mW': [lev[3]], 'GBd': [CFG['GBd']], 'SER_target': [CFG['SER_t']]},
            index=pd.Index([0], name='index')))
        ds.create_varblock_from_dataframe('TDECQ_vs_centre', pd.DataFrame(
            {'TDECQ_vs_centre_dB': [z[1] for z in sweep]}, index=pd.Index([uip(z[0]) for z in sweep], name='centre_UI')).sort_index())
        ds.create_varblock_from_dataframe('FFE_taps', pd.DataFrame(
            {'tap': rc['c']}, index=pd.Index(np.arange(nt) - npre, name='tap_index')))
        ds.create_varblock_from_dataframe('Popt_waveforms', pd.DataFrame(
            {'Popt_BT': y[ok], 'Popt_EQ': eqw[ok]}, index=pd.Index(tu[ok], name='time')))
    print('wrote', args[1])

if 'png' in kw:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
    ph = np.arange(-spui, spui) / spui
    E = np.stack([rc['eq'](q) for q in range(-spui, spui)])          # 2 UI centred on eye centre
    Y = np.stack([y[rc['idx0'] + q] for q in range(-spui, spui)])
    for k, (ttl, M) in enumerate([(f"Bessel-Thomson {CFG['fbt']/1e9:g} GHz (no EQ)", Y), ('After reference FFE', E)]):
        ax[k].plot(ph, M[:, :800], 'b', alpha=0.04, lw=0.6)
        for th in (rc["lev"][0] + rc["lev"][3]) / 2 + np.array([-1, 0, 1]) * rc['OMA'] / 3: ax[k].axhline(th, color='r', lw=0.6, ls='--')
        ax[k].set_title(ttl); ax[k].set_xlabel('UI'); ax[k].set_ylabel('Popt (mW)')
    for sgn in (-1, 1):
        ax[1].axvspan(sgn * CFG['win_off'] - CFG['win_w'] / 2, sgn * CFG['win_off'] + CFG['win_w'] / 2, color='g', alpha=0.2)
    xs = sorted(sweep, key=lambda z: uip(z[0]))
    ax[2].plot([uip(z[0]) for z in xs], [z[1] for z in xs], 'k.-')
    ax[2].set_xlabel('window-pair centre vs crossing centre (UI)'); ax[2].set_ylabel('TDECQ (dB)')
    ax[2].set_title(f"TDECQ {rc['TDECQ']:.2f} dB (min {rm['TDECQ']:.2f})"); ax[2].grid(alpha=.3); ax[2].set_ylim(0, 10)
    fig.tight_layout(); fig.savefig(kw['png'], dpi=110); print('png', kw['png'])
