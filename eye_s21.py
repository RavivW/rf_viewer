"""Eye diagrams from frequency-domain data for rf_viewer (button "Eye diagram...").

A PRBS pattern (NRZ, or Gray-coded PAM4 "PRBSnQ") is passed through each complex transfer curve
H(f) (S21) and the result is folded on the symbol period.  Linear response only: no driver or
modulator non-linearity, no simulated noise.  TDECQ (PAM4) / TDEC (NRZ) follow the IEEE 802.3
method (reference receiver, histogram windows, noise added until the target error rate).
"""
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, ttk

import numpy as np
from scipy import signal, special
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.colors import LogNorm
from matplotlib.figure import Figure

SPS = 64            # samples per symbol
MAXSYM = 32767      # longer patterns (PRBS23, PRBS31): only the first MAXSYM symbols are used
TAPS = {7: (7, 6), 9: (9, 5), 11: (11, 9), 13: (13, 12, 2, 1), 15: (15, 14), 23: (23, 18), 31: (31, 28)}
NTAP, MAXPRE = 15, 3                  # PAM4 reference equaliser
SER_PAM4, BER_NRZ = 4.8e-4, 5e-5      # target error rates of TDECQ / TDEC
# driver of the ADS EAM PAM4 cells: 4th-order Bessel low-pass (-3 dB at GBd/2), FFE taps, 1 ps source edge.
# The ADS filter is lossless, so what it stops is reflected: S22 = F(s)/E(s), S21 = E(0)/E(s) (s = j f/f3dB;
# F fitted to an ADS S-parameter run of LPF_Bessel, N = 4)
ADS_F = (-1.0, -3.837847, -6.245628, -4.201226, 0.0)      # highest power first
ADS_FFE = (1.25, -0.25)               # main, post-cursor (one symbol later)
ADS_RISE_PS = 1.0

HELP = """Eye height: smallest clear vertical gap between two neighbouring levels at the sampling instant (time 0).  Larger = more margin.
Swing: highest minus lowest point of the waveform, with overshoot and ringing.  % of swing: eye height / swing (perfect channel: NRZ 100 %, PAM4 33 %).
TDECQ (PAM4): extra optical power in dB needed, compared with an ideal transmitter of the same OMA, to reach SER 4.8e-4.  Lower is better; slightly below 0 means Ceq < 1.
TDEC (NRZ): the same penalty for NRZ, at BER 5e-5 and without equaliser.
OMA: optical modulation amplitude, top level minus bottom level (levels reached within a few symbols, measured after the receiver).\nER: extinction ratio, top / bottom level in dB.
Ceq: how much the equaliser amplifies receiver noise (1 = not at all)."""


def prbs(order, nbits):
    """nbits of the PRBS of the given order (one period is 2**order - 1 bits)."""
    taps = TAPS[order]
    period = 2 ** order - 1
    warm = 0 if period <= MAXSYM else 5000            # skip the all-ones start of a long pattern
    need = min(nbits, period) + warm
    bits = [1] * order
    for i in range(order, need):
        v = 0
        for k in taps:
            v ^= bits[i - k]
        bits.append(v)
    return np.resize(np.array(bits[warm:], dtype=np.int8), nbits)


def pattern(order, levels):
    """(symbol values 0 ... levels-1, description)."""
    period = 2 ** order - 1
    n = min(period, MAXSYM)
    part = f"one full period, {n} symbols" if period <= MAXSYM else f"first {n} symbols only"
    if levels == 2:
        return prbs(order, n).astype(int), f"PRBS{order} ({part})"
    b = prbs(order, 2 * n).reshape(-1, 2)
    gray = np.array([[0, 1], [3, 2]])                  # 00, 01, 11, 10 -> 0, 1, 2, 3
    return gray[b[:, 0], b[:, 1]], f"PRBS{order}Q, Gray coded ({part})"


def ads_filter(f, f3):
    """(S21, S22) of the ADS driver's Bessel low-pass with -3 dB at f3."""
    b, a = signal.bessel(4, 1.0, "low", analog=True, norm="mag")
    s = 1j * np.asarray(f) / f3
    e = np.polyval(a, s)
    return b[0] / e, np.polyval(ADS_F, s) / e


def synth(f, h, gbd, sym_int, levels=4, rise_ps=0.0, ads_driver=False, load=None, pre=True):
    """(t in UI from -1 to 1, value) of the eye at the output of H(f); levels sent are 0 ... 1.

    f in Hz (ascending), h complex.  Below f[0] the magnitude is held and the phase goes to 0;
    above f[-1] the response is taken as zero.  rise_ps: 20-80 % time of a Gaussian source edge.
    ads_driver: add the FFE and the Bessel low-pass of the ADS driver in front of H.  load: (f, S11) of the
    circuit input; with it the signal bouncing between the filter and the input is included.
    pre: False leaves the driver's pre-emphasis out (taps 1 / 0) and keeps the rest of the driver."""
    nsym = len(sym_int)
    n = nsym * SPS
    fs = gbd * 1e9 * SPS
    sym = sym_int / (levels - 1)
    fr = np.fft.rfftfreq(n, 1 / fs)
    mag = np.interp(fr, f, np.abs(h), right=0.0)
    ph = np.unwrap(np.angle(h))
    if f[0] > 0:                                       # anchor the phase at DC
        ph0 = ph[0] - f[0] * (ph[1] - ph[0]) / (f[1] - f[0])
        ph = ph - 2 * np.pi * np.round(ph0 / (2 * np.pi))
        fa, pa = np.r_[0.0, f], np.r_[np.pi * np.round((ph0 - 2 * np.pi * np.round(ph0 / (2 * np.pi))) / np.pi), ph]
    else:
        fa, pa = f, ph
    tf = mag * np.exp(1j * np.interp(fr, fa, pa))
    if rise_ps > 0:                                    # Gaussian edge: 20-80 % time = 1.683 sigma
        sigma = rise_ps * 1e-12 / 1.683
        tf = tf * np.exp(-2 * (np.pi * fr * sigma) ** 2)
    x = np.repeat(sym, SPS)
    drive = x
    if ads_driver:                                     # FFE keeps the settled levels (main + post = 1)
        main, post = ADS_FFE if pre else (1.0, 0.0)
        drive = np.repeat(main * sym + post * np.roll(sym, 1), SPS)
        s21, s22 = ads_filter(fr, gbd * 1e9 / 2)
        tf = tf * s21
        if load is not None:
            fl, g = load
            tf = tf / (1 - s22 * (np.interp(fr, fl, g.real) + 1j * np.interp(fr, fl, g.imag)))
    y = np.fft.irfft(np.fft.rfft(drive) * tf, n)
    # line the output up with the sent symbols, so that the widest part of the eye is in the centre
    lag = int(np.argmax(np.fft.irfft(np.fft.rfft(y - y.mean()) * np.conj(np.fft.rfft(x - x.mean())), n)))
    y = np.roll(y, -lag)
    best = max(range(-SPS // 2, SPS // 2), key=lambda k: opening(y[(np.arange(nsym) * SPS + SPS // 2 + k) % n],
                                                               sym, levels))
    y = np.roll(y, -best)
    height = opening(y[np.arange(nsym) * SPS + SPS // 2], sym, levels)
    t = np.mod(np.arange(n) / SPS - 0.5 + 1, 2) - 1     # 0 = centre of a symbol
    return t, y, height


def opening(samples, sym, levels):
    """Smallest vertical eye opening at the sampling instant (negative: closed)."""
    idx = np.rint(sym * (levels - 1)).astype(int)
    lo = np.array([samples[idx == k].min() for k in range(levels)])
    hi = np.array([samples[idx == k].max() for k in range(levels)])
    return float(np.min(lo[1:] - hi[:-1]))


def qfunc(x):
    return 0.5 * special.erfc(x / np.sqrt(2))


def tdecq(p, sym, gbd, levels):
    """TDECQ (levels=4) or TDEC (levels=2) of the periodic optical waveform p [mW].

    sym: sent symbols, symbol k centred at sample k*SPS + SPS//2.  Returns a dict with the penalty
    (inf: target error rate not reachable), OMA, the middle and outer levels lo / hi, Ceq and the
    waveform after receiver and equaliser, aligned in the same way.

    The levels are those reached within a few symbols (linear fit of 5 symbols before to 15 after),
    as a scope measures them; a slower tail of the channel is not part of OMA."""
    n, nsym = len(p), len(sym)
    fr = np.fft.rfftfreq(n, 1 / (gbd * 1e9 * SPS))
    f3 = gbd * 1e9 * (0.5 if levels == 4 else 0.75)     # 4th-order Bessel-Thomson reference receiver
    b, a = signal.bessel(4, 2 * np.pi * f3, "low", analog=True, norm="mag")
    bt = signal.freqs(b, a, 2 * np.pi * fr)[1]
    y = np.fft.irfft(np.fft.rfft(p) * bt, n)
    base = np.arange(nsym) * SPS + SPS // 2
    u = sym / (levels - 1) - 0.5
    spec = np.fft.rfft(np.repeat(u - u.mean(), SPS))
    delay = int(np.argmax(np.fft.irfft(np.fft.rfft(y - y.mean()) * np.conj(spec), n)))
    delay = (delay + n // 2) % n - n // 2
    X = np.stack([np.roll(u, j) for j in range(-5, 16)] + [np.ones(nsym)], 1)
    at = max(range(delay - SPS // 2, delay + SPS // 2),          # sampling instant: largest main tap
             key=lambda off: float(u @ y[(base + off) % n]))
    fit = np.linalg.lstsq(X, y[(base + at) % n], rcond=None)[0]
    oma, mid = float(fit[:-1].sum()), float(fit[-1])
    want = mid + oma * u
    nt, npres = (NTAP, range(MAXPRE + 1)) if levels == 4 else (1, [0])
    cands = []
    for off in range(delay - SPS // 2, delay + SPS // 2, 2):
        for npre in npres:
            x = np.stack([y[(base + off - (i - npre) * SPS) % n] for i in range(nt)], 1)
            if nt == 1:
                c = np.ones(1)
            else:                                       # least squares, sum of taps = 1
                k = np.zeros((nt + 1, nt + 1))
                k[:nt, :nt] = x.T @ x
                k[:nt, nt] = k[nt, :nt] = 1
                c = np.linalg.solve(k, np.r_[x.T @ want, 1.0])[:nt]
            cands.append((np.mean((x @ c - want) ** 2), off, npre, c))
    cands.sort(key=lambda z: z[0])
    th = mid + oma * ((np.arange(levels - 1) + 0.5) / (levels - 1) - 0.5)
    centre, width = (0.05, 0.04) if levels == 4 else (0.10, 0.04)
    windows = [[q for q in range(-SPS // 2, SPS // 2) if abs(q - w * SPS) <= width * SPS / 2]
               for w in (-centre, centre)]
    target = SER_PAM4 if levels == 4 else BER_NRZ
    qt = np.sqrt(2) * special.erfcinv(2 * (target / 1.5 if levels == 4 else target))
    up = np.where(sym < levels - 1, th[np.minimum(sym, levels - 2)], np.inf)
    down = np.where(sym > 0, th[np.maximum(sym - 1, 0)], -np.inf)
    power = np.abs(bt) ** 2
    best = None
    for _, off, npre, c in cands[:8]:
        eq = sum(c[i] * np.roll(y, (i - npre) * SPS) for i in range(len(c)))
        eq = np.roll(eq, -off)
        vs = [[eq[(base + q) % n] for q in w] for w in windows]

        def errors(sig):
            return max(np.mean([np.mean(qfunc((v - down) / sig) + qfunc((up - v) / sig)) for v in w])
                       for w in vs)

        lo, hi = 1e-6 * oma, oma
        if errors(lo) > target:
            sig = 0.0
        else:
            for _i in range(30):
                sig = np.sqrt(lo * hi)
                lo, hi = (lo, sig) if errors(sig) > target else (sig, hi)
            sig = lo
        cf = sum(c[i] * np.exp(-2j * np.pi * fr * (i - npre) / (gbd * 1e9)) for i in range(len(c)))
        ceq = float(np.sum(power * np.abs(cf) ** 2) / np.sum(power))
        noise = sig / np.sqrt(ceq)                      # noise tolerated at the equaliser input
        if best is None or noise > best[0]:
            best = (noise, ceq, eq)
    noise, ceq, eq = best
    value = 10 * np.log10(oma / (2 * (levels - 1) * qt) / noise) if noise > 0 else np.inf
    return dict(value=value, ceq=ceq, wave=eq, oma=oma, mid=mid, lo=mid - oma / 2, hi=mid + oma / 2)


class S21EyeWindow:
    def __init__(self, root, path, curves, formulas=None, loads=None):
        """curves: {label: (f in Hz, complex H)}; formulas: {label: how H was calculated}."""
        self.path, self.curves, self.formulas = Path(path), curves, formulas or {}
        self.loads = loads or {}                       # {label: (f, S11)} for the ADS driver option
        title = self.path.name
        self.win = win = tk.Toplevel(root)
        win.title("Eye from S21 - " + title)
        win.geometry(f"1500x{min(980, win.winfo_screenheight() - 90)}")
        bar = ttk.Frame(win)
        bar.pack(side="top", fill="x", padx=6, pady=4)
        self.gbd = self._entry(bar, "GBd:", "112")
        ttk.Label(bar, text="Format:").pack(side="left", padx=(8, 2))
        self.fmt = ttk.Combobox(bar, state="readonly", width=6, values=["PAM4", "NRZ"])
        self.fmt.set("PAM4")
        self.fmt.pack(side="left")
        self.fmt.bind("<<ComboboxSelected>>", lambda _e: self.draw())
        ttk.Label(bar, text="PRBS:").pack(side="left", padx=(8, 2))
        self.order = ttk.Combobox(bar, state="readonly", width=4, values=list(TAPS))
        self.order.set(13)
        self.order.pack(side="left")
        self.order.bind("<<ComboboxSelected>>", lambda _e: self.draw())
        self.rise = self._entry(bar, "Source rise time 20-80 % [ps]:", "0")
        self.pavg = self._entry(bar, "TX average power [mW]:", "1")
        self.er = self._entry(bar, "TX static ER [dB]:", "4")
        self.ads = tk.BooleanVar(value=False)
        ttk.Checkbutton(bar, text="ADS driver", variable=self.ads,
                        command=self._ads_toggled).pack(side="left", padx=(8, 0))
        self.pre = tk.BooleanVar(value=True)          # part of the ADS driver; no effect without it
        ttk.Checkbutton(bar, text="pre-emphasis", variable=self.pre,
                        command=self.draw).pack(side="left", padx=(8, 0))
        ttk.Button(bar, text="Draw", command=self.draw).pack(side="left", padx=8)
        ttk.Button(bar, text="Save picture...", command=self.save).pack(side="left")
        self.status = tk.StringVar()
        ttk.Label(win, textvariable=self.status, anchor="w").pack(side="bottom", fill="x", padx=6, pady=2)
        self.fig = Figure(figsize=(12, 5), constrained_layout=True)
        self.canvas = FigureCanvasTkAgg(self.fig, master=win)
        NavigationToolbar2Tk(self.canvas, win).update()
        self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
        self.draw()

    def _entry(self, bar, label, value):
        ttk.Label(bar, text=label).pack(side="left", padx=(8, 2))
        e = ttk.Entry(bar, width=7)
        e.insert(0, value)
        e.pack(side="left")
        e.bind("<Return>", lambda _e: self.draw())
        return e

    def _ads_toggled(self):
        self.rise.delete(0, "end")
        self.rise.insert(0, f"{ADS_RISE_PS:g}" if self.ads.get() else "0")
        self.draw()

    def save(self):
        name = filedialog.asksaveasfilename(parent=self.win, initialfile="eye_s21.png",
                                            defaultextension=".png", filetypes=[("PNG", "*.png")])
        if name:
            self.fig.savefig(name, dpi=130)

    def draw(self):
        try:
            gbd, rise = float(self.gbd.get()), float(self.rise.get())
            pavg, er = float(self.pavg.get()), float(self.er.get())
            assert 1 <= gbd <= 1000 and 0 <= rise <= 1000 and pavg > 0 and 0 < er <= 30
        except (ValueError, AssertionError):
            self.status.set("Check the numbers: GBd 1-1000, rise time 0 or more, power above 0, ER 0-30 dB")
            return
        self.status.set("computing ...")
        self.win.update_idletasks()
        levels = 4 if self.fmt.get() == "PAM4" else 2
        sym, pat = pattern(int(self.order.get()), levels)
        name = "TDECQ" if levels == 4 else "TDEC"
        dc = {k: float(np.abs(h[0])) for k, (_f, h) in self.curves.items()}
        ref = max(dc, key=dc.get)                      # this curve gets exactly the entered ER
        ratio = 10 ** (er / 10)
        full = 2 * pavg * (ratio - 1) / (ratio + 1)
        self.fig.clear()
        axes = self.fig.subplots(2, len(self.curves), squeeze=False, sharey=True)
        for col, (label, (f, h)) in enumerate(self.curves.items()):
            if np.cos(np.angle(h[0])) < 0:             # inverting path: polarity does not matter here
                h = -h
            t, y, _ = synth(f, h, gbd, sym, levels, rise, self.ads.get(), self.loads.get(label), self.pre.get())
            p = pavg + full * (y - dc[label] / 2) / dc[ref]
            height = opening(p[np.arange(len(sym)) * SPS + SPS // 2], sym / (levels - 1), levels)
            state = (f"eye height {height:.3f} mW ({100 * height / np.ptp(p):.0f} % of {np.ptp(p):.3f} mW swing)"
                     if height > 0 else f"eye closed (swing {np.ptp(p):.3f} mW)")
            top, bottom = axes[0][col], axes[1][col]
            top.hist2d(t, p, bins=(2 * SPS, 300), cmap="turbo", norm=LogNorm())
            formula = self.formulas.get(label, "complex curve from the result file")
            top.set_title(f"{label}  =  {formula}\nbefore the receiver: {state}", fontsize=9)
            r = tdecq(p, sym, gbd, levels)
            oma, mid = r["oma"], r["mid"]
            bottom.hist2d(t, r["wave"], bins=(2 * SPS, 300), cmap="turbo", norm=LogNorm())
            for k in range(levels - 1):
                bottom.axhline(mid + oma * ((k + 0.5) / (levels - 1) - 0.5), color="k", lw=0.6, ls="--")
            value = f"{r['value']:.2f} dB" if np.isfinite(r["value"]) else "eye closed"
            lo, hi = r["lo"], r["hi"]
            er_text = f"{10 * np.log10(hi / lo):.2f} dB" if lo > 0 else "-"
            stage = "receiver + 15-tap FFE" if levels == 4 else "receiver"
            bottom.set_title(f"after {stage}:  {name} {value}" + (f"   Ceq {r['ceq']:.2f}" if levels == 4 else "")
                             + f"\nOMA {oma:.3f} mW ({10 * np.log10(oma):.2f} dBm)    ER {er_text}", fontsize=9)
            bottom.set_xlabel("time (UI)")
        for row in axes:
            row[0].set_ylabel("optical power [mW]")
        fmin = max(f[0] for f, _ in self.curves.values())
        fmax = min(f[-1] for f, _ in self.curves.values())
        points = min(len(f) for f, _ in self.curves.values())
        sch = self.path.parent / (self.path.name.split(".dat")[0] + ".sch")
        source = f"S21 from {self.path}" + (f"   (schematic {sch.name})" if sch.is_file() else "")
        rx = f"{gbd * (0.5 if levels == 4 else 0.75):g} GHz Bessel-Thomson"
        driver = (f"   |   ADS driver: Bessel {gbd / 2:g} GHz, "
                  + (f"FFE {ADS_FFE[0]:g} / {ADS_FFE[1]:g}, " if self.pre.get() else "NO pre-emphasis, ")
                  + ("with S11 reflections" if all(k in self.loads for k in self.curves)
                     else "NO S11 in the file: reflections left out") if self.ads.get() else "")
        self.fig.suptitle(
            f"{self.fmt.get()}  {gbd:g} GBd   |   pattern {pat}   |   source rise time {rise:g} ps{driver}\n{source}\n"
            f"{fmin / 1e6:g} MHz - {fmax / 1e9:g} GHz, {points} points   |   reference receiver {rx}\n"
            f"entered (assumed, not from S21): average {pavg:g} mW, static ER {er:g} dB (applies to {ref}; the others scale with "
            f"their low-frequency gain)", fontsize=10)
        self.fig.supxlabel(HELP, fontsize=8.5)
        note = ("Linear S21 estimate: no driver / modulator non-linearity, no RIN.  Equaliser taps are least-squares, "
                "not searched for minimum TDECQ, so a scope may read slightly lower.")
        if fmax < gbd * 1e9:
            note += "  WARNING: data stops below the symbol rate."
        self.status.set(note)
        self.canvas.draw_idle()
