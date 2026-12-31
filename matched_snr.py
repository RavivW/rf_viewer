"""Matched-filter SNR of a received pulse for rf_viewer (button "Matched filter SNR...").

VI : the ideal received pulse (voltage vs time, e.g. measured close to the transmitter).
VO : the pulse at the receiver output (simulated TRAN, no noise).
en : the receiver output noise density (simulated NOISE run, V/sqrt(Hz), one-sided).

    VIN = VI / max(VI)
    S   = peak over time of  integral VO(t) VIN(t - tau) dt          [V s]   (matched filter output, signal)
    N   = sqrt( integral_0^inf en(f)^2 |VIN(f)|^2 df )                [V s]   (matched filter output, noise rms)
    SNR = S / N (voltage ratio),  SNR power = (S / N)^2 = 20 log10(S / N) dB

VIN(f) is the continuous Fourier transform of VIN (units s).  The second result ("whitened") uses the filter
VIN*(f) / en(f)^2, which is the optimum when the noise is not white; for white noise both are equal.
"""
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure

MAX_GRID = 1 << 22


def _uniform(t, v, dt, n):
    """v(t) resampled on t[0] + k*dt, k < n  (0 after the end)."""
    tt = t[0] + dt * np.arange(n)
    return np.interp(tt, t, v, right=0.0)


def matched_snr(t_vi, vi, t_vo, vo, f_n, en, baseline=True, vo_zero=None):
    """-> dict(S, N, snr, snr_db, N_w, snr_w, snr_w_db, lag, out_frac, vin_max)"""
    t_vi, vi = np.asarray(t_vi, float), np.asarray(vi, float)
    t_vo, vo = np.asarray(t_vo, float), np.asarray(vo, float)
    f_n, en = np.asarray(f_n, float), np.asarray(en, float)
    ok = np.isfinite(t_vi) & np.isfinite(vi)
    t_vi, vi = t_vi[ok], vi[ok]
    ok = np.isfinite(t_vo) & np.isfinite(vo)
    t_vo, vo = t_vo[ok], vo[ok]
    ok = np.isfinite(f_n) & np.isfinite(en) & (f_n > 0)
    f_n, en = f_n[ok], np.abs(en[ok])
    for nm, t in (("VI", t_vi), ("VO", t_vo)):
        if t.size < 8:
            raise ValueError(f"{nm} has too few points")
    if f_n.size < 2:
        raise ValueError("The noise density has too few points")
    o = np.argsort(t_vi, kind="stable")
    t_vi, vi = t_vi[o], vi[o]
    o = np.argsort(t_vo, kind="stable")
    t_vo, vo = t_vo[o], vo[o]
    o = np.argsort(f_n, kind="stable")
    f_n, en = f_n[o], en[o]
    if baseline:                                              # the zero level: first 5 % of VI, and of VO unless a window is given
        vi = vi - np.median(vi[: max(3, vi.size // 20)])
        if vo_zero:
            w = (t_vo >= min(vo_zero)) & (t_vo <= max(vo_zero))
            if w.sum() < 3:
                raise ValueError("the VO zero-level window holds fewer than 3 points")
            vo = vo - np.median(vo[w])
        else:
            vo = vo - np.median(vo[: max(3, vo.size // 20)])
    top = vi.max() if vi.max() > 0 else vi[np.argmax(np.abs(vi))]
    if top == 0:
        raise ValueError("VI is zero")
    vin = vi / top
    d1, d2 = np.diff(t_vi), np.diff(t_vo)
    dt = min(np.median(d1[d1 > 0]), np.median(d2[d2 > 0]))
    n1, n2 = int((t_vi[-1] - t_vi[0]) / dt) + 2, int((t_vo[-1] - t_vo[0]) / dt) + 2
    n = 1 << int(np.ceil(np.log2(n1 + n2)))
    while n > MAX_GRID:                                       # very fine steps: coarser grid
        dt *= 2
        n1, n2 = int((t_vi[-1] - t_vi[0]) / dt) + 2, int((t_vo[-1] - t_vo[0]) / dt) + 2
        n = 1 << int(np.ceil(np.log2(n1 + n2)))
    x = np.fft.rfft(_uniform(t_vi, vin, dt, n1), n) * dt      # V s -> s (VIN is dimensionless)
    y = np.fft.rfft(_uniform(t_vo, vo, dt, n2), n) * dt       # V s
    f = np.fft.rfftfreq(n, dt)
    df = f[1] - f[0]
    e = np.interp(f, f_n, en)                                 # holds the end values outside the simulated range
    # plain matched filter H = X*
    corr = np.fft.irfft(y * np.conj(x), n) / dt               # = integral VO(t) VIN(t - tau) dt, circular but zero padded
    k = int(np.argmax(np.abs(corr)))
    S = abs(corr[k])
    lag = (k if k < n // 2 else k - n) * dt
    N = float(np.sqrt(np.trapezoid(e ** 2 * np.abs(x) ** 2, f)))
    # whitened matched filter H = X* / en^2, up to the highest simulated noise frequency
    band = f <= f_n[-1]                                       # below the first noise point the density is held
    ew = np.maximum(e, 1e-30)
    g = np.where(band, y * np.conj(x) / ew ** 2, 0.0)
    corr_w = np.fft.irfft(g, n) / dt
    Sw = float(np.max(np.abs(corr_w)))
    Nw = float(np.sqrt(np.trapezoid(np.where(band, np.abs(x) ** 2 / ew ** 2, 0.0), f)))
    snr_w = Sw / Nw if Nw > 0 else np.nan
    sp = np.abs(x[1:]) ** 2
    out = float(np.sum(sp[f[1:] > f_n[-1]]) / np.sum(sp)) if np.sum(sp) > 0 else 0.0
    snr = S / N if N > 0 else np.nan
    db = lambda r: 20 * np.log10(r) if r and r > 0 else np.nan
    return dict(S=S, N=N, snr=snr, snr_db=db(snr), snr_w=snr_w, snr_w_db=db(snr_w), lag=lag, out_frac=out,
                vin_max=float(top), t_vin=t_vi - t_vi[0], vin=vin, t_vo=t_vo - t_vo[0] + lag, vo=vo)


def _fmt(v):
    return "-" if v is None or not np.isfinite(v) else f"{v:.4g}"


class MatchedSnrWindow:
    """loader(path) -> data, series(data, name) -> (xname, [(label, x, y)]), names(data) -> list of variables"""

    def __init__(self, root, loader, series, names, cur_path=None, cur_data=None, vi_default=None, evalexpr=None, parse_number=None):
        self.loader, self.series, self.names, self.evalexpr = loader, series, names, evalexpr
        self.cur_path, self.cur_data = cur_path, cur_data
        self.vi = None                                        # (t, v, label)
        self.parse = parse_number or float
        self.runs = []                                        # dicts: label, result
        self.win = tk.Toplevel(root)
        self.win.title("Matched filter SNR")
        self.win.geometry("1000x720")
        top = ttk.LabelFrame(self.win, text="VI - the ideal pulse (CSV, time vs voltage)")
        top.pack(fill="x", padx=8, pady=(8, 2))
        self.vi_path, self.vi_var, self.vi_info = tk.StringVar(), tk.StringVar(), tk.StringVar()
        ttk.Entry(top, textvariable=self.vi_path, width=60).pack(side="left", padx=4, pady=4)
        ttk.Button(top, text="Browse...", command=self.pick_vi).pack(side="left")
        self.vi_cb = ttk.Combobox(top, textvariable=self.vi_var, width=18, state="readonly")
        self.vi_cb.pack(side="left", padx=4)
        self.vi_cb.bind("<<ComboboxSelected>>", lambda e: self.set_vi())
        ttk.Label(top, textvariable=self.vi_info).pack(side="left", padx=6)
        opt = ttk.Frame(self.win)
        opt.pack(fill="x", padx=8, pady=2)
        self.base_v = tk.BooleanVar(value=True)
        ttk.Checkbutton(opt, text="Subtract the zero level (first 5 % of VI and VO)", variable=self.base_v,
                        command=self.recalc).pack(side="left")
        self.z0, self.z1 = tk.StringVar(), tk.StringVar()
        ttk.Label(opt, text="   VO zero level from").pack(side="left")
        for var in (self.z0, self.z1):
            e = ttk.Entry(opt, textvariable=var, width=9)
            e.pack(side="left", padx=2)
            e.bind("<Return>", lambda ev: self.recalc())
            e.bind("<FocusOut>", lambda ev: self.recalc())
            if var is self.z0:
                ttk.Label(opt, text="to").pack(side="left")
        ttk.Label(opt, text="s (empty = first 5 %)").pack(side="left")
        ttk.Button(opt, text="Add run...", command=self.add_run).pack(side="left", padx=(20, 4))
        ttk.Button(opt, text="Remove", command=self.remove_run).pack(side="left")
        ttk.Button(opt, text="Copy table", command=self.copy_table).pack(side="left", padx=4)
        cols = ("label", "S", "N", "snr", "db", "dbw", "note")
        heads = (("label", "Run", 150), ("S", "S [V s]", 90), ("N", "N [V s]", 90), ("snr", "S / N", 80),
                 ("db", "SNR [dB]", 80), ("dbw", "whitened [dB]", 100), ("note", "Note", 330))
        fr = ttk.Frame(self.win)
        fr.pack(fill="x", padx=8, pady=4)
        self.tv = ttk.Treeview(fr, columns=cols, show="headings", height=7, selectmode="browse")
        for c, t, w in heads:
            self.tv.heading(c, text=t)
            self.tv.column(c, width=w, anchor="w" if c in ("label", "note") else "e")
        self.tv.pack(fill="x")
        self.tv.bind("<<TreeviewSelect>>", lambda e: self.draw())
        self.err = tk.StringVar()
        ttk.Label(self.win, textvariable=self.err, foreground="#c00000", justify="left").pack(anchor="w", padx=8)
        self.fig = Figure(figsize=(8, 5), dpi=100)
        self.cv = FigureCanvasTkAgg(self.fig, master=self.win)
        NavigationToolbar2Tk(self.cv, self.win).pack(fill="x")
        self.cv.get_tk_widget().pack(fill="both", expand=True)
        self.draw()
        if vi_default:
            self.vi_path.set(vi_default)
            self.load_vi(vi_default)

    # ---- VI
    def pick_vi(self):
        p = filedialog.askopenfilename(parent=self.win, title="VI (CSV)", filetypes=[("Data", "*.csv *.txt *.dat"), ("All", "*.*")])
        if p:
            self.vi_path.set(p)
            self.load_vi(p)

    def load_vi(self, p):
        try:
            self.vi_data = self.loader(p)
            nm = [n for n in self.names(self.vi_data)]
            self.vi_cb["values"] = nm
            if not nm:
                raise ValueError("no variables in the file")
            self.vi_var.set(nm[0])
            self.set_vi()
        except Exception as e:
            self.err.set(f"VI: {e}")

    def set_vi(self):
        try:
            xn, cur = self.series(self.vi_data, self.vi_var.get())
            _, x, y = cur[0]
            self.vi = (np.real(np.asarray(x, float)), np.real(np.asarray(y)), self.vi_var.get())
            self.vi_info.set(f"{len(x)} points, {x[0]:.4g} .. {x[-1]:.4g} s, max {np.max(np.real(y)):.4g}")
            self.err.set("")
            self.recalc()
        except Exception as e:
            self.err.set(f"VI: {e}")

    # ---- runs
    def add_run(self):
        dlg = tk.Toplevel(self.win)
        dlg.title("Add run")
        dlg.transient(self.win)
        v = {k: tk.StringVar() for k in ("label", "tpath", "tvar", "npath", "nvar")}
        v["label"].set(str(len(self.runs) + 1))
        if self.cur_path and self.cur_data is not None:
            dn = self.names(self.cur_data)
            if any("onoise" in n.lower() for n in dn):
                v["npath"].set(self.cur_path)
            else:
                v["tpath"].set(self.cur_path)
        cbs = {}

        def row(r, text, kp, kv):
            ttk.Label(dlg, text=text).grid(row=r, column=0, sticky="w", padx=6, pady=3)
            ttk.Entry(dlg, textvariable=v[kp], width=55).grid(row=r, column=1, padx=4)
            cb = ttk.Combobox(dlg, textvariable=v[kv], width=30, state="normal" if kv == "tvar" else "readonly")
            cb.grid(row=r, column=3, padx=4)
            cbs[kv] = cb

            def pick():
                p = filedialog.askopenfilename(parent=dlg)
                if p:
                    v[kp].set(p)
                    fill(kp, kv)
            ttk.Button(dlg, text="Browse...", command=pick).grid(row=r, column=2)

        def fill(kp, kv):
            try:
                d = self.loader(v[kp].get())
                nm = self.names(d)
                cbs[kv]["values"] = nm
                pref = [n for n in nm if (n.lower() == "v(onoise) [rthz]" or n.lower() == "v(onoise_spectrum) [rthz]")] \
                    if kv == "nvar" else [n for n in nm if n.lower().startswith("v(") and "noise" not in n.lower()]
                v[kv].set((pref or nm)[0] if nm else "")
            except Exception as e:
                messagebox.showerror("Matched filter SNR", str(e), parent=dlg)

        ttk.Label(dlg, text="Label (e.g. bandwidth)").grid(row=0, column=0, sticky="w", padx=6, pady=3)
        ttk.Entry(dlg, textvariable=v["label"], width=20).grid(row=0, column=1, sticky="w", padx=4)
        row(1, "VO file (TRAN)", "tpath", "tvar")
        row(2, "Noise file (NOISE, V/sqrt(Hz))", "npath", "nvar")
        ttk.Label(dlg, text="VO can be an expression, e.g.  V(X1)-V(X2)").grid(row=3, column=0, columnspan=4, sticky="w", padx=6)
        ttk.Label(dlg, text="A .step file gives one run per step (VO and noise with the same number of steps).").grid(
            row=4, column=0, columnspan=4, sticky="w", padx=6)
        for kp, kv in (("tpath", "tvar"), ("npath", "nvar")):
            if v[kp].get():
                fill(kp, kv)

        def ok():
            try:
                self.compute_run(v["label"].get(), v["tpath"].get(), v["tvar"].get(), v["npath"].get(), v["nvar"].get())
                dlg.destroy()
            except Exception as e:
                messagebox.showerror("Matched filter SNR", str(e), parent=dlg)
        bt = ttk.Frame(dlg)
        bt.grid(row=5, column=0, columnspan=4, pady=8)
        ttk.Button(bt, text="Add", command=ok).pack(side="left", padx=6)
        ttk.Button(bt, text="Cancel", command=dlg.destroy).pack(side="left")

    def compute_run(self, label, tpath, tvar, npath, nvar):
        if self.vi is None:
            raise ValueError("Load VI first")
        if not (tpath and tvar and npath and nvar):
            raise ValueError("Choose the VO and the noise file and variables")
        td, nd = self.loader(tpath), self.loader(npath)
        if tvar not in td.deps:                               # typed expression, e.g. V(X1)-V(X2)
            if not self.evalexpr:
                raise ValueError(f"{tvar} is not a variable of the file")
            tvar = self.evalexpr(td, tvar)
        vo_c = self.series(td, tvar)[1]
        en_c = self.series(nd, nvar)[1]
        if len(en_c) not in (1, len(vo_c)):
            raise ValueError(f"VO has {len(vo_c)} curves but the noise has {len(en_c)}")
        for i, (lb, x, y) in enumerate(vo_c):
            en = en_c[0] if len(en_c) == 1 else en_c[i]
            name = label if len(vo_c) == 1 else f"{label} {lb.split('[')[-1].rstrip(']') if '[' in lb else i + 1}"
            self.runs.append(dict(label=name, vo=(np.real(np.asarray(x, float)), np.real(np.asarray(y))),
                                  en=(np.real(np.asarray(en[1], float)), np.abs(np.asarray(en[2])))))
        self.recalc()

    def recalc(self):
        self.tv.delete(*self.tv.get_children())
        if self.vi is None:
            return
        errs = []
        for i, r in enumerate(self.runs):
            try:
                res = matched_snr(self.vi[0], self.vi[1], *r["vo"], *r["en"], baseline=self.base_v.get(), vo_zero=self.zero_window())
                r["res"] = res
                note = f"peak at lag {res['lag']:.4g} s"
                if res["out_frac"] > 0.01:
                    note += f"; {100 * res['out_frac']:.1f} % of the VIN spectrum is above the noise range"
            except Exception as e:
                r["res"] = None
                note = str(e)
                errs.append(f"{r['label']}: {e}")
            res = r["res"] or {}
            self.tv.insert("", "end", iid=str(i), values=(r["label"], _fmt(res.get("S")), _fmt(res.get("N")),
                           _fmt(res.get("snr")), _fmt(res.get("snr_db")), _fmt(res.get("snr_w_db")), note))
        self.err.set("; ".join(errs))
        self.draw()

    def zero_window(self):
        a, b = self.z0.get().strip(), self.z1.get().strip()
        if not a or not b:
            return None
        from_eng = self.parse
        return (from_eng(a), from_eng(b))

    def remove_run(self):
        for s in self.tv.selection():
            self.runs.pop(int(s))
        self.recalc()

    def copy_table(self):
        lines = ["Run\tS [V s]\tN [V s]\tS/N\tSNR [dB]\twhitened [dB]"]
        for r in self.runs:
            s = r.get("res") or {}
            lines.append("\t".join([r["label"]] + [_fmt(s.get(k)) for k in ("S", "N", "snr", "snr_db", "snr_w_db")]))
        self.win.clipboard_clear()
        self.win.clipboard_append("\n".join(lines))

    def draw(self):
        self.fig.clear()
        good = [r for r in self.runs if r.get("res")]
        sel = self.tv.selection()
        cur = self.runs[int(sel[0])] if sel and self.runs[int(sel[0])].get("res") else (good[-1] if good else None)
        ax1 = self.fig.add_subplot(211)
        ax2 = self.fig.add_subplot(212)
        if cur:
            res = cur["res"]
            ax1.plot(res["t_vin"], res["vin"], label="VIN (normalised VI)")
            ax1.plot(res["t_vo"], res["vo"] / np.max(np.abs(res["vo"])) if np.max(np.abs(res["vo"])) else res["vo"],
                     label=f"VO / max, run {cur['label']} (shifted by the lag)")
            ax1.set_xlabel("time [s]")
            ax1.legend(fontsize=8)
            ax1.grid(True, alpha=0.3)
        if good:
            try:
                xs = [float(r["label"]) for r in good]
            except ValueError:
                xs = list(range(len(good)))
                ax2.set_xticks(xs)
                ax2.set_xticklabels([r["label"] for r in good])
            o = np.argsort(xs)
            xs = np.asarray(xs)[o]
            ax2.plot(xs, [good[i]["res"]["snr_db"] for i in o], "o-", label="matched filter")
            ax2.plot(xs, [good[i]["res"]["snr_w_db"] for i in o], "s--", label="whitened")
            ax2.set_ylabel("SNR (power) [dB]")
            ax2.set_xlabel("run")
            ax2.legend(fontsize=8)
            ax2.grid(True, alpha=0.3)
        self.fig.tight_layout()
        self.cv.draw_idle()
