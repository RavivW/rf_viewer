"""Matched-filter SNR of a received pulse for rf_viewer (button "Matched filter SNR...").

VI : the ideal received pulse (voltage vs time, e.g. measured close to the transmitter).
VO : the pulse at the receiver output (simulated TRAN, no noise).
en : the receiver output noise density (simulated NOISE run, V/sqrt(Hz), one-sided).

    VIN = VI / max(VI)
    S   = peak over time of  integral VO(t) VIN(t - tau) dt          [V s]   (matched filter output, signal)
    N   = sqrt( integral_0^inf en(f)^2 |VIN(f)|^2 df )                [V s]   (matched filter output, noise rms)
    SNR = S / N (voltage ratio),  SNR power = (S / N)^2 = 20 log10(S / N) dB

VIN(f) is the continuous Fourier transform of VIN (units s).  The second result ("optimum") is the best any linear filter
could reach with this VO and this noise: SNR^2 = 4 * integral_0^inf |VO(f)|^2 / en(f)^2 df (filter VO*(f) / en(f)^2).
It is never below the matched-filter result; the difference shows what the filter matched to VI gives away.
"""
import csv
import re
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure
from matplotlib.ticker import EngFormatter

MAX_GRID = 1 << 22


def _uniform(t, v, dt, n):
    """v(t) resampled on t[0] + k*dt, k < n  (0 after the end)."""
    tt = t[0] + dt * np.arange(n)
    return np.interp(tt, t, v, right=0.0)


def matched_snr(t_vi, vi, t_vo, vo, f_n, en, baseline=True, vo_zero=None):
    """-> dict(S, N, snr, snr_db, snr_o, snr_o_db, lag, out_frac, vin_max)"""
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
    # optimum filter VO* / en^2, up to the highest simulated noise frequency
    band = f <= f_n[-1]                                       # below the first noise point the density is held
    ew = np.maximum(e, 1e-30)
    I = float(np.trapezoid(np.where(band, np.abs(y) ** 2 / ew ** 2, 0.0), f))
    snr_o = 2.0 * np.sqrt(I)
    sp = np.abs(x[1:]) ** 2
    out = float(np.sum(sp[f[1:] > f_n[-1]]) / np.sum(sp)) if np.sum(sp) > 0 else 0.0
    snr = S / N if N > 0 else np.nan
    db = lambda r: 20 * np.log10(r) if r and r > 0 else np.nan
    return dict(S=S, N=N, snr=snr, snr_db=db(snr), snr_o=snr_o, snr_o_db=db(snr_o), lag=lag, out_frac=out,
                vin_max=float(top), t_vin=t_vi - t_vi[0], vin=vin, t_vo=t_vo - t_vo[0] + lag, vo=vo)


def step_tag(label, i):
    """'V(out) [cd=100n]' -> 'cd=100n';  a curve without a tag -> its number"""
    return label.rsplit("[", 1)[1].rstrip("]") if "[" in label else str(i + 1)


_TAGGED = re.compile(r"^(.*) \[([^\[\]]*=[^\[\]]*)\]$")          # 'diffo [FC=100]' -> ('diffo', 'FC=100')


def family(all_names, var):
    """A CSV saved from a .step run has one column per step: 'diffo [FC=100]', 'diffo [FC=110]' ...
    -> the names of all the columns of the same variable (in file order), or [var] when there is no such family"""
    m = _TAGGED.match(var)
    if not m:
        return [var]
    fam = [n for n in all_names if (mm := _TAGGED.match(n)) and mm.group(1) == m.group(1)]
    return fam if len(fam) > 1 else [var]


def pair_steps(vo_c, en_c):
    """for every VO step the index of its noise curve: one noise curve -> all; equal step tags -> by tag; else by number"""
    if len(en_c) == 1:
        return [0] * len(vo_c)
    tv = [step_tag(c[0], i) for i, c in enumerate(vo_c)]
    te = [step_tag(c[0], i) for i, c in enumerate(en_c)]
    if len(set(te)) == len(te) and all(t in te for t in tv):
        return [te.index(t) for t in tv]
    if len(vo_c) == len(en_c):
        return list(range(len(vo_c)))
    raise ValueError(f"VO has {len(vo_c)} steps but the noise has {len(en_c)}, and their step values do not match")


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
        self.last = None                                      # files / variables of the previous Add run: offered again
        self.added = set()                                    # (files, variables, step) already added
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
        btn = ttk.Frame(self.win)                             # the buttons in a row of their own: the window may be narrow
        btn.pack(fill="x", padx=8, pady=2)
        ttk.Button(btn, text="Add run...", command=self.add_run).pack(side="left", padx=(0, 4))
        ttk.Button(btn, text="Remove", command=self.remove_run).pack(side="left")
        ttk.Button(btn, text="Select all runs", command=self.select_all).pack(side="left", padx=4)
        ttk.Button(btn, text="Copy table", command=self.copy_table).pack(side="left", padx=4)
        ttk.Button(btn, text="Save graphs as CSV...", command=self.save_graphs).pack(side="left", padx=4)
        cols = ("label", "S", "N", "snr", "db", "dbw", "note")
        heads = (("label", "Run", 150), ("S", "S [V s]", 90), ("N", "N [V s]", 90), ("snr", "S / N", 80),
                 ("db", "SNR [dB]", 80), ("dbw", "optimum [dB]", 100), ("note", "Note", 330))
        fr = ttk.Frame(self.win)
        fr.pack(fill="x", padx=8, pady=4)
        self.tv = ttk.Treeview(fr, columns=cols, show="headings", height=7, selectmode="extended")
        for c, t, w in heads:
            self.tv.heading(c, text=t)
            self.tv.column(c, width=w, anchor="w" if c in ("label", "note") else "e")
        self.tv.pack(fill="x")
        self.tv.bind("<<TreeviewSelect>>", lambda e: self.draw())
        self.tv.bind("<Control-a>", lambda e: (self.select_all(), "break")[1])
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
            self.vi_info.set(f"{len(x)} points, {np.nanmin(self.vi[0]):.4g} .. {np.nanmax(self.vi[0]):.4g} s, max {np.nanmax(self.vi[1]):.4g}")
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
        if self.cur_path and self.cur_data is not None:
            dn = self.names(self.cur_data)
            if any("onoise" in n.lower() for n in dn):
                v["npath"].set(self.cur_path)
            else:
                v["tpath"].set(self.cur_path)
        if self.last:                                         # the files chosen last time stay chosen
            for k in ("tpath", "npath"):
                v[k].set(self.last[k])
        cbs = {}
        cache = {"data": {}, "vo": None, "en": None}          # loaded files; the VO / noise curves of the chosen variables
        status = tk.StringVar()

        def data_of(path):
            if path not in cache["data"]:
                cache["data"][path] = self.loader(path)
            return cache["data"][path]

        def row(r, text, kp, kv):
            ttk.Label(dlg, text=text).grid(row=r, column=0, sticky="w", padx=6, pady=3)
            ttk.Entry(dlg, textvariable=v[kp], width=55).grid(row=r, column=1, padx=4)
            cb = ttk.Combobox(dlg, textvariable=v[kv], width=30, state="normal" if kv == "tvar" else "readonly")
            cb.grid(row=r, column=3, padx=4)
            cb.bind("<<ComboboxSelected>>", lambda e: refresh_steps())
            if kv == "tvar":
                cb.bind("<Return>", lambda e: refresh_steps())
                cb.bind("<FocusOut>", lambda e: refresh_steps())
            cbs[kv] = cb

            def pick():
                p = filedialog.askopenfilename(parent=dlg)
                if p:
                    v[kp].set(p)
                    cache["data"].pop(p, None)
                    fill(kp, kv)
            ttk.Button(dlg, text="Browse...", command=pick).grid(row=r, column=2)

        def fill(kp, kv, keep=None):
            try:
                d = data_of(v[kp].get())
                nm = self.names(d)
                cbs[kv]["values"] = nm
                pref = [n for n in nm if (n.lower() == "v(onoise) [rthz]" or n.lower() == "v(onoise_spectrum) [rthz]")] \
                    if kv == "nvar" else [n for n in nm if n.lower().startswith("v(") and "noise" not in n.lower()]
                v[kv].set(keep if keep and (keep in nm or kv == "tvar") else ((pref or nm)[0] if nm else ""))
            except Exception as e:
                messagebox.showerror("Matched filter SNR", str(e), parent=dlg)
                return
            if keep is None:
                refresh_steps()

        def curves(path, var, expr_ok):
            d = data_of(path)
            if var not in d.deps:                             # typed expression, e.g. V(X1)-V(X2)
                if not (expr_ok and self.evalexpr):
                    raise ValueError(f"{var} is not a variable of the file")
                var = self.evalexpr(d, var)
            return self.step_curves(d, var)

        def refresh_steps():
            cache["vo"] = cache["en"] = None
            lb.delete(0, "end")
            status.set("")
            if not (v["tpath"].get() and v["tvar"].get() and v["npath"].get() and v["nvar"].get()):
                return
            try:
                vo_c, en_c = curves(v["tpath"].get(), v["tvar"].get(), True), curves(v["npath"].get(), v["nvar"].get(), False)
            except Exception as e:
                status.set(str(e))
                return
            try:
                pair_steps(vo_c, en_c)
            except ValueError as e:
                status.set(str(e))
                return
            cache["vo"], cache["en"] = vo_c, en_c
            base = (v["tpath"].get(), v["tvar"].get(), v["npath"].get(), v["nvar"].get())
            for i, c in enumerate(vo_c):
                done = (base, i) in self.added
                lb.insert("end", f"{'[added]  ' if done else ''}{i + 1}:  {step_tag(c[0], i)}")
                if not done:
                    lb.selection_set(i)                      # new steps are selected, the ones already added are not
            status.set(f"{len(vo_c)} step(s) in VO, {len(en_c)} in the noise: each VO step goes with the noise step of the same "
                       "value (or the same number)" if len(en_c) > 1 else f"{len(vo_c)} step(s) in VO, one noise curve for all")

        ttk.Label(dlg, text="Label (blank = the step values)").grid(row=0, column=0, sticky="w", padx=6, pady=3)
        ttk.Entry(dlg, textvariable=v["label"], width=20).grid(row=0, column=1, sticky="w", padx=4)
        row(1, "VO file (TRAN)", "tpath", "tvar")
        row(2, "Noise file (NOISE, V/sqrt(Hz))", "npath", "nvar")
        ttk.Label(dlg, text="VO can be an expression, e.g.  V(X1)-V(X2)").grid(row=3, column=0, columnspan=4, sticky="w", padx=6)
        ttk.Label(dlg, text="Steps to use (a .step file holds several runs; select one or more):").grid(
            row=4, column=0, columnspan=4, sticky="w", padx=6, pady=(6, 0))
        lf = ttk.Frame(dlg)
        lf.grid(row=5, column=0, columnspan=3, sticky="we", padx=6)
        sb = ttk.Scrollbar(lf, orient="vertical")
        lb = tk.Listbox(lf, selectmode="multiple", exportselection=False, height=9, yscrollcommand=sb.set)
        sb.config(command=lb.yview)
        lb.pack(side="left", fill="both", expand=True)
        sb.pack(side="left", fill="y")
        sf = ttk.Frame(dlg)
        sf.grid(row=5, column=3, sticky="n", padx=4)
        ttk.Button(sf, text="Select all", command=lambda: lb.selection_set(0, "end")).pack(fill="x", pady=1)
        ttk.Button(sf, text="Select none", command=lambda: lb.selection_clear(0, "end")).pack(fill="x", pady=1)
        ttk.Label(dlg, textvariable=status, foreground="#555", wraplength=760, justify="left").grid(
            row=6, column=0, columnspan=4, sticky="w", padx=6, pady=2)
        for kp, kv in (("tpath", "tvar"), ("npath", "nvar")):
            if v[kp].get():
                fill(kp, kv, self.last[kv] if self.last else None)
        refresh_steps()

        def ok(close=True):
            try:
                if cache["vo"] is None:
                    refresh_steps()
                if cache["vo"] is None:
                    raise ValueError(status.get() or "Choose the VO and the noise file and variables")
                picks = list(lb.curselection())
                if not picks:
                    raise ValueError("Select at least one step")
                base = (v["tpath"].get(), v["tvar"].get(), v["npath"].get(), v["nvar"].get())
                self.add_curves(v["label"].get().strip(), cache["vo"], cache["en"], picks, base)
                self.added.update((base, i) for i in picks)
                self.last = {k: v[k].get() for k in ("tpath", "tvar", "npath", "nvar")}
                if close:
                    dlg.destroy()
                else:
                    refresh_steps()
            except Exception as e:
                messagebox.showerror("Matched filter SNR", str(e), parent=dlg)
        bt = ttk.Frame(dlg)
        bt.grid(row=7, column=0, columnspan=4, pady=8)
        ttk.Button(bt, text="Add", command=ok).pack(side="left", padx=6)
        ttk.Button(bt, text="Add and keep open", command=lambda: ok(False)).pack(side="left", padx=6)
        ttk.Button(bt, text="Cancel", command=dlg.destroy).pack(side="left")

    def add_curves(self, label, vo_c, en_c, picks, key=None):
        """runs for the chosen steps: step i of VO with step i of the noise (or the single noise curve)"""
        if self.vi is None:
            raise ValueError("Load VI first")
        pair = pair_steps(vo_c, en_c)
        for i in picks:
            lb_, x, y = vo_c[i]
            en = en_c[pair[i]]
            tag = step_tag(lb_, i) if len(vo_c) > 1 else ""
            name = (f"{label} {tag}".strip() if label else tag) or str(len(self.runs) + 1)
            xv, xn = None, ""
            if "=" in tag and "," not in tag:                  # one stepped parameter: its value is the x of the SNR graph
                try:
                    xn, xs = tag.split("=", 1)
                    xv = self.parse(xs)
                except Exception:
                    xv = None
            self.runs.append(dict(label=name, x=xv, xname=xn.strip(), key=(key, i) if key else None,
                                  vo=(np.real(np.asarray(x, float)), np.real(np.asarray(y))),
                                  en=(np.real(np.asarray(en[1], float)), np.abs(np.asarray(en[2])))))
        self.recalc()

    def step_curves(self, d, var):
        """the steps of a variable: the curves of a .step run, or the columns 'name [tag=value]' of a CSV saved from one"""
        names = self.names(d)
        fam = family(names, var)
        if len(fam) == 1:
            return self.series(d, var)[1]
        out = []
        for n in fam:
            c = self.series(d, n)[1]
            out.append((n, c[0][1], c[0][2]))
        return out

    def compute_run(self, label, tpath, tvar, npath, nvar):
        """all steps of one VO / noise pair (kept for scripts)"""
        td, nd = self.loader(tpath), self.loader(npath)
        if tvar not in td.deps:
            tvar = self.evalexpr(td, tvar)
        vo_c, en_c = self.step_curves(td, tvar), self.step_curves(nd, nvar)
        self.add_curves(label, vo_c, en_c, list(range(len(vo_c))))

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
                           _fmt(res.get("snr")), _fmt(res.get("snr_db")), _fmt(res.get("snr_o_db")), note))
        self.err.set("; ".join(errs))
        self.draw()

    def zero_window(self):
        a, b = self.z0.get().strip(), self.z1.get().strip()
        if not a or not b:
            return None
        from_eng = self.parse
        return (from_eng(a), from_eng(b))

    def shown_runs(self):
        """the runs of the top graph: the marked ones, else the last one"""
        sel = [int(i) for i in self.tv.selection() if self.runs[int(i)].get("res")]
        good = [r for r in self.runs if r.get("res")]
        return [self.runs[i] for i in sel] or good[-1:]

    def save_graphs(self):
        """two CSV files, one per graph: <name>_pulses.csv (VIN and the VO of the runs shown, on one time axis) and
        <name>_snr.csv (the SNR graph: one row per run)"""
        good = [r for r in self.runs if r.get("res")]
        if not good:
            messagebox.showinfo("Matched filter SNR", "Nothing to save yet: add a run first.", parent=self.win)
            return
        p = filedialog.asksaveasfilename(parent=self.win, title="Base name of the two CSV files", defaultextension=".csv",
                                         initialfile="matched_snr.csv", filetypes=[("CSV", "*.csv")])
        if not p:
            return
        base = p[:-4] if p.lower().endswith(".csv") else p
        p1, p2 = base + "_pulses.csv", base + "_snr.csv"
        try:
            curs = self.shown_runs()
            series = [("VIN", curs[0]["res"]["t_vin"], curs[0]["res"]["vin"])]
            for r in curs:
                m = np.max(np.abs(r["res"]["vo"])) or 1.0
                series.append((f"VO/max [{r['label']}]", r["res"]["t_vo"], r["res"]["vo"] / m))
            t0 = min(float(np.min(t)) for _, t, _ in series)
            t1 = max(float(np.max(t)) for _, t, _ in series)
            dt = min(float(np.median(np.diff(t))) for _, t, _ in series)
            n = int(round((t1 - t0) / dt)) + 1
            if n > 50000:
                n = 50000
            tg = np.linspace(t0, t1, n)
            zero = self.base_v.get()                           # zero level removed: outside the record = 0, else the end values
            cols = [np.interp(tg, t, y, left=0.0 if zero else None, right=0.0 if zero else None) for _, t, y in series]
            with open(p1, "w", encoding="utf-8", newline="") as f:
                w = csv.writer(f, lineterminator="\n")
                w.writerow(["time"] + [nm for nm, _, _ in series])
                for i in range(n):
                    w.writerow([f"{tg[i]:.12g}"] + [f"{c[i]:.9g}" for c in cols])
            numeric = all(r.get("x") is not None for r in good)
            order = sorted(range(len(good)), key=lambda i: good[i]["x"] if numeric else i)
            xname = (good[0].get("xname") or "x") if numeric else "run"
            with open(p2, "w", encoding="utf-8", newline="") as f:
                if not numeric:
                    for i, k in enumerate(order, 1):
                        f.write(f"# run {i} = {good[k]['label']}\n")
                w = csv.writer(f, lineterminator="\n")
                w.writerow([xname, "SNR_dB", "optimum_dB", "S_Vs", "N_Vs", "lag_s"])
                for i, k in enumerate(order, 1):
                    r = good[k]["res"]
                    w.writerow([f"{good[k]['x']:.10g}" if numeric else i] + [f"{r[q]:.10g}" for q in ("snr_db", "snr_o_db", "S", "N", "lag")])
        except Exception as e:
            messagebox.showerror("Matched filter SNR", str(e), parent=self.win)
            return
        messagebox.showinfo("Matched filter SNR", f"Saved:\n{p1}\n{p2}", parent=self.win)

    def select_all(self):
        self.tv.selection_set(self.tv.get_children())
        self.draw()

    def remove_run(self):
        for s in sorted(self.tv.selection(), key=int, reverse=True):
            r = self.runs.pop(int(s))
            self.added.discard(r.get("key"))
        self.recalc()

    def copy_table(self):
        lines = ["Run\tS [V s]\tN [V s]\tS/N\tSNR [dB]\toptimum [dB]"]
        for r in self.runs:
            s = r.get("res") or {}
            lines.append("\t".join([r["label"]] + [_fmt(s.get(k)) for k in ("S", "N", "snr", "snr_db", "snr_o_db")]))
        self.win.clipboard_clear()
        self.win.clipboard_append("\n".join(lines))

    def draw(self):
        self.fig.clear()
        good = [r for r in self.runs if r.get("res")]
        curs = self.shown_runs()
        ax1 = self.fig.add_subplot(211)
        ax2 = self.fig.add_subplot(212)
        if curs:
            ax1.plot(curs[0]["res"]["t_vin"], curs[0]["res"]["vin"], "k", lw=1.5, label="VIN (normalised VI)")
            for cur in curs:
                res = cur["res"]
                m = np.max(np.abs(res["vo"]))
                ax1.plot(res["t_vo"], res["vo"] / m if m else res["vo"], label=f"VO / max, {cur['label']}")
            ax1.set_xlabel("time [s]   (VO shifted by the lag of each run)")
            ax1.legend(fontsize=7, ncol=2 if len(curs) > 6 else 1)
            ax1.grid(True, alpha=0.3)
        if good:
            xlabel = "run"
            if all(r.get("x") is not None for r in good):
                xs = [r["x"] for r in good]
                xlabel = good[0].get("xname") or "run"
            else:
                try:
                    xs = [float(r["label"]) for r in good]
                except ValueError:
                    xs = list(range(len(good)))
                    ax2.set_xticks(xs)
                    ax2.set_xticklabels([r["label"] for r in good])
            o = np.argsort(xs)
            xs = np.asarray(xs)[o]
            ax2.plot(xs, [good[i]["res"]["snr_db"] for i in o], "o-", label="matched to VI")
            ax2.plot(xs, [good[i]["res"]["snr_o_db"] for i in o], "s--", label="optimum (filter matched to VO and the noise)")
            ax2.set_ylabel("SNR (power) [dB]")
            if all(r.get("x") is not None for r in good):
                ax2.xaxis.set_major_formatter(EngFormatter())
            ax2.set_xlabel(xlabel)
            ax2.legend(fontsize=8)
            ax2.grid(True, alpha=0.3)
        self.fig.tight_layout()
        self.cv.draw_idle()
