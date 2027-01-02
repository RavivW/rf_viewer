"""csv_tool.py - edit time-domain CSV files so SPICE (PWL file) can read them.

* every Y column of the CSV is a graph of its own (first column = time, may be negative)
* click on the graph to mark points in time; consecutive pairs of markers (1-2, 3-4, ...) are ranges (pulses)
* Y arithmetic (+ - x /) on the whole graph, inside the ranges or outside them; zero inside / outside the ranges
* split every range into a graph of its own, crop between the first and last marker
* add zeros at the start and / or at the end
* save: the time starts at 0 and keeps the steps of the original file

Run:  python csv_tool.py [file.csv]        (needs numpy and matplotlib)
"""
import csv
import os
import re
import sys
import tkinter as tk
from tkinter import filedialog, messagebox, simpledialog, ttk

import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure
from matplotlib.ticker import EngFormatter

VERSION = "2027-01-02 b"

_SUFFIX = {"f": 1e-15, "p": 1e-12, "n": 1e-9, "u": 1e-6, "µ": 1e-6, "m": 1e-3, "k": 1e3, "meg": 1e6, "g": 1e9, "t": 1e12}
_NUM = re.compile(r"^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?)\s*(meg|mil|[fpnuµmkgt])?[a-z]*\s*$", re.I)


# --------------------------------------------------------------------------- reading / writing
def parse_number(text):
    """'1.5', '1e-9', '2.2u', '10meg' (SPICE suffixes) -> float; ValueError otherwise"""
    t = str(text).strip().replace(",", ".") if str(text).count(",") == 1 and ";" not in str(text) else str(text).strip()
    try:
        return float(t)
    except ValueError:
        pass
    m = _NUM.match(t)
    if not m:
        raise ValueError(f"not a number: {text!r}")
    v = float(m.group(1))
    s = (m.group(2) or "").lower()
    if s == "mil":
        return v * 25.4e-6
    return v * _SUFFIX.get(s, 1.0)


def read_csv(path):
    """-> (time array, {name: y array}).  Separator and header are detected; the first column is the time."""
    with open(path, "r", encoding="utf-8-sig", errors="replace") as f:
        lines = [ln.strip() for ln in f if ln.strip() and not ln.lstrip().startswith(("*", "#", "//"))]
    if not lines:
        raise ValueError("the file is empty")
    sample = "\n".join(lines[:20])
    sep = None
    for cand in (";", "\t", ",") if sample.count(";") or sample.count("\t") else (",",):
        if all(cand in ln for ln in lines[:5]):
            sep = cand
            break
    rows = []
    for ln in lines:
        parts = [p.strip() for p in (ln.split(sep) if sep else re.split(r"\s+", ln))]
        rows.append(parts)
    header = None
    while rows:                                              # leading text lines (e.g. "x-axis," / "second,Volt")
        try:
            parse_number(rows[0][0])
            break
        except ValueError:
            if sum(1 for p in rows[0] if p) >= 2 or header is None:
                header = rows[0]
            rows = rows[1:]
    data, ncol = [], max(len(r) for r in rows[:50]) if rows else 0
    for r in rows:
        if len(r) < 2:
            continue
        try:
            data.append([parse_number(p) for p in r[:ncol]] + [np.nan] * (ncol - len(r)))
        except ValueError:
            continue                                         # a stray text line
    if len(data) < 2 or ncol < 2:
        raise ValueError("no time / value columns found")
    a = np.array(data, float)
    a = a[np.isfinite(a[:, 0])]
    order = np.argsort(a[:, 0], kind="stable")
    a = a[order]
    names = []
    for i in range(1, ncol):
        nm = header[i] if header and i < len(header) and header[i] else f"Y{i}"
        while nm in names:
            nm += "_"
        names.append(nm)
    return a[:, 0].copy(), {nm: a[:, i + 1].copy() for i, nm in enumerate(names)}


def write_csv(path, t, y, sep=",", header=None, shift=True):
    t = np.asarray(t, float)
    if shift and t.size:
        t = t - t[0]
        t[0] = 0.0
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        if header:
            f.write(sep.join(header) + "\n")
        for a, b in zip(t, y):
            f.write(f"{a:.12g}{sep}{b:.10g}\n")


# --------------------------------------------------------------------------- operations (pure functions)
def pairs(markers):
    """sorted markers -> ranges (m1, m2), (m3, m4), ...  (an odd last marker is ignored)"""
    m = sorted(markers)
    return [(m[i], m[i + 1]) for i in range(0, len(m) - 1, 2)]


def mask_of(t, ranges):
    k = np.zeros(t.shape, bool)
    for a, b in ranges:
        k |= (t >= a) & (t <= b)
    return k


def baseline_level(t, y, ranges=None):
    """The idle level of the graph: the median of the samples outside the ranges (when given), otherwise the median of
    the samples that stay within 5 % of the full swing of it (repeated a few times, so the pulses do not pull it)."""
    y = np.asarray(y, float)
    if ranges:
        out = ~mask_of(np.asarray(t, float), ranges)
        if out.sum() >= 5:
            return float(np.median(y[out]))
    lv = float(np.median(y))
    for _ in range(5):
        swing = np.max(np.abs(y - lv))
        idle = np.abs(y - lv) <= 0.05 * swing
        if idle.sum() < 3:
            break
        new = float(np.median(y[idle]))
        if new == lv:
            break
        lv = new
    return lv


def detect_ranges(t, y, pct=5.0, margin=None):
    """pulses = runs of samples further than pct % of the swing from the idle level, widened by `margin` seconds on both
    sides (blank = 3 samples) and merged when they touch -> [(start, end), ...] at sample times"""
    t, y = np.asarray(t, float), np.asarray(y, float)
    lv = baseline_level(t, y)
    dev = np.abs(y - lv)
    act = dev > pct / 100.0 * dev.max()
    if not act.any():
        return []
    mg = 3 * float(np.median(np.diff(t))) if margin is None else margin
    idx = np.flatnonzero(act)
    runs, s0, prev = [], idx[0], idx[0]
    for i in idx[1:]:
        if i != prev + 1:
            runs.append((s0, prev))
            s0 = i
        prev = i
    runs.append((s0, prev))
    out = []
    for a, b in runs:
        lo, hi = t[a] - mg, t[b] + mg
        if out and lo <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], hi))
        else:
            out.append((lo, hi))
    snap = lambda x: float(t[int(np.argmin(np.abs(t - x)))])
    return [(snap(a), snap(b)) for a, b in out]


def value_of(text, y, t=None, ranges=None):
    """number with SPICE suffix, or a value taken from the trace: max min mean first last pp (peak to peak), and
    base = the idle level (see baseline_level)"""
    s = text.strip().lower()
    if s == "base":
        return baseline_level(np.arange(len(y)) if t is None else t, y, ranges)
    words = {"max": np.max, "min": np.min, "mean": np.mean, "pp": np.ptp, "first": lambda v: v[0], "last": lambda v: v[-1]}
    if s in words:
        return float(words[s](y))
    return parse_number(text)


def apply_y(t, y, op, val, scope, ranges):
    """op in + - * /,  scope in 'all' 'inside' 'outside'"""
    k = np.ones(t.shape, bool) if scope == "all" else mask_of(t, ranges)
    if scope == "outside":
        k = ~k
    out = y.copy()
    if op == "+":
        out[k] += val
    elif op == "-":
        out[k] -= val
    elif op == "*":
        out[k] *= val
    elif op == "/":
        if val == 0:
            raise ValueError("division by zero")
        out[k] /= val
    else:
        raise ValueError(op)
    return out


def zero_points(t, y, ranges, inside=True):
    k = mask_of(t, ranges)
    out = y.copy()
    out[k if inside else ~k] = 0.0
    return out


def duplicate_times(t):
    """number of samples whose time is not larger than the previous one (SPICE rejects such a file)"""
    return int(np.sum(np.diff(np.asarray(t, float)) <= 0))


def rebuild_time(t):
    """Uniform time axis between the first and last time, for files whose time column was rounded (e.g. 3 digits).
    -> (new t, largest change)"""
    t = np.asarray(t, float)
    if t.size < 3:
        raise ValueError("too few points")
    new = np.linspace(t[0], t[-1], t.size)
    return new, float(np.max(np.abs(new - t)))


def crop(t, y, a, b):
    k = (t >= a) & (t <= b)
    return t[k].copy(), y[k].copy()


def pad_zeros(t, y, start=0.0, end=0.0, step=None):
    """zeros before the first and / or after the last sample, spaced like the first / last step of the trace (or `step`)"""
    t, y = np.asarray(t, float), np.asarray(y, float)
    if t.size < 2:
        raise ValueError("the graph has too few points")
    s0 = step or (t[1] - t[0])
    s1 = step or (t[-1] - t[-2])
    pre = np.empty(0)
    post = np.empty(0)
    if start > 0:
        n = max(1, int(round(start / s0)))
        pre = t[0] - s0 * np.arange(n, 0, -1)
    if end > 0:
        n = max(1, int(round(end / s1)))
        post = t[-1] + s1 * np.arange(1, n + 1)
    return (np.r_[pre, t, post], np.r_[np.zeros(pre.size), y, np.zeros(post.size)])


# --------------------------------------------------------------------------- GUI
class CsvTool:
    def __init__(self, root):
        self.root = root
        root.title(f"CSV tool for SPICE {VERSION}")
        root.geometry("1250x800")
        self.g = {}                                  # name -> dict(t, y, hist, markers)
        self.cur = None                              # the graph the operations and the markers work on
        self.shown = []                              # names of the graphs drawn (the selection in the list)
        self.view_v = tk.StringVar(value="Overlay")
        self.axmap = {}
        self.src = None
        self.sep_v = tk.StringVar(value="comma")
        self.hdr_v = tk.BooleanVar(value=False)
        self.op_v, self.val_v, self.scope_v = tk.StringVar(value="*"), tk.StringVar(), tk.StringVar(value="whole graph")
        self.pad0_v, self.pad1_v, self.step_v = tk.StringVar(), tk.StringVar(), tk.StringVar()
        self.mk_v, self.info_v = tk.StringVar(), tk.StringVar()
        self.thr_v, self.mar_v = tk.StringVar(value="5"), tk.StringVar()
        left = ttk.Frame(root, width=330)
        left.pack(side="left", fill="y", padx=6, pady=6)
        left.pack_propagate(False)
        ttk.Button(left, text="Open CSV...", command=self.open_file).pack(fill="x")
        ttk.Label(left, text="Graphs (click = show / hide; the last clicked is the active one)").pack(anchor="w", pady=(6, 0))
        self.lb = tk.Listbox(left, height=6, exportselection=False, selectmode="multiple")
        self.lb.pack(fill="x")
        self.lb.bind("<<ListboxSelect>>", lambda e: self.select_from_list())
        vr = ttk.Frame(left)
        vr.pack(fill="x", pady=2)
        ttk.Label(vr, text="View").pack(side="left")
        cbv = ttk.Combobox(vr, textvariable=self.view_v, values=["Overlay", "Stacked"], width=9, state="readonly")
        cbv.pack(side="left", padx=3)
        cbv.bind("<<ComboboxSelected>>", lambda e: self.redraw())
        ttk.Button(vr, text="Show all", command=self.show_all).pack(side="left", padx=2)
        ttk.Button(vr, text="Active only", command=self.show_active).pack(side="left")
        r = ttk.Frame(left)
        r.pack(fill="x", pady=2)
        for txt, cmd in (("Duplicate", self.duplicate), ("Rename...", self.rename), ("Remove", self.remove)):
            ttk.Button(r, text=txt, command=cmd).pack(side="left", expand=True, fill="x")

        mf = ttk.LabelFrame(left, text="Markers (click on the graph; right click removes)")
        mf.pack(fill="x", pady=4)
        self.mlb = tk.Listbox(mf, height=5, exportselection=False, selectmode="extended")
        self.mlb.pack(fill="x", padx=3, pady=3)
        r = ttk.Frame(mf)
        r.pack(fill="x", padx=3)
        ttk.Entry(r, textvariable=self.mk_v, width=12).pack(side="left")
        ttk.Button(r, text="Add at time", command=self.add_marker_text).pack(side="left", padx=2)
        ttk.Button(r, text="Delete", command=self.del_markers).pack(side="left")
        ttk.Button(r, text="Clear", command=self.clear_markers).pack(side="left", padx=2)
        ttk.Label(mf, text="Ranges = marker pairs 1-2, 3-4 ... (pulses)", foreground="#555").pack(anchor="w", padx=3)

        of = ttk.LabelFrame(left, text="Y arithmetic")
        of.pack(fill="x", pady=4)
        r = ttk.Frame(of)
        r.pack(fill="x", padx=3, pady=3)
        ttk.Combobox(r, textvariable=self.op_v, values=["+", "-", "*", "/"], width=3, state="readonly").pack(side="left")
        ttk.Entry(r, textvariable=self.val_v, width=10).pack(side="left", padx=3)
        ttk.Combobox(r, textvariable=self.scope_v, width=14, state="readonly",
                     values=["whole graph", "inside ranges", "outside ranges"]).pack(side="left")
        ttk.Button(r, text="Apply", command=self.do_arith).pack(side="left", padx=3)
        ttk.Label(of, text="value: 2.5, 10m, or base (idle level) max min mean first last pp", foreground="#555").pack(anchor="w", padx=3)
        r = ttk.Frame(of)
        r.pack(fill="x", padx=3, pady=3)
        ttk.Button(r, text="Zero inside ranges", command=lambda: self.do_zero(True)).pack(side="left", expand=True, fill="x")
        ttk.Button(r, text="Zero outside ranges", command=lambda: self.do_zero(False)).pack(side="left", expand=True, fill="x")

        af = ttk.LabelFrame(left, text="Pulses / idle level")
        af.pack(fill="x", pady=4)
        r = ttk.Frame(af)
        r.pack(fill="x", padx=3, pady=3)
        ttk.Label(r, text="threshold %").pack(side="left")
        ttk.Entry(r, textvariable=self.thr_v, width=5).pack(side="left", padx=2)
        ttk.Label(r, text="margin").pack(side="left")
        ttk.Entry(r, textvariable=self.mar_v, width=8).pack(side="left", padx=2)
        ttk.Label(r, text="(blank = 3 samples)").pack(side="left")
        ttk.Button(af, text="Auto-mark the pulses", command=self.do_automark).pack(fill="x", padx=3, pady=1)
        ttk.Button(af, text="Auto clean: mark pulses, subtract idle level, zero outside",
                   command=self.do_autoclean).pack(fill="x", padx=3, pady=1)
        sf = ttk.LabelFrame(left, text="Time")
        sf.pack(fill="x", pady=4)
        ttk.Button(sf, text="Split every range into a graph of its own", command=self.do_split).pack(fill="x", padx=3, pady=1)
        ttk.Button(sf, text="Crop: keep first marker .. last marker", command=self.do_crop).pack(fill="x", padx=3, pady=1)
        ttk.Button(sf, text="Start the time at 0", command=self.do_shift).pack(fill="x", padx=3, pady=1)
        ttk.Button(sf, text="Rebuild a uniform time (rounded / repeated times)", command=self.do_rebuild).pack(fill="x", padx=3, pady=1)
        pf = ttk.LabelFrame(left, text="Add zeros")
        pf.pack(fill="x", pady=4)
        r = ttk.Frame(pf)
        r.pack(fill="x", padx=3, pady=3)
        ttk.Label(r, text="before").pack(side="left")
        ttk.Entry(r, textvariable=self.pad0_v, width=8).pack(side="left", padx=2)
        ttk.Label(r, text="after").pack(side="left")
        ttk.Entry(r, textvariable=self.pad1_v, width=8).pack(side="left", padx=2)
        ttk.Label(r, text="step").pack(side="left")
        ttk.Entry(r, textvariable=self.step_v, width=7).pack(side="left", padx=2)
        ttk.Button(pf, text="Add zeros: before = duration of zeros in front of the graph, after = at its end (s, e.g. 10n); empty step = the file's step", command=self.do_pad).pack(fill="x", padx=3, pady=2)
        ttk.Button(left, text="Undo", command=self.undo).pack(fill="x", pady=2)

        sv = ttk.LabelFrame(left, text="Save (time starts at 0)")
        sv.pack(fill="x", pady=4)
        r = ttk.Frame(sv)
        r.pack(fill="x", padx=3, pady=3)
        ttk.Label(r, text="separator").pack(side="left")
        ttk.Combobox(r, textvariable=self.sep_v, values=["comma", "space", "tab", "semicolon"], width=9, state="readonly").pack(side="left", padx=3)
        ttk.Checkbutton(r, text="header line", variable=self.hdr_v).pack(side="left")
        ttk.Button(sv, text="Save this graph as CSV...", command=self.save_one).pack(fill="x", padx=3, pady=1)
        ttk.Button(sv, text="Save all graphs to a folder...", command=self.save_all).pack(fill="x", padx=3, pady=1)

        right = ttk.Frame(root)
        right.pack(side="left", fill="both", expand=True)
        self.fig = Figure(figsize=(8, 6), dpi=100)
        self.cv = FigureCanvasTkAgg(self.fig, master=right)
        self.tb = NavigationToolbar2Tk(self.cv, right)
        self.tb.pack(fill="x")
        self.cv.get_tk_widget().pack(fill="both", expand=True)
        ttk.Label(right, textvariable=self.info_v).pack(anchor="w")
        self.cv.mpl_connect("button_press_event", self.on_click)
        self.redraw()

    # ---- bookkeeping
    def err(self, e):
        messagebox.showerror("CSV tool", str(e))

    @property
    def G(self):
        return self.g.get(self.cur)

    def open_file(self, path=None):
        path = path or filedialog.askopenfilename(title="CSV file", filetypes=[("CSV / text", "*.csv *.txt *.dat"), ("All", "*.*")])
        if not path:
            return
        try:
            t, ys = read_csv(path)
        except Exception as e:
            self.err(e)
            return
        self.src = path
        self.g.clear()
        for nm, y in ys.items():
            self.g[nm] = dict(t=t.copy(), y=y, hist=[], markers=[])
        self.cur = next(iter(self.g))
        self.shown = [self.cur]
        self.root.title(f"CSV tool for SPICE {VERSION} - {os.path.basename(path)}")
        self.refresh_list()
        self.redraw()
        n = duplicate_times(t)
        if n:
            messagebox.showinfo("CSV tool", f"{n} time points repeat the previous time (the time column is rounded).\n"
                                "SPICE rejects such a file; use 'Rebuild a uniform time' if the sampling is uniform.")

    def refresh_list(self):
        self.shown = [n for n in self.g if n in self.shown] or ([self.cur] if self.cur else [])
        self.lb.delete(0, "end")
        for i, nm in enumerate(self.g):
            self.lb.insert("end", nm)
            if nm in self.shown:
                self.lb.selection_set(i)
            if nm == self.cur:
                self.lb.activate(i)

    def select_from_list(self):
        names = list(self.g)
        sel = [names[i] for i in self.lb.curselection()]
        clicked = names[self.lb.index("active")] if names else None
        if clicked in sel:
            self.cur = clicked                              # a graph that was switched on becomes the active one
        elif self.cur not in sel:
            self.cur = sel[0] if sel else clicked           # the active one was switched off
        if not sel and self.cur:
            sel = [self.cur]
        self.shown = [n for n in names if n in sel]
        self.refresh_list()
        self.redraw()

    def show_all(self):
        self.shown = list(self.g)
        self.refresh_list()
        self.redraw()

    def show_active(self):
        self.shown = [self.cur] if self.cur else []
        self.refresh_list()
        self.redraw()

    def duplicate(self):
        if not self.G:
            return
        nm, n = self.cur + "_copy", 1
        while nm in self.g:
            n += 1
            nm = f"{self.cur}_copy{n}"
        G = self.G
        self.g[nm] = dict(t=G["t"].copy(), y=G["y"].copy(), hist=[], markers=list(G["markers"]))
        self.shown.append(nm)
        self.cur = nm
        self.refresh_list()
        self.redraw()

    def rename(self):
        if not self.G:
            return
        nm = simpledialog.askstring("Rename", "New name:", initialvalue=self.cur, parent=self.root)
        if nm and nm != self.cur and nm not in self.g:
            self.g = {(nm if k == self.cur else k): v for k, v in self.g.items()}
            self.shown = [nm if k == self.cur else k for k in self.shown]
            self.cur = nm
            self.refresh_list()
            self.redraw()

    def remove(self):
        if not self.G:
            return
        del self.g[self.cur]
        self.shown = [n for n in self.shown if n != self.cur]
        self.cur = self.shown[0] if self.shown else next(iter(self.g), None)
        self.refresh_list()
        self.redraw()

    def push(self):
        G = self.G
        G["hist"].append((G["t"].copy(), G["y"].copy()))
        del G["hist"][:-30]

    def undo(self):
        G = self.G
        if G and G["hist"]:
            G["t"], G["y"] = G["hist"].pop()
            self.redraw()

    # ---- markers
    def snap(self, x):
        t = self.G["t"]
        return float(t[int(np.argmin(np.abs(t - x)))])

    def on_click(self, ev):
        name = self.axmap.get(ev.inaxes)
        if not self.G or name is None or ev.xdata is None or self.tb.mode:
            return
        if name != self.cur:                                  # a click in another panel makes that graph the active one
            self.cur = name
            self.refresh_list()
        if ev.button == 1:
            self.G["markers"].append(self.snap(ev.xdata))
        elif ev.button == 3 and self.G["markers"]:
            m = self.G["markers"]
            m.pop(int(np.argmin([abs(v - ev.xdata) for v in m])))
        else:
            return
        self.redraw()

    def add_marker_text(self):
        if not self.G:
            return
        try:
            self.G["markers"].append(self.snap(parse_number(self.mk_v.get())))
        except Exception as e:
            self.err(e)
            return
        self.redraw()

    def del_markers(self):
        if not self.G:
            return
        ms = sorted(self.G["markers"])
        for i in reversed(self.mlb.curselection()):
            ms.pop(i)
        self.G["markers"] = ms
        self.redraw()

    def clear_markers(self):
        if self.G:
            self.G["markers"] = []
            self.redraw()

    def ranges(self):
        return pairs(self.G["markers"])

    # ---- operations
    def run(self, fn):
        if not self.G:
            self.err("Open a CSV file first")
            return
        try:
            self.push()
            fn()
        except Exception as e:
            self.G["hist"].pop()
            self.err(e)
            return
        self.redraw()

    def do_arith(self):
        scope = {"whole graph": "all", "inside ranges": "inside", "outside ranges": "outside"}[self.scope_v.get()]

        def f():
            if scope != "all" and not self.ranges():
                raise ValueError("Mark at least two points (a range) first")
            G = self.G
            G["y"] = apply_y(G["t"], G["y"], self.op_v.get(), value_of(self.val_v.get(), G["y"], G["t"], self.ranges()), scope, self.ranges())
        self.run(f)

    def do_zero(self, inside):
        def f():
            if not self.ranges():
                raise ValueError("Mark at least two points (a range) first")
            G = self.G
            G["y"] = zero_points(G["t"], G["y"], self.ranges(), inside)
        self.run(f)

    def detect(self):
        G = self.G
        pct = parse_number(self.thr_v.get()) if self.thr_v.get().strip() else 5.0
        mg = parse_number(self.mar_v.get()) if self.mar_v.get().strip() else None
        rg = detect_ranges(G["t"], G["y"], pct, mg)
        if not rg:
            raise ValueError("No pulse found; lower the threshold")
        return rg

    def do_automark(self):
        def f():
            self.G["markers"] = [m for a, b in self.detect() for m in (a, b)]
        self.run(f)

    def do_autoclean(self):
        """one undo step: pulses marked (unless already marked), the idle level subtracted, everything outside the ranges = 0"""
        def f():
            G = self.G
            if len(G["markers"]) < 2:
                G["markers"] = [m for a, b in self.detect() for m in (a, b)]
            rg = self.ranges()
            lv = baseline_level(G["t"], G["y"], rg)
            G["y"] = zero_points(G["t"], G["y"] - lv, rg, inside=False)
            self.info_v.set(f"idle level removed: {lv:.6g}")
        self.run(f)

    def do_crop(self):
        def f():
            m = self.G["markers"]
            if len(m) < 2:
                raise ValueError("Mark at least two points first")
            G = self.G
            G["t"], G["y"] = crop(G["t"], G["y"], min(m), max(m))
            G["markers"] = []
            G["t"] = G["t"] - G["t"][0]
        self.run(f)

    def do_rebuild(self):
        def f():
            G = self.G
            new, dev = rebuild_time(G["t"])
            step = new[1] - new[0]
            if dev > 0.006 * max(abs(G["t"][0]), abs(G["t"][-1])) + 0.5 * step:     # more than 3-digit rounding explains
                raise ValueError(f"The time steps are not uniform (largest change would be {dev:.3g} s, step {step:.3g} s); not rebuilt")
            G["t"] = new
            self.info_v.set(f"time rebuilt with a uniform step of {step:.6g} s (largest change {dev:.3g} s)")
        self.run(f)

    def do_shift(self):
        def f():
            G = self.G
            sh = G["t"][0]
            G["t"] = G["t"] - sh
            G["markers"] = [m - sh for m in G["markers"]]
        self.run(f)

    def do_pad(self):
        def f():
            G = self.G
            a = parse_number(self.pad0_v.get()) if self.pad0_v.get().strip() else 0.0
            b = parse_number(self.pad1_v.get()) if self.pad1_v.get().strip() else 0.0
            if a <= 0 and b <= 0:
                raise ValueError("Give the duration of the zeros: 'before' = in front of the first point, 'after' = behind the last point (e.g. 10n). These are durations, not times.")
            step = parse_number(self.step_v.get()) if self.step_v.get().strip() else None
            t, y = pad_zeros(G["t"], G["y"], a, b, step)
            G["t"], G["y"] = t, y                      # the time is NOT shifted: zeros added at the start sit before the old first time
        self.run(f)                                    # (Save always starts the file at time 0)

    def do_split(self):
        if not self.G:
            self.err("Open a CSV file first")
            return
        rg = self.ranges()
        if not rg:
            self.err("Mark at least two points (a range) first")
            return
        G, base = self.G, self.cur
        for i, (a, b) in enumerate(rg, 1):
            t, y = crop(G["t"], G["y"], a, b)
            if t.size < 2:
                continue
            nm = f"{base}_p{i}"
            while nm in self.g:
                nm += "_"
            self.g[nm] = dict(t=t - t[0], y=y, hist=[], markers=[])
        self.refresh_list()
        self.redraw()

    # ---- saving
    def sep(self):
        return {"comma": ",", "space": " ", "tab": "\t", "semicolon": ";"}[self.sep_v.get()]

    def save_one(self):
        if not self.G:
            return
        p = filedialog.asksaveasfilename(defaultextension=".csv", initialfile=self.cur + ".csv",
                                         filetypes=[("CSV", "*.csv"), ("Text", "*.txt")])
        if p:
            self._write(p, self.cur)

    def save_all(self):
        if not self.g:
            return
        d = filedialog.askdirectory(title="Folder for the CSV files")
        if d:
            for nm in self.g:
                self._write(os.path.join(d, re.sub(r'[\\/:*?"<>|]', "_", nm) + ".csv"), nm)
            messagebox.showinfo("CSV tool", f"{len(self.g)} files saved in\n{d}")

    def _write(self, path, nm):
        G = self.g[nm]
        n = duplicate_times(G["t"])
        if n and not messagebox.askyesno("CSV tool", f"{nm}: {n} time points are not larger than the previous one (SPICE will "
                                         "reject this file).\nUse 'Rebuild a uniform time' first.\n\nSave anyway?"):
            return
        try:
            write_csv(path, G["t"], G["y"], self.sep(), ["time", nm] if self.hdr_v.get() else None, True)
        except Exception as e:
            self.err(e)

    # ---- drawing
    def redraw(self):
        self.fig.clear()
        self.axmap = {}
        self.mlb.delete(0, "end")
        G = self.G
        if not G:
            self.fig.add_subplot(111).text(0.5, 0.5, "Open a CSV file", ha="center", va="center")
            self.cv.draw_idle()
            return
        names = [n for n in self.g if n in self.shown] or [self.cur]
        stacked = self.view_v.get() == "Stacked" and len(names) > 1
        if stacked:
            axes = list(self.fig.subplots(len(names), 1, sharex=True, squeeze=False)[:, 0])
            for ax, nm in zip(axes, names):
                self.axmap[ax] = nm
        else:
            ax0 = self.fig.add_subplot(111)
            axes = [ax0] * len(names)
            self.axmap[ax0] = self.cur
        for k, (ax, nm) in enumerate(zip(axes, names)):
            H = self.g[nm]
            act = nm == self.cur
            if stacked or act:
                ax.plot(H["t"], H["y"], ".-", ms=3, lw=1.2 if act else 0.9, label=nm, color=f"C{k % 10}")
            else:
                ax.plot(H["t"], H["y"], "-", lw=0.9, alpha=0.75, label=nm, color=f"C{k % 10}")
            if stacked or act:                                # ranges and markers: each panel its own, overlay: the active one
                for a, b in pairs(H["markers"]):
                    ax.axvspan(a, b, color="orange", alpha=0.2 if act else 0.1)
                for i, m in enumerate(sorted(H["markers"]), 1):
                    ax.axvline(m, color="r", lw=0.8 if act else 0.5)
                    ax.annotate(str(i), (m, 1), xycoords=("data", "axes fraction"), color="r", fontsize=8, va="top")
            if stacked:
                ax.set_ylabel(nm + ("  (active)" if act else ""), fontsize=8, fontweight="bold" if act else "normal")
            ax.grid(True, alpha=0.3)
        for i, m in enumerate(sorted(G["markers"]), 1):
            self.mlb.insert("end", f"{i}:  {m:.9g} s")
        ax = axes[-1]
        ax.xaxis.set_major_formatter(EngFormatter(unit="s"))
        if not stacked:
            ax.set_title(self.cur + ("" if len(names) == 1 else f"   (active; {len(names)} graphs shown)"))
            if len(names) > 1:
                ax.legend(fontsize=8)
        t, y = G["t"], G["y"]
        dts = np.diff(t)
        self.info_v.set(f"active: {self.cur} | {t.size} points, time {t[0]:.6g} .. {t[-1]:.6g} s, step {np.min(dts):.4g} .. {np.max(dts):.4g} s, "
                        f"y {np.min(y):.5g} .. {np.max(y):.5g}, idle level {baseline_level(t, y, self.ranges()):.5g}"
                        f"   |  ranges: {len(self.ranges())}")
        self.fig.tight_layout()
        self.cv.draw_idle()


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    root = tk.Tk()
    try:                                                     # csv_tool.ico next to this file
        root.iconbitmap(os.path.join(os.path.dirname(os.path.abspath(__file__)), "csv_tool.ico"))
    except Exception:
        pass
    app = CsvTool(root)
    root.app = app
    if argv:
        app.open_file(argv[0])
    root.mainloop()


if __name__ == "__main__":
    main()
