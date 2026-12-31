"""Eye diagram and TDECQ window for rf_viewer (button "Eye / TDECQ..." on time-domain data).

TDECQ runs eye_tdecq.py + tdecq.py (next to this file) with the Python that comes
with ADS (no ADS licence needed). Without ADS the eye diagrams are still shown.
"""
import queue
import re
import subprocess
import tempfile
import threading
import tkinter as tk
import traceback
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.colors import LogNorm
from matplotlib.figure import Figure

HERE = Path(__file__).resolve().parent
WORKER = HERE / "eye_tdecq.py"
NONE = "(none)"
HELP = ("Swing: highest minus lowest point of the electrical signal.\n"
        "TDECQ: extra optical power this transmitter needs compared with an ideal one, after the reference "
        "receiver (and FFE).  Lower is better, 0 dB is ideal.\n"
        "ER (extinction ratio): top level / bottom level of the light, in dB.  "
        "OMA (optical modulation amplitude): top level minus bottom level, in mW.")


def ads_python():
    found = sorted(Path(r"C:\Program Files\Keysight").glob("ADS*/tools/python/python.exe"))
    return found[-1] if found else None


def node(name):
    """'tran.v(popt)', 'V(popt)' or 'popt.Vt' -> 'popt'."""
    m = re.search(r"\((.*)\)", name)
    return m.group(1) if m else name.split(".")[0]


def rate_from_schematic(path):
    """GBd written in the Qucs-S schematic that produced this result file, if there is one."""
    stem = path.name.split(".dat")[0]
    for sch in sorted(path.parent.glob("*.sch"), key=lambda s: s.stem != stem):
        text = sch.read_text(errors="replace")
        if sch.stem == stem or f"<DataSet={stem}.dat>" in text:
            m = re.search(r'"GBd=([0-9.]+)"', text)
            if m:
                return float(m.group(1)), sch.name
    return None


def rate_from_pattern(t, y):
    """GBd from the repeat period of a 127-symbol (PRBS7 length) pattern."""
    dt = 0.1e-12
    if t[-1] / dt > 2e7:                  # a run of milliseconds (not a ps-scale eye simulation): do not build a huge grid
        return None
    x = np.interp(np.arange(1e-9, t[-1], dt), t, y)
    n = len(x)
    first, last = int(127 / 320e9 / dt), int(0.7 * n)
    if last <= first:
        return None
    x = x - x.mean()
    r = np.fft.irfft(np.abs(np.fft.rfft(x, 2 * n)) ** 2)[:n] / np.arange(n, 0, -1)
    if r[0] <= 0:
        return None
    r /= r[0]
    hits = np.nonzero(r[first:last] > 0.98)[0]
    if not len(hits):
        return None
    a = first + hits[0]
    k = a + int(np.argmax(r[a:a + int(20e-12 / dt)]))
    d = 0.5 * (r[k - 1] - r[k + 1]) / (r[k - 1] - 2 * r[k] + r[k + 1])
    return round(127 / ((k + d) * dt) / 1e9, 2)


def fold(t, v, gbd):
    """(time in UI from -1 to 1, value) of one signal, centred on its eye."""
    ui = 1e-9 / gbd
    grid = np.arange(t[0] + min(1e-9, 0.1 * (t[-1] - t[0])), t[-1], 0.02e-12)
    y = np.interp(grid, t, v)
    above = y > y.mean()
    cross = grid[1:][above[1:] != above[:-1]]
    edge = np.angle(np.mean(np.exp(2j * np.pi * cross / ui))) / (2 * np.pi) * ui if len(cross) else 0
    return np.mod(grid - edge - ui / 2 + ui, 2 * ui) / ui - 1, y


def db(v):
    if not np.isfinite(v):
        return "eye closed"
    return f"{v:.2f} dB" + ("  (eye closed)" if v > 10 else "")


def draw_eye(ax, x, y, title, ylabel):
    ax.clear()
    ax.hist2d(x, y, bins=(240, 300), cmap="turbo", norm=LogNorm())
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("time (UI)")
    ax.set_ylabel(ylabel)
    ax.set_xlim(-1, 1)


def message(ax, title, text):
    ax.clear()
    ax.set_title(title, fontsize=10)
    ax.text(0.5, 0.5, text, ha="center", va="center", transform=ax.transAxes, color="0.4")
    ax.set_xticks([])
    ax.set_yticks([])


class EyeWindow:
    def __init__(self, root, path, curves):
        """curves: {label: (t in s, values)} of the time-domain results."""
        self.path, self.curves = path, curves
        self.job, self.done = 0, queue.Queue()
        self.win = win = tk.Toplevel(root)
        win.title("Eye / TDECQ - " + path.name)
        win.geometry("1500x640")

        bar = ttk.Frame(win)
        bar.pack(side="top", fill="x", padx=6, pady=4)
        names = list(curves)
        opt = next((n for n in names if "popt" in node(n).lower()),
                   next((n for n in names if "opt" in node(n).lower()), NONE))
        others = [n for n in names if n != opt]
        elec = next((n for n in names if node(n).lower() in ("drv50", "out", "vout")),
                    others[0] if others else NONE)
        self.sel = {}
        for key, label, default in (("elec", "Electrical eye:", elec), ("opt", "Optical power [mW]:", opt)):
            ttk.Label(bar, text=label).pack(side="left", padx=(8, 2))
            box = ttk.Combobox(bar, state="readonly", width=22, values=[NONE] + names)
            box.set(default)
            box.pack(side="left")
            box.bind("<<ComboboxSelected>>", lambda _e: self.draw())
            self.sel[key] = box
        ttk.Label(bar, text="GBd:").pack(side="left", padx=(8, 2))
        self.gbd = ttk.Entry(bar, width=8)
        self.gbd.pack(side="left")
        self.gbd.bind("<Return>", lambda _e: self.draw())
        ttk.Button(bar, text="Draw", command=self.draw).pack(side="left", padx=8)
        ttk.Button(bar, text="Save picture...", command=self.save).pack(side="left")

        self.status = tk.StringVar()
        ttk.Label(win, textvariable=self.status, anchor="w").pack(side="bottom", fill="x", padx=6, pady=2)
        self.fig = Figure(figsize=(15, 5.5), layout="constrained")
        self.ax = self.fig.subplots(1, 3)
        self.canvas = FigureCanvasTkAgg(self.fig, master=win)
        NavigationToolbar2Tk(self.canvas, win).update()
        self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)

        found = rate_from_schematic(path)
        if found:
            gbd, self.source = found[0], f"GBd from {found[1]}"
        else:
            probe = opt if opt != NONE else elec
            gbd = rate_from_pattern(*curves[probe]) if probe != NONE else None
            self.source = "GBd from a 127-symbol pattern period" if gbd else ""
        if gbd:
            self.gbd.insert(0, f"{gbd:g}")
        self.draw()

    def save(self):
        name = filedialog.asksaveasfilename(
            parent=self.win, initialdir=self.path.parent, initialfile=self.path.name.split(".")[0] + "_eyes.png",
            defaultextension=".png", filetypes=[("PNG", "*.png")])
        if name:
            self.fig.savefig(name, dpi=130)

    def draw(self):
        self.job += 1                                       # drops any older TDECQ result
        try:
            gbd = float(self.gbd.get())
            assert 1 <= gbd <= 1000
        except (ValueError, AssertionError):
            for ax in self.ax:
                message(ax, "", "type the symbol rate in GBd and press Enter")
            self.canvas.draw_idle()
            self.status.set("Symbol rate not found: type it in the GBd box")
            return
        self.fig.suptitle(f"{self.path.name}   |   {gbd:g} GBd")
        self.fig.supxlabel(HELP, fontsize=9)
        elec, opt = self.sel["elec"].get(), self.sel["opt"].get()
        if elec == NONE:
            message(self.ax[0], "Electrical", "no signal selected")
        else:
            t, v = self.curves[elec]
            x, y = fold(t, v, gbd)
            draw_eye(self.ax[0], x, y, f"{elec}\nswing {np.ptp(y):.3g} peak to peak", node(elec))
        if opt == NONE:
            for ax in self.ax[1:]:
                message(ax, "Optical power", "no signal selected")
            self.status.set(self.source)
        else:
            t, v = self.curves[opt]
            x, y = fold(t, v, gbd)
            draw_eye(self.ax[1], x, y, f"{opt}\n(as simulated)", "mW")
            self.analyse(t, v, gbd)
        self.canvas.draw_idle()

    def analyse(self, t, popt, gbd):
        title = "After 15-tap FFE"
        python = ads_python()
        if python is None or not WORKER.exists():
            message(self.ax[2], title, "TDECQ needs ADS Python\nand eye_tdecq.py")
            self.status.set(self.source)
            return
        message(self.ax[2], title, "optimising the taps ...")
        self.status.set(self.source + "   computing TDECQ ...")
        threading.Thread(target=self.compute, args=(self.job, python, t, popt, gbd), daemon=True).start()
        self.win.after(300, self.poll, self.job)

    def compute(self, job, python, t, popt, gbd):
        """Runs eye_tdecq.py with the ADS Python, off the window's thread."""
        try:
            with tempfile.TemporaryDirectory() as tmp:
                src, out = Path(tmp) / "in.npz", Path(tmp) / "out.npz"
                np.savez(src, t=t, popt=popt, gbd=gbd)
                r = subprocess.run([str(python), "-W", "ignore::UserWarning", str(WORKER), str(src), str(out)],
                                   capture_output=True, text=True, cwd=tmp,
                                   creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
                if r.returncode or not out.exists():
                    self.done.put((job, None, (r.stderr or r.stdout)[-1500:]))
                else:
                    with np.load(out) as z:
                        self.done.put((job, dict(z), None))
        except Exception:
            self.done.put((job, None, traceback.format_exc()))

    def poll(self, wanted):
        if wanted != self.job or not self.win.winfo_exists():
            return
        try:
            job, r, error = self.done.get_nowait()
        except queue.Empty:
            self.win.after(300, self.poll, wanted)
            return
        if job != wanted:                                   # an older run finished late
            self.win.after(300, self.poll, wanted)
            return
        if error:
            message(self.ax[2], "After FFE", "TDECQ analysis failed")
            self.status.set("TDECQ failed")
            self.canvas.draw()
            messagebox.showerror(
                "TDECQ analysis failed",
                "It needs PAM4 optical power and a run of several ns (the first 3 ns are skipped).\n\n" + error,
                parent=self.win)
            return
        x = np.repeat(r["span"][:, None], r["before"].shape[1], 1).ravel()
        for ax, key, tag, name in ((self.ax[1], "before", "raw", "Reference receiver"),
                                   (self.ax[2], "after", "eq", "After 15-tap FFE")):
            oma, er = float(r[f"oma_{tag}"]), float(r[f"er_{tag}"])
            er_text = f"{er:.2f} dB" if np.isfinite(er) else "-"
            draw_eye(ax, x, r[key].ravel(),
                     f"{name}\nTDECQ {db(float(r[f'tdecq_{tag}']))}    ER {er_text}    OMA {oma:.3g} mW", "mW")
        for v in r["th"]:
            self.ax[2].axhline(v, color="k", lw=0.6, ls="--")
        self.canvas.draw()
        self.status.set(self.source)
