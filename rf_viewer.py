"""
RF results viewer: XY plots (dB / phase / ...) and Smith chart, with easy zooming and markers.

Reads
  * Qucs-S result files (.dat) and QSPICE result files (.qraw)
  * CSV / text files, e.g. openEMS results exported with numpy / Octave

Requirements (once, while online):
    pip install matplotlib numpy        (tkinter ships with the normal Python installer)

Usage:
    python rf_viewer.py                   -> file-open dialog
    python rf_viewer.py results.csv       -> open this file directly
    python rf_viewer.py results.dat --select S21_dB_T-COIL,S11_dB_T-COIL
                                          -> open it with these variables already ticked (comma separated; case and a
                                             leading "ac." are ignored; applies to the first file opened only)

CSV layout (auto-detected; comma / semicolon / tab / space separated, '#' comment lines allowed)
    first column                 frequency (or time). Unit taken from the header ("f [GHz]", "freq_MHz")
                                 or chosen in the "X unit" box (default Hz)
    header row (optional)        e.g.   freq,Re(S11),Im(S11),Re(S21),Im(S21)
    complex pairs recognised     Re/Im ("S11_re","S11_im"), dB/deg ("S11_dB","S11_deg"), mag/phase
    complex numbers in one cell  "0.5+0.3j" are also accepted
    any other numeric column     shown as a real variable (e.g. voltage/current vs time)
  Example from Python (openEMS):
    np.savetxt("s11.csv", np.c_[f, s11.real, s11.imag], delimiter=",", header="f,Re(S11),Im(S11)")

XY tab, "XY graphs (stacked)": tick any combination of dB, Magnitude, Phase, Group delay (-dphi/domega),
    Real, Imag - each ticked item is its own graph, all sharing one X axis (default for complex data:
    dB + Phase). Group delay needs complex data versus frequency.
Time-domain (TRAN) data: the menus switch automatically (no dB/phase/Smith options): all test points are shown on
    one graph ("Overlay") or one graph each ("Stacked"); a table lists min / max / pk-pk / mean / RMS of the
    visible time window and follows your zoom; click two points to read dt, 1/dt and dV.
FFT (TRAN, button in the time-domain bar): spectrum of the selected curves over the visible time window, window
    functions, THD and harmonics (dBc); handles the simulator's non-uniform time steps.
    The FFT window has zoom (drag a rectangle, wheel; Ctrl = X only, Shift = Y only) and cursors A / B (right click, drag a
    line, Max / Min jump) with a table of the values at A and B and their difference.
Variable list: names you gave (V(out), I(R1) ...) first in ABC order, automatic nodes (n001, 1, 2 ...) after them; the
    "Filter" box above the list shows only names that contain all typed words (Select all / Clear act on the shown names).
    Nothing is selected when a file is opened; Reload keeps the selection.
Cursors "Go to": moves the cursor chosen in "Jump cursor" to special points of the curve selected in the table (visible
    window): Max, Min, "Drop from max / start / other cursor" (3 dB by default, or the dB typed in "Level / dB"; for
    -3 dB from a value read at the other cursor, place that cursor first), Peaks, Valleys (minimum height in "Level / dB",
    default 0.1 % of the visible span), a typed Level, Zero crossing, and "Rise 10-90 %" (sets A and B on the edge and
    shows the rise time).  The ◄ / ► buttons step to the previous / next point.
Live files: a file the simulator is still writing is read with retries, unwritten zero records are cut off, and
    "Auto reload" re-reads the file whenever it changes.
Legend: "Outside right" (default) keeps the curve names beside the graphs, on every tab (XY, Smith, stacked TRAN,
    FFT window); "Inside" puts it in the graph; "Hidden".
    The legend can be dragged with the mouse.
Y axes: "Separate Y axis for V / I" puts currents on a right-hand axis and voltages on the left when both are shown
    (AC panels and TRAN overlay); wheel zoom, markers and cursors work on both axes.
Math (button under the variable list): new variables from expressions, e.g.  V(ot)-V(oi),  V(ot)/V(oi),  I(R1)*1k,
    db(V(ot)/V(oi)),  integ(I(C1)),  rms(V(ot)).  Each .step run is calculated separately.  "Remove math" deletes it.
    Filters: median(y,n), hampel(y,n,k), savgol(y,n,order), gauss(y,sigma), lpf(y,fc), hpf(y,fc).
    Fits: polyfit(y,order[,x1,x2]) and logfit(...) (against log10 x).  The Math window also has a "Polynomial fit"
    panel: order, X range ("Use visible X range"), "Show coefficients" (equation, R2, slope; per decade for log X),
    "Add fit curve" and "Add residual".
Instrument ".dat" exports with several traces (e.g. a spectrum analyzer: "Trace;1;", "Values;401;", then x;y; rows;
    empty lines ignored): every trace is one variable "Trace N" with its own X values.
PSpice (OrCAD / Cadence) binary ".dat" probe files (.PROBE output of a TRAN / AC / DC run): every saved variable is listed
    (V(node), I(part), W(part) and the V1()/V2() pin aliases); only the first run of a file is read.
Home Assistant / sheet CSV files: "entity_id,state,last_changed" history exports (every entity = one curve, drawn as
    steps; 'unavailable' / 'unknown' are skipped) and tables whose first column is text or a date: with a time of day
    the X axis is the elapsed time (d hh:mm:ss), with a date only the X axis is the row number.
Noise (QSPICE): the input-referred current noise I(INOISE_SPECTRUM) gets "[rtHz]" (A/sqrt(Hz)) and "[cum rms]" too; GAIN_ohm =
    V(onoise) / I(inoise) is added automatically.  "Noise contributors..." (under the variable list) ranks every resistor /
    transistor by its share of the output (or input-referred) noise, as spectral density at one frequency or rms in a band.
Math: the X axis can be written x, freq, f, t, or by its name in the file (Frequency / time); omega = 2*pi*x.
Math variables follow the circuit: define them on the AC file and they are there when you open the NOISE or TRAN file
    of the same schematic (the "Title:" line decides; an expression that does not fit the new analysis is skipped and
    comes back with the file it fits).  "Remove math" removes it from all of them.
Rise / fall time: Math functions rise(y[,lo,hi,low,high,x1,x2]) and fall(...) (10-90 % by default, 0.2/0.8 or 20/80 for
    20-80 %), overshoot(y), undershoot(y), lowlevel(y), highlevel(y); the 0 % and 100 % levels are found from the
    time-weighted histogram of the signal (overshoot / ringing do not move them) or typed / taken from cursors A and B
    in the "Rise / fall time" panel of the Math window, which lists every edge and can mark them on the graph.
Y min / Y max (top right): fixed Y limits of the XY graphs (the dB graphs when there are any); empty = automatic.
AUTO_MATH: when a file is opened, S11_<in> = 2*V(in)-1 is added for every node "in", "in2" ...  and S21_<popt> for the
    nodes in AUTO_S21 (the S21 equation of the schematic); they appear in the variable list like any Math variable.
Eye / TDECQ (button in the time-domain bar): eye diagram window; needs eye_view.py next to rf_viewer.py.
Noise (QSPICE .noise): put cursors A and B -> the table column "Noise A→B (rms)" gives sqrt(integral of the
    spectral density between A and B) in volts rms; variables "... [cum rms]" plot the running integral versus frequency.
QSPICE (.qraw): AC, TRAN, NOISE and .step runs (every step becomes its own curve, labelled e.g. "V(ot) [RA=2000]");
    currents defined by ".alias I(R1) (0.001mho*V(a,b))" are computed; noise also gets "... [rtHz]" (V/sqrt(Hz)) variables.
Open dialog: shows *.dat, *.ngspice (e.g. "name.dat.ngspice"), *.csv and *.txt without switching to "All files";
    the format is detected from the file content, not from the extension.

Controls (both tabs)
    Mouse wheel          zoom in/out around the pointer (XY tab: Ctrl = X only, Shift = Y only; or the "Wheel zoom" selector)
    Toolbar magnifier    drag a rectangle to zoom to it;  cross-arrows = pan;  house = full view
    Left click           place a marker on the nearest point (when no toolbar tool is active)
    Left drag            draw a rectangle (dashed); on release the graph zooms to it (toolbar Back/Home undo it).
                         Starting exactly on a cursor line (4 px) drags the cursor instead: hold Shift to zoom there;
                         the right button moves the nearest cursor
                         (a cursor that is out of the zoomed view is brought back first)
Smith tab
    "Smith input" says what the selected variables are: Gamma (S-parameters), Z [ohm] or Y [S];
    Z / Y are converted with the chosen Z0.  "Auto (by name)" (default) treats s_1_1 / S[1,1] as Gamma and
    converts y_* / z_* (Y[1,1], Z11 ...) each with its own formula.  Markers show f, Gamma, |Gamma|, VSWR, Z and Y.
    "Smith grid": Auto (Y parameters -> admittance grid, S / Z -> impedance grid), Z, Y or Both.  With both grids the
    impedance grid is red and its curves solid, the admittance grid blue and its curves dashed; every curve's legend
    entry says "[Z grid]" or "[Y grid]".  "Smith chart per S / Y / Z": one chart per family, each with its own grid.
    Positions are always the true Gamma: a short (Z = 0, Y = ∞) is the left edge on both grids.
Port loads (button under the variable list): connect real loads (R, L, C, series / parallel, open, short) to any port of
    an S-parameter file AFTER the simulation, optionally with a 1 V AC source (ideal or with a source impedance) at one
    port.  New variables PREFIX_Sij, PREFIX_Zinj and, with a source, PREFIX_Vk (voltage / source voltage), PREFIX_Iin,
    PREFIX_Zsrc.  The port reference impedances are read from NAME.sNp next to NAME_results.csv ([Reference]).
XY tab, "Separate S / Y / Z graphs" (default on): when S, Y and Z parameters are selected together, each family gets
    its own graph (per ticked panel) with its own scale and unit: S dimensionless, Z in Ω, Y in S (e.g. "20 mS").
"""
import os
import re
import sys

VERSION = "2027-01-01 b"      # raise on every change; shown in the window title

import numpy as np

PRESELECT = []                # variable names given with --select on the command line (used once, on the first open)
from matplotlib.figure import Figure
from matplotlib.ticker import EngFormatter, LogFormatter, LogLocator, Locator

STACKED = "Stacked dB+Phase+GD"
PANEL_CHOICES = [("dB", "dB"), ("Magnitude", "Magnitude"), ("Phase [deg]", "Phase"),
                 ("Group delay", "Group delay"), ("Real", "Real"), ("Imag", "Imag")]
SMITH_KINDS = ["Auto (by name)", "Γ (S-parameter)", "Z [ohm]", "Y [S]"]
FAMILY_UNITS = {"S": "", "Y": "S", "Z": "Ω"}      # unit of the linear values (Magnitude / Real / Imag)
_FAMILY_RE = re.compile(r"^([syz])(?:_\d+_\d+|\[\s*\d+\s*,\s*\d+\s*\]|\d\d)$", re.IGNORECASE)


def rf_family(name):
    """'S', 'Y' or 'Z' for network parameters recognised by name (ac.s_1_1, S[2,1], y_1_1, Z11 ...), else None."""
    base = re.sub(r"\s*\[[^\]]*=.*\]$", "", name.strip())      # drop a step tag like "[RA=1k]"
    base = base.rsplit(".", 1)[-1]
    m = _FAMILY_RE.match(base)
    return m.group(1).upper() if m else None
X_TIME = {"s": 1.0, "ms": 1e-3, "us": 1e-6, "ns": 1e-9, "ps": 1e-12}          # CSV X column is time in this unit
X_UNITS = {"Auto": None, "Hz": 1.0, "kHz": 1e3, "MHz": 1e6, "GHz": 1e9, "THz": 1e12, **X_TIME}
_TIME_WORDS = {"s": "s", "sec": "s", "secs": "s", "second": "s", "seconds": "s", "ms": "ms", "us": "us",
               "\u00b5s": "us", "\u03bcs": "us", "ns": "ns", "ps": "ps"}

_UNS = r"(?:\d+\.?\d*|\.\d+|nan|inf)(?:[eE][+-]?\d+)?"
_CPLX = re.compile(rf"^([+-]?{_UNS})([+-])j({_UNS})$", re.IGNORECASE)


# --------------------------------------------------------------------------- data model
class QucsData:
    """indeps: name -> 1-D array;  deps: name -> (list of indep names, array)"""

    def __init__(self):
        self.indeps = {}
        self.deps = {}
        self.density = set() # names of noise spectral densities in V^2/Hz (for the band-noise integral)
        self.noise = False
        self.op = None       # operating-point file: [(name, value, type), ...] (nothing to plot)
        self.kinds = {}      # name -> "voltage" | "current" (decides the left / right Y axis)
        self.custom = set()  # names of variables created with the Math window
        self.suggest = []    # names the file itself suggests to plot (QSPICE "Plot Suggestion")
        self.stepped = False
        self.curves = {}     # optional: name -> [(label, x, y), ...] (stepped files whose steps have their own X)
        self.time_fmt = None  # "duration" (X = seconds, shown as d hh:mm:ss) | "samples" (X = row number) | None
        self.xlabel = None    # text for the X axis (overrides the variable name)
        self.x_lin = False    # the file says its X axis is linear (spectrum analyzer export): do not start with Log X
        self.steps = False    # draw as steps (a state that holds its value until the next change)


_AUTO_NODE = re.compile(r"^_?(?:n|net|node)?_?\d+\w*$", re.IGNORECASE)


def variable_sort_key(name):
    """Order of the variable list: names the user gave (V(out), I(R1), V(vcc) ...) first, in ABC order;
    then the automatic ones (V(n001), V(1), ...), also in ABC order with numbers sorted as numbers."""
    m = re.match(r"^\s*\w+\(\s*([^,)]*)", name)
    inner = (m.group(1) if m else name).strip()
    auto = bool(_AUTO_NODE.match(inner))
    return (1 if auto else 0, [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", name.lower()) if t])


def filter_names(names, text):
    """Names that contain every word of the filter text (case-insensitive); empty text -> all."""
    words = text.lower().split()
    return [n for n in names if all(w in n.lower() for w in words)]


def plottable_names(data):
    return [n for n, (dep_on, _) in data.deps.items()
            if dep_on and all(k in data.indeps for k in dep_on)]


# --------------------------------------------------------------------------- Qucs .dat
def _parse_qucs_value(tok):
    try:
        return float(tok)
    except ValueError:
        m = _CPLX.match(tok)
        if not m:
            raise ValueError(f"Cannot parse number: {tok!r}")
        im = float(m.group(3))
        return complex(float(m.group(1)), -im if m.group(2) == "-" else im)


def _to_array(tokens):
    vals = [_parse_qucs_value(t) for t in tokens]
    if any(isinstance(v, complex) for v in vals):
        return np.array(vals, dtype=complex)
    return np.array(vals, dtype=float)


def parse_trace_dat(path):
    """Text export of an instrument / probe program with several traces in one file: a header of 'key;value;...' lines,
    then for every trace  'Trace;N;'  (optional per-trace keys such as Values;401;)  and rows  'x;y;'  (or x,y / x y).
    Empty lines anywhere are ignored.  Without 'Trace;' lines a new trace starts whenever X goes back (probe-style
    exports with one X column per graph).  Every trace is one variable with its own X values (Trace 1, Trace 2 ...)."""
    num = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$")
    meta, traces, cur = {}, [], None

    def start(label=None):
        nonlocal cur
        cur = {"label": label, "x": [], "y": [], "meta": {}}
        traces.append(cur)
    with open(path, "r", encoding="utf-8-sig", errors="replace") as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            parts = [t.strip() for t in re.split(r"[;\t]|,(?=[^,]*$)|\s{2,}", line) if t.strip() != ""] \
                if ";" in line or "\t" in line else line.replace(",", " ").split()
            if len(parts) >= 2 and num.match(parts[0]) and num.match(parts[1]):
                x, y = float(parts[0]), float(parts[1])
                if cur is None or (cur["x"] and x < cur["x"][-1] and not cur.get("explicit")):
                    start()
                cur["x"].append(x)
                cur["y"].append(y)
                continue
            if ";" not in line or len(parts) < 2:
                continue                                    # e-mail text, notes ...
            key, val = parts[0], parts[1]
            if key.lower() == "trace":
                start(f"Trace {val}")
                cur["explicit"] = True
            elif cur is not None and cur.get("explicit") and not cur["x"]:
                cur["meta"][key] = val                      # keys between 'Trace;N;' and its values
            elif cur is None or not cur.get("explicit"):
                meta[key] = val
    traces = [t for t in traces if len(t["x"]) >= 2]
    if not traces:
        raise ValueError("No x;y rows found in this file.")
    unit = meta.get("x-Unit", "").strip()
    xname = {"hz": "Frequency", "s": "time"}.get(unit.lower(), unit or "x")
    data = QucsData()
    data.x_lin = meta.get("x-Axis", "").upper().startswith("LIN") or xname != "Frequency"
    for n, t in enumerate(traces, 1):
        name = t["label"] or f"Trace {n}"
        x, y = np.array(t["x"], float), np.array(t["y"], float)
        if len(set(name for name in data.deps)) and name in data.deps:
            name = f"{name} ({n})"
        data.curves[name] = [(name, x, y)]
        data.deps[name] = ([xname], y)
    data.indeps[xname] = np.array(traces[0]["x"], float)
    return data


def is_pspice_dat(head):
    """PSpice / OrCAD binary probe file (.dat): a header of key/value records, always with these two keys."""
    return b"AnalysisName\x00" in head and b"NumberofAnalogRows\x00" in head


def parse_pspice_dat(path, copy=False):
    """PSpice (OrCAD / Cadence) binary waveform file '.dat' written by a .PROBE run.
    Layout (found by analysing real files): key/value header (AnalysisName, NumberofAnalogColumns, NumberofAnalogRows ...),
    then the name table - one group per data column, the names of a group are aliases of the same data (V(R2:1), V1(R2) ...;
    the first column is the X axis: Time / Frequency / the swept source), then a table of block offsets, then one block per
    column:  32 bytes of block header (row count / capacity at +8) followed by float64 values (real columns) or, for complex AC columns, the real
    parts and then the imaginary parts as two float64 arrays.  Only the first run of the file is read (a .STEP / .TEMP sweep is not supported)."""
    import struct
    b = _read_raw(path, copy)
    u32 = lambda q: struct.unpack_from("<I", b, q)[0]

    def key_int(key):
        m = re.search(re.escape(key.encode()) + rb"\x00", b)
        return u32(m.end()) if m else None
    ncols, nrows = key_int("NumberofAnalogColumns"), key_int("NumberofAnalogRows")
    if not ncols or not nrows:
        raise ValueError("PSpice .dat: no analog columns / rows in the header")
    m = re.search(rb"AnalysisName\x00", b)
    analysis = b[m.end() + 4:m.end() + 4 + u32(m.end())].decode("latin-1") if m else ""
    # name table: groups of [1][8][n]  n x ([len][name][0])   (the very first group has no leading 1)
    k = b.find(b"SweepMode\x00") + len(b"SweepMode\x00") + 8          # after the SweepMode value and the column count
    p = k
    groups = []
    while len(groups) < ncols:
        if p + 8 <= len(b) and u32(p) == 1 and u32(p + 4) == 8:
            p += 4
        if p + 8 > len(b) or u32(p) != 8:
            break
        n, q, names = u32(p + 4), p + 8, []
        for _ in range(n):
            ln = u32(q)
            names.append(b[q + 4:q + 4 + ln].decode("latin-1"))
            q += 4 + ln + 1
        groups.append(names)
        p = q
    if len(groups) != ncols:
        raise ValueError(f"PSpice .dat: found {len(groups)} name groups but the header says {ncols} columns")
    # table of block offsets: 8 zero bytes, then ncols uint64 (the 3rd uint64 onward in files seen so far)
    offs = None
    for skip in range(0, 64, 4):
        try:
            cand = [struct.unpack_from("<Q", b, p + skip + 8 * i)[0] for i in range(ncols)]
        except struct.error:
            break
        if all(0 < c < len(b) for c in cand) and cand == sorted(cand) and cand[0] > p:
            offs = cand
            break
    if offs is None:
        raise ValueError("PSpice .dat: block offset table not found")
    cols, elem = [], 8
    for i, o in enumerate(offs):
        cap = struct.unpack_from("<q", b, o + 8)[0]         # capacity of the block (AnalogMemorySize) or the row count
        if cap < 1:
            raise ValueError("PSpice .dat: unexpected block header")
        if i + 1 < len(offs):                                # 8 bytes per value (real) or 16 (complex pair)
            elem = (offs[i + 1] - o - 32) // cap
        if elem not in (8, 16):
            raise ValueError("PSpice .dat: unexpected block size")
        rows = min(nrows, cap)
        if elem == 16:
            re_ = np.frombuffer(b, "<f8", rows, o + 32)              # planar: all real parts, then all imaginary parts
            im_ = np.frombuffer(b, "<f8", rows, o + 32 + 8 * cap)
            cols.append(re_ + 1j * im_)
        else:
            cols.append(np.frombuffer(b, "<f8", rows, o + 32).copy())
    x = np.real(cols[0]).astype(float)
    xname = groups[0][0]
    if xname.lower() == "time":
        xname = "time"
    elif xname.lower() in ("frequency", "freq"):
        xname = "Frequency"
    data = QucsData()
    data.indeps[xname] = x
    for names, y in zip(groups[1:], cols[1:]):
        for nm in names:
            if nm in data.deps:
                continue
            data.deps[nm] = ([xname], y)
            data.kinds[nm] = "current" if nm.upper().startswith("I(") else "voltage"
    data.xlabel = None
    data.x_lin = not xname.lower().startswith("freq")
    return data


def parse_qucs_dat(path):
    data = QucsData()
    kind, name, dep_on, buf = None, None, [], []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith("</"):
                if kind == "indep":
                    data.indeps[name] = _to_array(buf)
                elif kind == "dep":
                    data.deps[name] = (dep_on, _to_array(buf))
                kind, buf = None, []
            elif line.startswith("<indep"):
                parts = line.strip("<>").split()
                kind, name, buf = "indep", parts[1], []
            elif line.startswith("<dep"):
                parts = line.strip("<>").split()
                kind, name, dep_on, buf = "dep", parts[1], parts[2:], []
            elif line.startswith("<"):
                continue  # header line, e.g. <Qucs Dataset 0.0.19>
            elif kind:
                buf.extend(line.split())
    return data


# --------------------------------------------------------------------------- CSV / text
_UNIT_RE = re.compile(r"(?<![A-Za-z])(thz|ghz|mhz|khz|hz)(?![A-Za-z])", re.IGNORECASE)
_UNIT_MULT = {"thz": 1e12, "ghz": 1e9, "mhz": 1e6, "khz": 1e3, "hz": 1.0}
_DEC_COMMA = re.compile(r"^[+-]?\d+,\d+(?:[eE][+-]?\d+)?$")

_RE_TOK, _IM_TOK = {"re", "real"}, {"im", "imag", "imaginary"}
_MAG_TOK, _DB_TOK = {"mag", "abs", "magnitude", "lin"}, {"db"}
_PH_TOK = {"ph", "phase", "ang", "angle", "deg", "arg"}


def _cell(tok):
    t = tok.strip().strip('"').strip("'")
    if t == "":
        return np.nan
    try:
        return float(t)
    except ValueError:
        pass
    t2 = t.replace(" ", "").replace("(", "").replace(")", "").replace("i", "j").replace("I", "j")
    try:
        return complex(t2)
    except ValueError:
        return np.nan


def _is_num(tok):
    t = tok.strip().strip('"').strip("'")
    if t == "":
        return True
    try:
        float(t)
        return True
    except ValueError:
        pass
    try:
        complex(t.replace(" ", "").replace("(", "").replace(")", "").replace("i", "j"))
        return True
    except ValueError:
        return False


def _split(line, delim):
    toks = line.split() if delim is None else [t.strip() for t in line.split(delim)]
    if delim != ",":
        toks = [t.replace(",", ".") if _DEC_COMMA.match(t) else t for t in toks]
    return toks


def _canon(name):
    """'S11_re' -> ('S11_#', 're'); 'Re(S11)' -> ('#_S11', 're'); 'dB(S11)' -> ('#_S11', 'db')"""
    out, role = [], None
    for t in (t for t in re.split(r"[^A-Za-z0-9]+", name) if t):
        low = t.lower()
        r = ("re" if low in _RE_TOK else "im" if low in _IM_TOK else "db" if low in _DB_TOK
             else "mag" if low in _MAG_TOK else "ph" if low in _PH_TOK else None)
        if r:
            role = r
            out.append("#")
        else:
            out.append(t)
    return "_".join(out), role


_TS_RE = re.compile(r"(\d{4})-(\d\d)-(\d\d)[T ](\d\d):(\d\d):(\d\d)(?:[.,](\d+))?\s*(Z|[+-]\d\d:?\d\d)?$")
_DATE_FORMATS = ("%a %b %d %Y", "%d/%m/%Y %H:%M:%S", "%d/%m/%Y %H:%M", "%d/%m/%Y", "%Y-%m-%d", "%d.%m.%Y %H:%M:%S",
                 "%d.%m.%Y %H:%M", "%d.%m.%Y", "%m/%d/%Y %H:%M:%S", "%m/%d/%Y")


def _parse_stamp(t):
    """'2026-10-25T20:00:00.000Z', '2026-10-25 22:00:00', 'Fri Oct 30 2026', '25/10/2026 20:00' -> (epoch seconds, has_time) or None.
    A stamp without a zone is taken as UTC (only differences matter; a zone is only used for the start label)."""
    import calendar
    import datetime as dt
    t = t.strip().strip('"')
    m = _TS_RE.match(t)
    if m:
        y, mo, d, h, mi, se = (int(g) for g in m.groups()[:6])
        frac = float("0." + m.group(7)) if m.group(7) else 0.0
        off = 0
        z = m.group(8)
        if z and z != "Z":
            z = z.replace(":", "")
            off = (1 if z[0] == "+" else -1) * (int(z[1:3]) * 3600 + int(z[3:5]) * 60)
        return calendar.timegm((y, mo, d, h, mi, se)) + frac - off, True
    for fmt in _DATE_FORMATS:
        try:
            d = dt.datetime.strptime(t, fmt)
        except ValueError:
            continue
        return float(calendar.timegm(d.timetuple())), ("%H" in fmt)
    return None


def _state_value(t):
    """Home Assistant state text -> float, or None for 'unavailable', 'unknown', text ..."""
    t = t.strip()
    low = t.lower()
    if low in ("on", "true", "open", "home", "detected"):
        return 1.0
    if low in ("off", "false", "closed", "not_home", "clear"):
        return 0.0
    try:
        return float(t.replace(",", "."))
    except ValueError:
        return None


def _parse_text_csv(path):
    """CSV files whose first column is text (not numbers):
    1. Home Assistant history export  entity_id,state,last_changed  (long format, every entity on its own time points);
    2. a table with a date / time-stamp or label column first, then numeric columns with empty cells (e.g. a sheet
       that logs one sensor per row).  Time stamps with a time of day -> time axis; date only (or labels) -> row number.
    Returns QucsData, or None when the file is an ordinary numeric CSV (parse_csv carries on)."""
    import csv
    import datetime as dt
    with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as f:
        rows = [r for r in csv.reader(f) if r and any(c.strip() for c in r) and not r[0].lstrip().startswith(("#", "%", "!", "//"))]
    if len(rows) < 3:
        return None
    head = [h.strip().strip('"') for h in rows[0]]
    low = [h.lower() for h in head]
    body = rows[1:]
    data = QucsData()
    data.time_fmt = "duration"
    if "entity_id" in low and "state" in low and any(k in low for k in ("last_changed", "last_updated", "time")):
        ie, isv = low.index("entity_id"), low.index("state")
        it = next(low.index(k) for k in ("last_changed", "last_updated", "time") if k in low)
        per = {}
        for r in body:
            if len(r) <= max(ie, isv, it):
                continue
            ts, v = _parse_stamp(r[it]), _state_value(r[isv])
            if ts is None or v is None:
                continue                                   # 'unavailable', 'unknown', text states
            per.setdefault(r[ie].strip(), []).append((ts[0], v))
        per = {k: sorted(v) for k, v in per.items() if v}
        if not per:
            raise ValueError("No numeric states found in this Home Assistant history file.")
        t0 = min(v[0][0] for v in per.values())
        for k, v in per.items():
            a = np.array(v, float)
            x, y = a[:, 0] - t0, a[:, 1]
            data.curves[k] = [(k, x, y)]
            data.deps[k] = (["time"], y)
        data.indeps["time"] = next(iter(data.curves.values()))[0][1]
        data.steps = True
        data.t0 = t0
        data.xlabel = "time since " + dt.datetime.fromtimestamp(t0).strftime("%Y-%m-%d %H:%M:%S") + "  (d hh:mm:ss, local)"
        return data
    # --- table with a text first column
    n = len(head)
    body = [r + [""] * (n - len(r)) for r in body if len(r) >= 2]
    first = [r[0].strip() for r in body]
    if not first or sum(_is_num(t) for t in first if t) > 0.5 * len(first):
        return None
    cols = []
    for j in range(1, n):
        vals = [(i, _state_value(r[j])) for i, r in enumerate(body) if r[j].strip() != ""]
        vals = [(i, v) for i, v in vals if v is not None]
        if vals:
            cols.append((head[j] or f"col{j + 1}", vals))
    if not cols:
        return None
    stamps = [_parse_stamp(t) for t in first]
    ok = all(s is not None for s in stamps)
    dates = [s[0] for s in stamps] if ok else []
    if ok and any(s[1] for s in stamps) and len(set(dates)) > 0.5 * len(dates):
        t0 = dates[0]
        for nm, vals in cols:
            idx = np.array([i for i, _ in vals])
            x, y = np.array(dates)[idx] - t0, np.array([v for _, v in vals], float)
            data.curves[nm] = [(nm, x, y)]
            data.deps[nm] = (["time"], y)
        data.indeps["time"] = next(iter(data.curves.values()))[0][1]
        data.xlabel = "time since " + dt.datetime.fromtimestamp(t0).strftime("%Y-%m-%d %H:%M:%S") + "  (d hh:mm:ss, local)"
        return data
    data.time_fmt = "samples"                              # no usable time of day: the row number is the X axis
    for nm, vals in cols:
        x, y = np.array([i + 1 for i, _ in vals], float), np.array([v for _, v in vals], float)
        data.curves[nm] = [(nm, x, y)]
        data.deps[nm] = (["time"], y)
    data.indeps["time"] = next(iter(data.curves.values()))[0][1]
    days, seen = [], {}
    for t in first:
        seen[t] = seen.get(t, 0) + 1
    if len(seen) <= 6:
        days = [f"{k}: {v} rows" for k, v in seen.items()]
    data.xlabel = "row number" + (f"  ({'; '.join(days)}; the file has no time of day)" if days else "")
    return data


def parse_csv(path, x_unit="Auto"):
    special = _parse_text_csv(path)
    if special is not None:
        return special
    with open(path, "r", encoding="utf-8-sig", errors="replace") as f:
        lines = [ln.rstrip("\r\n") for ln in f]
    comments, body = [], []
    for ln in lines:
        s = ln.strip()
        if not s:
            continue
        if s[0] in "#%!" or s.startswith("//"):
            if not body:
                comments.append(s.lstrip("#%!/ ").strip())
            continue
        body.append(s)
    if not body:
        raise ValueError("The file contains no data rows.")

    first = body[0]
    delim = next((d for d in (";", "\t", ",") if d in first), None)
    toks0 = _split(first, delim)
    header = None
    if not all(_is_num(t) for t in toks0):
        header, body = toks0, body[1:]
    elif comments:
        cand = _split(comments[-1], delim)
        if len(cand) == len(toks0) and not all(_is_num(t) for t in cand):
            header = cand

    rows = [_split(s, delim) for s in body]
    if not rows:
        raise ValueError("The file contains a header but no data rows.")
    counts = {}
    for r in rows:
        counts[len(r)] = counts.get(len(r), 0) + 1
    ncols = max(counts, key=counts.get)
    rows = [r for r in rows if len(r) == ncols]
    units_row = None
    if header and rows and not any(_is_num(t) for t in rows[0]):        # a second header line with units: "second,Volt"
        units_row, rows = rows[0], rows[1:]
        if not rows:
            raise ValueError("The file contains a header but no data rows.")

    names = [f"col{j + 1}" for j in range(ncols)]
    if header:
        for j in range(min(ncols, len(header))):
            if header[j].strip():
                names[j] = header[j].strip().strip('"')

    cols = []
    for j in range(ncols):
        vals = [_cell(r[j]) for r in rows]
        cplx = any(isinstance(v, complex) for v in vals)
        cols.append(np.array(vals, dtype=complex if cplx else float))

    # --- X column
    xi = next((j for j, n in enumerate(names) if re.search(r"(?i)freq|^time", n)), None)
    if xi is None:
        xi = next((j for j, n in enumerate(names) if n.strip().lower() in ("f", "t")), 0)
    xraw = names[xi]
    m = _UNIT_RE.search(xraw)
    is_freq = bool(re.search(r"(?i)freq", xraw)) or m is not None or xraw.strip().lower() == "f"
    tunit = x_unit if x_unit in X_TIME else None                        # chosen in "X unit (CSV)": time in s / ms / us / ns / ps
    if tunit is None and x_unit == "Auto" and not is_freq:              # time recognised from the header: "Time", "t (ns)", "second"
        mt = re.search(r"[\[(]\s*(s|ms|us|\u00b5s|\u03bcs|ns|ps)\s*[\])]\s*$", xraw.strip(), re.I)
        ut = units_row[xi].strip().strip("[]() ").lower() if units_row and xi < len(units_row) else ""
        if mt:
            tunit = _TIME_WORDS[mt.group(1).lower()]
        elif ut in _TIME_WORDS:
            tunit = _TIME_WORDS[ut]
        elif re.match(r"(?i)^(time|t)\b", xraw.strip()):
            tunit = "s"
    if tunit:
        mult, xname = X_TIME[tunit], "time"
    else:
        if x_unit == "Auto":
            mult = _UNIT_MULT[m.group(1).lower()] if m else 1.0
        else:
            mult = X_UNITS[x_unit]
        xname = "frequency" if (is_freq or x_unit != "Auto") else xraw
    x = np.real(cols[xi]) * mult

    data = QucsData()
    data.indeps[xname] = x

    # --- complex pairs
    groups = {}
    for j, n in enumerate(names):
        if j == xi:
            continue
        key, role = _canon(n)
        if role:
            groups.setdefault(key, {})[role] = j
    used = {xi}
    for key, roles in groups.items():
        if "re" in roles and "im" in roles:
            z = np.real(cols[roles["re"]]) + 1j * np.real(cols[roles["im"]])
        elif ("db" in roles or "mag" in roles) and "ph" in roles:
            mag = (10 ** (np.real(cols[roles["db"]]) / 20) if "db" in roles
                   else np.real(cols[roles["mag"]]))
            ph = np.real(cols[roles["ph"]])
            if not re.search(r"(?i)rad", names[roles["ph"]]):
                ph = np.radians(ph)
            z = mag * np.exp(1j * ph)
        else:
            continue
        vname = re.sub(r"_+", "_", key.replace("#", "")).strip("_") or "value"
        while vname in data.deps:
            vname += "_2"
        data.deps[vname] = ([xname], z)
        used.update(roles.values())

    for j, n in enumerate(names):
        if j in used:
            continue
        vname = n
        while vname in data.deps:
            vname += "_2"
        data.deps[vname] = ([xname], cols[j])
    return data



# --------------------------------------------------------------------------- port loads (terminate ports)
_LOAD_SI = {"f": 1e-15, "p": 1e-12, "n": 1e-9, "u": 1e-6, "m": 1e-3, "k": 1e3, "meg": 1e6, "M": 1e6, "G": 1e9}


def _si_num(txt):
    t = txt.strip()
    m = re.fullmatch(r"([-+0-9.eE]+?)(meg|[fpnumkMG])?", t)
    if not m:
        raise ValueError(f"cannot read the number '{txt}'")
    return float(m.group(1)) * (_LOAD_SI[m.group(2)] if m.group(2) else 1.0)


def parse_level(text):
    """'-3', '1m', '2.5k', '0,7', '10mV', '−6 dB' -> float (SPICE suffixes; m = milli, meg / M = mega)."""
    t = text.strip().replace("\u2212", "-").replace(",", ".")
    m = re.fullmatch(r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(meg|[fpnuµmkMGT])?\s*(?:dB|V|A|Hz|s|ohm|Ω)?", t)
    if not m:
        raise ValueError("Level: type a number, e.g. -3, 0.5, 10m, 2.5k")
    mult = {"f": 1e-15, "p": 1e-12, "n": 1e-9, "u": 1e-6, "µ": 1e-6, "m": 1e-3, "k": 1e3, "meg": 1e6,
            "M": 1e6, "G": 1e9, "T": 1e12}.get(m.group(2), 1.0)
    return float(m.group(1)) * mult


def load_impedance(spec, f):
    """Z_L(f) of 'C=20f', 'R=2,L=1n' (series), 'par,R=1k,C=20f' (parallel), 'open', 'short'."""
    w = 2 * np.pi * np.asarray(f, float)
    parts = [p.strip() for p in spec.split(",") if p.strip()]
    parallel = bool(parts) and parts[0].lower() == "par"
    if parallel:
        parts = parts[1:]
    if len(parts) == 1 and parts[0].lower() == "open":
        return np.full(len(w), 1e12, complex)
    if len(parts) == 1 and parts[0].lower() == "short":
        return np.full(len(w), 1e-9, complex)
    zs = []
    for p in parts:
        m = re.fullmatch(r"([RLC])\s*=\s*(\S+)", p, re.I)
        if not m:
            raise ValueError(f"cannot read '{p}' (use R=, L=, C=, e.g. C=20f or par,R=1k,C=20f)")
        kind, val = m.group(1).upper(), _si_num(m.group(2))
        zs.append(np.full(len(w), val, complex) if kind == "R" else
                  1j * w * val if kind == "L" else 1.0 / (1j * w * val))
    if not zs:
        raise ValueError("empty load")
    return 1.0 / sum(1.0 / z for z in zs) if parallel else sum(zs)


def terminate_ports(f, S, z0, loads):
    """S [nf,n,n] with real reference impedances z0 [n]; loads {port index: Z_L(f)}.
    a_k = Gamma_k b_k, Gamma_k = (Z_L - z0_k)/(Z_L + z0_k);  S' = Saa + Sab G (I - Sbb G)^-1 Sba.
    Returns (S', z0', kept port indices)."""
    n = S.shape[1]
    b = sorted(loads)
    a = [k for k in range(n) if k not in loads]
    if not a:
        raise ValueError("at least one port must stay without a load")
    G = np.zeros((len(f), len(b), len(b)), complex)
    for r, k in enumerate(b):
        zl = np.asarray(loads[k], complex)
        G[:, r, r] = (zl - z0[k]) / (zl + z0[k])
    X = np.linalg.solve(np.eye(len(b)) - S[:, b][:, :, b] @ G, S[:, b][:, :, a])
    return S[:, a][:, :, a] + S[:, a][:, :, b] @ G @ X, np.asarray(z0, float)[a], a


def renormalize_s(S, z_old, z_new):
    """New real reference impedances (power waves): S' = (D + C S)(C + D S)^-1,
    C = (p/q + q/p)/2, D = (p/q - q/p)/2, p = sqrt(z_old), q = sqrt(z_new)."""
    z_old, z_new = np.asarray(z_old, float), np.asarray(z_new, float)
    if np.allclose(z_old, z_new):
        return S
    p, q = np.sqrt(z_old), np.sqrt(z_new)
    C, D = np.diag((p / q + q / p) / 2), np.diag((p / q - q / p) / 2)
    return np.array([(D + C @ M) @ np.linalg.inv(C + D @ M) for M in S])


def s_ports(data):
    """{(i, j): variable name} of the S-parameters S11, S21 ... (1-based) with one curve each."""
    out = {}
    for nm, (dep, y) in data.deps.items():
        m = re.fullmatch(r"S(\d)(\d)", nm)
        if m and dep:
            out[(int(m.group(1)), int(m.group(2)))] = nm
    return out


def reference_from_touchstone(path, n):
    """[Reference] of the Touchstone file next to the results CSV (NAME_results.csv -> NAME.sNp)."""
    base = re.sub(r"_results$", "", os.path.splitext(path)[0])
    for cand in (f"{base}.s{n}p",):
        try:
            refs, single = None, None
            with open(cand) as fh:
                for ln in fh:
                    t = ln.split("!")[0].strip()
                    if t.lower().startswith("[reference]"):
                        refs = [float(v) for v in t.split("]", 1)[1].split()]
                    elif t.startswith("#"):
                        w = t.split()
                        if "R" in w and w.index("R") + 1 < len(w):
                            single = float(w[w.index("R") + 1])
            if refs and len(refs) == n:
                return refs, os.path.basename(cand)
            if single:
                return [single] * n, os.path.basename(cand)
        except (OSError, ValueError):
            pass
    return [50.0] * n, None


def ac_response(f, S, z0, loads, src, zs):
    """AC (1 V source) response on the FULL port set. loads {port: Z_L(f)}; src port index; zs source
    impedance (0 = ideal source). Ports without a load are metered with their own reference impedance.
    Waves: source a_i = Gs b_i + Vs sqrt(z_i)/(z_i + zs), load a_k = Gk b_k, b = S a  ->
    b = (I - S Gamma)^-1 S e_i c;  V_k = sqrt(z_k)(a_k + b_k);  I_in = (a_i - b_i)/sqrt(z_i).
    Returns V [nf,n] (V_k / Vs), Iin [nf] (A per 1 V)."""
    n = S.shape[1]
    z0 = np.asarray(z0, float)
    Gam = np.zeros((len(f), n), complex)
    for k, zl in loads.items():
        zl = np.asarray(zl, complex)
        Gam[:, k] = (zl - z0[k]) / (zl + z0[k])
    Gam[:, src] = (zs - z0[src]) / (zs + z0[src])
    c = np.sqrt(z0[src]) / (z0[src] + zs)
    V = np.zeros((len(f), n), complex)
    Iin = np.zeros(len(f), complex)
    for m in range(len(f)):
        A = np.eye(n) - S[m] * Gam[m][None, :]
        e = np.zeros(n, complex)
        e[src] = c
        b = np.linalg.solve(A, S[m] @ e)
        a = Gam[m] * b
        a[src] += c
        V[m] = np.sqrt(z0) * (a + b)
        Iin[m] = (a[src] - b[src]) / np.sqrt(z0[src])
    return V, Iin


def add_terminated(data, tag, z_ref, loads, z_new=None, src=None):
    """Add the S-parameters (and Zin) of the network with the given loads connected; with src =
    (port index, source impedance) also the AC response to a 1 V source. Returns the names."""
    xname = next(iter(data.indeps))
    f = np.asarray(data.indeps[xname], float)
    ports = s_ports(data)
    n = max(max(i, j) for i, j in ports)
    S = np.zeros((len(f), n, n), complex)
    for (i, j), nm in ports.items():
        y = np.asarray(data.deps[nm][1])
        if y.size != len(f):
            raise ValueError(f"{nm} has several curves (a .step run); terminating ports needs one sweep")
        S[:, i - 1, j - 1] = y
    if len(ports) < n * n:
        raise ValueError(f"S-parameter matrix incomplete: {len(ports)} of {n * n} parameters in the file "
                         "(excite every port in the simulation)")
    z_ref = np.asarray(z_ref, float)
    z0 = z_ref
    if loads:
        S2, z0, kept = terminate_ports(f, S, z_ref, {k: load_impedance(v, f) for k, v in loads.items()})
    else:
        S2, kept = S, list(range(n))
    if z_new:
        S2, z0 = renormalize_s(S2, z0, [z_new] * len(kept)), np.full(len(kept), float(z_new))
    names = []

    def put(name, y):
        if name in data.deps and name not in data.custom:
            raise ValueError(f"'{name}' already exists in the file; use another name prefix")
        data.curves[name] = [(name, f, y)]
        data.deps[name] = ([xname], y)
        data.custom.add(name)
        data.kinds[name] = "voltage"
        names.append(name)

    for a, ka in enumerate(kept):
        for b, kb in enumerate(kept):
            put(f"{tag}_S{ka + 1}{kb + 1}", S2[:, a, b])
    for a, ka in enumerate(kept):
        sa = S2[:, a, a]
        put(f"{tag}_Zin{ka + 1}", z0[a] * (1 + sa) / (1 - sa + 1e-30))
    if src is not None:
        sp, zs = src
        if not 0 <= sp < n:
            raise ValueError(f"source port must be 1..{n}")
        if sp in loads:
            raise ValueError("the source port must not have a load")
        V, Iin = ac_response(f, S, z_ref, {k: load_impedance(v, f) for k, v in loads.items()}, sp, float(zs))
        for k in range(n):
            put(f"{tag}_V{k + 1}", V[:, k])
        put(f"{tag}_Iin", Iin)
        put(f"{tag}_Zsrc", V[:, sp] / (Iin + 1e-30))
    return names


# --------------------------------------------------------------------------- reading files that are still in use
import time


class ZeroDataError(ValueError):
    """The file holds only zeros: the simulator has created it but has not written the data yet."""


def _open_shared(path):
    """open(path, 'rb') that also works on a file another program (the simulator) has open.  On Windows the
    file is opened like the file manager does it: sharing read + write + delete allowed."""
    if sys.platform == "win32":
        try:
            import ctypes
            import msvcrt
            from ctypes import wintypes
            k32 = ctypes.WinDLL("kernel32", use_last_error=True)
            k32.CreateFileW.argtypes = [wintypes.LPCWSTR, wintypes.DWORD, wintypes.DWORD, wintypes.LPVOID,
                                        wintypes.DWORD, wintypes.DWORD, wintypes.HANDLE]
            k32.CreateFileW.restype = wintypes.HANDLE
            h = k32.CreateFileW(os.fspath(path), 0x80000000, 7, None, 3, 0x80, None)
            if h is None or h == ctypes.c_void_p(-1).value:
                raise ctypes.WinError(ctypes.get_last_error())
            return os.fdopen(msvcrt.open_osfhandle(h, os.O_RDONLY | os.O_BINARY), "rb")
        except OSError:
            raise
        except Exception:
            pass
    return open(path, "rb")


def _read_raw(path, copy=False):
    """Read a whole file.  The simulator may still hold it open: retry a few times; with copy=True the file is
    copied first (what a file manager does) and the copy is read."""
    last = None
    for _ in range(4):
        try:
            if copy:
                import shutil
                import tempfile
                d = tempfile.mkdtemp(prefix="rfv_")
                dst = os.path.join(d, os.path.basename(path))
                try:
                    shutil.copyfile(path, dst)
                    with open(dst, "rb") as f:
                        return f.read()
                finally:
                    shutil.rmtree(d, ignore_errors=True)
            with _open_shared(path) as f:
                return f.read()
        except OSError as e:
            last = e
            time.sleep(0.3)
    raise last


def _read_head(path, size=4096):
    """First bytes of a file, even if the simulator has it open (retries, then a temporary copy)."""
    for _ in range(4):
        try:
            with _open_shared(path) as f:
                return f.read(size)
        except OSError:
            time.sleep(0.3)
    return _read_raw(path, copy=True)[:size]


def _drop_unwritten(cols, path, n_have, n_head, body_len):
    """A file that is still being written is padded with zero records: cut them off.  Only zeros -> error."""
    x = np.real(cols[0])
    rz = x == 0
    for c in cols[1:]:
        rz = rz & (c == 0)
    nz = np.flatnonzero(~rz)
    if len(rz) > 2 and nz.size == 0:
        raise ZeroDataError(
            f"{os.path.basename(path)}: all {n_have} records are zero (header says {n_head} points, "
            f"{body_len} data bytes read). The simulator has probably not written the data yet - "
            f"let the simulation finish (or close its waveform window) and use Reload.")
    if nz.size and nz[-1] < len(rz) - 2:                  # a single zero record can be a real first point
        keep = int(nz[-1]) + 1
        return [c[:keep] for c in cols]
    return cols


def _with_retry(parser, path):
    last = None
    for attempt in range(4):
        try:
            return parser(path, copy=(attempt >= 2))
        except ZeroDataError as e:
            last = e
            time.sleep(0.5)
    raise last


# --------------------------------------------------------------------------- QSPICE .qraw
_ALIAS_MHO = re.compile(r"^\(\s*([0-9.eE+-]+)\s*mho\s*\*\s*V\(\s*([^,()]+?)\s*(?:,\s*([^()]+?)\s*)?\)\s*\)$", re.IGNORECASE)


def parse_qraw(path, copy=False):
    """QSPICE result file: text header (variables, flags, aliases) followed by 'Binary:' and raw float64 data,
    one record per point:  real files = all float64;  'complex' files = X as float64, the rest as complex128.
    'stepped' files hold every .step run one after the other; the parameter column tells the runs apart."""
    raw = _read_raw(path, copy)
    k = raw.find(b"Binary:")
    if k < 0:
        raise ValueError("Not a binary QSPICE .qraw file (no 'Binary:' marker found)")
    head = raw[:k].decode("latin-1").replace("\x95", "\u2022")      # QSPICE hierarchy separator (cp1252 bullet)
    body = raw[k + len("Binary:"):]
    if body[:2] == b"\r\n":
        body = body[2:]
    elif body[:1] == b"\n":
        body = body[1:]
    flags = (re.search(r"^Flags:\s*(.*)$", head, re.M) or [None, ""])[1].lower().split()
    nv = int(re.search(r"No\. Variables:\s*(\d+)", head).group(1))
    npts = int(re.search(r"No\. Points:\s*(\d+)", head).group(1))
    plotname = (re.search(r"^Plotname:\s*(.*)$", head, re.M) or [None, ""])[1].strip()
    vars_, in_vars = [], False
    for ln in head.splitlines():
        if ln.startswith("Variables:"):
            in_vars = True
            continue
        if in_vars:
            p = ln.split()
            if len(p) >= 3 and p[0].isdigit():
                vars_.append((p[1], p[2].lower()))
    if len(vars_) != nv:
        raise ValueError(f"Header lists {len(vars_)} variables but says {nv}")
    cplx = "complex" in flags
    if cplx:
        dt = np.dtype([("x", "<f8")] + [(f"v{i}", "<c16") for i in range(nv - 1)])
    else:
        dt = np.dtype([(f"v{i}", "<f8") for i in range(nv)])
    n = min(npts, len(body) // dt.itemsize)           # tolerate a file that is still being written
    if n == 0:
        raise ValueError("The .qraw file holds no data points")
    a = np.frombuffer(body, dtype=dt, count=n)
    cols = ([a["x"]] + [a[f"v{i}"] for i in range(nv - 1)]) if cplx else [a[f"v{i}"] for i in range(nv)]
    cols = _drop_unwritten([np.array(c) for c in cols], path, n, npts, len(body))
    if n == 1 and "operating" in plotname.lower():            # .qopraw / .op: one value per variable, nothing to plot
        data = QucsData()
        data.op = [(nm, float(np.real(cols[i][0])), t) for i, (nm, t) in enumerate(vars_)]
        return data
    xname = vars_[0][0]
    names = {nm.lower(): i for i, (nm, _) in enumerate(vars_)}

    # derived variables from ".alias NAME (<k>mho*V(a,b))", i.e. currents through resistors
    extra = {}
    for m in re.finditer(r"^\.alias\s+(\S+)\s+(\(.*\))\s*$", head, re.M):
        name, expr = m.group(1), m.group(2)
        mm = _ALIAS_MHO.match(expr)
        if not mm or name.lower() in names:
            continue
        ka, va, vb = float(mm.group(1)), mm.group(2).lower(), (mm.group(3) or "").lower()
        ia, ib = names.get(f"v({va})"), (names.get(f"v({vb})") if vb else None)
        if ia is None or (vb and ib is None):
            continue
        y = cols[ia] - (cols[ib] if ib is not None else 0)
        extra[name] = ka * y

    params = [i for i, (_, t) in enumerate(vars_) if t == "parameter"]
    plot_vars = [(i, nm) for i, (nm, t) in enumerate(vars_) if i != 0 and t != "parameter"]
    kinds = {nm: ("current" if vars_[i][1] == "current" else "voltage") for i, nm in plot_vars}
    kinds.update({nm: "current" for nm in extra})
    series = [(nm, cols[i]) for i, nm in plot_vars] + list(extra.items())
    if "noise" in plotname.lower():                      # spectral density -> also in V/sqrt(Hz)
        dens = [(nm, y) for nm, y in list(series) if is_density(nm)]
        series += [(f"{nm} [rtHz]", np.sqrt(np.abs(y))) for nm, y in dens]
        if "stepped" not in flags:                       # running integral: rms noise from the first frequency up to f
            fx = np.real(cols[0]).astype(float)
            for nm, y in dens:
                cum = np.concatenate([[0.0], np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(fx))])
                series.append((f"{nm} [cum rms]", np.sqrt(np.abs(cum))))

    data = QucsData()
    for nm, _ in series:
        data.kinds[nm] = kinds.get(nm) or kinds.get(re.sub(r" \[.*\]$", "", nm), "voltage")
    sg = re.search(r"^Plot Suggestion\(s\):\s*(.*)$", head, re.M)
    if sg:
        want = {t.strip().lower() for t in re.findall(r"\xab([^\xbb]*)\xbb", sg.group(1))}
        data.suggest = [nm for nm, _ in series if nm.lower() in want]
    data.stepped = "stepped" in flags
    x_all = np.real(cols[0]).astype(float)
    if "stepped" in flags:
        brk = np.zeros(len(x_all), dtype=bool)
        for pi in params:
            brk[1:] |= np.diff(np.real(cols[pi])) != 0
        if not params:
            brk[1:] = np.diff(x_all) < 0
        starts = np.flatnonzero(brk)
        starts = np.concatenate([[0], starts, [len(x_all)]])
        pname = vars_[params[0]][0] if params else "step"
        for nm, y in series:
            curves = []
            for si in range(len(starts) - 1):
                a0, a1 = starts[si], starts[si + 1]
                tag = f"{pname}={np.real(cols[params[0]][a0]):g}" if params else f"step {si + 1}"
                curves.append((f"{nm} [{tag}]", x_all[a0:a1], y[a0:a1]))
            data.curves[nm] = curves
            data.deps[nm] = ([xname], y)
        data.indeps[xname] = x_all
    else:
        data.indeps[xname] = x_all
        for nm, y in series:
            data.deps[nm] = ([xname], y)
    return data



# --------------------------------------------------------------------------- V / I kinds
def var_kind(data, name):
    """'current' (right Y axis when V and I are split) or 'voltage' (everything else)."""
    k = data.kinds.get(name)
    if k:
        return k
    base = re.sub(r"\s*\[.*\]$", "", name.lower())
    if base.startswith("i("):
        return "current"
    return "current" if re.fullmatch(r"i(t)?", base.rsplit(".", 1)[-1]) else "voltage"


# --------------------------------------------------------------------------- math on results
import ast

_SI = {"f": 1e-15, "p": 1e-12, "n": 1e-9, "u": 1e-6, "µ": 1e-6, "m": 1e-3, "k": 1e3, "K": 1e3,
       "meg": 1e6, "G": 1e9, "T": 1e12}
_NUM_SI = re.compile(r"(?<![\w.])((?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)((?i:meg)|[fpnuµmkKGT])(?![\w])")
_ALLOWED_NODES = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Call, ast.Name, ast.Constant, ast.Load,
                  ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.Mod, ast.FloorDiv, ast.UAdd, ast.USub)


# --- filters and polynomial fits used by the Math functions ------------------------------------------
def _per_part(f, y):
    """Apply a real-valued filter f to y; complex data: real and imaginary part separately."""
    y = np.asarray(y)
    if np.iscomplexobj(y):
        return f(np.real(y).astype(float)) + 1j * f(np.imag(y).astype(float))
    return f(y.astype(float))


def _odd(n, size):
    n = max(1, int(round(float(n))))
    n += 1 - n % 2                               # window length must be odd
    while n > size and n > 1:
        n -= 2
    return n


def _windows(v, n, func):
    """func(matrix of centred windows of n samples, edge padded) -> one value per sample (processed in chunks)."""
    from numpy.lib.stride_tricks import sliding_window_view
    n = _odd(n, len(v))
    if len(v) == 0 or n == 1:
        return v.copy()
    w = sliding_window_view(np.pad(v, n // 2, mode="edge"), n)
    out = np.empty(len(v))
    rows = max(1, 4_000_000 // n)
    for i in range(0, len(v), rows):
        out[i:i + rows] = func(w[i:i + rows])
    return out


def median_filter(y, n=5):
    """Running median over n samples (odd, edge padded): removes spikes and keeps edges."""
    return _per_part(lambda v: _windows(v, n, lambda w: np.median(w, axis=1)), y)


def hampel_filter(y, n=7, k=3.0):
    """Replace samples further than k robust sigmas (MAD) from the running median by that median."""
    def one(v):
        med = _windows(v, n, lambda w: np.median(w, axis=1))
        mad = _windows(v, n, lambda w: np.median(np.abs(w - np.median(w, axis=1)[:, None]), axis=1))
        bad = np.abs(v - med) > float(k) * 1.4826 * mad
        return np.where(bad, med, v)
    return _per_part(one, y)


def savgol_filter(y, n=11, order=2):
    """Savitzky-Golay smoothing: local polynomial of the given order over n samples (uniform spacing assumed)."""
    def one(v):
        m = _odd(n, len(v))
        o = min(max(0, int(order)), m - 1)
        h = m // 2
        if m == 1:
            return v.copy()
        a = np.vander(np.arange(-h, h + 1), o + 1, increasing=True).astype(float)
        c = np.linalg.pinv(a)[0]
        return np.convolve(np.pad(v, h, mode="edge"), c[::-1], mode="valid")
    return _per_part(one, y)


def gauss_filter(y, sigma=2.0):
    """Gaussian smoothing, sigma in samples (edge padded)."""
    def one(v):
        s = max(0.1, float(sigma))
        h = max(1, int(np.ceil(4 * s)))
        k = np.exp(-0.5 * (np.arange(-h, h + 1) / s) ** 2)
        return np.convolve(np.pad(v, h, mode="edge"), k / k.sum(), mode="valid")
    return _per_part(one, y)


def lowpass_filter(x, y, fc):
    """First order RC low pass with corner frequency fc (Hz) applied along x (time).  Starts at y[0]."""
    fc = float(fc)
    if not fc > 0:
        raise ValueError("lpf / hpf: the corner frequency must be > 0")
    y = np.asarray(y)
    if len(y) < 2:
        return y.copy()
    a = (1 - np.exp(-np.diff(np.asarray(x, float)) * 2 * np.pi * fc)).tolist()
    vals = y.tolist()
    s = vals[0]
    out = [s]
    for i in range(1, len(vals)):
        s += a[i - 1] * (vals[i] - s)
        out.append(s)
    return np.array(out)


def poly_fit(x, y, order=1, x1=None, x2=None, logx=False):
    """Least squares polynomial of y against x (or log10 x) using only the points with x1 <= x <= x2.
    -> (numpy Polynomial in t, t, mask of the points used)."""
    order = int(round(float(order)))
    if not 0 <= order <= 15:
        raise ValueError("The fit order must be between 0 and 15")
    x, y = np.asarray(x, float), np.asarray(y)
    with np.errstate(all="ignore"):
        t = np.log10(x) if logx else x.copy()
    ok = np.isfinite(t) & np.isfinite(y)
    if logx:
        ok &= x > 0
    lo = -np.inf if x1 is None else float(x1)
    hi = np.inf if x2 is None else float(x2)
    ok &= (x >= min(lo, hi)) & (x <= max(lo, hi))
    if ok.sum() <= order:
        raise ValueError(f"Fit of order {order} needs more than {order} points in the chosen X range "
                         f"(found {int(ok.sum())})")
    return np.polynomial.Polynomial.fit(t[ok], y[ok], order), t, ok


def poly_fit_curve(x, y, order=1, x1=None, x2=None, logx=False):
    """The fitted polynomial evaluated at every x of the curve (also outside the fitted range)."""
    P, t, ok = poly_fit(x, y, order, x1, x2, logx)
    out = np.full(len(t), np.nan, dtype=complex if np.iscomplexobj(y) else float)
    good = np.isfinite(t)
    out[good] = P(t[good])
    return out


def fit_report(x, y, order=1, x1=None, x2=None, logx=False, prefix=""):
    """Text: polynomial coefficients, R^2 and rms error of the fit."""
    P, t, ok = poly_fit(x, y, order, x1, x2, logx)
    yy, ff = np.asarray(y)[ok], P(t[ok])
    res = yy - ff
    ss_res = float(np.sum(np.abs(res) ** 2))
    ss_tot = float(np.sum(np.abs(yy - np.mean(yy)) ** 2))
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    c = P.convert().coef
    tn = "log10(x)" if logx else "x"
    terms = []
    for k, ck in enumerate(c):
        cs = f"{ck:.6g}"
        terms.append(cs if k == 0 else f"({cs})*{tn}" if k == 1 else f"({cs})*{tn}^{k}")
    xs = np.asarray(x, float)[ok]
    head = f"{prefix}  " if prefix else ""
    lines = [f"{head}y = " + " + ".join(terms),
             f"    {len(yy)} points, x = {xs.min():.6g} ... {xs.max():.6g},   R2 = {r2:.6f},   "
             f"rms error = {np.sqrt(ss_res / len(yy)):.4g}"]
    if len(c) >= 2:
        lines.append(f"    slope = {c[1]:.6g}" + (" per decade" if logx else " per unit of x") +
                     ("  (at x = 0)" if len(c) > 2 and not logx else ""))
    return "\n".join(lines)


def _frac(v, default):
    """10 or 0.1 -> 0.1 (a value above 1 is a percentage)."""
    try:
        v = float(v)
    except (TypeError, ValueError):
        return default
    return v / 100.0 if v > 1.0 else v


def edge_levels(x, y):
    """(low, high) logic levels of a signal: the two most visited values, weighted by TIME (so the adaptive time
    steps of a simulator do not matter).  The range is split in two halves and the fullest histogram bin of each half
    is taken (IEEE 181 histogram method): overshoot, undershoot and ringing do not move the levels."""
    x, y = np.asarray(x, float), np.real(np.asarray(y))
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(y) < 3:
        raise ValueError("Too few points")
    w = np.gradient(x) if len(x) > 2 else np.ones(len(x))
    w = np.abs(w)
    lo, hi = float(y.min()), float(y.max())
    if hi - lo <= 0:
        raise ValueError("The signal is constant: no edge to measure")
    nb = 100
    h, ed = np.histogram(y, bins=nb, range=(lo, hi), weights=w)
    c = (ed[:-1] + ed[1:]) / 2
    mid = (lo + hi) / 2
    out = []
    for sel in (c < mid, c >= mid):
        if not sel.any() or h[sel].max() <= 0:
            raise ValueError("Cannot find two signal levels")
        k = int(np.argmax(np.where(sel, h, -1)))
        near = (y >= ed[k] - (hi - lo) / nb) & (y <= ed[k + 1] + (hi - lo) / nb)       # median of the plateau samples
        out.append(float(np.median(y[near])) if near.any() else float(c[k]))
    if out[1] - out[0] < 0.1 * (hi - lo):
        raise ValueError("The two levels are too close: type the levels by hand or place cursors")
    return out[0], out[1]


def _cross(x, y, i, lvl):
    """x where the straight line between samples i and i+1 crosses lvl."""
    y0, y1 = y[i], y[i + 1]
    return x[i] if y1 == y0 else x[i] + (lvl - y0) * (x[i + 1] - x[i]) / (y1 - y0)


def edge_analysis(x, y, p_lo=0.1, p_hi=0.9, low=None, high=None, x1=None, x2=None):
    """Rise / fall times (p_lo ... p_hi of the swing between the two levels), overshoot and undershoot.
    low / high = the 0 % and 100 % levels (None: found automatically).  x1 / x2 limit the measured X range.
    -> dict: low, high, rises, falls (lists of (t_lo, t_hi, dt)), over, under (% of the swing, per edge)."""
    x, y = np.asarray(x, float), np.real(np.asarray(y))
    ok = np.isfinite(x) & np.isfinite(y)
    if x1 is not None:
        ok &= x >= x1
    if x2 is not None:
        ok &= x <= x2
    x, y = x[ok], y[ok]
    if len(x) < 3:
        raise ValueError("Too few points in the X range")
    if low is None or high is None:
        a, b = edge_levels(x, y)
        low, high = a if low is None else low, b if high is None else high
    if high == low:
        raise ValueError("The 0 % and 100 % levels are equal")
    swing = high - low
    sgn = 1.0 if swing > 0 else -1.0
    t_lo, t_hi = low + p_lo * swing, low + p_hi * swing
    z = (y - low) / swing                                  # 0 .. 1 whatever the polarity of the levels
    zone = np.where(z <= p_lo, 0, np.where(z >= p_hi, 1, -1))
    rises, falls, spans = [], [], []
    last_i, last_z = None, None
    for i, zn in enumerate(zone):
        if zn < 0:
            continue
        if last_z is not None and zn != last_z:
            seg = slice(last_i, i + 1)
            xs, zs = x[seg], z[seg]
            if zn == 1:                                    # rising: last time below p_lo ... first time at p_hi
                ta = _cross(x, y, last_i, t_lo)
                tb = _cross(x, y, i - 1, t_hi)
                rises.append((ta, tb, tb - ta))
            else:                                          # falling
                ta = _cross(x, y, last_i, t_hi)
                tb = _cross(x, y, i - 1, t_lo)
                falls.append((ta, tb, tb - ta))
            spans.append((i, zn))
        last_i, last_z = i, zn
    over, under = [], []
    for k, (i, zn) in enumerate(spans):
        j = spans[k + 1][0] if k + 1 < len(spans) else len(z)
        zz = z[i:j]
        if len(zz) == 0:
            continue
        if zn == 1:
            over.append(100.0 * max(0.0, float(zz.max()) - 1.0))
        else:
            under.append(100.0 * max(0.0, -float(zz.min())))
    return {"low": low, "high": high, "rises": rises, "falls": falls, "over": over, "under": under,
            "t_lo": t_lo, "t_hi": t_hi, "sgn": sgn}


def edge_report(res, p_lo, p_hi, unit="s", prefix=""):
    """Text of an edge_analysis() result."""
    f = EngFormatter(unit=unit, places=4, sep=" ")
    g = EngFormatter(unit="", places=4, sep="")
    head = f"{prefix}  " if prefix else ""
    lines = [f"{head}0 % = {g(res['low'])}   100 % = {g(res['high'])}   swing = {g(res['high'] - res['low'])}   "
             f"{p_lo * 100:g} % = {g(res['t_lo'])}   {p_hi * 100:g} % = {g(res['t_hi'])}"]
    for nm, lst, ov in (("Rise", res["rises"], res["over"]), ("Fall", res["falls"], res["under"])):
        if not lst:
            lines.append(f"    {nm}: no edge found")
        for n, (ta, tb, dt) in enumerate(lst, 1):
            extra = (f"   {'overshoot' if nm == 'Rise' else 'undershoot'} = {ov[n - 1]:.3g} %" if n - 1 < len(ov) else "")
            lines.append(f"    {nm} {n}: {f(dt)}   ({f(ta)} ... {f(tb)}){extra}")
    return "\n".join(lines)


def _first_edge(res, key, idx=0):
    lst = res[key]
    return lst[idx][2] if len(lst) > idx else float("nan")


def _edge_funcs(x):
    """Math functions rise / fall / overshoot / undershoot / lowlevel / highlevel (a number for every curve)."""
    def lv(v):
        return None if v is None or (isinstance(v, float) and not np.isfinite(v)) else float(v)

    def run(y, lo, hi, low, high, x1, x2):
        return edge_analysis(x, y, _frac(lo, 0.1), _frac(hi, 0.9), lv(low), lv(high),
                             lv(x1) if lv(x1) is not None and np.isfinite(lv(x1)) else None,
                             lv(x2) if lv(x2) is not None and np.isfinite(lv(x2)) else None)

    def safe(fn):
        def w(*a, **k):
            try:
                return fn(*a, **k)
            except ValueError:
                return float("nan")
        return w
    return {
        "rise": safe(lambda y, lo=0.1, hi=0.9, low=None, high=None, x1=None, x2=None:
                     _first_edge(run(y, lo, hi, low, high, x1, x2), "rises")),
        "fall": safe(lambda y, lo=0.1, hi=0.9, low=None, high=None, x1=None, x2=None:
                     _first_edge(run(y, lo, hi, low, high, x1, x2), "falls")),
        "overshoot": safe(lambda y, low=None, high=None, x1=None, x2=None:
                          (run(y, 0.1, 0.9, low, high, x1, x2)["over"] or [float("nan")])[0]),
        "undershoot": safe(lambda y, low=None, high=None, x1=None, x2=None:
                           (run(y, 0.1, 0.9, low, high, x1, x2)["under"] or [float("nan")])[0]),
        "lowlevel": safe(lambda y, x1=None, x2=None: run(y, 0.1, 0.9, None, None, x1, x2)["low"]),
        "highlevel": safe(lambda y, x1=None, x2=None: run(y, 0.1, 0.9, None, None, x1, x2)["high"]),
    }


def _math_funcs(x):
    def tw_mean(y, power=1):                 # time (x) weighted mean of y**power over the whole sweep
        y = np.real(np.asarray(y, dtype=complex)) ** power if power != 1 else np.real(y)
        span = x[-1] - x[0]
        if len(x) < 2 or span == 0:
            return float(np.mean(y))
        return float(np.sum((y[1:] + y[:-1]) / 2 * np.diff(x)) / span)

    def integ(y):
        y = np.asarray(y)
        return np.concatenate([[0], np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(x))])

    def smooth(y, n=5):
        n = max(1, int(n))
        return np.convolve(np.asarray(y), np.ones(n) / n, mode="same")

    def gd(y):
        return group_delay(x, np.asarray(y, dtype=complex))

    return {
        "abs": np.abs, "mag": np.abs, "real": np.real, "imag": np.imag, "conj": np.conj,
        "db": lambda y: np.where(np.abs(y) > 0, 20 * np.log10(np.where(np.abs(y) > 0, np.abs(y), 1.0)), np.nan),
        "db10": lambda y: np.where(np.abs(y) > 0, 10 * np.log10(np.where(np.abs(y) > 0, np.abs(y), 1.0)), np.nan),
        "phase": lambda y: np.degrees(np.angle(y)),
        "unwrap": lambda y: np.degrees(np.unwrap(np.angle(y))),
        "sqrt": np.sqrt, "log10": np.log10, "log": np.log10, "ln": np.log, "exp": np.exp,
        "sin": np.sin, "cos": np.cos, "tan": np.tan, "atan": np.arctan, "atan2": np.arctan2,
        "sign": np.sign, "hypot": np.hypot, "pow": np.power,
        "integ": integ, "deriv": lambda y: np.gradient(np.asarray(y), x),
        "mean": tw_mean, "avg": tw_mean,
        "rms": lambda y: float(np.sqrt(tw_mean(np.abs(np.asarray(y)), 2))),
        "max": lambda y: float(np.max(np.real(y))), "min": lambda y: float(np.min(np.real(y))),
        "pkpk": lambda y: float(np.max(np.real(y)) - np.min(np.real(y))),
        "smooth": smooth, "norm": lambda y: np.asarray(y) / np.max(np.abs(y)), "gd": gd,
        "median": median_filter, "hampel": hampel_filter, "savgol": savgol_filter, "gauss": gauss_filter,
        "lpf": lambda y, fc: lowpass_filter(x, y, fc),
        "hpf": lambda y, fc: np.asarray(y) - lowpass_filter(x, y, fc),
        "polyfit": lambda y, order=1, x1=None, x2=None: poly_fit_curve(x, y, order, x1, x2, False),
        "logfit": lambda y, order=1, x1=None, x2=None: poly_fit_curve(x, y, order, x1, x2, True),
        **_edge_funcs(x),
    }


MATH_FUNC_NAMES = ("abs", "db", "db10", "phase", "unwrap", "real", "imag", "conj", "sqrt", "log10", "ln", "exp",
                   "sin", "cos", "atan2", "integ", "deriv", "mean", "rms", "max", "min", "pkpk", "smooth", "norm", "gd",
                   "median", "hampel", "savgol", "gauss", "lpf", "hpf", "polyfit", "logfit",
                   "rise", "fall", "overshoot", "undershoot", "lowlevel", "highlevel")


def _compile_expr(data, expr):
    """Replace variable names by placeholders, SI suffixes (1k, 10u, 2.2meg) by numbers; check the syntax tree."""
    xnames = {k for k in data.indeps}
    names = sorted(set(data.deps) | xnames, key=len, reverse=True)
    mapping, text = {}, expr.strip()
    if not text:
        raise ValueError("Empty expression")
    if names:
        rx = re.compile("(?<![\\w.])(" + "|".join(re.escape(n) for n in names) + ")(?![\\w])", re.IGNORECASE)
        lower = {n.lower(): n for n in names}

        def sub(m):
            real = lower[m.group(1).lower()]
            ph = f"__v{len(mapping)}"
            mapping[ph] = real
            return ph
        text = rx.sub(sub, text)
    text = re.sub(r"(?<![\w.])[A-Za-z_]\w*", lambda m: m.group(0).lower(), text)    # DB(), PI, X, FREQ, OMEGA ... any case
    text = _NUM_SI.sub(lambda m: repr(float(m.group(1)) * _SI["meg" if m.group(2).lower() == "meg" else m.group(2)]), text)
    text = text.replace("^", "**")
    try:
        tree = ast.parse(text, mode="eval")
    except SyntaxError as e:
        raise ValueError(f"Syntax error in the expression ({e.msg})")
    funcs = set(_math_funcs(np.array([0.0, 1.0])))
    for node in ast.walk(tree):
        if not isinstance(node, _ALLOWED_NODES):
            raise ValueError("Only numbers, variables, + - * / ^ and functions are allowed")
        if isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name) or node.func.id not in funcs or node.keywords:
                nm = node.func.id if isinstance(node.func, ast.Name) else "?"
                nm = mapping.get(nm, nm)
                raise ValueError(f"Unknown variable or function '{nm}'. Functions: " + ", ".join(MATH_FUNC_NAMES))
        if isinstance(node, ast.Constant) and not isinstance(node.value, (int, float, complex)):
            raise ValueError("Only numbers are allowed as constants")
        if isinstance(node, ast.Name) and not (node.id in mapping or node.id in funcs
                                               or node.id in ("pi", "j", "x", "omega", "e", "inf", "freq", "f", "t")):
            raise ValueError(f"Unknown name '{node.id}'. Use variable names from the list; "
                             f"constants: pi, e, j, inf, x / freq / f / t (the X axis), omega (2*pi*x)")
    return compile(tree, "<math>", "eval"), mapping


def evaluate_math(data, expr):
    """Evaluate expr on every curve (step) of the variables it uses.  -> (xname, [(tag, x, y), ...], used names)"""
    code, mapping = _compile_expr(data, expr)
    refs = [(ph, nm) for ph, nm in mapping.items() if nm in data.deps]
    if not refs:                      # only constants and x: take the sampling of the first variable
        if not data.deps:
            raise ValueError("No variables in the file")
        refs = [("__base", next(iter(data.deps)))]
    series = {}
    for ph, nm in refs:
        xn, cv = build_series(data, nm)
        series[ph] = (xn, cv)
    xnames = {xn for xn, _ in series.values()}
    if len(xnames) > 1:
        raise ValueError("The variables have different X axes: " + ", ".join(sorted(xnames)))
    xname = xnames.pop()
    counts = {len(cv) for _, cv in series.values()} - {1}
    if len(counts) > 1:
        raise ValueError("The variables have different numbers of steps")
    n = counts.pop() if counts else 1
    first_ph = refs[0][0]
    out = []
    for k in range(n):
        base = series[first_ph][1]
        label0, x, _ = base[k if len(base) > 1 else 0]
        x = np.asarray(x, dtype=float)
        env = {"pi": np.pi, "e": np.e, "j": 1j, "x": x, "freq": x, "f": x, "t": x,
               "omega": 2 * np.pi * x, "inf": np.inf}
        env.update(_math_funcs(x))
        for ph, nm in mapping.items():
            if nm in data.deps:
                cv = series[ph][1]
                _, xk, yk = cv[k if len(cv) > 1 else 0]
                xk, yk = np.asarray(xk, dtype=float), np.asarray(yk)
                if len(xk) != len(x) or not np.allclose(xk, x, rtol=1e-12, atol=0):
                    o = np.argsort(xk)       # different sampling (e.g. other time steps): interpolate onto x
                    yk = np.interp(x, xk[o], np.real(yk[o])) + (
                        1j * np.interp(x, xk[o], np.imag(yk[o])) if np.iscomplexobj(yk) else 0)
                env[ph] = yk
            else:
                env[ph] = x                  # the independent variable itself, e.g. "Time" or "Frequency"
        with np.errstate(all="ignore"):
            try:
                y = eval(code, {"__builtins__": {}}, env)
            except Exception as e:
                raise ValueError(f"Cannot evaluate: {e}")
        y = np.asarray(y)
        if y.ndim == 0:
            y = np.full(len(x), y.item())
        if y.shape != x.shape:
            raise ValueError("The result has a different length than the X axis")
        tag = label0.split(" [", 1)[1].rstrip("]") if " [" in label0 else ""
        out.append((tag, x, y))
    return xname, out, [nm for _, nm in refs]


def add_math(data, name, expr, side="Auto"):
    """Create the variable 'name' = expr and store it in data (always as per-step curves)."""
    name = name.strip()
    if not name:
        raise ValueError("Give the new variable a name")
    if name in data.deps and name not in data.custom:
        raise ValueError(f"'{name}' already exists in the file")
    xname, out, used = evaluate_math(data, expr)
    data.curves[name] = [((f"{name} [{t}]" if t else name), x, y) for t, x, y in out]
    data.deps[name] = ([xname], np.concatenate([y for _, _, y in out]))
    data.custom.add(name)
    if side.startswith("Right"):
        data.kinds[name] = "current"
    elif side.startswith("Left"):
        data.kinds[name] = "voltage"
    else:
        data.kinds[name] = "current" if all(var_kind(data, u) == "current" for u in used) else "voltage"
    return name


# Math variables added automatically when a file with these nodes is opened.  They are linear and complex, so the
# "dB" mode of the viewer shows them in dB (and Phase shows the phase):
#   S11_<in>   = 2*V(in) - 1                           (one 1 V AC source behind 50 Ohm per circuit)
#   S21_<popt> = 2*V(popt) * Hsinc * Hlf               (the S21 equation of the schematic, equal to the ADS S21;
#                                                       Hsinc and Hlf are taken from the file when it has them)
# Node names are matched with or without a prefix such as "ac.".
AUTO_S21 = ("popt1", "popt2")
# Display names of the circuits in EAM_Sparams.circuit123_compare.sch: output node -> (name, its input node).
CIRCUIT_NAMES = {"popt1": ("trnms_line", "in"), "popt2": ("normal", "in2")}
S21_FALLBACK = ("sin(pi*x*120*3.3/3e14)/(pi*x*120*3.3/3e14)"
                "*exp(ln(10)*4/120*exp(-0.28*x/1e9))")     # Hsinc*Hlf with Lactive = 120, as in the schematic


def _find_var(data, base):
    """Name of the variable 'base' (e.g. 'v(popt1)', 'hsinc') in the file, with or without a prefix like 'ac.'."""
    want = base.lower()
    for n in data.deps:
        low = n.lower()
        if low == want or low.endswith("." + want):
            return n
    return None


def _find_voltage(data, node):
    """Variable name of V(node) in the file, e.g. 'ac.v(popt1)' or 'V(popt1)', or None."""
    return _find_var(data, f"v({node})")


def circuit_key(path):
    """Identifies the circuit a results file comes from, so the Math variables follow it from the AC file to the NOISE
    or TRAN file of the same schematic: the 'Title:' line of a QSPICE / LTspice file (the schematic path), otherwise the
    folder + file name without a trailing _ac / _tran / _noise / _dc / _op."""
    try:
        with open(path, "rb") as f:
            h = f.read(600)
        txt = h.decode("utf-16-le", "ignore") if h[:2] in (b"T\x00", b"\xff\xfe") else h.decode("latin-1")
        m = re.search(r"Title:\s*(.+)", txt.replace("\ufeff", ""))
        if m and m.group(1).strip():
            return "title:" + os.path.normcase(m.group(1).strip().lstrip("* ").strip())
    except OSError:
        pass
    stem = re.sub(r"(?i)[_\- ]?(ac|tran|transient|noise|dc|op|step)$", "", os.path.splitext(os.path.basename(path))[0])
    return "file:" + os.path.normcase(os.path.join(os.path.dirname(os.path.abspath(path)), stem))


def rename_circuit_traces(data):
    """Rename the schematic's own S11 / S21 equations: ac.s21_db -> S21_dB_trnms_line (circuit of popt1),
    ac.s21_db_tc -> S21_dB_T-COIL (circuit of popt1_tc).  Only when the file has that output node."""
    for node, suffix, tag in (("popt1", "", "trnms_line"), ("popt1_tc", "_tc", "T-COIL")):
        if not _find_voltage(data, node):
            continue
        for sp in ("S11", "S21"):
            for db in ("", "_dB"):
                old = _find_var(data, f"{sp}{db}{suffix}")
                new = f"{sp}{db}_{tag}"
                if not old or new in data.deps:
                    continue
                data.deps = {new if k == old else k: v for k, v in data.deps.items()}   # keeps the order
                if old in data.kinds:
                    data.kinds[new] = data.kinds.pop(old)
                data.suggest = [new if k == old else k for k in data.suggest]
                if old in data.curves:
                    data.curves[new] = data.curves.pop(old)


COMPARE = [False]            # --compare: list only the dB S21 / S11 of the three circuits
COMPARE_CIRCUITS = ("trnms_line", "normal", "T-COIL")        # circuit 1, 2, 3


def compare_view(data):
    """Reduce a file of EAM_Sparams.circuit123_compare.sch to six real dB traces.  -> True if it was that file."""
    hs, hl = _find_var(data, "hsinc"), _find_var(data, "hlf")
    vi, vo = _find_voltage(data, "in2"), _find_voltage(data, "popt2")
    others = [f"{sp}_dB_{c}" for sp in ("S21", "S11") for c in ("trnms_line", "T-COIL")]
    if not (vi and vo and hs and hl and all(n in data.deps for n in others)):
        return False
    dep = data.deps[vo][0]
    with np.errstate(divide="ignore"):                  # circuit 2 has no equation in the schematic
        data.deps["S11_dB_normal"] = (dep, 20 * np.log10(np.abs(2 * data.deps[vi][1] - 1)))
        data.deps["S21_dB_normal"] = (dep, 20 * np.log10(np.abs(2 * data.deps[vo][1]
                                                              * data.deps[hs][1] * data.deps[hl][1])))
    names = [f"{sp}_dB_{c}" for sp in ("S21", "S11") for c in COMPARE_CIRCUITS]
    fvar = data.deps[vo][0][0]                          # keep the complex S21 for "Eye from S21..."
    data.eye_tf = {c: (np.real(data.indeps[fvar]), data.deps[f"S21_{c}"][1])
                   for c in ("trnms_line", "T-COIL") if f"S21_{c}" in data.deps}
    data.eye_tf["normal"] = (np.real(data.indeps[fvar]), 2 * data.deps[vo][1] * data.deps[hs][1] * data.deps[hl][1])
    data.eye_tf = {f"S21_{c}": data.eye_tf[c] for c in COMPARE_CIRCUITS if c in data.eye_tf}
    data.eye_formula = {"S21_trnms_line": "2 V(popt1) Hsinc Hlf", "S21_normal": "2 V(popt2) Hsinc Hlf",
                        "S21_T-COIL": "2 V(popt1_tc) Hsinc Hlf"}
    data.deps = {n: (data.deps[n][0], np.real(data.deps[n][1])) for n in names}
    data.compare = True
    return True


def add_auto_math(data):
    """Add S11 for every input node 'in', 'in2', ... and S21 for the nodes in AUTO_S21 that exist.
    -> [(name, expr, side)] that were added."""
    added = []

    def put(name, expr):
        if name in data.deps:
            return
        try:
            add_math(data, name, expr, "Auto")
            data.curves[name] = [(name, x, y) for _, x, y in data.curves[name]]     # no [rtHz] tag inherited from the operands
            added.append((name, expr, "Auto"))
        except Exception:
            pass

    ins = sorted((m.group(1).lower() for n in data.deps for m in [re.match(r"(?:.*\.)?v\((in\d*)\)$", n, re.I)] if m),
                 key=lambda t: (len(t), t))
    labels = {out: name for out, (name, _) in CIRCUIT_NAMES.items() if _find_voltage(data, out)}
    in_labels = {CIRCUIT_NAMES[out][1]: name for out, name in labels.items()}
    for node in ins:
        vi = _find_voltage(data, node)
        if vi:
            put(f"S11_{in_labels.get(node, node)}", f"2*{vi}-1")
    hs, hl = _find_var(data, "hsinc"), _find_var(data, "hlf")
    factor = f"{hs}*{hl}" if hs and hl else S21_FALLBACK
    for node in AUTO_S21:
        vo = _find_voltage(data, node)
        if vo:
            put(f"S21_{labels.get(node, node)}", f"2*{vo}*{factor}")
    # noise files: transimpedance gain  V(onoise) / I(inoise)  in ohm (input-referred current noise vs output noise)
    vo = next((n for n in data.deps if re.fullmatch(r"V\(onoise(?:_spectrum)?\) \[rtHz\]", n, re.I)), None)
    ii = next((n for n in data.deps if re.fullmatch(r"I\((?:i|o)noise(?:_spectrum)?\) \[rtHz\]", n, re.I)), None)
    if vo and ii:
        put("GAIN_ohm", f"{vo} / {ii}")
    return added


def remove_math(data, name):
    if name in data.custom:
        for d in (data.deps, data.curves, data.kinds):
            d.pop(name, None)
        data.custom.discard(name)


# --------------------------------------------------------------------------- LTspice .raw
def _eng_text(v):
    """1e-07 -> '100n', 2200 -> '2.2k'  (SPICE style suffixes)"""
    if v == 0:
        return "0"
    for scale, suf in ((1e9, "G"), (1e6, "meg"), (1e3, "k"), (1, ""), (1e-3, "m"), (1e-6, "u"),
                       (1e-9, "n"), (1e-12, "p"), (1e-15, "f")):
        if abs(v) >= scale * 0.9999999:
            return f"{v / scale:.6g}{suf}"
    return f"{v:.6g}"


def _pretty_step(text):
    """'cd=1e-07 RA=1k' -> 'cd=100n RA=1k'"""
    def sub(m):
        try:
            return f"{m.group(1)}={_eng_text(float(m.group(2)))}"
        except ValueError:
            return m.group(0)
    return re.sub(r"(\w+)=([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)(?![\w.])", sub, re.sub(r"\s+", " ", text.strip()))


def _read_log_steps(lp):
    """Step values written in an LTspice .log: '.step cd=1e-07' lines (LTspice 24+), or the older
    'Step Information: RA=2k (Run: 1/5)'.  -> list of strings, in run order"""
    raw = open(lp, "rb").read()
    txt = raw.decode("utf-16") if raw[:2] in (b"\xff\xfe", b"\xfe\xff") or b"\x00" in raw[:200] else raw.decode("latin-1")
    steps = [m.group(1) for m in re.finditer(r"^\.step\s+(.+?)\s*$", txt, re.M | re.I)]
    if not steps:
        found = {}
        for m in re.finditer(r"Step Information:\s*(.+?)\s*\(Run:\s*(\d+)\s*/\s*(\d+)\)", txt):
            found.setdefault(int(m.group(2)), m.group(1))
        steps = [found[i] for i in sorted(found)] if found and sorted(found) == list(range(1, len(found) + 1)) else []
    return [_pretty_step(t) for t in steps]


def _ltspice_step_labels(path, nsteps):
    """Step values for a stepped .raw (the .raw itself does not store them): look at the .log files in the
    same folder: NAME.log next to NAME.raw; if the files were renamed, the .log with the right number of
    steps whose name is most similar."""
    folder, fn = os.path.split(os.path.abspath(path))

    def tokens(name):
        name = re.sub(r"^[0-9a-f]{8}-", "", os.path.splitext(name)[0].lower())     # (upload prefix)
        return {t for t in re.split(r"[_.\-\s]+", name) if t}

    stem = os.path.splitext(fn)[0].lower()
    try:                                   # normal case: NAME.raw and NAME.log are written together
        for f in os.listdir(folder):
            if f.lower() == stem + ".log":
                steps = _read_log_steps(os.path.join(folder, f))
                return steps if len(steps) == nsteps else None
    except OSError:
        return None
    want = tokens(fn)                      # renamed files: look for the most similar log with the right step count
    best = None
    try:
        logs = [f for f in os.listdir(folder) if f.lower().endswith(".log")][:300]
    except OSError:
        return None
    for f in logs:
        lp = os.path.join(folder, f)
        try:
            steps = _read_log_steps(lp)
            if len(steps) != nsteps:
                continue
            tk_ = tokens(f)
            an = {"ac", "tran", "noise", "dc", "op", "tf"}
            if (want & an) and (tk_ & an) and not (want & tk_ & an):
                continue                     # a log of another analysis (e.g. ..._AC_STEP.log for a tran .raw)
            score = (len(want & tk_) / max(1, len(want | tk_)), os.path.getmtime(lp))
        except Exception:
            continue
        if best is None or score > best[0]:
            best = (score, steps)
    return best[1] if best else None


def parse_ltspice(path, copy=False):
    """LTspice .raw file: UTF-16 text header, then 'Binary:' and the data, one record per point.
    Real analyses (.tran, .noise, .op): first variable (time / frequency) float64, the others float32
    (all float64 if the file says 'double'); .ac ('complex'): everything complex128.
    'stepped' files hold the .step runs one after the other, the X axis starts over for every run."""
    raw = _read_raw(path, copy)
    wide = raw[:2] in (b"T\x00", b"\xff\xfe")
    mark = "Binary:\n".encode("utf-16-le" if wide else "latin-1")
    k = raw.find(mark)
    if k < 0:
        raise ValueError("Only binary LTspice .raw files are supported (no 'Binary:' marker; "
                         "ASCII 'Values:' files are not)")
    head = raw[:k].decode("utf-16-le" if wide else "latin-1").lstrip("\ufeff")
    body = raw[k + len(mark):]
    flags = (re.search(r"^Flags:\s*(.*)$", head, re.M) or [None, ""])[1].lower().split()
    nv = int(re.search(r"No\. Variables:\s*(\d+)", head).group(1))
    npts = int(re.search(r"No\. Points:\s*(\d+)", head).group(1))
    plotname = (re.search(r"^Plotname:\s*(.*)$", head, re.M) or [None, ""])[1].strip()
    vars_, in_vars = [], False
    for ln in head.splitlines():
        if ln.startswith("Variables:"):
            in_vars = True
            continue
        if in_vars:
            p = ln.split()
            if len(p) >= 3 and p[0].isdigit():
                vars_.append((p[1], p[2].lower()))
    if len(vars_) != nv:
        raise ValueError(f"Header lists {len(vars_)} variables but says {nv}")
    if "fastaccess" in flags:
        raise ValueError("'fastaccess' LTspice files are not supported (save the .raw without 'Fast Access')")
    cplx = "complex" in flags
    if cplx:
        dt = np.dtype([(f"v{i}", "<c16") for i in range(nv)])
    else:
        dt = np.dtype([("v0", "<f8")] + [(f"v{i}", "<f4") for i in range(1, nv)])
        if len(body) // dt.itemsize < npts and len(body) >= npts * nv * 8:
            dt = np.dtype([(f"v{i}", "<f8") for i in range(nv)])
    n = min(npts, len(body) // dt.itemsize)
    if n == 0:
        raise ValueError("The .raw file holds no data points")
    a = np.frombuffer(body, dtype=dt, count=n)
    cols = [np.array(a[f"v{i}"], dtype=complex if cplx else float) for i in range(nv)]
    norm = lambda nm: re.sub(r"^i\(", "I(", re.sub(r"^v\(", "V(", nm))
    data = QucsData()

    if n == 1 and "operating" in plotname.lower():            # .op: one value per variable, nothing to plot
        data.op = [(norm(nm), float(np.real(cols[i][0])), t) for i, (nm, t) in enumerate(vars_)]
        return data
    cols = _drop_unwritten(cols, path, n, npts, len(body))

    xname = vars_[0][0]
    x_all = np.abs(np.real(cols[0])).astype(float)
    kinds = {}
    series = []
    noise = plotname.lower().startswith("noise")
    for i in range(1, nv):
        nm, typ = norm(vars_[i][0]), vars_[i][1]
        y = cols[i]
        kind = "current" if "current" in typ else "voltage"
        if noise and typ == "voltage":                         # V/sqrt(Hz): keep, and square it to V^2/Hz
            series.append((f"{nm} [rtHz]", y))
            series.append((nm, y * y))
            data.density.add(nm)
            kinds[f"{nm} [rtHz]"] = kinds[nm] = kind
        else:
            series.append((nm, y))
            kinds[nm] = kind
    if noise:
        data.noise = True
        data.suggest = [nm for nm in ("V(onoise) [rtHz]", "V(inoise) [rtHz]") if nm in dict(series)]
        if "stepped" not in flags:
            for nm, y in [(nm, y) for nm, y in series if nm in data.density]:
                if nm.lower().startswith(("v(onoise", "v(inoise")):
                    cum = np.concatenate([[0.0], np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(x_all))])
                    series.append((f"{nm} [cum rms]", np.sqrt(np.abs(cum))))
                    kinds[f"{nm} [cum rms]"] = "voltage"
    data.kinds.update(kinds)
    data.stepped = "stepped" in flags
    if data.stepped:
        starts = np.concatenate([[0], np.flatnonzero(np.diff(x_all) < 0) + 1, [len(x_all)]])
        labels = _ltspice_step_labels(path, len(starts) - 1) or [f"step {i + 1}" for i in range(len(starts) - 1)]
        for nm, y in series:
            data.curves[nm] = [(f"{nm} [{labels[si]}]", x_all[starts[si]:starts[si + 1]], y[starts[si]:starts[si + 1]])
                               for si in range(len(starts) - 1)]
            data.deps[nm] = ([xname], y)
        data.indeps[xname] = x_all
    else:
        data.indeps[xname] = x_all
        for nm, y in series:
            data.deps[nm] = ([xname], y)
    return data


def auto_trim(path):
    """Qucs-S results of the T-coil study schematics in DEFAULT_DIR: run trim_results.py on them before loading
    (a fresh F2 file holds the dB curves as complex numbers, which would be converted to dB a second time)."""
    p = os.path.abspath(path)
    script = os.path.join(DEFAULT_DIR, "trim_results.py")
    if (os.path.normcase(os.path.dirname(p)) != os.path.normcase(os.path.abspath(DEFAULT_DIR))
            or os.path.basename(p).lower() not in ("eam_diff_sparams.dat.ngspice", "eam_diff_compare.dat.ngspice",
                                                     "eam_diff_tcoil.dat.ngspice")
            or not os.path.isfile(script)):
        return
    try:
        with open(p, "rb") as f:
            if not f.read().rstrip().endswith((b"</dep>", b"</indep>")):
                return                                   # still being written
        ns = {"__name__": "trim_results", "__file__": script}
        with open(script, encoding="utf-8") as f:
            exec(compile(f.read(), script, "exec"), ns)
        ns["trim"](ns["Path"](p))
    except (Exception, SystemExit) as e:                 # load the file as it is
        print("auto trim failed:", e)


def load_any(path, x_unit="Auto"):
    first = _read_head(path)
    if first[:10] == "Title:".encode("utf-16-le")[:10] or first[:2] == b"\xff\xfe":
        return _with_retry(parse_ltspice, path)    # UTF-16 header: LTspice
    if b"Linear Technology" in first or b"LTspice" in first:
        return _with_retry(parse_ltspice, path)
    if first.startswith(b"Title:") and b"Variables:" in first or path.lower().endswith(".qraw"):
        return _with_retry(parse_qraw, path)
    if path.lower().endswith(".dat") and is_pspice_dat(first):
        return _with_retry(parse_pspice_dat, path)   # PSpice binary probe file
    with open(path, "r", encoding="utf-8-sig", errors="replace") as f:
        head = next((ln.strip() for ln in f if ln.strip()), "")
    if head.lower().startswith("<qucs dataset"):
        return parse_qucs_dat(path)
    if path.lower().endswith(".dat"):                 # instrument / probe text export: several x;y traces in one file
        with open(path, "r", encoding="utf-8-sig", errors="replace") as f:
            txt = f.read(6000)
        if re.search(r"(?mi)^\s*Trace;\d+;?\s*$", txt) or re.search(r"(?mi)^\s*Values;\d+;?\s*$", txt):
            return parse_trace_dat(path)
    return parse_csv(path, x_unit)


# --------------------------------------------------------------------------- series / math
def export_csv(path, series, xname="x", source=""):
    """Write curves to a CSV file.  series: [(label, x, y), ...] (y may be complex).
    All curves on the same X values -> one X column, then one column per curve.
    Different X values (e.g. .step runs with their own time points) -> every curve gets its own X column;
    shorter columns are left empty at the end.  Complex values are written as Re(label) / Im(label), the
    pair notation that this program reads back.  Values are in base units (Hz, s, V, A), full precision."""
    import csv
    series = [(lb, np.asarray(x, dtype=float), np.asarray(y)) for lb, x, y in series]
    if not series:
        raise ValueError("Nothing to save: select variables first")
    common = all(len(x) == len(series[0][1]) and np.array_equal(x, series[0][1]) for _, x, _ in series)
    cols = []                                   # (header, [text, ...])
    num = lambda v: repr(float(v))

    def add_y(label, y):
        if np.iscomplexobj(y):
            cols.append((f"Re({label})", [num(v) for v in np.real(y)]))
            cols.append((f"Im({label})", [num(v) for v in np.imag(y)]))
        else:
            cols.append((label, [num(v) for v in y]))

    if common:
        cols.append((xname, [num(v) for v in series[0][1]]))
        for lb, _, y in series:
            add_y(lb, y)
    else:
        for lb, x, y in series:
            cols.append((f"{lb} | {xname}", [num(v) for v in x]))
            add_y(lb, y)
    n = max(len(c[1]) for c in cols)
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        f.write(f"# saved by rf_viewer {VERSION}" + (f" from {os.path.basename(source)}" if source else "") + "\n")
        w = csv.writer(f)
        w.writerow([c[0] for c in cols])
        for i in range(n):
            w.writerow([c[1][i] if i < len(c[1]) else "" for c in cols])
    return len(cols), n


def build_series(data, name):
    """Return (xname, [(label, x, y), ...]). First listed independent variable is X;
    the other ones (parameter sweeps) become separate curves (best effort)."""
    dep_on, y = data.deps[name]
    xname = dep_on[0]
    if name in data.curves:
        return xname, list(data.curves[name])
    x = data.indeps[xname]
    n = len(x)
    if n == 0 or y.size % n:
        return xname, []
    rows = y.reshape(-1, n)
    outer_names = dep_on[1:]
    outer_sizes = [len(data.indeps[k]) for k in outer_names]
    curves = []
    for r in range(rows.shape[0]):
        if outer_names and int(np.prod(outer_sizes)) == rows.shape[0]:
            idx = np.unravel_index(r, outer_sizes[::-1])[::-1]
            tag = ", ".join(f"{k}={np.real(data.indeps[k][i]):g}"
                            for k, i in zip(outer_names, idx))
            label = f"{name} [{tag}]"
        else:
            label = name if rows.shape[0] == 1 else f"{name} #{r + 1}"
        curves.append((label, x, rows[r]))
    return xname, curves


def transform(y, mode, unwrap=False):
    cplx = np.iscomplexobj(y)
    if mode == "Auto":
        mode = "dB" if cplx else "Real"
    if mode == "dB":
        m = np.abs(y)                       # exact zeros (e.g. a grounded node) are skipped instead of plotting -6000 dB
        with np.errstate(divide="ignore"):
            return np.where(m > 0, 20 * np.log10(np.where(m > 0, m, 1.0)), np.nan), "dB"
    if mode == "Magnitude":
        return np.abs(y), "Magnitude"
    if mode == "Phase [deg]":
        ph = np.angle(y)
        if unwrap:
            ph = np.unwrap(ph)
        return np.degrees(ph), "Phase [deg]"
    if mode == "Imag":
        return np.imag(y), "Imag"
    return np.real(y), ""


def group_delay(x, y):
    """Group delay in seconds: -d(phase)/d(omega). x = frequency in Hz, y = complex response."""
    ph = np.unwrap(np.angle(y))
    with np.errstate(all="ignore"):
        gd = -np.gradient(ph, x) / (2 * np.pi)
    gd[~np.isfinite(gd)] = np.nan
    return gd


def to_gamma(v, kind, z0):
    """kind: 'G' (already reflection coefficient), 'Z' (ohm) or 'Y' (siemens)."""
    v = np.asarray(v, dtype=complex)
    with np.errstate(all="ignore"):
        if kind == "Z":
            return (v - z0) / (v + z0)
        if kind == "Y":
            return (1 - v * z0) / (1 + v * z0)
    return v


def zoomed_limits(lim, center, factor, log):
    lo, hi = lim
    if log and lo > 0 and hi > 0 and center is not None and center > 0:
        lo, hi, center = np.log10(lo), np.log10(hi), np.log10(center)
        return 10 ** (center - (center - lo) * factor), 10 ** (center + (hi - center) * factor)
    return center - (center - lo) * factor, center + (hi - center) * factor


def nearest_point(ax, px, py):
    """Nearest data point (screen pixels) over all real curves. -> (label, x, y) or None"""
    r = nearest_point_d(ax, px, py)
    return None if r is None else r[1:]


def nearest_point_d(ax, px, py):
    """Like nearest_point but returns (distance in pixels, label, x, y)."""
    best = None
    for ln in ax.get_lines():
        label = ln.get_label()
        if label.startswith("_"):
            continue
        x = np.asarray(ln.get_xdata(), dtype=float)
        y = np.asarray(ln.get_ydata(), dtype=float)
        ok = np.isfinite(x) & np.isfinite(y)
        if not ok.any():
            continue
        x, y = x[ok], y[ok]
        pts = ax.transData.transform(np.column_stack([x, y]))
        fin = np.isfinite(pts).all(axis=1)
        if not fin.any():
            continue
        d = np.hypot(pts[fin, 0] - px, pts[fin, 1] - py)
        i = int(d.argmin())
        if best is None or d[i] < best[0]:
            best = (d[i], label, x[fin][i], y[fin][i])
    return best


def measure(x, y, x0, x1):
    """Min / max / pk-pk and time-weighted mean / RMS of y(x) inside [x0, x1] (trapezoid rule, so
    non-uniform simulator time steps are handled correctly)."""
    x, y = np.asarray(x, dtype=float), np.real(np.asarray(y))
    m = (x >= min(x0, x1)) & (x <= max(x0, x1)) & np.isfinite(y)
    if not m.any():
        return None
    xs, ys = x[m], y[m]
    out = {"min": float(ys.min()), "max": float(ys.max()), "pkpk": float(ys.max() - ys.min())}
    span = xs[-1] - xs[0]
    if len(xs) > 1 and span > 0:
        dx = np.diff(xs)
        out["mean"] = float(np.sum((ys[1:] + ys[:-1]) / 2 * dx) / span)
        out["rms"] = float(np.sqrt(np.sum((ys[1:] ** 2 + ys[1:] * ys[:-1] + ys[:-1] ** 2) / 3 * dx) / span))
    else:
        out["mean"] = float(ys.mean())
        out["rms"] = float(np.sqrt(np.mean(ys ** 2)))
    return out


NOISE_TOTALS = ("v(onoise_spectrum)", "v(onoise)")


def noise_contributors(data, include_parts=False):
    """Names of the noise sources of a QSPICE .noise run: every V(onoise_<device>) density except the total and
    (unless include_parts) the parts of a device such as q1.rc / q1.ib (they are already inside the device total).
    -> (total name or None, [names])"""
    total = next((n for n in data.deps if n.lower() in NOISE_TOTALS), None)
    out = []
    for n in data.deps:
        if "[" in n or n == total or not n.lower().startswith("v(onoise_") or n.lower() in NOISE_TOTALS:
            continue
        comp = n[len("V(onoise_"):-1]
        if not include_parts and re.search(r"\.[A-Za-z0-9]+$", comp):
            continue
        out.append(n)
    return total, out


def noise_label(name):
    """V(onoise_r5\x95x_e_n\x95x1) -> 'r5  @ x_e_n @ x1'  (device, then the subcircuit instances it sits in)."""
    comp = name[len("V(onoise_"):-1]
    return re.sub(r"\s*[\x95\u2022]\s*", " @ ", comp)


def is_density(label, extra=()):
    """Noise spectral density curves in V^2/Hz, e.g. QSPICE 'V(onoise_spectrum)' (a step tag is allowed)."""
    base, _, tag = label.partition(" [")
    if tag.startswith(("rtHz", "cum rms")):
        return False
    return base in extra or base.lower().startswith(("v(onoise", "v(inoise", "i(inoise", "i(onoise"))


def band_integral(x, y, x0, x1):
    """Integral of y(x) dx between x0 and x1 (trapezoid rule, ends interpolated), or None."""
    x, y = np.asarray(x, dtype=float), np.real(np.asarray(y, dtype=float))
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 2:
        return None
    o = np.argsort(x[ok])
    x, y = x[ok][o], y[ok][o]
    a, b = sorted((x0, x1))
    if a < x[0] or b > x[-1] or a == b:
        return None
    m = (x > a) & (x < b)
    xs = np.concatenate([[a], x[m], [b]])
    ys = np.concatenate([[np.interp(a, x, y)], y[m], [np.interp(b, x, y)]])
    return float(np.sum((ys[1:] + ys[:-1]) / 2 * np.diff(xs)))


GO_KINDS = ["Max", "Min", "Drop from max", "Drop from start", "Drop from other cursor", "Peaks", "Valleys",
            "Level crossing", "Zero crossing", "Rise 10-90 %"]
GO_DROP = ("Drop from max", "Drop from start", "Drop from other cursor")


def _crossings(x, y, level):
    """X positions where y(x) crosses 'level' (linear interpolation between samples), in X order."""
    d = y - level
    out = []
    for i in np.flatnonzero(((d[:-1] < 0) & (d[1:] >= 0)) | ((d[:-1] > 0) & (d[1:] <= 0))):
        out.append(float(x[i] if d[i + 1] == d[i] else x[i] + (level - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i])))
    return out


def _local_extrema(y, kind, prom):
    """Indices of local maxima (kind 'max') or minima ('min') that stand out by at least 'prom'
    (prominence).  Uses scipy when it is installed, otherwise a numpy version that looks at most
    3000 samples to each side."""
    s = y if kind == "max" else -y
    try:
        from scipy.signal import find_peaks
        return [int(i) for i in find_peaks(s, prominence=prom)[0]]
    except ImportError:
        pass
    cand = np.flatnonzero((s[1:-1] > s[:-2]) & (s[1:-1] >= s[2:])) + 1
    if len(cand) > 20000:                              # noise: keep the highest ones
        cand = np.sort(cand[np.argsort(s[cand])[-20000:]])
    keep, W = [], 3000
    for i in cand:
        v = s[i]
        seg = s[max(0, i - W):i]                       # to the left, up to the next higher sample
        up = np.flatnonzero(seg > v)
        left = v - (seg[up[-1] + 1:].min() if up.size and up[-1] + 1 < len(seg) else seg.min() if not up.size and len(seg) else v)
        seg = s[i + 1:i + 1 + W]                       # to the right
        up = np.flatnonzero(seg > v)
        right = v - (seg[:up[0]].min() if up.size and up[0] > 0 else seg.min() if not up.size and len(seg) else v)
        if min(left, right) >= prom:
            keep.append(int(i))
    return keep


def special_points(x, y, kind, xlo, xhi, level=None, db=False, power=False, ref_x=None):
    """Interesting X positions of a curve inside [xlo, xhi].  -> (list of x, text).
    kind: Max, Min;
      'Drop from max' / 'Drop from start' / 'Drop from other cursor': where the curve is 'level' dB (default 3)
        below the maximum / the first visible value / the value at ref_x.  dB graphs: that many dB lower;
        linear amplitude: 10^(-dB/20) of it; power quantities (V^2/Hz): 10^(-dB/10);
      Peaks, Valleys (level = minimum prominence in y units, default 0.1 % of the visible span);
      'Level crossing' (level = y value), 'Zero crossing';
      'Rise 10-90 %': A and B of a rising (or falling) edge."""
    x, y = np.asarray(x, dtype=float), np.real(np.asarray(y, dtype=float))
    ok = np.isfinite(x) & np.isfinite(y)
    yref = None
    if ref_x is not None and ok.sum() > 1:                 # value at the other cursor (from the whole curve)
        oo = np.argsort(x[ok], kind="stable")
        yref = float(np.interp(ref_x, x[ok][oo], y[ok][oo]))
    m = ok & (x >= min(xlo, xhi)) & (x <= max(xlo, xhi))
    x, y = x[m], y[m]
    if len(x) < 2:
        return [], "too few points in the visible window"
    o = np.argsort(x, kind="stable")
    x, y = x[o], y[o]
    lo, hi = float(y.min()), float(y.max())
    if kind == "Max":
        return [float(x[int(np.argmax(y))])], f"maximum, y = {hi:.6g}"
    if kind == "Min":
        return [float(x[int(np.argmin(y))])], f"minimum, y = {lo:.6g}"
    if kind in GO_DROP:
        drop = 3.0 if level is None else abs(float(level))
        if kind.endswith("max"):
            ref, what = hi, "the maximum"
        elif kind.endswith("start"):
            ref, what = float(y[0]), "the first visible value"
        else:
            if yref is None:
                return [], "place the other cursor first (it gives the reference value)"
            ref, what = yref, "the value at the other cursor"
        if db:
            lev, txt = ref - drop, f"{ref - drop:.5g} dB ({drop:g} dB below {what}, {ref:.5g} dB)"
        elif ref <= 0:
            return [], "the reference value is not positive"
        else:
            lev = ref * 10 ** (-drop / (10 if power else 20))
            txt = f"{lev:.5g} ({drop:g} dB below {what}, {ref:.5g}; {'power' if power else 'amplitude'})"
        xs = _crossings(x, y, lev)
        return xs, (f"level = {txt}" if xs else f"the curve never reaches {txt} in the visible window")
    if kind in ("Peaks", "Valleys"):
        k = "max" if kind == "Peaks" else "min"
        prom = 0.001 * (hi - lo) if level is None else abs(float(level))
        idx = _local_extrema(y, k, prom) if hi > lo else []
        return [float(x[i]) for i in idx], (f"{len(idx)} {kind.lower()} (prominence at least {prom:.4g}); "
                                            "type a smaller / larger value in Level to find more / fewer")
    if kind in ("Level crossing", "Zero crossing"):
        lev = 0.0 if kind == "Zero crossing" else level
        if lev is None:
            return [], "type a level first"
        xs = _crossings(x, y, lev)
        return xs, (f"crossings of {lev:.6g}" if xs else f"the curve never crosses {lev:.6g} in the visible window")
    if kind == "Rise 10-90 %":
        span = hi - lo
        if span <= 0:
            return [], "the curve is flat"
        l10, l90 = lo + 0.1 * span, lo + 0.9 * span
        up = [(a, b) for a in _crossings(x, y, l10) for b in _crossings(x, y, l90) if b > a]
        if up:                                         # first rising edge: 10 % point, then the next 90 % point
            a = up[0][0]
            return [a, min(b for aa, b in up if aa == a)], "rising edge, 10 % and 90 % of the visible span"
        dn = [(a, b) for a in _crossings(x, y, l90) for b in _crossings(x, y, l10) if b > a]
        if dn:
            a = dn[0][0]
            return [a, min(b for aa, b in dn if aa == a)], "falling edge, 90 % and 10 % of the visible span"
        return [], "no complete edge between 10 % and 90 % in the visible window"
    return [], "unknown function"


def x_unit_for(xname):
    low = (xname or "").lower()
    return "Hz" if "freq" in low else ("s" if low == "time" else "")


class DurationFormatter(EngFormatter):
    """Seconds -> '1d 02:30', '03:15:20', '12.5 s' (ticks and cursor read-outs of long Home-Assistant style logs)."""

    def __init__(self):
        super().__init__(unit="")

    def __call__(self, v, pos=None):
        sg, a = ("-" if v < 0 else ""), abs(float(v))
        if a < 60:
            return f"{sg}{a:.4g} s" if a else "0"
        d, r = divmod(int(round(a)), 86400)
        h, r = divmod(r, 3600)
        m, s = divmod(r, 60)
        hms = f"{h:02d}:{m:02d}" + (f":{s:02d}" if s else "")
        return f"{sg}{d}d {hms}" if d else f"{sg}{hms}"


class TimeLocator(Locator):
    """Ticks at round durations (seconds, minutes, hours, days) whatever the span."""
    STEPS = (1, 2, 5, 10, 15, 30, 60, 120, 300, 600, 900, 1800, 3600, 7200, 10800, 21600, 43200,
             86400, 172800, 432000, 604800, 1209600, 2592000)

    def __call__(self):
        return self.tick_values(*self.axis.get_view_interval())

    def tick_values(self, vmin, vmax):
        if vmax < vmin:
            vmin, vmax = vmax, vmin
        span = vmax - vmin
        if span <= 0:
            return np.array([vmin])
        step = next((s for s in self.STEPS if span / s <= 9), self.STEPS[-1])
        return np.arange(np.ceil(vmin / step) * step, vmax + step * 0.5, step)


# --------------------------------------------------------------------------- XY plotting
class EngLogLocator(Locator):
    """Log-axis ticks on engineering steps: every 10^3 (... n, u, m, 1, k, M, G ...) when the view spans
    many decades, otherwise every decade (the view limits are re-read on every zoom)."""

    def __init__(self):
        self._dec, self._eng = LogLocator(base=10.0, numticks=12), LogLocator(base=1000.0, numticks=12)

    def _pick(self):
        vmin, vmax = self.axis.get_view_interval()
        if vmin > 0 and vmax / vmin >= 1e6:
            return self._eng
        return self._dec

    def __call__(self):
        loc = self._pick()
        loc.axis = self.axis
        return loc()

    def tick_values(self, vmin, vmax):
        loc = self._pick()
        loc.axis = self.axis
        return loc.tick_values(vmin, vmax)


# --------------------------------------------------------------------------- XY plotting
class EngLogFormatter(LogFormatter):
    """Log-axis labels like '1 kHz' / '200 Hz' (minor labels appear only when zoomed in)."""

    def __init__(self, unit=""):
        super().__init__(base=10.0, labelOnlyBase=False)
        self._eng = EngFormatter(unit=unit)

    def _num_to_string(self, x, vmin, vmax):
        return self._eng(x)


class Plotter:
    PANELS_STACKED = ("dB", "Phase [deg]", "Group delay")
    UNITS = {"dB": " dB", "Phase [deg]": "°", "dB - voltage": " dB", "dB - current": " dB"}
    SPLIT_PANELS = ("Auto", "dB", "Magnitude", "Real", "Imag")

    def __init__(self, fig):
        self.fig = fig
        self.ax = fig.add_subplot(111)
        self.axes = [self.ax]
        self.markers = []
        self.xfmt = None
        self.yfmts = {}
        self.pts = []        # recent markers: (axes, label, x, y)
        self.curves = []     # (label, x, y, axes) of the last plot (used by measurements and cursors)
        self.cursors = [None, None]   # X positions of cursors A and B
        self.cur_art = []
        self.time = False
        self.twins = {}      # primary axes -> twin axes (right Y axis for currents)
        self.density = set()
        self.legend_mode = "Outside right"     # "Outside right" | "Inside" | "Hidden"
        self.leg_fig = None
        self.ysuffix = {}    # axes -> unit text added to marker / cursor values (e.g. " dB", "°")

    def _suffix(self, ax):
        return self.ysuffix.get(ax, self.UNITS.get(ax.get_ylabel(), ""))

    def group_of(self, ax):
        """The axes sharing one drawing area: [primary] or [primary, twin]."""
        for p, t in self.twins.items():
            if ax is p or ax is t:
                return [p, t]
        return [ax]

    def _legend(self, ax, loc, fontsize, more=()):
        """Legend of the curves of ax (and its twin).  'Outside right': a figure legend at the right edge
        (the graph is made narrower, nothing is covered); 'Inside': in the graph; always draggable."""
        hs, ls = ax.get_legend_handles_labels()
        tw = self.twins.get(ax)
        if tw is not None:
            h2, l2 = tw.get_legend_handles_labels()
            hs, ls = hs + h2, ls + l2
        for a in more:                                 # curves that sit in other graphs (S / Y / Z rows)
            for g in self.group_of(a):
                for h, l in zip(*g.get_legend_handles_labels()):
                    if l not in ls:
                        hs.append(h)
                        ls.append(l)
        if not hs or self.legend_mode == "Hidden":
            return
        if self.legend_mode == "Inside":
            leg = (tw or ax).legend(hs, ls, loc=loc, fontsize=fontsize)
        else:
            leg = self.fig.legend(hs, ls, loc="center right", fontsize=fontsize)
            self.leg_fig = leg
        leg.set_draggable(True)

    def _eng_y(self, a, unit, log):
        """Engineering Y ticks (m, u, n, k, M, G ...) - on log axes major ticks every 10^3 for wide ranges."""
        f = EngFormatter(unit=unit)
        self.yfmts[a] = f
        if log:
            a.yaxis.set_major_locator(EngLogLocator())
            a.yaxis.set_major_formatter(EngLogFormatter(unit=unit))
            a.yaxis.set_minor_formatter(EngLogFormatter(unit=unit))
        else:
            a.yaxis.set_major_formatter(f)

    def relayout(self):
        """tight_layout that leaves room for an outside legend (also called when the window is resized)."""
        fig = self.fig
        try:
            if self.leg_fig is not None:
                w = self.leg_fig.get_window_extent(fig.canvas.get_renderer()).width / max(fig.bbox.width, 1)
                fig.tight_layout(rect=(0, 0, max(0.35, 1 - w - 0.01), 1))
            else:
                fig.tight_layout()
        except Exception:
            pass

    def plot(self, data, names, panels, logx, logy, grid, unwrap, split=False, by_family=False):
        """panels: list of panel names (dB, Magnitude, Phase [deg], Group delay, Real, Imag) drawn as
        stacked graphs sharing one X axis. A single string is accepted too ('Auto' or STACKED).
        split=True: currents get their own (right) Y axis when voltages and currents are shown together.
        by_family=True: S, Y and Z parameters (and other variables) get graphs of their own, each with its
        own scale and unit (Ω, S), when more than one family is selected."""
        if isinstance(panels, str):
            panels = list(self.PANELS_STACKED) if panels == STACKED else [panels]
        panels = list(panels) or ["Auto"]
        fig = self.fig
        fig.clear()
        self.markers, self.yfmts, self.pts, self.curves = [], {}, [], []
        self.cur_art, self.time, self.twins, self.leg_fig = [], False, {}, None
        self.ysuffix = {}
        fams = []
        for nm in names:
            f = rf_family(nm)
            if f not in fams:
                fams.append(f)
        if by_family and len(fams) > 1:
            fams.sort(key=lambda f: "SZY".find(f) if f else 9)
            rows = [(p, [n for n in names if rf_family(n) == f], f or "other") for f in fams for p in panels]
        else:
            rows = [(p, list(names), None) for p in panels]
        compare = getattr(data, "compare", False) and panels == ["Real"]
        if compare:
            rows = [("Real", [n for n in names if n.startswith(sp + "_dB_")], None) for sp in ("S21", "S11")]
            rows = [r for r in rows if r[1]] or [("Real", [], None)]
        multi = len(rows) > 1
        axes = list(fig.subplots(len(rows), 1, sharex=True)) if multi else [fig.add_subplot(111)]
        self.axes, self.ax = axes, axes[0]

        xname = None
        for nm in names:
            xname = build_series(data, nm)[0]
            break
        unit = x_unit_for(xname)
        self.xfmt = EngFormatter(unit=unit)
        n_curves = 0
        kinds = {nm: var_kind(data, nm) for nm in names}
        do_split = split and "current" in kinds.values() and any(k != "current" for k in kinds.values())
        colors = {}

        for ax, (panel, rnames, fam) in zip(axes, rows):
            ylabels = set()
            can_split = do_split and panel in self.SPLIT_PANELS
            tw = None
            for nm in rnames:
                xn, curves = build_series(data, nm)
                for label, x, y in curves:
                    if panel == "Group delay":
                        if not np.iscomplexobj(y) or x_unit_for(xn) != "Hz":
                            continue
                        yt, yl = group_delay(x, y), "Group delay"
                    else:
                        yt, yl = transform(y, panel, unwrap)
                    ylabels.add(yl)
                    tgt = ax
                    if can_split and kinds[nm] == "current":
                        if tw is None:
                            tw = ax.twinx()
                            self.twins[ax] = tw
                        tgt = tw
                    if compare:                      # same colour for a circuit in both graphs
                        col = f"C{COMPARE_CIRCUITS.index(label.split('_dB_', 1)[1])}"
                    else:
                        col = f"C{colors.setdefault(label, len(colors)) % 10}"
                    tgt.plot(x, yt, label=label, linewidth=1.4, color=col)
                    self.curves.append((label if len(rows) == 1 else f"{label} - {panel}", x, yt, tgt))
                    n_curves += 1
            base = ylabels.pop() if len(ylabels) == 1 else panel if panel != "Auto" else ""
            if compare and rnames:
                base = rnames[0][:3] + " [dB]"
            if tw is not None:
                base = base or ("Real" if panel in ("Auto", "Real") else panel)
                ax.set_ylabel(f"{base} - voltage")
                tw.set_ylabel(f"{base} - current")
                if base != "dB":                      # engineering units on the ticks, e.g. "20 mV" / "5 mA"
                    self.yfmts[ax], self.yfmts[tw] = EngFormatter(unit="V"), EngFormatter(unit="A")
                    ax.yaxis.set_major_formatter(self.yfmts[ax])
                    tw.yaxis.set_major_formatter(self.yfmts[tw])
            else:
                ax.set_ylabel(base)
            # set the scale first: changing the scale resets the tick formatters
            use_log = logy and panel in ("Magnitude", "Real", "Group delay")
            for a in (ax, tw):
                if a is not None:
                    a.set_yscale("log" if use_log else "linear")
            # variables that already hold dB values (S21_dB_...), shown as "Real": cursors and markers say dB
            in_db = (panel in ("Auto", "Real") and tw is None and bool(rnames)
                     and all(re.search(r"(?<![a-z])db(?![a-z])", n, re.I) for n in rnames))
            if panel == "Group delay":
                self._eng_y(ax, "s", use_log)
            elif in_db:
                self.ysuffix[ax] = " dB"
            elif base != "dB" and not panel.startswith(("dB", "Phase")) and not (fam and tw is None):
                if tw is not None:
                    self._eng_y(ax, "V", use_log)
                    self._eng_y(tw, "A", use_log)
                else:
                    self._eng_y(ax, "", use_log)
            if fam and tw is None:
                self._family_axis(ax, fam, panel, base, use_log)
            ax.grid(grid, which="both", alpha=0.4)

        axes[-1].set_xlabel(xname or "")
        for ax in axes:
            ax.set_xscale("log" if logx else "linear")
        if logx:
            axes[0].xaxis.set_major_formatter(EngLogFormatter(unit=unit))
            axes[0].xaxis.set_minor_formatter(EngLogFormatter(unit=unit))
        else:
            axes[0].xaxis.set_major_formatter(self.xfmt)
        if n_curves:
            self._legend(axes[0], "best", 9, more=axes[1:] if compare or any(f for _, _, f in rows) else ())
        else:
            axes[0].text(0.5, 0.5, "Select variables in the list" if not names else
                         "Nothing to show for the chosen panels\n"
                         "(Group delay needs complex data versus frequency)",
                         transform=axes[0].transAxes, ha="center", va="center", color="gray")
        self.relayout()

    def _family_axis(self, ax, fam, panel, base, use_log):
        """Y label, unit and tick labels of one S / Y / Z / other graph."""
        unit = FAMILY_UNITS.get(fam, "")
        kind = base or panel
        if kind in ("", "Auto", "Real"):
            kind = "Real"
        if kind == "dB":
            ref = {"Y": "dB re 1 S", "Z": "dB re 1 Ω"}.get(fam, "dB")
            ax.set_ylabel(f"{fam}: {ref}")
            self.ysuffix[ax] = " dB"
        elif kind == "Phase [deg]":
            ax.set_ylabel(f"{fam}: Phase [deg]")
            self.ysuffix[ax] = "°"
        elif kind == "Group delay":
            ax.set_ylabel(f"{fam}: Group delay")
        else:                                          # Magnitude / Real / Imag: engineering units on the ticks
            name = {"Magnitude": "|·|", "Real": "Re", "Imag": "Im"}.get(kind, kind)
            ax.set_ylabel(f"{fam}: {name}" + (f" [{unit}]" if unit else ""))
            self._eng_y(ax, unit if fam in FAMILY_UNITS else "", use_log)

    def add_marker(self, px, py, ax=None):
        ax = ax or self.ax
        best = None
        for a in self.group_of(ax):
            r = nearest_point_d(a, px, py)
            if r is not None and (best is None or r[0] < best[0][0]):
                best = (r, a)
        if best is None:
            return
        (_, label, x, y), ax = best
        (pt,) = ax.plot([x], [y], "o", color="black", markersize=5, label="_marker")
        xs = self.xfmt(x) if self.xfmt else f"{x:.6g}"
        yfmt = self.yfmts.get(ax)
        ys = yfmt(y) if yfmt else f"{y:.5g}{self._suffix(ax)}"
        ann = ax.annotate(
            f"{label}\nx = {xs}\ny = {ys}", xy=(x, y), xytext=(12, 12),
            textcoords="offset points", fontsize=9,
            bbox=dict(boxstyle="round", fc="lightyellow", ec="gray"),
            arrowprops=dict(arrowstyle="->"))
        self.markers += [pt, ann]
        self.pts.append((ax, label, x, y))
        del self.pts[:-2]

    def delta_text(self):
        """Difference between the last two markers, e.g.  dt / 1/dt / dV  or  df / dB."""
        if len(self.pts) < 2:
            return ""
        (a1, _, x1, y1), (a2, _, x2, y2) = self.pts[-2:]
        dx = x2 - x1
        txt = f"Δx = {self.xfmt(dx)}"
        if dx != 0 and self.xfmt.unit == "s":
            txt += f" (1/Δx = {EngFormatter(unit='Hz')(1 / abs(dx))})"
        if a1 is a2:
            dy = y2 - y1
            yfmt = self.yfmts.get(a1)
            txt += "   Δy = " + (yfmt(dy) if yfmt else f"{dy:.5g}{self._suffix(a1)}")
        return txt

    def plot_time(self, data, names, layout, grid, split=False):
        """Time-domain (TRAN) view: every selected variable on ONE graph ('Overlay'),
        or one graph per variable sharing the time axis ('Stacked').  split=True (Overlay only):
        currents on their own right-hand Y axis, voltages on the left."""
        fig = self.fig
        fig.clear()
        self.markers, self.yfmts, self.pts, self.curves = [], {}, [], []
        self.cur_art, self.time, self.twins, self.leg_fig = [], True, {}, None
        stacked = layout == "Stacked" and len(names) > 1
        axes = list(fig.subplots(len(names), 1, sharex=True)) if stacked else [fig.add_subplot(111)]
        self.axes, self.ax = axes, axes[0]
        kinds = {nm: var_kind(data, nm) for nm in names}
        do_split = (split and not stacked and "current" in kinds.values()
                    and any(k != "current" for k in kinds.values()))
        tw = None
        if do_split:
            tw = axes[0].twinx()
            self.twins[axes[0]] = tw
        colors = {}
        xname = None
        for i, nm in enumerate(names):
            xn, curves = build_series(data, nm)
            xname = xname or xn
            ax = axes[i] if stacked else axes[0]
            tgt = tw if (tw is not None and kinds[nm] == "current") else ax
            for label, x, y in curves:
                yt = np.real(y)
                col = f"C{colors.setdefault(label, len(colors)) % 10}"
                tgt.plot(x, yt, label=label, linewidth=1.4, color=col,
                         drawstyle="steps-post" if getattr(data, "steps", False) else "default")
                self.curves.append((label, x, yt, tgt))
            if stacked:
                ax.set_ylabel(nm)
                if ax.get_lines() and self.legend_mode != "Hidden":
                    if self.legend_mode == "Inside":
                        ax.legend(loc="upper right", fontsize=8).set_draggable(True)
                    else:                          # beside the graph, never over the curves
                        ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), borderaxespad=0,
                                  fontsize=8).set_draggable(True)
        if tw is not None:
            ax = axes[0]
            ax.set_ylabel("Voltage")
            tw.set_ylabel("Current")
            self.yfmts[ax], self.yfmts[tw] = EngFormatter(unit="V"), EngFormatter(unit="A")
            ax.yaxis.set_major_formatter(self.yfmts[ax])
            tw.yaxis.set_major_formatter(self.yfmts[tw])
        else:
            for i, a in enumerate(axes):
                nn = [names[i]] if stacked else list(names)
                ks = {kinds[n] for n in nn}
                if any(n in data.custom for n in nn) or getattr(data, "time_fmt", None):
                    ks = set()                       # math results / Home Assistant data: unit unknown
                self._eng_y(a, "A" if ks == {"current"} else "V" if ks == {"voltage"} else "", False)
        tf = getattr(data, "time_fmt", None)
        if tf == "duration":
            self.xfmt = DurationFormatter()
            axes[0].xaxis.set_major_locator(TimeLocator())
        elif tf == "samples":
            self.xfmt = EngFormatter(unit="")
        else:
            self.xfmt = EngFormatter(unit=x_unit_for(xname))
        axes[0].xaxis.set_major_formatter(self.xfmt)
        axes[-1].set_xlabel(getattr(data, "xlabel", None) or xname or "")
        for ax in axes:
            ax.grid(grid, which="both", alpha=0.4)
        if self.curves and not stacked:
            self._legend(axes[0], "best", 9)
        if not self.curves:
            axes[0].text(0.5, 0.5, "Select variables in the list", transform=axes[0].transAxes,
                         ha="center", va="center", color="gray")
        self.relayout()

    # ---- cursors A / B (vertical lines that can be dragged along X) ----------------------
    CUR_COLORS = ("#d62728", "#1f77b4")

    def fmt_y(self, ax, y):
        f = self.yfmts.get(ax)
        if f:
            return f(y)
        if self.time:
            return EngFormatter(places=4, sep="")(y)
        return f"{y:.5g}{self._suffix(ax)}"

    def draw_cursors(self):
        for a in self.cur_art:
            try:
                a.remove()
            except Exception:
                pass
        self.cur_art = []
        lims = [(ax, ax.get_xlim(), ax.get_ylim()) for ax in self.axes]
        for k, (name, col) in enumerate(zip("AB", self.CUR_COLORS)):
            x = self.cursors[k]
            if x is None:
                continue
            for ax in self.axes:
                self.cur_art.append(ax.axvline(x, color=col, lw=1.3, ls="--", label="_cursor" + name))
            self.cur_art.append(self.axes[0].text(
                x, 1.0, name, transform=self.axes[0].get_xaxis_transform(), color=col,
                ha="center", va="bottom", fontweight="bold"))
        for ax, xl, yl in lims:              # a cursor must never change the view
            ax.set_xlim(xl)
            ax.set_ylim(yl)

    def set_cursor(self, k, x):
        self.cursors[k] = float(x)
        self.draw_cursors()

    def default_cursors(self):
        lo, hi = sorted(self.ax.get_xlim())
        if self.ax.get_xscale() == "log" and lo > 0:
            a, b = np.log10(lo), np.log10(hi)
            self.cursors = [10 ** (a + (b - a) / 3), 10 ** (a + 2 * (b - a) / 3)]
        else:
            self.cursors = [lo + (hi - lo) / 3, lo + 2 * (hi - lo) / 3]
        self.draw_cursors()

    def find_extreme(self, idx, kind):
        """X of the minimum / maximum of curve number idx inside the visible X window, or None."""
        if not (0 <= idx < len(self.curves)):
            return None
        _, x, y, _ = self.curves[idx]
        x, y = np.asarray(x, dtype=float), np.real(np.asarray(y, dtype=float))
        lo, hi = sorted(self.ax.get_xlim())
        m = np.isfinite(x) & np.isfinite(y) & (x >= lo) & (x <= hi)
        if not m.any():
            return None
        xs, ys = x[m], y[m]
        return float(xs[int(np.argmin(ys) if kind == "min" else np.argmax(ys))])

    def go_points(self, idx, kind, level=None, ref_x=None):
        """special_points() of curve number idx in the visible X window -> (list of x, text)."""
        if not (0 <= idx < len(self.curves)):
            return [], "no curve"
        label, x, y, ax = self.curves[idx]
        lo, hi = sorted(self.ax.get_xlim())
        return special_points(x, y, kind, lo, hi, level, db=self._suffix(ax) == " dB",
                              power=is_density(label, self.density), ref_x=ref_x)

    def clear_cursors(self):
        self.cursors = [None, None]
        self.draw_cursors()

    def offscreen_cursor(self):
        """Index of the one cursor that lies outside the visible X range (the other is inside), else None."""
        lo, hi = sorted(self.ax.get_xlim())
        out = [k for k, x in enumerate(self.cursors) if x is not None and not (lo <= x <= hi)]
        inside = [k for k, x in enumerate(self.cursors) if x is not None and lo <= x <= hi]
        return out[0] if len(out) == 1 and inside else None

    def nearest_cursor(self, px):
        """(index, distance in pixels) of the cursor closest to screen x, or None."""
        best = None
        for k, x in enumerate(self.cursors):
            if x is None:
                continue
            d = abs(self.ax.transData.transform((x, 0))[0] - px)
            if best is None or d < best[1]:
                best = (k, d)
        return best

    def cursor_table(self):
        """-> (header text, rows). Each row: (curve index, (curve, y at A, y at B, delta y)), interpolated at the cursors."""
        xa, xb = self.cursors
        if xa is None and xb is None:
            return "", []
        xs = lambda v: "-" if v is None else self.xfmt(v)
        head = f"A:  {xs(xa)}      B:  {xs(xb)}"
        if xa is not None and xb is not None:
            dx = xb - xa
            head += f"      Δx = {self.xfmt(dx)}"
            if dx != 0 and self.xfmt.unit == "s":
                head += f"   (1/Δx = {EngFormatter(unit='Hz')(1 / abs(dx))})"
            elif dx != 0 and self.xfmt.unit == "Hz" and xa > 0 and xb > 0:
                head += f"   (B/A = {max(xa, xb) / min(xa, xb):.4g}x = {abs(np.log2(xb / xa)):.3g} oct)"
        rows = []
        for i, (label, x, y, ax) in enumerate(self.curves):
            x, y = np.asarray(x, dtype=float), np.real(np.asarray(y, dtype=float))
            ok = np.isfinite(x) & np.isfinite(y)
            if not ok.any():
                continue
            o = np.argsort(x[ok])
            xx, yy = x[ok][o], y[ok][o]
            v = [None if c is None or c < xx[0] or c > xx[-1] else float(np.interp(c, xx, yy))
                 for c in (xa, xb)]
            d = None if None in v else v[1] - v[0]
            band = ""
            if is_density(label, self.density) and xa is not None and xb is not None:
                q = band_integral(x, y, xa, xb)
                band = "-" if q is None else EngFormatter(unit="A" if label.lower().startswith("i(") else "V",
                                                          places=4, sep="")(np.sqrt(max(q, 0.0)))
            rows.append((i, (label,) + tuple("-" if t is None else self.fmt_y(ax, t) for t in (v[0], v[1], d)) + (band,)))
        return head, rows

    def clear_markers(self):
        for a in self.markers:
            try:
                a.remove()
            except Exception:
                pass
        self.markers, self.pts = [], []


# --------------------------------------------------------------------------- Smith plotting
SMITH_GRIDS = ["Auto", "Impedance (Z)", "Admittance (Y)", "Both (ZY)"]
GRID_STYLE = {   # (grid line colour, label colour) of each grid when both are drawn
    "Z": ("#e6a5a0", "#a93226"),
    "Y": ("#9cc3e0", "#1f618d"),
}


def draw_smith_frame(ax):
    th = np.linspace(0, 2 * np.pi, 721)
    ax.plot(np.cos(th), np.sin(th), color="black", lw=1.3, zorder=1)
    ax.plot([-1, 1], [0, 0], color="0.55", lw=0.8, zorder=0)


def draw_smith_grid(ax, grid=True, adm=False, color="0.72", lcolor="0.35"):
    """Impedance grid (R, X circles), or with adm=True the admittance grid (G, B circles).
    The admittance grid is the impedance grid turned by 180°: Gamma = (1 - y) / (1 + y).
    Point positions are always the true Gamma, so a short is on the left on both grids."""
    if not grid:
        return
    s = -1.0 if adm else 1.0                         # point reflection through the centre for the Y grid
    th = np.linspace(0, 2 * np.pi, 721)
    vals = (0.2, 0.5, 1, 2, 5)
    for r in vals:                                  # constant-R (or constant-G) circles
        c, rad = r / (1 + r), 1 / (1 + r)
        ax.plot(s * (c + rad * np.cos(th)), s * rad * np.sin(th), color=color, lw=0.7, zorder=0)
    for xv in vals:                                 # constant-X (or constant-B) arcs inside |Gamma| <= 1
        for sg in (1, -1):
            cy, rad = 1 / (sg * xv), 1 / xv
            gx, gy = 1 + rad * np.cos(th), cy + rad * np.sin(th)
            inside = gx ** 2 + gy ** 2 <= 1 + 1e-9
            ax.plot(np.where(inside, s * gx, np.nan), np.where(inside, s * gy, np.nan),
                    color=color, lw=0.7, zorder=0)
    sym, q = ("g", "b") if adm else ("r", "x")
    dy = -0.015 if adm else 0.015                   # Y labels under the real axis, Z labels above it
    for r in (0,) + vals:                           # R (or G) labels on the real axis
        g = s * (r - 1) / (r + 1)
        ax.text(g, dy, f"{r:g}", fontsize=7, color=lcolor, ha="center",
                va="top" if adm else "bottom", clip_on=True)
    for xv in vals:                                 # X (or B) labels around the circle
        for sg in (1, -1):
            g = s * (1j * sg * xv - 1) / (1j * sg * xv + 1)
            r = 1.07 if not adm else 1.15
            ax.text(r * g.real, r * g.imag, f"{'+' if sg > 0 else '-'}j{xv:g}", fontsize=7,
                    color=lcolor, ha="center", va="center", clip_on=True,
                    fontstyle="italic" if adm else "normal")
    ax.text(0.01 if not adm else 0.99, 0.99 if not adm else 0.01,      # outside the circle, in the corners
            "Z grid: r + jx" if not adm else "Y grid: g + jb", transform=ax.transAxes,
            fontsize=8, color=lcolor, ha="left" if not adm else "right",
            va="top" if not adm else "bottom", fontweight="bold")


def _fmt_c(z, digits=4):
    if not np.isfinite(z):
        return "inf"
    return f"{z.real:.{digits}g}{z.imag:+.{digits}g}j"


def _fmt_eng_c(z, unit):
    """Complex value with engineering units: '20 mS - j3.2 mS';  inf -> '∞'."""
    if not np.isfinite(z) or abs(z) > 1e15:
        return "∞"
    f = EngFormatter(unit=unit, places=3, sep=" ")
    im = z.imag
    return f"{f(z.real)} {'-' if im < 0 else '+'} j{f(abs(im))}"


class SmithPlotter:
    def __init__(self, fig):
        self.fig = fig
        self.ax = fig.add_subplot(111)
        self.axes = [self.ax]
        self.markers = []
        self.aux = {}       # Line2D -> (x array, gamma array, grid "Z" / "Y")
        self.legend_mode = "Outside right"     # "Outside right" | "Inside" | "Hidden"
        self.leg_fig = None
        self.z0 = 50.0
        self.xname = None
        self.xfmt = EngFormatter(unit="")

    def group_of(self, ax):
        return [ax]

    relayout = Plotter.relayout          # leaves room at the right for an outside legend

    @staticmethod
    def _curve_kind(nm, kind):
        """How a variable is turned into Gamma: 'G' (as is), 'Z' or 'Y'."""
        if kind != "A":
            return kind
        return {"Y": "Y", "Z": "Z"}.get(rf_family(nm), "G")

    def plot(self, data, names, kind, z0, grid, grid_mode="Auto", separate=False):
        """grid_mode: Auto | Impedance (Z) | Admittance (Y) | Both (ZY).
        Auto: Y parameters are read on the admittance grid, S and Z on the impedance grid.
        separate=True: one chart per family (S, Z, Y), each with its own grid."""
        fig = self.fig
        fig.clear()
        self.markers, self.aux, self.z0, self.leg_fig = [], {}, z0, None
        all_h, all_l = [], []
        skipped, xname = [], None
        items = []                                  # (name, conversion kind, grid it belongs to)
        for nm in names:
            if not np.iscomplexobj(data.deps[nm][1]):
                skipped.append(nm)
                continue
            k = self._curve_kind(nm, kind)
            own = "Y" if k == "Y" else "Z"
            if grid_mode.startswith("Imp"):
                own = "Z"
            elif grid_mode.startswith("Adm"):
                own = "Y"
            items.append((nm, k, own))

        if separate and len({(rf_family(nm) or "other") for nm, _, _ in items}) > 1:
            fams = []
            for nm, _, _ in items:
                f = rf_family(nm) or "other"
                if f not in fams:
                    fams.append(f)
            fams.sort(key=lambda f: "SZY".find(f) if f in "SZY" else 9)
            groups = [(f, [it for it in items if (rf_family(it[0]) or "other") == f]) for f in fams]
        else:
            groups = [(None, items)]

        n = len(groups)
        ncol = n if n <= 3 else 2
        nrow = int(np.ceil(n / ncol))
        axes = [fig.add_subplot(nrow, ncol, i + 1) for i in range(n)]
        self.axes, self.ax = axes, axes[0]

        for ax, (fam, its) in zip(axes, groups):
            grids = {own for _, _, own in its} or {"Z"}
            if grid_mode.startswith("Both"):
                grids = {"Z", "Y"}
            both = len(grids) == 2
            draw_smith_frame(ax)
            for gname in ("Z", "Y"):
                if gname in grids:
                    col, lcol = GRID_STYLE[gname] if both else ("0.72", "0.35")
                    draw_smith_grid(ax, grid, adm=(gname == "Y"), color=col, lcolor=lcol)
            for nm, k, own in its:
                xn, curves = build_series(data, nm)
                xname = xname or xn
                for label, x, y in curves:
                    g = to_gamma(y, k, z0)
                    if k != "G":
                        label = f"{label}  ({k}→Γ)"
                    if both:
                        label += f"  [{own} grid]"
                    ls = "--" if (both and own == "Y") else "-"
                    col = f"C{len(self.aux) % 10}"          # one colour per curve over all charts
                    (ln,) = ax.plot(g.real, g.imag, lw=1.6, ls=ls, label=label, color=col, zorder=3)
                    ax.plot(g.real[:1], g.imag[:1], "o", ms=4, mfc="white", mec=ln.get_color(),
                            label="_start", zorder=4)
                    self.aux[ln] = (x, g, own)
            ax.set_xlim(-1.25, 1.25)
            ax.set_ylim(-1.25, 1.25)
            ax.set_aspect("equal", adjustable="box")
            ax.set_xlabel("Re(Γ)")
            ax.set_ylabel("Im(Γ)")
            if fam is not None:
                what = {"S": "S parameters", "Z": "Z parameters", "Y": "Y parameters"}.get(fam, "other")
                gtxt = " + ".join({"Z": "impedance grid", "Y": "admittance grid"}[gname]
                                  for gname in ("Z", "Y") if gname in grids)
                ax.set_title(f"{what} - {gtxt}", fontsize=10)
            if ax.get_lines() and any(l in self.aux for l in ax.get_lines()):
                hs, ls_ = ax.get_legend_handles_labels()
                if both:                            # explain the two grids and the two line styles
                    from matplotlib.lines import Line2D
                    hs += [Line2D([], [], color=GRID_STYLE["Z"][1], lw=1.2, ls="-"),
                           Line2D([], [], color=GRID_STYLE["Y"][1], lw=1.2, ls="--")]
                    ls_ += ["Z grid (red): solid curves", "Y grid (blue): dashed curves"]
                if self.legend_mode == "Inside":
                    ax.legend(hs, ls_, loc="upper right", fontsize=8).set_draggable(True)
                for h, l in zip(hs, ls_):
                    if l not in all_l:
                        all_h.append(h)
                        all_l.append(l)
            else:
                ax.text(0, 0, "Select complex variables\n(S-parameters / impedance)",
                        ha="center", va="center", color="gray", clip_on=True)
        self.xname = xname
        self.xfmt = EngFormatter(unit=x_unit_for(xname))
        if all_h and self.legend_mode == "Outside right":     # one legend for all charts, beside them
            self.leg_fig = fig.legend(all_h, all_l, loc="center right", fontsize=8)
            self.leg_fig.set_draggable(True)
        self.relayout()
        return skipped

    def add_marker(self, px, py, ax=None):
        best = None
        for ln, (x, g, own) in self.aux.items():
            a = ln.axes
            if ax is not None and a is not ax:
                continue
            pts = a.transData.transform(np.column_stack([g.real, g.imag]))
            ok = np.isfinite(pts).all(axis=1)
            if not ok.any():
                continue
            d = np.hypot(pts[:, 0] - px, pts[:, 1] - py)
            d[~ok] = np.inf
            i = int(d.argmin())
            if best is None or d[i] < best[0]:
                best = (d[i], ln, i)
        if best is None:
            return
        _, ln, i = best
        a = ln.axes
        x, g, own = self.aux[ln]
        gi, mag = g[i], abs(g[i])
        with np.errstate(all="ignore"):
            z = self.z0 * (1 + gi) / (1 - gi) if abs(1 - gi) > 1e-12 else complex(np.inf, 0)
            yv = (1 - gi) / (self.z0 * (1 + gi)) if abs(1 + gi) > 1e-12 else complex(np.inf, 0)
            vswr = (1 + mag) / (1 - mag) if mag < 1 else float("inf")
            mag_db = 20 * np.log10(max(mag, 1e-300))
        zl = f"Z = {_fmt_eng_c(z, 'Ω')}"
        yl = f"Y = {_fmt_eng_c(yv, 'S')}"
        first, second = (yl, zl) if own == "Y" else (zl, yl)      # the value of the curve's own grid first
        text = (f"{ln.get_label()}\n"
                f"{'f' if x_unit_for(self.xname) == 'Hz' else 'x'} = {self.xfmt(x[i])}\n"
                f"Γ = {_fmt_c(gi)}\n"
                f"|Γ| = {mag_db:.2f} dB, ∠ {np.degrees(np.angle(gi)):.1f}°   VSWR = {vswr:.3g}\n"
                f"{first}   ◄ {own} grid\n"
                f"{second}\n"
                f"(Z0 = {self.z0:g} Ω)")
        (pt,) = a.plot([gi.real], [gi.imag], "o", color="black", markersize=5,
                       label="_marker", zorder=5)
        ann = a.annotate(text, xy=(gi.real, gi.imag), xytext=(14, 14), textcoords="offset points",
                         fontsize=8, zorder=6,
                         bbox=dict(boxstyle="round", fc="lightyellow", ec="gray"),
                         arrowprops=dict(arrowstyle="->"))
        self.markers += [pt, ann]

    def clear_markers(self):
        for a in self.markers:
            try:
                a.remove()
            except Exception:
                pass
        self.markers = []


# --------------------------------------------------------------------------- GUI
ICON_PNG_B64 = (
    "iVBORw0KGgoAAAANSUhEUgAAAEAAAABACAYAAACqaXHeAAATAElEQVR42uWbeXBd9XXHP+f3u/e++97TLnkBhBewMWCDMQZjVkMI"
    "YJY6oWxumoRJQyaZtGmSdiYradpsU8g0aQMkNA7TQJZimCxsjg3EQMxiTIlZYxsTsLHABsuWrKe33nt/p39cedeTJVszDc2duZJG"
    "7/eTzjm/79nPT9j7EbjKwN0JYNonn3kpuCtU9XSFToEc74JHoSTQJSJPgfnFttefeABwcJWFu126ZBfD7Puztkw+/TKrfAWROYig"
    "6kCVd9UjgohJ6VZdlQhf7339qfv35HNPpnd9b5s093ti7N8CqEsU1IGYfYT1LgFCSrsYKwP83LJ9w8q/3wMBKrthD62TNi021r9C"
    "k1oMmAHG/x886gAnNvBcEv2iZ8OR16S/v9vZAb1IWic13GxscK3GUQ0RH+SgTlwATwSRPRRtNBBtDCLmIGEoAmJwrmY8/4SweVtH"
    "pfeh++GqFBqtE+fON9b7jbo4AvyDF7QSAcXEYUVotOYAy3WAvAOzlVRLaJJgggzGCw5FlpEYz3dJfHHPxpVLLczzsq3xYsGMA8fB"
    "wF5V8X2fJMgxMwPfmjqO0xsCVuyooHWMh6ojyGTx/IA4rqUGq87hqXNMnv9xjnzPXyJRQnnrG+hBo0ERjChuRqV3ym2mdUL5IiP2"
    "JNVYQezBitUaiwYZJmYsf3VEC1eOaTig0DzPxw8yu5AwlAqPmXk+neddSnPnMQjuUJTJqsZqxJ7UOqF8kUHMQkSUUVDZlBEZ0Xod"
    "gXsVQJ2OhktWRBQxCz3QuapODtXiKxCIsLESsfitXrYUa6Pq07e+8Ailbesob92I8QKSRA/BMYtJeda50jppblkgHMkpmH1EFSeK"
    "H2TI5xvZ3P0OlSR1om1+fY1yLiGXb8JYj/6+7RjjDQnCqL+XqFqm7fDJYDxKxT58z+zzN0cGY4WKNxLmjUCi0FvY7SRFoDGbfq8p"
    "jA8sxzRkKScJL48WClRpmTIbEwbYSplyz2aMCL3F3dqgCk15sAJOh32YoTds5g1UI/AEPnu54ezjhVoC9z6l3PV4TKsvlJzj4qaQ"
    "n82awB97S5y2elPqVw4R/prETLv6etpmHMuGO2/ijw/fQSn2WXi2sOB0IbCw4g/KbUsdVYWMn6JhOI833JOPYmjIwOIveJx9mkAt"
    "5ezK9woX3AefuU132yZVklHOHVQdOHBOqUWw6O8sH7zMpJBUWHA+LJhjuOZfY0o18O3wkDBsw1eN4I7PpMzXusEVIS5A1Kt86H2G"
    "73zEo1ASEKg4peJGVwAuqkFcZUe/4zt/Y/ng+wxRrxIXUlpq3XD2acIdn/GoRiMAWNukuUNS6lno7oN/fJ/hxk9Zaj0QBJDEYG1q"
    "dOIY/EbD1d/wWPpUkSmtHpVYebuWjJoRzDa30VvxufTEKou/WCIqKJ6XqleSgPWgVoOgFT53U8K/3ePoaII4OQQEiEC5BkePh+sX"
    "WlwxZToxsOCbMZ9elCDZgbwrcXz5/RWqojzfV+XVcjSaXpDC25uwPa9y/V9sRwdgL1n49KKEBd+MSUxKmyumtB49PqX9QFG2GSpI"
    "MTgKJeW6Cy1NHRBVwDbAontjlqxKuOWBmGWPJ/hN6T+eeZxwy2V5Hjl+Ij85bhyo4gaCnf1fV+fnfV4UF0ccu/CrzPnyHWjnWVAu"
    "4Tcalj2e0rBkVcKie2NsQ0pjUwdcd6GlUEp5GCrYqisAz/dRm2XCuIAPnytoGfwMFHoMNy0LGNMeks+H3HCPj6sKae1Bue4cj3M6"
    "cpzRnMUPMnXfIEjzAM/zCYKh1oZ4foaxU08kM+VkttTGIDYmrhluuMcnnw8Z0x5y07KAQo/Bz4CW4cPnChPGBajN4vv+yLyAqpIN"
    "QwpRlivOqjH+iCK1HRC0KD9+wNLVl2NMk6LA813wyOp+zj9VSRxQE2wZwtCSzTXipE4y5BxBJkTEouoQY+vYAAEX0R8FVIuQNBg0"
    "pyx/yvB8V46OtvTvd/UJP364xKeuSqj1CuOPgCvOyvHjRwNymQqFvr5Bs05vcJ0Tiv199Jd2sGCWD2qxHpR3CIuWloj7C/TUBCOw"
    "ox9+uMxy/hwfjQR7eMS6iT38YEWVQm8vidYzgjH5fDPG8yjs2IYx/qACMAZK5YQPJIuZ1jGeo5O1iIb8aFmFHdsKmGrq7uKasmip"
    "5boLfQIvrfUsmFXg5l9HmJzUzTa9en6/VDOcdLRw5gxLUkx1/5HfOda+Ca0NHnGS1pNaGuHB55Q16x3HTRboqBEuKPGD+xKy6uHZ"
    "+rnLziKHMR5mEASIQOKU9mbL9dP+i1xjBLSyZl2Oh5+r0dJod+1oyMHaN5VHnnNcco4h6YczZ1hOOlp5+Q0lFwweF5h6UV+5Clef"
    "afAbUzcDsPgJJU3G0uRRVbFG6S3CXU8o5KD2tsfELS18aUYjUbwzyaz37plK7f8aUfrLcN4Jypvt81m29QP0mkn88skKPUXBGt2L"
    "FqcpjQy4Rr8x5aFc3T9/GVIAcQJNObh0dhrx+Rno3gKPvuhoCPeWpHOQC+CBZxxR2eF1Z+CucXzEthP6w4/L67m/ROHyOcrP+j7F"
    "F7Z9jWe3ncLy35fIBGavcNcpNIQpjd1bUpqppTw05erHA2ZQnavCzMnCtElCXE797cPPO7q2QcbbG9JOIRsoa960vLgxwIQOxZHL"
    "QUtDehIHU10UgUoNJo0Vzp8plCs12rPw/BsB67ZkyPpuL+GqprR1bUtplSzEZZg2SZg5WSjVQYEZTP+rEcw/2WCyA0mFg3tXKaZO"
    "odMIVGPDQy/lIOOIwoSOKY5zZxiKlTRDG3GFSaBYgfNOEJrHCWG8nSPDrax4KaEcGYwMXpMwktKa5g1gsikv1YhB9+wngMRBPgMX"
    "zhSIIAiha5Oy/AVHQzb9fD+LrpDNwEPPCHFrBfvxLrhsK/NPPvRWwvxZguLxpTFf4ZbGq+ld8yjOawD2x3TioCELy19wdG1SghCI"
    "Ul7ymcFpN/ueZLkG0zqFE48SkjIQwiMvKVv7SN0L9QWwZpPy8kbFNgKRMm+64bA2qMYjUwORdM9hbTBvuoEyZLIRa1+rsG5TQjYj"
    "aaV/kCfwYGtfSjMhJGU48ShhWqdQru2PAjOY9Z83XfCbBiTmYNnqAfgPYdAsQtE57vtVALcfQfTLDsaOgznHDOjfCARgJLVDc6Ya"
    "xo4XNHbcsOVfuCG7mLEnnkNSKdY166rp/mWrUzVIHPhNKU+DeQOz72bfI4VuAr4PfduFp1+BfCgogkj91xlYvV7hbR/X40OoXDDT"
    "kDjBmKH37vkaIyROuOAkQT0wUuat2pHsyE0gzOVJ4hpi7KB7FSEfpjT3bRd8P9WW+ScLvrf/IXr7Zn5TDhPOmm5wJTA5WPF0hVe7"
    "ajTnhUqlfskqdsrh2RxfPLINwgRb8GB1A+fNLpD3axSLyQCBu9Nhz89gbEK1WtmVDgtQVSUfWOad0IDE/TxcupINcSd5TbBz3s+G"
    "p5dQ2Pom1g8GTXSsgVe7lBUvBlw6L4MrwVnTDVMOc7yxVcn4uwXh7bmpVIVzZwiZJqj2QphzvLB1AhOn5GhrcIMakRT+yg7x+WS7"
    "zynZfpJE8VTgdy1M/VA/7zljImveaiQXJLtcl6oSBCFiLNXK4QOhqu6KQo8bX2Ra52aqlRZ+WvgEESE2jsl2TuCY+R+j5/GfYnPN"
    "qEsGFcD2fsMLW0tcwmaqNUOmJeXt1qVKLrM7LvD2dCEi6QcmhGwLUBWefCVLa0uOwLq6NsCgZIyPtXuXZZMEbFa5eHbA2ndyZHPJ"
    "rqhSNa0kizEIuksA1kLZWeafEmGyiiukOm1kd/DoeT5hNo8JczCIAESg1TM8+YoiVUl5CVPe9u1ZensS25yDux53HH+HMHeWcPv9"
    "jqWPvUwucENHdKpIkOGmtg7mdGY4tTWHE4XTeyEUTh7zOq/9YS1vBbuh51xCvqEZY3cmQwMqMBAAzb42Ay5L1uvlqvBWvtvzD4Q5"
    "n3LXG/zhvu9T6O5Ke4R1TsUIvFQzfDIbcu1lhpWrlbsedzTndof2g5bEVKG/khYVYwdNOUFVhixXpelzlj4bMt8rcef0CcTNFfwP"
    "b0acECXC6Z+LWdelZAeSEuccuXzjQEmsB2MsRnSXG37q2x5GFdMgLPltga+V72DynON59Wf/wcZHf4Lzc4i6IYveIkpfSfEMREka"
    "KosMIxJsyad+vTmXVmGHrNgMvM45rEDOGowxBL4giRAn4Dcp506HYiXtSNWrCIkoxUq61m/UXZC959kA9UL80GCCDBiLugPR5HBO"
    "ac6lvLTkhxkJ6kBEpUpdo1evNWYFtkUJzxXKrNxSpbjT7yZw8clmUDc0mBu++GSzyw0XtysrXnbotlfoXreWWmH7EMUTBo0Od/Ki"
    "B9sXGFbZWpVGa3hsW4Wznn+DYlH5zVke8880aBlOmyZMGgube9KkxQ2CvEoEk8ama7WcxvErfu/44zuWprv/iXW1Gs3t4/EyDUSl"
    "AmIOfYBlVEdgHBAaoTP0aLGWJc8qGKhF0NAG82YYShUwg2DRGChV0jUNbekeDCx5Ni21BY2thK3jsEEI6kaN5lETgBWhEDvmtYSs"
    "PGUS988az6MvKuXeFNYAl52SFgi1jgohA2tI95R705g+9CKO/etvceY3fkH7jHlE1f4BNeBPCwE7W+QtnmFc1rB+s7JqnaZpdQnO"
    "O9Ew9TCo1BSzhzlOXZ8y9bB0jSul8H/mFeXVt5RsIJhMniDfhLHBqI7sjboAjKRfMlaoxXDvKgceRBE0dqT9u/7K3kmJldT1Lphj"
    "aOxI1+LBPasctXigJW99jM+A3o+eALwDTwMMX/8brGFlX5Urn+uiHCfkM8LS1crXt0MYpLn5lWcYbl4yEFjJTgMqZIP0M6LU+pe2"
    "w9Lfa5qEGcv6X97Ia0tDKPTiZRpIqpURzHToyAWw0zcPd9QlSSxZHBvLNV4txmCU9kBYtwkefQEuOccjLsDs44TTjhFWvBiTzSqC"
    "o68Yc/YJGWYfJ8Ql8Brh0f+JWbcpHiirCVtfeoy4Wqb9iKNALEkcY+zwBCBIXY9RtzESZhvwgzBtSw8HSp5H7IecM34M17R6dEfK"
    "oh0JiS/ctcpxyVmlNFfPKNddGPDMhibyjVmMMYSNhusurGAyCUlFwMFdq5pobDU05iGJHe3nX0umo4PSumcpbHgBLxiLDEMVRAxx"
    "VKVc6h9JYwSSJIZaZWeadEAEGJQSlokBfGxSO2/tqHDzO1vJWliySlmzXjn2aMH1C5efATf+ukZ30SLGcvTYKpefAa5f8HKwZr3y"
    "wKoaWV+oVgWNI8bNvoS26ZN4rbeH7jVPojYzDAGktDuX1J1F9OqBJqpVqWll+NNhLiQKhKorA0LsHJVSP8bCtj744YMe3/20JSpC"
    "tln54oIiH7k1NW7fvqZEtimk1gtBI/zwQUd3TzFtb7tUAC6OUQWXxFQrRRKJhoWAXXOiI+kM7WyPyTALeaoKYsgYw5bY8Zu3C7xZ"
    "rCDGoKTl8Z8/5vjsAkPn4ULcr1xzkc/Daz2MMSy80CcuKF4O3nhd+fljjtaGdK8xAtajZ/3TRJW3qGzfjOeHqFNkFOa3DzggMexJ"
    "0SBDLt/I293vUHYCRmnz7K4hi2198NELDP/5+XTIwvd3zmoDokRROtzw8RsSbnvI0b7PcENcKhDXyrSOn4gTQ7lYwIxCKOyNZhyQ"
    "KLT7liNzGWqJ4/VKtKvT1NoAty93zJ8lXD7fEHWDsansXQJBB/xqqeP25Y7Whn07OUpD57GI7xG4hHJf959oKJw4zm4OeeLUifz0"
    "2HHsWUVQ0rT0ozcn3L/c4beDzYPNKX473L/c8dGbE7KZfby2CJokHPeBf+aMr/437dPPJq6MXig8qgjYa5hykFR3Z2Fi4Y0J1z7r"
    "uOiUABFh6TNVbv+t4tmhprvMyGrr/5cCUBh0nNlpag88Cz94IOYnv8thrE9fb5G2prQkVr/05g6t01rvsEY6KjuUEczkGtG+bfvZ"
    "gMFRsveUmDLUlJgStnXuZQMq5dIhG0GFiodqF8ZMGfGod52G5ttRQldPeS8vUK9Sk7jUESSufv9+p7j6u9bu8gKjoP+adnJclwFZ"
    "KWL0UKsMRoRi4ji9KeS+WZ3cOnUsMhp5mwjqEqZe8XlO/dyPaJ02l6RarH/BYph3iFKeZaVB3Z0DZV85VHdSU2FS6HHZka0sPMCF"
    "id1X22RYw9JjT7qACe89j/z4o3BxdLBXmnZDSlVQd6et7JjyetgSLTDijU876gcnWmMMDiHrIlqN8FRvmeW95SEzCWPSCbEkjoa8"
    "MoMqQWM75e5tbH95JcVDuzKTiHjGafJ8z8bs5wVG99JUjFBOHEYgf6B0VXWgI3VgVpJaGXUO4wUYz2cUL01dZSs7HlwfNo8fa2ww"
    "F+dqCPZg9dUKZK0QmGGkKiPIN6yXwQaZQzOASk08P3Cu9v2ejU9/b+e1uT/ri5N/9ldn7b4FwHJv15JMS+ezRnWKiOmUtO4k77pD"
    "FxEx1kh6+3tVgn6iZ8PKfx+kEv/nfX3+fwEp62kYqzuhhQAAAABJRU5ErkJggg=="
)



# --------------------------------------------------------------------------- FFT of time-domain data
_WIN_COEF = {                      # cosine-sum windows: w(k) = sum (-1)^i a_i cos(2 pi i k / N)
    "Rectangular": [1.0],
    "Hann": [0.5, 0.5],
    "Hamming": [0.54, 0.46],
    "Blackman": [0.42, 0.5, 0.08],
    "Blackman-Harris": [0.35875, 0.48829, 0.14128, 0.01168],
    "Flat-top": [0.21557895, 0.41663158, 0.277263158, 0.083578947, 0.006947368],
}
FFT_WINDOWS = list(_WIN_COEF)


def fft_window(name, n):
    k = np.arange(n)
    return sum(((-1) ** i) * a * np.cos(2 * np.pi * i * k / n) for i, a in enumerate(_WIN_COEF[name]))


def fft_spectrum(t, y, window="Hann", n=None, t0=None, t1=None, remove_dc=True):
    """Single-sided amplitude spectrum (peak amplitude of each sine) of y(t) between t0 and t1.
    Simulator time steps are not uniform, so the data is first interpolated onto n equal steps.
    -> (f, amp, dc, info)"""
    t, y = np.asarray(t, dtype=float), np.real(np.asarray(y))
    t0 = t[0] if t0 is None else t0
    t1 = t[-1] if t1 is None else t1
    m = np.isfinite(t) & np.isfinite(y) & (t >= min(t0, t1)) & (t <= max(t0, t1))
    ts, ys = t[m], y[m]
    if len(ts) < 8 or ts[-1] <= ts[0]:
        raise ValueError("Too few points in the chosen time window")
    span = float(ts[-1] - ts[0])
    if not n:
        n = int(2 ** np.ceil(np.log2(max(4096, 2 * len(ts)))))
    n = int(min(max(n, 64), 2 ** 21))
    tu = ts[0] + span * np.arange(n) / n                 # N points, the window is treated as one period
    yu = np.interp(tu, ts, ys)
    dc = float(np.mean(yu))
    if remove_dc:
        yu = yu - dc
    w = fft_window(window, n)
    Y = np.fft.rfft(yu * w)
    amp = np.abs(Y) / np.sum(w) * 2.0
    amp[0] /= 2.0
    if n % 2 == 0:
        amp[-1] /= 2.0
    f = np.fft.rfftfreq(n, d=span / n)
    return f, amp, dc, {"n": n, "span": span, "df": 1.0 / span, "fs": n / span, "samples": int(len(ts))}


def _refine_peak(f, amp, k):
    """Peak frequency and amplitude near bin k (parabola through the log magnitudes)."""
    if 1 <= k < len(amp) - 1 and amp[k - 1] > 0 and amp[k] > 0 and amp[k + 1] > 0:
        a, b, c = np.log(amp[k - 1]), np.log(amp[k]), np.log(amp[k + 1])
        den = a - 2 * b + c
        d = 0.5 * (a - c) / den if den != 0 else 0.0
        d = float(np.clip(d, -1, 1))
        return (k + d) * (f[1] - f[0]), float(np.exp(b - 0.25 * (a - c) * d))
    return float(f[k]), float(amp[k])


def fft_analyze(f, amp, f0=None, nharm=9):
    """Fundamental and harmonics -> dict(f0, a0, harmonics=[(n, f, a)], thd) (thd as a ratio).
    f0 None: the largest peak above the first few bins."""
    df = f[1] - f[0]
    if f0 is None:
        k0 = int(np.argmax(amp[3:])) + 3 if len(amp) > 4 else int(np.argmax(amp))
    else:
        k0 = int(round(f0 / df))
    k0 = max(1, min(k0, len(amp) - 2))
    # follow the local maximum so a rough f0 still finds the real peak
    lo, hi = max(1, k0 - 2), min(len(amp) - 1, k0 + 3)
    k0 = lo + int(np.argmax(amp[lo:hi]))
    fa, a0 = _refine_peak(f, amp, k0)
    harm = []
    for h in range(2, nharm + 2):
        kh = int(round(h * fa / df))
        if kh + 2 >= len(amp):
            break
        lo, hi = max(1, kh - 2), min(len(amp) - 1, kh + 3)
        k = lo + int(np.argmax(amp[lo:hi]))
        fh, ah = _refine_peak(f, amp, k)
        harm.append((h, fh, ah))
    thd = float(np.sqrt(sum(a * a for _, _, a in harm)) / a0) if a0 > 0 and harm else float("nan")
    return {"f0": fa, "a0": a0, "harmonics": harm, "thd": thd}


# folder the Open dialog starts in while no file is loaded
DEFAULT_DIR = r"C:\Design\c_T-coil\simulation\Qucs\Qucs_t-coil_sim\hdi_diff_tcoil_claude"


def run_gui(path=None):
    import tkinter as tk
    from tkinter import ttk, filedialog, messagebox
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

    class View:
        """One tab: figure + canvas + toolbar + its own mouse handlers."""

        def __init__(self, parent, kind, on_marker=None, on_cursor=None):
            self.kind = kind
            self.on_marker = on_marker
            self.on_cursor = on_cursor
            self._drag = None
            self._rb = None                # rubber-band zoom: [x0, y0, axes, patch or None]
            self.zoom_mode = "XY"          # wheel zoom: "XY" | "X only" | "Y only"
            self.fig = Figure(figsize=(8, 6), dpi=100)
            self.plotter = Plotter(self.fig) if kind == "xy" else SmithPlotter(self.fig)
            self.canvas = FigureCanvasTkAgg(self.fig, master=parent)
            self.toolbar = NavigationToolbar2Tk(self.canvas, parent)
            self.toolbar.update()
            self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
            self.canvas.mpl_connect("scroll_event", self.on_scroll)
            self.canvas.mpl_connect("button_press_event", self.on_click)
            self.canvas.mpl_connect("resize_event", self.on_resize)
            self.canvas.mpl_connect("motion_notify_event", self.on_motion)
            self.canvas.mpl_connect("button_release_event", self.on_release)

        # -- keep the user's zoom when the plot is rebuilt (signal added, Reload, option changed) --
        def _view_state(self):
            return [(a.get_ylabel(), a.get_xscale(), a.get_yscale(), tuple(a.get_xlim()), tuple(a.get_ylim()))
                    for a in self.fig.axes]

        def mark_auto(self):
            """Call right after a plot is built: remembers the automatic (unzoomed) view."""
            self._auto_view = self._view_state()

        def capture_view(self):
            """The current zoomed view, or None when the user did not zoom (the view is still the automatic one).
            Works when the number of axes changed (a twin axis appeared / disappeared) and when the figure is
            empty (all signals removed): the last zoom is then kept for the next plot."""
            cur, auto = self._view_state(), getattr(self, "_auto_view", None)
            if not cur:
                return getattr(self, "_last_zoom", None)
            if auto is None:
                return None
            ne = lambda p, q: not np.allclose(p, q, rtol=1e-9, atol=0)
            pool = {}
            for t in auto:
                pool.setdefault(t[0], []).append(t)
            zoomed = ne(cur[0][3], auto[0][3]) if auto else False          # X is shared by the stacked graphs
            for c in cur:
                items = pool.get(c[0])
                if items:
                    t = items.pop(0)
                    zoomed = zoomed or ne(c[3] + c[4], t[3] + t[4])
            if zoomed:
                self._last_zoom = cur
                return cur
            self._last_zoom = None
            return None

        def restore_view(self, saved, keep_y=True):
            """Re-apply a captured view: Y per axis with the same Y label and scale, X on every axis (it is shared)."""
            if not saved:
                return
            pool = {}
            for lab, xs, ys, xl, yl in saved:
                pool.setdefault(lab, []).append((xs, ys, xl, yl))
            for a in self.fig.axes:
                items = pool.get(a.get_ylabel())
                if items:
                    xs, ys, xl, yl = items.pop(0)
                else:
                    xs, ys, xl, yl = saved[0][1], None, saved[0][3], None
                if xs == a.get_xscale():
                    a.set_xlim(xl)
                if keep_y and ys is not None and ys == a.get_yscale():
                    a.set_ylim(yl)
            self.canvas.draw_idle()
            self.toolbar.push_current()                  # Back returns to the full view, Home too

        def refresh(self):
            self.canvas.draw_idle()
            self.toolbar.update()          # forget old zoom history ...
            self.toolbar.push_current()    # ... and make the fresh full view the "home" view

        def on_scroll(self, ev):
            ax = ev.inaxes
            if ax is None or ev.xdata is None:
                return
            factor = 0.8 if ev.button == "up" else 1.25
            key = ev.key or ""
            if self.kind == "smith":
                both, ctrl, shift = True, False, False
            else:
                st = getattr(getattr(ev, "guiEvent", None), "state", 0)
                st = st if isinstance(st, int) else 0
                ctrl = "control" in key or "ctrl" in key or bool(st & 0x4)     # Tk modifier bits
                shift = "shift" in key or bool(st & 0x1)
                if ctrl and shift:
                    ctrl = shift = False
                if not (ctrl or shift):                                       # the "Wheel zoom" selector
                    ctrl, shift = self.zoom_mode == "X only", self.zoom_mode == "Y only"
                both = not (ctrl or shift)
            if both or ctrl:
                ax.set_xlim(*zoomed_limits(ax.get_xlim(), ev.xdata, factor, ax.get_xscale() == "log"))
            if both or shift:
                group = self.plotter.group_of(ax) if self.kind == "xy" else [ax]
                for a in group:                      # twin Y axes zoom around the same screen point
                    yd = a.transData.inverted().transform((ev.x, ev.y))[1]
                    a.set_ylim(*zoomed_limits(a.get_ylim(), yd, factor, a.get_yscale() == "log"))
            self.canvas.draw_idle()

        def on_resize(self, ev):
            if hasattr(self.plotter, "relayout") and self.plotter.leg_fig is not None:
                self.plotter.relayout()

        def _over_legend(self, ev):
            legs = list(self.fig.legends) + [a.get_legend() for a in self.fig.axes if a.get_legend()]
            return any(lg.contains(ev)[0] for lg in legs)

        def _move_cursor(self, ev):
            pl = self.plotter
            x = pl.ax.transData.inverted().transform((ev.x, ev.y))[0]
            pl.set_cursor(self._drag, x)
            self.canvas.draw_idle()
            if self.on_cursor:
                self.on_cursor(pl)

        @staticmethod
        def _clip_px(ax, x, y):
            bb = ax.bbox
            return min(max(x, bb.x0), bb.x1), min(max(y, bb.y0), bb.y1)

        def on_motion(self, ev):
            if self._drag is not None and ev.x is not None:
                self._move_cursor(ev)
                return
            rb = self._rb
            if rb is None or ev.x is None:
                return
            x0, y0, ax, patch = rb
            if patch is None and (abs(ev.x - x0) < 5 and abs(ev.y - y0) < 5):
                return                                    # still a click, not a drag
            x1, y1 = self._clip_px(ax, ev.x, ev.y)
            inv = ax.transData.inverted()
            (dx0, dy0), (dx1, dy1) = inv.transform((x0, y0)), inv.transform((x1, y1))
            if patch is None:
                from matplotlib.patches import Rectangle
                patch = Rectangle((0, 0), 1, 1, fill=True, fc=(0.2, 0.4, 1.0, 0.12), ec="#1f4fd8",
                                  lw=1.2, ls="--", zorder=100, transform=ax.transData)
                ax.add_patch(patch)
                rb[3] = patch
            patch.set_xy((min(dx0, dx1), min(dy0, dy1)))
            patch.set_width(abs(dx1 - dx0))
            patch.set_height(abs(dy1 - dy0))
            self.canvas.draw_idle()

        def _finish_zoom(self, ev):
            """Left button released: zoom to the dashed rectangle, or (plain click) place the marker."""
            x0, y0, ax, patch = self._rb
            self._rb = None
            if patch is None:
                self.plotter.add_marker(x0, y0, ax)
                self.canvas.draw_idle()
                if self.on_marker and hasattr(self.plotter, "delta_text"):
                    self.on_marker(self.plotter)
                return
            patch.remove()
            x1, y1 = self._clip_px(ax, ev.x if ev.x is not None else x0, ev.y if ev.y is not None else y0)
            if abs(x1 - x0) < 3 or abs(y1 - y0) < 3:      # degenerate rectangle: ignore
                self.canvas.draw_idle()
                return
            group = self.plotter.group_of(ax) if self.kind == "xy" else [ax]
            inv = ax.transData.inverted()
            xa, xb = sorted((inv.transform((x0, y0))[0], inv.transform((x1, y1))[0]))
            ax.set_xlim(xa, xb)
            for a in group:                              # twin Y axes: the same screen rows
                ia = a.transData.inverted()
                ya, yb = sorted((ia.transform((x0, y0))[1], ia.transform((x1, y1))[1]))
                a.set_ylim(ya, yb)
            self.canvas.draw_idle()
            self.toolbar.push_current()                  # so the toolbar Back / Home buttons undo it

        def on_release(self, ev):
            self._drag = None
            if self._rb is not None:
                self._finish_zoom(ev)

        def on_click(self, ev):
            if str(self.toolbar.mode) or ev.x is None or self._over_legend(ev):
                return
            if self.kind == "xy":
                pl = self.plotter
                if ev.button == 3 and ev.inaxes is not None:        # right button: place / move a cursor
                    if pl.cursors[0] is None:
                        self._drag = 0
                    elif pl.cursors[1] is None:
                        self._drag = 1
                    else:                                           # a cursor zoomed out of view is brought back first
                        off = pl.offscreen_cursor()
                        self._drag = off if off is not None else pl.nearest_cursor(ev.x)[0]
                    self._move_cursor(ev)
                    return
                if ev.button == 1:                                   # left button right on a cursor line: drag it
                    st = getattr(getattr(ev, "guiEvent", None), "state", 0)
                    shift = "shift" in (ev.key or "") or (isinstance(st, int) and bool(st & 0x1))
                    near = None if shift else pl.nearest_cursor(ev.x)    # Shift + drag: zoom even over a cursor line
                    if near and near[1] <= 4:
                        self._drag = near[0]
                        return
            if ev.inaxes is None or ev.button != 1:
                return
            self._rb = [ev.x, ev.y, ev.inaxes, None]      # marker or rectangle zoom: decided on release

        def clear_markers(self):
            self.plotter.clear_markers()
            self.canvas.draw_idle()

    class App:
        HINT = ("Wheel: zoom (XY: Ctrl = X only, Shift = Y only)  |  Left drag: zoom (Shift on a cursor line)  |  "
                "Left click: point marker  |  Right click / drag: cursors A, B")
        HINT_T = ("Wheel: zoom (Ctrl = X only, Shift = Y only)  |  Left drag: zoom (Shift on a cursor line)  |  "
                  "Left click two points: Δt, 1/Δt, ΔV  |  Right click / drag: cursors A, B  |  Table = min/max/mean/RMS of the visible window")

        def __init__(self, root):
            self.root = root
            self.path, self.data = None, None
            self.math_defs = []            # (name, expression, axis side) of the Math variables of the open file
            self.circ_math = {}            # circuit key -> {name: (expression, side)}: Math follows the circuit to its other files
            self.circ_key = None
            self.term_defs = []            # (tag, z_ref, loads, z_new, names) of "Port loads..."
            root.title(f"RF results viewer {VERSION}")
            root.geometry("1250x760")

            top = ttk.Frame(root)
            top.pack(side="top", fill="x", padx=6, pady=4)
            ttk.Button(top, text="Open...", command=self.open_file).pack(side="left")
            ttk.Button(top, text="Reload", command=self.reload).pack(side="left", padx=(4, 4))
            ttk.Button(top, text="Reset view", command=self.replot).pack(side="left", padx=(0, 10))

            ttk.Label(top, text="X unit (CSV):").pack(side="left")
            self.xunit = tk.StringVar(value="Auto")
            cu = ttk.Combobox(top, textvariable=self.xunit, values=list(X_UNITS), state="readonly", width=6)
            cu.pack(side="left", padx=(2, 10))
            cu.bind("<<ComboboxSelected>>", lambda e: self.reload())

            self.logx = tk.BooleanVar(value=True)
            self.logy = tk.BooleanVar(value=False)
            self.grid = tk.BooleanVar(value=True)
            self.unwrap = tk.BooleanVar(value=False)
            self.by_family = tk.BooleanVar(value=True)
            self.ac_opts = ttk.Frame(top)            # options that only make sense for AC / frequency data
            self.ac_opts.pack(side="left")
            for text, var in (("Log X", self.logx), ("Log Y", self.logy), ("Unwrap phase", self.unwrap),
                              ("Separate S / Y / Z graphs", self.by_family)):
                ttk.Checkbutton(self.ac_opts, text=text, variable=var, command=self.replot).pack(side="left", padx=2)
            self.grid_cb = ttk.Checkbutton(top, text="Grid", variable=self.grid, command=self.replot)
            self.grid_cb.pack(side="left", padx=2)
            self.legend_v = tk.StringVar(value="Outside right")
            ttk.Label(top, text="Legend").pack(side="left", padx=(8, 2))
            lc = ttk.Combobox(top, textvariable=self.legend_v, values=["Outside right", "Inside", "Hidden"],
                              state="readonly", width=12)
            lc.pack(side="left")
            lc.bind("<<ComboboxSelected>>", lambda e: self.replot())
            self.zoom_v = tk.StringVar(value="XY")
            ttk.Label(top, text="Wheel zoom").pack(side="left", padx=(8, 2))
            zc = ttk.Combobox(top, textvariable=self.zoom_v, values=["XY", "X only", "Y only"],
                              state="readonly", width=7)
            zc.pack(side="left")

            def _set_zoom(e=None):
                for v in (self.xy, self.smith):
                    v.zoom_mode = self.zoom_v.get()
                zc.selection_clear()
            zc.bind("<<ComboboxSelected>>", _set_zoom)
            self.split = tk.BooleanVar(value=True)
            ttk.Checkbutton(top, text="Separate Y axis for V / I", variable=self.split,
                            command=self.replot).pack(side="left", padx=2)
            self.auto_reload = tk.BooleanVar(value=False)
            ttk.Checkbutton(top, text="Auto reload", variable=self.auto_reload).pack(side="left", padx=(8, 2))
            self._sig, self._pending = None, None
            root.after(1000, self._poll_file)
            self.cur_on = tk.BooleanVar(value=False)
            ttk.Checkbutton(top, text="Cursors A/B", variable=self.cur_on,
                            command=self.toggle_cursors).pack(side="left", padx=(8, 2))
            ttk.Button(top, text="Clear markers", command=self.clear_markers).pack(side="left", padx=10)

            top2 = ttk.Frame(root)
            top2.pack(side="top", fill="x", padx=6, pady=(0, 4))

            # --- Y axis limits of the XY graphs (empty = automatic)
            self.ymin_v, self.ymax_v = tk.StringVar(), tk.StringVar()
            yf = ttk.Frame(top2)
            yf.pack(side="right", padx=(8, 0))
            for text, var in (("Y min", self.ymin_v), ("Y max", self.ymax_v)):
                ttk.Label(yf, text=text).pack(side="left", padx=(6, 2))
                ey = ttk.Entry(yf, textvariable=var, width=7)
                ey.pack(side="left")
                ey.bind("<Return>", lambda e: self.replot())
                ey.bind("<FocusOut>", lambda e: self.replot())

            # --- AC bar (frequency-domain data)
            self.ac_bar = ttk.Frame(top2)
            self.ac_bar.pack(side="left")
            ttk.Label(self.ac_bar, text="XY graphs (stacked):").pack(side="left")
            self.panel_vars = {}
            for key, text in PANEL_CHOICES:
                v = tk.BooleanVar(value=key in ("dB", "Phase [deg]"))
                self.panel_vars[key] = v
                ttk.Checkbutton(self.ac_bar, text=text, variable=v, command=self.replot).pack(side="left", padx=2)
            self.last_kind = None
            ttk.Label(self.ac_bar, text="     Smith input:").pack(side="left")
            self.skind = tk.StringVar(value=SMITH_KINDS[0])
            cs = ttk.Combobox(self.ac_bar, textvariable=self.skind, values=SMITH_KINDS, state="readonly", width=15)
            cs.pack(side="left", padx=(2, 6))
            cs.bind("<<ComboboxSelected>>", lambda e: self.replot())
            ttk.Label(self.ac_bar, text="Z0 [ohm]:").pack(side="left")
            self.z0var = tk.StringVar(value="50")
            ez = ttk.Entry(self.ac_bar, textvariable=self.z0var, width=6)
            ez.pack(side="left", padx=(2, 8))
            ez.bind("<Return>", lambda e: self.replot())
            ez.bind("<FocusOut>", lambda e: self.replot())
            ttk.Label(self.ac_bar, text="Smith grid:").pack(side="left")
            self.sgrid = tk.StringVar(value=SMITH_GRIDS[0])
            cg = ttk.Combobox(self.ac_bar, textvariable=self.sgrid, values=SMITH_GRIDS, state="readonly", width=14)
            cg.pack(side="left", padx=(2, 6))
            cg.bind("<<ComboboxSelected>>", lambda e: self.replot())
            self.smith_sep = tk.BooleanVar(value=False)
            ttk.Checkbutton(self.ac_bar, text="Smith chart per S / Y / Z", variable=self.smith_sep,
                            command=self.replot).pack(side="left", padx=2)

            # --- TRAN bar (time-domain data); shown instead of the AC bar
            self.tr_bar = ttk.Frame(top2)
            ttk.Label(self.tr_bar, text="Time-domain (TRAN)   Layout:").pack(side="left")
            self.layout = tk.StringVar(value="Overlay")
            cl = ttk.Combobox(self.tr_bar, textvariable=self.layout, values=["Overlay", "Stacked"],
                              state="readonly", width=9)
            cl.pack(side="left", padx=(2, 12))
            cl.bind("<<ComboboxSelected>>", lambda e: self.replot())
            self.show_meas = tk.BooleanVar(value=True)
            ttk.Checkbutton(self.tr_bar, text="Measurements table (visible window)",
                            variable=self.show_meas, command=self._place_meas).pack(side="left", padx=4)
            ttk.Button(self.tr_bar, text="FFT...", command=self.open_fft).pack(side="left", padx=10)
            ttk.Button(self.tr_bar, text="Eye / TDECQ...", command=self.open_eye).pack(side="left")
            self.time_mode = None

            # status line and measurement table are packed BEFORE the body so they are never squeezed out
            self.status = tk.StringVar(value=self.HINT)
            ttk.Label(root, textvariable=self.status, anchor="w").pack(side="bottom", fill="x", padx=6, pady=2)
            self.meas_frame = ttk.Frame(root)
            cols = ("var", "min", "max", "pkpk", "mean", "rms")
            heads = {"var": "Variable", "min": "Min", "max": "Max", "pkpk": "Pk-Pk", "mean": "Mean", "rms": "RMS"}
            self.meas = ttk.Treeview(self.meas_frame, columns=cols, show="headings", height=3)
            for c in cols:
                self.meas.heading(c, text=heads[c])
                self.meas.column(c, width=200 if c == "var" else 110, anchor="w" if c == "var" else "e")
            self.meas.pack(fill="x")

            self.cur_frame = ttk.Frame(root)
            self.cur_head = tk.StringVar()
            ttk.Label(self.cur_frame, textvariable=self.cur_head, anchor="w",
                      font=("TkDefaultFont", 10, "bold")).pack(fill="x")
            jb = ttk.Frame(self.cur_frame)
            jb.pack(fill="x", pady=(0, 2))
            ttk.Label(jb, text="Jump cursor").pack(side="left")
            self.jump_c = tk.StringVar(value="A")
            ttk.Combobox(jb, textvariable=self.jump_c, values=["A", "B"], state="readonly",
                         width=3).pack(side="left", padx=3)
            ttk.Label(jb, text="to the").pack(side="left")
            ttk.Button(jb, text="Min", width=6, command=lambda: self.jump("min")).pack(side="left", padx=2)
            ttk.Button(jb, text="Max", width=6, command=lambda: self.jump("max")).pack(side="left", padx=2)
            ttk.Label(jb, text="of the curve selected in the table (first row if none), visible window only",
                      foreground="gray").pack(side="left", padx=6)
            gb = ttk.Frame(self.cur_frame)
            gb.pack(fill="x", pady=(0, 2))
            ttk.Label(gb, text="Go to:").pack(side="left")
            self.go_kind = tk.StringVar(value="Drop from max")
            ttk.Combobox(gb, textvariable=self.go_kind, values=GO_KINDS, state="readonly",
                         width=22).pack(side="left", padx=3)
            ttk.Label(gb, text="Level / dB:").pack(side="left", padx=(6, 0))
            self.go_level = tk.StringVar()
            ttk.Entry(gb, textvariable=self.go_level, width=9).pack(side="left", padx=3)
            ttk.Button(gb, text="◄", width=3, command=lambda: self.go(-1)).pack(side="left", padx=2)
            ttk.Button(gb, text="►", width=3, command=lambda: self.go(+1)).pack(side="left", padx=2)
            ttk.Label(gb, text="Level / dB: the drop in dB for the 'Drop' functions (empty = 3), the value for 'Level "
                               "crossing', the minimum height for Peaks / Valleys", foreground="gray").pack(side="left", padx=6)
            ccols = ("curve", "a", "b", "d", "i")
            cheads = {"curve": "Curve", "a": "Y at A", "b": "Y at B", "d": "Δ (B - A)",
                      "i": "Noise A→B (rms)"}
            cw = ttk.Frame(self.cur_frame)
            cw.pack(fill="x")
            csb = ttk.Scrollbar(cw, orient="vertical")
            self.cur_tab = ttk.Treeview(cw, columns=ccols, show="headings", height=3, yscrollcommand=csb.set)
            csb.config(command=self.cur_tab.yview)
            for c in ccols:
                self.cur_tab.heading(c, text=cheads[c])
                self.cur_tab.column(c, width=220 if c == "curve" else 140, anchor="w" if c == "curve" else "e")
            self.cur_tab.pack(side="left", fill="x", expand=True)
            csb.pack(side="left", fill="y")

            self.body = ttk.Frame(root)
            self.body.pack(side="top", fill="both", expand=True)
            body = self.body
            left = ttk.Frame(body)
            left.pack(side="left", fill="y", padx=(6, 0))
            ttk.Label(left, text="Variables (Ctrl/Shift = multi)").pack(anchor="w")
            fr = ttk.Frame(left)
            fr.pack(fill="x", pady=(0, 2))
            ttk.Label(fr, text="Filter:").pack(side="left")
            self.filter_v = tk.StringVar()
            fe = ttk.Entry(fr, textvariable=self.filter_v, width=14)
            fe.pack(side="left", fill="x", expand=True, padx=(3, 2))
            ttk.Button(fr, text="x", width=2, command=lambda: self.filter_v.set("")).pack(side="left")
            self.filter_v.trace_add("write", lambda *a: self._fill_list())
            fe.bind("<Escape>", lambda e: self.filter_v.set(""))
            self._shown = []
            self._fresh_view, self._ysig = True, ("", "")     # zoom is kept across replots unless a new file / mode
            self.sel = set()               # names of the selected variables (also those hidden by the filter)
            self.file_order = []           # variable names in the order of the file (plot order)
            bf = ttk.Frame(left)
            bf.pack(side="bottom", fill="x", pady=(3, 0))
            ttk.Button(bf, text="Select all", command=self.select_all).pack(side="left", expand=True, fill="x")
            ttk.Button(bf, text="Clear", command=self.select_none).pack(side="left", expand=True, fill="x")
            bf2 = ttk.Frame(left)
            bf2.pack(side="bottom", fill="x", pady=(3, 0))
            ttk.Button(bf2, text="Math...", command=self.open_math).pack(side="left", expand=True, fill="x")
            ttk.Button(bf2, text="Remove math", command=self.remove_selected_math).pack(side="left", expand=True, fill="x")
            bf2n = ttk.Frame(left)
            bf2n.pack(side="bottom", fill="x", pady=(3, 0))
            ttk.Button(bf2n, text="Noise contributors...", command=self.open_noise).pack(side="left", expand=True, fill="x")
            bf3 = ttk.Frame(left)
            bf3.pack(side="bottom", fill="x", pady=(3, 0))
            ttk.Button(bf3, text="Port loads (R, L, C)...", command=self.open_loads).pack(side="left", expand=True, fill="x")
            bf4 = ttk.Frame(left)
            bf4.pack(side="bottom", fill="x", pady=(3, 0))
            ttk.Button(bf4, text="Save selected as CSV...", command=self.save_csv).pack(side="left", expand=True, fill="x")
            bf5 = ttk.Frame(left)
            bf5.pack(side="bottom", fill="x", pady=(3, 0))
            ttk.Button(bf5, text="Eye diagram...", command=lambda: self.open_eye() if self.time_mode
                       else self.open_s21_eye()).pack(side="left", expand=True, fill="x")
            bf6 = ttk.Frame(left)
            bf6.pack(side="bottom", fill="x", pady=(3, 0))
            ttk.Button(bf6, text="Matched filter SNR...", command=self.open_snr).pack(side="left", expand=True, fill="x")
            lf = ttk.Frame(left)
            lf.pack(fill="y", expand=True)
            sb = ttk.Scrollbar(lf, orient="vertical")
            self.lb = tk.Listbox(lf, selectmode="extended", exportselection=False,
                                 width=24, yscrollcommand=sb.set)
            sb.config(command=self.lb.yview)
            self.lb.pack(side="left", fill="y", expand=True)
            sb.pack(side="left", fill="y")
            self.lb.bind("<<ListboxSelect>>", lambda e: self.on_list_select())

            self.nb = ttk.Notebook(body)
            self.nb.pack(side="left", fill="both", expand=True)
            self.f_xy, self.f_sm = ttk.Frame(self.nb), ttk.Frame(self.nb)
            self.nb.add(self.f_xy, text="  XY  ")
            self.nb.add(self.f_sm, text="  Smith chart  ")
            self.xy = View(self.f_xy, "xy", on_marker=self.show_delta, on_cursor=self.show_cursors)
            self.smith = View(self.f_sm, "smith")

        # -- data ---------------------------------------------------------------
        def open_file(self):
            start = os.path.dirname(self.path) if self.path else DEFAULT_DIR
            if not os.path.isdir(start):
                start = os.getcwd()
            p = filedialog.askopenfilename(
                title="Open results file", initialdir=start,
                filetypes=[("Qucs-S / QSPICE / LTspice / ngspice / CSV results", "*.dat *.ngspice *.qraw *.raw *.csv *.txt"),
                           ("All files", "*.*")])
            if p:
                self.load(p)

        def _file_sig(self):
            try:
                st = os.stat(self.path)
                return (st.st_mtime_ns, st.st_size)
            except (OSError, TypeError):
                return None

        def _poll_file(self):
            """'Auto reload': follow a file the simulator is writing (reload when it stopped changing)."""
            try:
                if self.auto_reload.get() and self.path:
                    sig = self._file_sig()
                    if sig and sig != self._sig:
                        if sig == self._pending:               # unchanged for one more second: the write is done
                            self._pending = None
                            self.load(self.path, quiet=True)
                            self._sig = self._file_sig()
                        else:
                            self._pending = sig
                    else:
                        self._pending = None
            finally:
                self.root.after(1000, self._poll_file)

        def reload(self):
            if self.path:
                self.load(self.path)

        def load(self, p, quiet=False):
            try:
                auto_trim(p)
                data = load_any(p, self.xunit.get())
            except Exception as e:
                if quiet:
                    return False
                messagebox.showerror("Error reading file", f"{p}\n\n{e}")
                return False
            if data.op:                                   # operating point: show the numbers, keep the current plot
                self.show_op(p, data.op)
                return
            rename_circuit_traces(data)
            compare = COMPARE[0] and compare_view(data)
            key = circuit_key(p)
            if p == self.path:                            # reload: the current definitions
                defs = list(self.math_defs)
            else:                                         # another file: the Math of the same circuit (AC -> NOISE ...)
                defs = [(nm, ex, sd) for nm, (ex, sd) in self.circ_math.get(key, {}).items()]
            self.circ_key = key
            self.math_defs = []
            for nm, ex, sd in defs:                        # kept when the file is reloaded or its circuit comes back
                try:
                    add_math(data, nm, ex, sd)
                    self.math_defs.append((nm, ex, sd))
                except Exception:
                    pass                                   # does not fit this analysis; stays stored for the others
            if p != self.path and not compare:            # a newly opened file gets the AUTO_MATH dB curves
                self.math_defs += add_auto_math(data)
            tdefs = self.term_defs if p == self.path else []
            self.term_defs = []
            for tg, zr, ld, zn, _nm, sc in tdefs:           # keep the port loads when the same file is reloaded
                try:
                    self.term_defs.append((tg, zr, ld, zn, add_terminated(data, tg, zr, ld, zn, sc), sc))
                except Exception:
                    pass
            names = plottable_names(data)
            if not names:
                messagebox.showwarning("Nothing to plot", "No plottable variables found in this file.")
                return
            pre_real = False
            old = set(self.sel)                          # a reload keeps the selection; the first open selects nothing
            if p != self.path and PRESELECT:             # --select on the command line: tick these on the first open
                want = {w.lower() for w in PRESELECT}
                old = {n for n in names if n.lower() in want or n.lower().split(".", 1)[-1] in want}
                PRESELECT.clear()
                pre_real = bool(old)                     # the picked curves are already in dB: show them as "Real"
            if compare and p != self.path:               # compare view: all six ticked
                old, pre_real = set(names), True
            if p != self.path:
                self._reset_cursors()
                self._fresh_view = True
            self.path, self.data = p, data
            self.file_order = names
            self.sel = {n for n in names if n in old}
            self._fill_list()
            self.logx.set("freq" in data.deps[names[0]][0][0].lower() and not data.x_lin)
            self.root.title(f"RF results viewer {VERSION} - {os.path.basename(p)}")
            self._sig = self._file_sig()
            self._apply_mode()
            self._auto_panels()
            if pre_real:
                for k, v in self.panel_vars.items():
                    v.set(k == "Real")
            self.replot()

        # -- FFT ----------------------------------------------------------------
        def open_fft(self):
            pl = self.xy.plotter
            curves = [(lb, x, y) for lb, x, y, _ in pl.curves]
            if not self.data or not self.time_mode or not curves:
                messagebox.showinfo("FFT", "FFT works on time-domain (TRAN) data: select variables first.")
                return
            dlg = tk.Toplevel(self.root)
            dlg.title("FFT - " + os.path.basename(self.path or ""))
            dlg.geometry("1100x760")
            fig = Figure(figsize=(8, 4.6), dpi=100)
            ax = fig.add_subplot(111)

            ctl = ttk.Frame(dlg)
            ctl.pack(side="top", fill="x", padx=6, pady=4)
            lf = ttk.Frame(ctl)
            lf.pack(side="left")
            ttk.Label(lf, text="Curves (Ctrl/Shift = several)").pack(anchor="w")
            lbx = tk.Listbox(lf, selectmode="extended", height=6, width=30, exportselection=False)
            sbx = ttk.Scrollbar(lf, orient="vertical", command=lbx.yview)
            lbx.config(yscrollcommand=sbx.set)
            lbx.pack(side="left")
            sbx.pack(side="left", fill="y")
            for lb, _, _ in curves:
                lbx.insert("end", lb)
            lbx.selection_set(0)

            v_win = tk.StringVar(value="Hann")
            v_n = tk.StringVar(value="Auto")
            v_vis = tk.BooleanVar(value=True)
            v_dc = tk.BooleanVar(value=True)
            v_log = tk.BooleanVar(value=True)
            v_db = tk.BooleanVar(value=True)
            v_fmax, v_f0, v_nh = tk.StringVar(), tk.StringVar(), tk.StringVar(value="9")
            msg = tk.StringVar()

            g = ttk.Frame(ctl)
            g.pack(side="left", padx=12)

            def row(r, c, label, widget):
                ttk.Label(g, text=label).grid(row=r, column=c * 2, sticky="e", padx=(8, 2), pady=1)
                widget.grid(row=r, column=c * 2 + 1, sticky="w", pady=1)

            row(0, 0, "Window", ttk.Combobox(g, textvariable=v_win, values=FFT_WINDOWS, state="readonly", width=15))
            row(1, 0, "Points", ttk.Combobox(g, textvariable=v_n, state="readonly", width=9,
                                             values=["Auto", "4096", "16384", "65536", "262144", "1048576"]))
            row(0, 1, "Fundamental f0 [Hz]", ttk.Entry(g, textvariable=v_f0, width=11))
            row(1, 1, "Harmonics (THD)", ttk.Spinbox(g, from_=2, to=40, textvariable=v_nh, width=5))
            row(0, 2, "Max frequency [Hz]", ttk.Entry(g, textvariable=v_fmax, width=11))
            ttk.Checkbutton(g, text="Only the visible time window", variable=v_vis).grid(row=2, column=0, columnspan=3, sticky="w", padx=8)
            ttk.Checkbutton(g, text="Remove DC", variable=v_dc).grid(row=2, column=3, sticky="w")
            ttk.Checkbutton(g, text="Log frequency", variable=v_log).grid(row=2, column=4, sticky="w", padx=8)
            ttk.Checkbutton(g, text="Amplitude in dB", variable=v_db).grid(row=2, column=5, sticky="w")
            ttk.Button(ctl, text="Compute", command=lambda: compute()).pack(side="right", padx=6)
            ttk.Label(dlg, textvariable=msg, anchor="w", foreground="gray").pack(side="top", fill="x", padx=8)

            tab = ttk.Treeview(dlg, columns=("c", "f0", "a0", "dc", "thd", "thdb", "h"), show="headings", height=4)
            for c, h, w in (("c", "Curve", 230), ("f0", "Fundamental", 110), ("a0", "Amplitude (peak)", 120),
                            ("dc", "DC", 90), ("thd", "THD", 90), ("thdb", "THD [dB]", 80), ("h", "Harmonics: 2nd, 3rd, 4th, 5th (dBc)", 360)):
                tab.heading(c, text=h)
                tab.column(c, width=w, anchor="w" if c in ("c", "h") else "e")
            tab.pack(side="bottom", fill="x", padx=6, pady=4)

            # cursors A / B: right click places / moves, a line can be dragged; the table gives the values and the difference
            cur, cart, spec = [None, None], [], []
            rb, drag = {"s": None}, {"k": None}
            v_cur, cinfo = tk.StringVar(value="A"), tk.StringVar()
            ctab = ttk.Treeview(dlg, columns=("c", "a", "b", "d"), show="headings", height=3)
            for c, h, w in (("c", "Curve", 260), ("a", "Value at A", 140), ("b", "Value at B", 140), ("d", "B - A", 140)):
                ctab.heading(c, text=h)
                ctab.column(c, width=w, anchor="w" if c == "c" else "e")
            ctab.pack(side="bottom", fill="x", padx=6)
            cbar = ttk.Frame(dlg)
            cbar.pack(side="bottom", fill="x", padx=6, pady=(2, 0))
            ttk.Label(cbar, text="Cursor").pack(side="left")
            ttk.Combobox(cbar, textvariable=v_cur, values=["A", "B"], state="readonly", width=3).pack(side="left", padx=3)
            ttk.Button(cbar, text="Max", width=6, command=lambda: jump("max")).pack(side="left", padx=2)
            ttk.Button(cbar, text="Min", width=6, command=lambda: jump("min")).pack(side="left", padx=2)
            ttk.Button(cbar, text="Clear cursors", command=lambda: clear_cur()).pack(side="left", padx=8)
            ttk.Button(cbar, text="Full view", command=lambda: compute()).pack(side="left", padx=2)
            ttk.Label(cbar, textvariable=cinfo).pack(side="left", padx=10)

            canvas = FigureCanvasTkAgg(fig, master=dlg)
            tb = NavigationToolbar2Tk(canvas, dlg, pack_toolbar=False)
            tb.update()
            tb.pack(side="top", fill="x")
            canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
            note = {"a": None}

            fmt_f = lambda v: EngFormatter(unit="Hz", places=5, sep="")(v)
            fmt_a = lambda v: f"{v:.4g} dB" if v_db.get() else EngFormatter(places=4, sep="")(v)

            def fill_ctab():
                sel = ctab.selection()
                ctab.delete(*ctab.get_children())
                xa, xb = cur
                if xa is None and xb is None:
                    cinfo.set("")
                    return
                head = "A: " + ("-" if xa is None else fmt_f(xa)) + "     B: " + ("-" if xb is None else fmt_f(xb))
                if xa is not None and xb is not None:
                    head += f"     Δf = {fmt_f(abs(xb - xa))}"
                    if xa > 0 and xb > 0:
                        head += f"   (B/A = {max(xa, xb) / min(xa, xb):.4g}x = {abs(np.log2(xb / xa)):.3g} oct)"
                cinfo.set(head)
                for i, (lb, f, yy) in enumerate(spec):
                    ok = np.isfinite(yy)
                    v = [None if (c is None or not ok.any() or c < f[ok][0] or c > f[ok][-1])
                         else float(np.interp(c, f[ok], yy[ok])) for c in (xa, xb)]
                    d = None if None in v else v[1] - v[0]
                    ctab.insert("", "end", iid=str(i), values=(
                        lb, "-" if v[0] is None else fmt_a(v[0]), "-" if v[1] is None else fmt_a(v[1]),
                        "-" if d is None else (f"{d:.4g} dB" if v_db.get() else EngFormatter(places=4, sep="")(d))))
                if sel and ctab.exists(sel[0]):
                    ctab.selection_set(sel[0])
                ctab.configure(height=max(1, min(len(spec), 5)))

            def draw_cur():
                for a in cart:
                    try:
                        a.remove()
                    except Exception:
                        pass
                cart.clear()
                xl, yl = ax.get_xlim(), ax.get_ylim()
                for k, (nm, col) in enumerate(zip("AB", ("#d62728", "#2ca02c"))):
                    if cur[k] is None:
                        continue
                    cart.append(ax.axvline(cur[k], color=col, lw=1.3, ls="--", label="_cursor" + nm))
                    cart.append(ax.text(cur[k], 1.0, nm, transform=ax.get_xaxis_transform(), color=col,
                                        ha="center", va="bottom", fontweight="bold"))
                ax.set_xlim(xl)                               # a cursor must never change the view
                ax.set_ylim(yl)
                fill_ctab()
                canvas.draw_idle()

            def clear_cur():
                cur[0] = cur[1] = None
                draw_cur()

            def nearest_cur(px):
                best = None
                for k, x in enumerate(cur):
                    if x is None:
                        continue
                    p = ax.transData.transform((x, 0))[0]
                    if np.isfinite(p) and (best is None or abs(p - px) < best[1]):
                        best = (k, abs(p - px))
                return best

            def jump(kind):
                if not spec:
                    return
                sel = ctab.selection()
                lb, f, yy = spec[int(sel[0]) if sel else 0]
                lo, hi = sorted(ax.get_xlim())
                m = np.isfinite(yy) & (f >= lo) & (f <= hi)
                if not m.any():
                    return
                k = int(np.argmax(yy[m]) if kind == "max" else np.argmin(yy[m]))
                cur["AB".index(v_cur.get())] = float(f[m][k])
                draw_cur()

            def move_cur(ev):
                cur[drag["k"]] = float(ax.transData.inverted().transform((ev.x, ev.y))[0])
                draw_cur()

            def compute(*_):
                ax.clear()
                tab.delete(*tab.get_children())
                note["a"] = None
                spec.clear()
                cart.clear()
                sel = list(lbx.curselection()) or [0]
                t_lo, t_hi = (sorted(self.xy.plotter.ax.get_xlim()) if v_vis.get() else (None, None))
                try:
                    n = None if v_n.get() == "Auto" else int(v_n.get())
                    f0_in = float(v_f0.get()) if v_f0.get().strip() else None
                    fmax = float(v_fmax.get()) if v_fmax.get().strip() else None
                    nh = max(2, min(40, int(float(v_nh.get() or 9))))
                except ValueError:
                    msg.set("Numbers are expected in Points / f0 / Max frequency / Harmonics")
                    canvas.draw_idle()
                    return
                info = None
                for j, i in enumerate(sel):
                    lb, x, y = curves[i]
                    try:
                        f, amp, dc, info = fft_spectrum(x, y, v_win.get(), n, t_lo, t_hi, v_dc.get())
                    except ValueError as e:
                        msg.set(f"{lb}: {e}")
                        continue
                    res = fft_analyze(f, amp, f0_in, nh)
                    col = f"C{j % 10}"
                    fp, ap = f[1:], amp[1:]
                    if v_db.get():
                        with np.errstate(divide="ignore"):
                            yy = np.where(ap > 0, 20 * np.log10(np.where(ap > 0, ap, 1.0)), np.nan)
                    else:
                        yy = ap
                    ax.plot(fp, yy, color=col, lw=1.0, label=lb)
                    spec.append((lb, np.asarray(fp, dtype=float), np.asarray(yy, dtype=float)))
                    pts = [(res["f0"], res["a0"])] + [(fh, ah) for _, fh, ah in res["harmonics"]]
                    pf = np.array([p[0] for p in pts])
                    pa = np.array([p[1] for p in pts])
                    ax.plot(pf, 20 * np.log10(np.maximum(pa, 1e-300)) if v_db.get() else pa, "o", ms=4, color=col, mfc="none")
                    dbc = lambda a: f"{20 * np.log10(max(a, 1e-300) / res['a0']):.1f}"
                    hs = ", ".join(dbc(a) for _, _, a in res["harmonics"][:4])
                    thd = res["thd"]
                    tab.insert("", "end", values=(
                        lb, EngFormatter(unit="Hz", places=4, sep="")(res["f0"]),
                        EngFormatter(places=4, sep="")(res["a0"]), EngFormatter(places=3, sep="")(dc),
                        "-" if np.isnan(thd) else f"{100 * thd:.4g} %", "-" if np.isnan(thd) or thd <= 0 else f"{20 * np.log10(thd):.1f}", hs))
                ax.set_xlabel("Frequency")
                ax.set_ylabel("Amplitude [dB re 1 unit, peak]" if v_db.get() else "Amplitude (peak)")
                ax.set_xscale("log" if v_log.get() else "linear")
                if v_log.get():
                    ax.xaxis.set_major_formatter(EngLogFormatter(unit="Hz"))
                    ax.xaxis.set_minor_formatter(EngLogFormatter(unit="Hz"))
                else:
                    ax.xaxis.set_major_formatter(EngFormatter(unit="Hz"))
                if info:
                    top = fmax if fmax else info["fs"] / 2
                    ax.set_xlim(info["df"] if v_log.get() else 0, top)
                    if v_db.get():
                        ymax = ax.get_ylim()[1]
                        ax.set_ylim(max(ax.get_ylim()[0], ymax - 160), ymax + 5)
                    msg.set(f"{info['samples']} simulator points in the window -> {info['n']} equal steps; "
                            f"window {EngFormatter(unit='s')(info['span'])}, resolution {EngFormatter(unit='Hz')(info['df'])}, "
                            f"Nyquist {EngFormatter(unit='Hz')(info['fs'] / 2)}.   Click a point for its values; drag = zoom, wheel = zoom (Ctrl: X only, Shift: Y only); "
                            "right click = cursors A / B (drag a line to move it).  "
                            "THD is exact when the window holds whole periods (zoom the main graph first).")
                ax.grid(True, which="both", alpha=0.4)
                if ax.get_lines():
                    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), borderaxespad=0,
                              fontsize=8).set_draggable(True)
                fig.tight_layout()
                for k in (0, 1):
                    if cur[k] is not None and v_log.get() and cur[k] <= 0:
                        cur[k] = None
                draw_cur()
                tb.update()                                   # forget the old zoom history ...
                tb.push_current()                             # ... the fresh full view is the Home view

            def annotate_at(px, py):
                hit = nearest_point(ax, px, py)
                if hit is None:
                    return
                label, hx, hy = hit
                if note["a"] is not None:
                    try:
                        note["a"].remove()
                    except Exception:
                        pass
                val = f"{hy:.5g} dB" if v_db.get() else EngFormatter(places=4, sep="")(hy)
                note["a"] = ax.annotate(f"{label}\n{EngFormatter(unit='Hz', places=5, sep='')(hx)}\n{val}", (hx, hy),
                                        xytext=(12, 12), textcoords="offset points", fontsize=8,
                                        bbox=dict(boxstyle="round", fc="lightyellow", ec="gray"),
                                        arrowprops=dict(arrowstyle="->"))
                canvas.draw_idle()

            def on_press(ev):
                if str(tb.mode) or ev.x is None or ev.inaxes is not ax:
                    return
                if ev.button == 3:                            # right button: place / move a cursor
                    if cur[0] is None:
                        drag["k"] = 0
                    elif cur[1] is None:
                        drag["k"] = 1
                    else:
                        drag["k"] = nearest_cur(ev.x)[0]
                    move_cur(ev)
                    return
                if ev.button != 1:
                    return
                st = getattr(getattr(ev, "guiEvent", None), "state", 0)
                shift = "shift" in (ev.key or "") or (isinstance(st, int) and bool(st & 0x1))
                near = None if shift else nearest_cur(ev.x)
                if near and near[1] <= 4:                     # left button on a cursor line: drag it
                    drag["k"] = near[0]
                    return
                rb["s"] = [ev.x, ev.y, None]                  # value marker or rectangle zoom: decided on release

            def on_motion(ev):
                if drag["k"] is not None and ev.x is not None:
                    move_cur(ev)
                    return
                r = rb["s"]
                if r is None or ev.x is None:
                    return
                x0, y0, patch = r
                if patch is None and abs(ev.x - x0) < 5 and abs(ev.y - y0) < 5:
                    return                                    # still a click
                bb = ax.bbox
                x1, y1 = min(max(ev.x, bb.x0), bb.x1), min(max(ev.y, bb.y0), bb.y1)
                inv = ax.transData.inverted()
                (a0, b0), (a1, b1) = inv.transform((x0, y0)), inv.transform((x1, y1))
                if patch is None:
                    from matplotlib.patches import Rectangle
                    patch = Rectangle((0, 0), 1, 1, fill=True, fc=(0.2, 0.4, 1.0, 0.12), ec="#1f4fd8",
                                      lw=1.2, ls="--", zorder=100, transform=ax.transData)
                    ax.add_patch(patch)
                    r[2] = patch
                patch.set_xy((min(a0, a1), min(b0, b1)))
                patch.set_width(abs(a1 - a0))
                patch.set_height(abs(b1 - b0))
                canvas.draw_idle()

            def on_release(ev):
                drag["k"] = None
                r, rb["s"] = rb["s"], None
                if r is None:
                    return
                x0, y0, patch = r
                if patch is None:
                    annotate_at(x0, y0)
                    return
                patch.remove()
                bb = ax.bbox
                x1 = min(max(ev.x if ev.x is not None else x0, bb.x0), bb.x1)
                y1 = min(max(ev.y if ev.y is not None else y0, bb.y0), bb.y1)
                if abs(x1 - x0) < 3 or abs(y1 - y0) < 3:
                    canvas.draw_idle()
                    return
                inv = ax.transData.inverted()
                (a0, b0), (a1, b1) = inv.transform((x0, y0)), inv.transform((x1, y1))
                ax.set_xlim(*sorted((a0, a1)))
                ax.set_ylim(*sorted((b0, b1)))
                canvas.draw_idle()
                tb.push_current()                             # Back / Home of the toolbar undo it

            def on_scroll(ev):
                if ev.inaxes is not ax or ev.xdata is None:
                    return
                factor = 0.8 if ev.button == "up" else 1.25
                st = getattr(getattr(ev, "guiEvent", None), "state", 0)
                st = st if isinstance(st, int) else 0
                key = ev.key or ""
                ctrl = "control" in key or "ctrl" in key or bool(st & 0x4)
                shift = "shift" in key or bool(st & 0x1)
                if ctrl and shift:
                    ctrl = shift = False
                if not shift:
                    ax.set_xlim(*zoomed_limits(ax.get_xlim(), ev.xdata, factor, ax.get_xscale() == "log"))
                if not ctrl:
                    ax.set_ylim(*zoomed_limits(ax.get_ylim(), ev.ydata, factor, False))
                canvas.draw_idle()

            canvas.mpl_connect("button_press_event", on_press)
            canvas.mpl_connect("motion_notify_event", on_motion)
            canvas.mpl_connect("button_release_event", on_release)
            canvas.mpl_connect("scroll_event", on_scroll)
            for w in g.winfo_children():
                if isinstance(w, (ttk.Combobox, ttk.Spinbox)):
                    w.bind("<<ComboboxSelected>>", compute)
                    w.bind("<Return>", compute)
                elif isinstance(w, ttk.Entry):
                    w.bind("<Return>", compute)
                elif isinstance(w, ttk.Checkbutton):
                    w.configure(command=compute)
            lbx.bind("<<ListboxSelect>>", compute)
            compute()

        # -- eye / TDECQ --------------------------------------------------------
        def open_eye(self):
            if not self.data or not self.time_mode:
                messagebox.showinfo("Eye / TDECQ", "Eye diagrams work on time-domain (TRAN) data.")
                return
            try:
                import eye_view
            except ImportError:
                messagebox.showinfo("Eye / TDECQ", "The module eye_view.py was not found next to rf_viewer.py.\n"
                                    "Copy eye_view.py into the same folder.")
                return
            curves = {}
            for nm in plottable_names(self.data):
                if self.data.deps[nm][0][0].lower() != "time":
                    continue
                for label, x, y, *_ in build_series(self.data, nm)[1]:
                    t, first = np.unique(np.real(x), return_index=True)
                    curves[label] = (t, np.real(y)[first])
            eye_view.EyeWindow(self.root, eye_view.Path(self.path).resolve(), curves)

        # -- math ---------------------------------------------------------------
        def open_snr(self):
            """Matched-filter SNR of a pulse: VI (CSV), VO (TRAN) and the receiver noise density (NOISE) -> matched_snr.py."""
            try:
                import matched_snr
            except ImportError as e:
                messagebox.showinfo("Matched filter SNR", f"matched_snr.py could not be loaded ({e}).\n"
                                    "It must be next to rf_viewer.py.")
                return
            matched_snr.MatchedSnrWindow(self.root, load_any, build_series, plottable_names,
                                         cur_path=self.path, cur_data=self.data,
                                         evalexpr=lambda d, ex: (add_math(d, "VO_expr", ex), "VO_expr")[1],
                                         parse_number=parse_level)

        def open_s21_eye(self):
            """Eye of a random pattern through the complex S21 curves (frequency-domain data)."""
            if not self.data:
                return
            curves = dict(getattr(self.data, "eye_tf", {}))
            if not curves:                               # any other file: the ticked complex curves
                names = self.selected_names()
                if not any(np.iscomplexobj(self.data.deps[n][1]) and np.any(np.imag(self.data.deps[n][1]))
                           for n in names):              # nothing suitable ticked: take S21 itself
                    names = [n for n in plottable_names(self.data) if n.lower() in ("s21", "ac.s21")]
                for nm in names:
                    if "freq" not in self.data.deps[nm][0][0].lower():
                        continue
                    for label, x, y, *_ in build_series(self.data, nm)[1]:
                        f, first = np.unique(np.real(x), return_index=True)
                        if np.iscomplexobj(y) and np.any(np.imag(y)) and len(f) > 2:
                            curves[label] = (f, np.asarray(y)[first])
            if not curves or len(curves) > 4:
                messagebox.showinfo("Eye from S21", "Tick 1 to 4 complex transfer curves (S21, not the dB "
                                                    "version) in the variable list, then press the button again.")
                return
            loads = {}                                   # S11 of the same circuit, for the ADS driver option
            for label in curves:
                want = re.sub("s21", "s11", label, flags=re.I)
                var = next((n for n in self.data.deps if n.lower() == want.lower() and n != label), None)
                if var and np.iscomplexobj(self.data.deps[var][1]):
                    x, y = build_series(self.data, var)[1][0][1:3]
                    f, first = np.unique(np.real(x), return_index=True)
                    loads[label] = (f, np.asarray(y)[first])
            try:
                import eye_s21
            except ImportError as e:
                messagebox.showinfo("Eye from S21", f"The eye window could not be started ({e}).\n"
                                    "It needs eye_s21.py next to rf_viewer.py and  pip install scipy.")
                return
            eye_s21.S21EyeWindow(self.root, os.path.abspath(self.path), curves,
                                 getattr(self.data, "eye_formula", None), loads)

        def _refresh_names(self, select=None):
            names = plottable_names(self.data)
            self.file_order = names
            self.sel = ({select} if select else set(self.sel)) & set(names)
            self._fill_list()
            self.time_mode = None
            self._apply_mode()
            self._auto_panels()
            self.replot()

        def remove_selected_math(self):
            if not self.data:
                return
            gone = [n for n in self.selected_names() if n in self.data.custom]
            if not gone:
                messagebox.showinfo("Remove math", "Select one of the variables created with Math... first.")
                return
            for n in gone:
                remove_math(self.data, n)
            self.math_defs = [d for d in self.math_defs if d[0] not in gone]
            for n in gone:
                self.circ_math.get(self.circ_key, {}).pop(n, None)
            for d in list(self.term_defs):                  # removing one variable of a port-load set removes the set
                if any(n in gone for n in d[4]):
                    for n in d[4]:
                        remove_math(self.data, n)
                    self.term_defs.remove(d)
            self._refresh_names()

        def save_csv(self):
            """Save the selected variables (including Math and Port-load variables) as a CSV file."""
            if not self.data:
                messagebox.showinfo("Save CSV", "Open a results file first.")
                return
            names = self.selected_names()
            if not names:
                messagebox.showinfo("Save CSV", "Select the variables to save in the list first\n"
                                    "(Select all saves everything).")
                return
            stem = os.path.splitext(os.path.basename(self.path or "results"))[0]
            p = filedialog.asksaveasfilename(
                title="Save selected variables as CSV", defaultextension=".csv",
                initialdir=os.path.dirname(self.path) if self.path else os.getcwd(),
                initialfile=f"{stem}_selected.csv", filetypes=[("CSV file", "*.csv"), ("All files", "*.*")])
            if not p:
                return
            try:
                series, xname = [], None
                for nm in names:
                    xn, curves = build_series(self.data, nm)
                    xname = xname or xn
                    series += curves
                ncol, nrow = export_csv(p, series, xname or "x", self.path or "")
            except Exception as e:
                messagebox.showerror("Save CSV", f"{p}\n\n{e}")
                return
            self.status.set(f"Saved {len(series)} curves ({ncol} columns, {nrow} rows) to {p}")

        def open_loads(self):
            """Connect a real load (R, L, C, series / parallel) to any port, after the simulation."""
            if not self.data:
                messagebox.showinfo("Port loads", "Open a results file first.")
                return
            ports = s_ports(self.data)
            if not ports:
                messagebox.showinfo("Port loads", "This file has no S-parameters named S11, S21, ...")
                return
            n = max(max(i, j) for i, j in ports)
            refs, src = reference_from_touchstone(self.path or "", n)
            dlg = tk.Toplevel(self.root)
            dlg.title("Port loads - terminate ports with R, L, C")
            dlg.transient(self.root)
            ttk.Label(dlg, text=("Leave 'Load' empty to keep a port as a port. A port with a load disappears from the "
                                 "result; the other ports are calculated with that load connected.\n"
                                 "'Z ref' is the impedance the simulation used for that port"
                                 + (f" (read from {src})." if src else " (not found next to the file: check it!).")),
                      justify="left", wraplength=640).pack(anchor="w", padx=8, pady=(8, 4))
            tb = ttk.Frame(dlg)
            tb.pack(fill="x", padx=8)
            for c, t in enumerate(("Port", "Z ref [ohm]", "Load  (e.g.  C=20f   L=1n   R=100   C=20f,R=2   par,R=1k,C=20f   open   short)")):
                ttk.Label(tb, text=t).grid(row=0, column=c, sticky="w", padx=3)
            zv, lv = [], []
            for k in range(n):
                ttk.Label(tb, text=f"{k + 1}").grid(row=k + 1, column=0, padx=3)
                z = tk.StringVar(value=f"{refs[k]:g}")
                l = tk.StringVar()
                ttk.Entry(tb, textvariable=z, width=10).grid(row=k + 1, column=1, padx=3, pady=1)
                ttk.Entry(tb, textvariable=l, width=46).grid(row=k + 1, column=2, padx=3, pady=1, sticky="we")
                zv.append(z)
                lv.append(l)
            ro = ttk.Frame(dlg)
            ro.pack(fill="x", padx=8, pady=(8, 0))
            tag_v, zn_v, err_v = tk.StringVar(value="T"), tk.StringVar(), tk.StringVar()
            sp_v, zs_v = tk.StringVar(), tk.StringVar(value="0")
            ttk.Label(ro, text="Name prefix:").pack(side="left")
            ttk.Entry(ro, textvariable=tag_v, width=8).pack(side="left", padx=(4, 14))
            ttk.Label(ro, text="Renormalise the remaining ports to [ohm] (empty = keep):").pack(side="left")
            ttk.Entry(ro, textvariable=zn_v, width=8).pack(side="left", padx=4)
            ac = ttk.Frame(dlg)
            ac.pack(fill="x", padx=8, pady=(6, 0))
            ttk.Label(ac, text="AC source (1 V) at port:").pack(side="left")
            ttk.Entry(ac, textvariable=sp_v, width=4).pack(side="left", padx=(4, 12))
            ttk.Label(ac, text="source impedance [ohm] (0 = ideal source):").pack(side="left")
            ttk.Entry(ac, textvariable=zs_v, width=8).pack(side="left", padx=4)
            ttk.Label(dlg, text=("With a source: PREFIX_Vk = voltage at port k divided by the source voltage (across the load "
                                 "of a loaded port), PREFIX_Iin = source current, PREFIX_Zsrc = impedance seen by the source "
                                 "(its own port has no load; unloaded ports are metered with their Z ref)."),
                      foreground="gray", wraplength=640, justify="left").pack(anchor="w", padx=8, pady=(4, 0))
            ttk.Label(dlg, text=("New variables: PREFIX_Sij (original port numbers) and PREFIX_Zinj. "
                                 "S is a power-wave S-parameter, so |S| <= 1 for a passive network."),
                      foreground="gray", wraplength=640, justify="left").pack(anchor="w", padx=8, pady=(6, 0))
            ttk.Label(dlg, textvariable=err_v, foreground="#c00000", wraplength=640, justify="left").pack(anchor="w", padx=8)

            def do_apply(close=False):
                try:
                    zr = [float(v.get().replace(",", ".")) for v in zv]
                    if any(z <= 0 for z in zr):
                        raise ValueError("Z ref must be positive")
                    ld = {k: v.get().strip() for k, v in enumerate(lv) if v.get().strip()}
                    zn = float(zn_v.get().replace(",", ".")) if zn_v.get().strip() else None
                    tg = tag_v.get().strip() or "T"
                    for d in [d for d in self.term_defs if d[0] == tg]:       # same prefix: replace
                        for nm in d[4]:
                            remove_math(self.data, nm)
                        self.term_defs.remove(d)
                    sc = None
                    if sp_v.get().strip():
                        sc = (int(float(sp_v.get().replace(",", "."))) - 1, float(zs_v.get().replace(",", ".") or 0))
                    names = add_terminated(self.data, tg, zr, ld, zn, sc)
                except Exception as e:
                    err_v.set(str(e))
                    return
                self.term_defs.append((tg, zr, ld, zn, names, sc))
                err_v.set("")
                self._refresh_names(select=names[0])
                if close:
                    dlg.destroy()

            bt = ttk.Frame(dlg)
            bt.pack(fill="x", padx=8, pady=8)
            ttk.Button(bt, text="Apply", command=do_apply).pack(side="left")
            ttk.Button(bt, text="Apply and close", command=lambda: do_apply(True)).pack(side="left", padx=6)
            ttk.Button(bt, text="Close", command=dlg.destroy).pack(side="right")

        def open_noise(self):
            """Noise contributors: every resistor / transistor of a QSPICE .noise run ranked by its share of the output noise."""
            if not self.data:
                messagebox.showinfo("Noise contributors", "Open a QSPICE .noise results file first.")
                return
            tot_name, _ = noise_contributors(self.data)
            if not tot_name:
                messagebox.showinfo("Noise contributors", "This file has no V(onoise_spectrum) / V(onoise) with per-device "
                                    "noise (.noise run with the device contributions saved).")
                return
            d = self.data
            gain_ok = "GAIN_ohm" in d.deps
            dlg = tk.Toplevel(self.root)
            dlg.title("Noise contributors - " + os.path.basename(self.path or ""))
            dlg.geometry("900x640")
            mode_v, f_v, a_v, b_v = tk.StringVar(value="band"), tk.StringVar(), tk.StringVar(), tk.StringVar()
            inp_v, parts_v, err_v = tk.BooleanVar(value=False), tk.BooleanVar(value=False), tk.StringVar()
            xs = np.asarray(build_series(d, tot_name)[1][0][1], float)
            r1 = ttk.Frame(dlg)
            r1.pack(fill="x", padx=8, pady=(8, 2))
            ttk.Radiobutton(r1, text="Integrated rms between", variable=mode_v, value="band").pack(side="left")
            ttk.Entry(r1, textvariable=a_v, width=9).pack(side="left", padx=2)
            ttk.Label(r1, text="and").pack(side="left")
            ttk.Entry(r1, textvariable=b_v, width=9).pack(side="left", padx=2)
            ttk.Label(r1, text="Hz     ").pack(side="left")
            ttk.Radiobutton(r1, text="Spectral density at", variable=mode_v, value="f").pack(side="left")
            ttk.Entry(r1, textvariable=f_v, width=9).pack(side="left", padx=2)
            ttk.Label(r1, text="Hz").pack(side="left")
            r2 = ttk.Frame(dlg)
            r2.pack(fill="x", padx=8, pady=2)
            cb = ttk.Checkbutton(r2, text="Referred to the input (divide by GAIN_ohm)", variable=inp_v)
            cb.pack(side="left")
            if not gain_ok:
                cb.state(["disabled"])
            ttk.Checkbutton(r2, text="Show device parts (rc, rb, ic, ib, 1/f ...)", variable=parts_v).pack(side="left", padx=12)
            tree_fr = ttk.Frame(dlg)
            tree_fr.pack(fill="both", expand=True, padx=8, pady=4)
            cols = ("n", "who", "val", "share", "cum")
            tv = ttk.Treeview(tree_fr, columns=cols, show="headings", selectmode="extended")
            for c, t, w in (("n", "#", 40), ("who", "Contributor (device @ subcircuit)", 330), ("val", "Value", 130),
                            ("share", "Share of power", 110), ("cum", "Cumulative", 100)):
                tv.heading(c, text=t)
                tv.column(c, width=w, anchor="w" if c == "who" else "e")
            sb = ttk.Scrollbar(tree_fr, orient="vertical", command=tv.yview)
            tv.configure(yscrollcommand=sb.set)
            tv.pack(side="left", fill="both", expand=True)
            sb.pack(side="left", fill="y")
            info_v = tk.StringVar()
            ttk.Label(dlg, textvariable=info_v, justify="left").pack(anchor="w", padx=8)
            ttk.Label(dlg, textvariable=err_v, foreground="#c00000").pack(anchor="w", padx=8)
            rows_names = {}

            def interp(name, x):
                _, cv = build_series(d, name)
                xx, yy = np.asarray(cv[0][1], float), np.real(np.asarray(cv[0][2]))
                return np.interp(x, xx, yy)

            def calc():
                try:
                    mode = mode_v.get()
                    inp = inp_v.get() and gain_ok
                    g2 = np.maximum(np.abs(interp("GAIN_ohm", xs)), 1e-30) ** 2 if inp else 1.0
                    if mode == "band":
                        lo = parse_level(a_v.get()) if a_v.get().strip() else xs[0]
                        hi = parse_level(b_v.get()) if b_v.get().strip() else xs[-1]
                        lo, hi = max(min(lo, hi), xs[0]), min(max(lo, hi), xs[-1])
                        if lo >= hi:
                            raise ValueError("The band is outside the simulated range")
                    else:
                        fx = parse_level(f_v.get())
                        if not (xs[0] <= fx <= xs[-1]):
                            raise ValueError(f"f must be between {xs[0]:g} and {xs[-1]:g} Hz")
                except Exception as e:
                    err_v.set(str(e))
                    return
                err_v.set("")
                _, names = noise_contributors(d, parts_v.get())
                tot_y = np.asarray(build_series(d, tot_name)[1][0][2], float).real / g2

                def meas(y):
                    y = np.asarray(y, float) / g2
                    if mode == "band":
                        q = band_integral(xs, y, lo, hi)
                        return float(q or 0.0)
                    return float(np.interp(fx, xs, y if np.ndim(y) else np.full(len(xs), y)))
                vals = [(n, meas(build_series(d, n)[1][0][2])) for n in names]
                total = meas(build_series(d, tot_name)[1][0][2])
                vals.sort(key=lambda t: -t[1])
                unit = "A" if inp else "V"
                f1 = EngFormatter(unit=unit if mode == "band" else unit + "/√Hz", places=4, sep=" ")
                tv.delete(*tv.get_children())
                rows_names.clear()
                cum = 0.0
                s_sum = sum(v for _, v in vals) or 1.0
                for k, (n, v) in enumerate(vals, 1):
                    cum += v
                    iid = tv.insert("", "end", values=(k, noise_label(n), f1(np.sqrt(max(v, 0.0))),
                                                       f"{100 * v / s_sum:.2f} %", f"{100 * cum / s_sum:.1f} %"))
                    rows_names[iid] = n
                where = (f"{xs[0] if mode == 'band' and not a_v.get().strip() else lo:g} ... {hi:g} Hz" if mode == "band"
                         else f"{fx:g} Hz")
                chk = 100 * (s_sum - total) / total if total else 0.0
                info_v.set(f"Total {'input-referred ' if inp else 'output '}noise ({where}) = "
                           f"{f1(np.sqrt(max(total, 0.0)))}     sum of the contributors differs from it by {chk:+.3g} %\n"
                           "Share = power share (the contributions add as squares).  Select rows and press "
                           "'Plot selected' to see their spectra.")

            def plot_selected():
                names = [rows_names[i] + " [rtHz]" for i in tv.selection() if i in rows_names]
                names = [n for n in names if n in d.deps]
                if not names:
                    err_v.set("Select one or more rows first")
                    return
                self.sel = set(names)
                self._fill_list()
                self.on_select()

            def copy_table():
                lines = ["\t".join(tv.heading(c)["text"] for c in cols)]
                lines += ["\t".join(str(x) for x in tv.item(i)["values"]) for i in tv.get_children()]
                dlg.clipboard_clear()
                dlg.clipboard_append("\n".join(lines))

            def from_cursors():
                pl = self.xy.plotter
                ca, cb_ = pl.cursors
                if ca is None or cb_ is None:
                    err_v.set("Place cursors A and B first (tick Cursors, or right-click the graph)")
                    return
                a_v.set(f"{min(ca, cb_):.6g}")
                b_v.set(f"{max(ca, cb_):.6g}")
                f_v.set(f"{ca:.6g}")
                calc()

            bt = ttk.Frame(dlg)
            bt.pack(fill="x", padx=8, pady=8)
            ttk.Button(bt, text="Calculate", command=calc).pack(side="left")
            ttk.Button(bt, text="Band / f from cursors A, B", command=from_cursors).pack(side="left", padx=6)
            ttk.Button(bt, text="Plot selected", command=plot_selected).pack(side="left")
            ttk.Button(bt, text="Copy table", command=copy_table).pack(side="left", padx=6)
            ttk.Button(bt, text="Close", command=dlg.destroy).pack(side="right")
            f_v.set("1M")
            calc()

        def open_math(self):
            if not self.data:
                messagebox.showinfo("Math", "Open a results file first.")
                return
            dlg = tk.Toplevel(self.root)
            dlg.title("Math on results")
            dlg.geometry("780x930")
            dlg.transient(self.root)
            n = 1
            while f"M{n}" in self.data.deps:
                n += 1
            name_v, expr_v, side_v, err_v = tk.StringVar(value=f"M{n}"), tk.StringVar(), tk.StringVar(value="Auto"), tk.StringVar()

            r1 = ttk.Frame(dlg)
            r1.pack(fill="x", padx=8, pady=(8, 2))
            ttk.Label(r1, text="New variable name:").pack(side="left")
            ttk.Entry(r1, textvariable=name_v, width=16).pack(side="left", padx=(4, 14))
            ttk.Label(r1, text="Y axis:").pack(side="left")
            ttk.Combobox(r1, textvariable=side_v, values=["Auto", "Left axis (voltage)", "Right axis (current)"],
                         state="readonly", width=20).pack(side="left", padx=4)
            ttk.Label(dlg, text="Expression  (double-click a variable to insert it):").pack(anchor="w", padx=8, pady=(6, 0))
            ent = ttk.Entry(dlg, textvariable=expr_v, font=("TkFixedFont", 11))
            ent.pack(fill="x", padx=8, pady=2)
            mid = ttk.Frame(dlg)
            mid.pack(fill="both", expand=True, padx=8, pady=4)
            lf = ttk.Frame(mid)
            lf.pack(side="left", fill="y")
            sb = ttk.Scrollbar(lf, orient="vertical")
            vl = tk.Listbox(lf, width=30, height=12, exportselection=False, yscrollcommand=sb.set)
            sb.config(command=vl.yview)
            vl.pack(side="left", fill="y")
            sb.pack(side="left", fill="y")
            for nm in plottable_names(self.data):
                vl.insert("end", nm)

            def insert(text):
                ent.insert(ent.index(tk.INSERT), text)
                ent.focus_set()

            vl.bind("<Double-Button-1>", lambda e: vl.curselection() and insert(vl.get(vl.curselection()[0])))
            rf = ttk.Frame(mid)
            rf.pack(side="left", fill="both", expand=True, padx=(10, 0))
            ttk.Label(rf, text="Operators").pack(anchor="w")
            ob = ttk.Frame(rf)
            ob.pack(anchor="w")
            for t in ("+", "-", "*", "/", "^", "(", ")"):
                ttk.Button(ob, text=t, width=3, command=lambda t=t: insert(t)).pack(side="left", padx=1)
            ttk.Label(rf, text="Functions").pack(anchor="w", pady=(8, 0))
            fb = ttk.Frame(rf)
            fb.pack(anchor="w")
            for i, f in enumerate(MATH_FUNC_NAMES):
                ttk.Button(fb, text=f, width=7, command=lambda f=f: insert(f + "(")).grid(row=i // 5, column=i % 5, padx=1, pady=1)
            help_txt = ("Examples:   V(ot)-V(oi)    V(ot)/V(oi)    V(ot)*2.5    I(R1)*1k    V(ot)*I(C1)\n"
                        "db(V(ot)/V(oi))    phase(V(ot))    mean(V(ot))    rms(V(ot))    integ(I(C1))/1u\n"
                        "deriv(V(ot))    gd(V(ot))    smooth(V(ot),9)    abs(V(ot))^2/50\n"
                        "Filters:  median(y,n) running median (spikes)   hampel(y,n,k) spike remover   savgol(y,n,order)\n"
                        "          gauss(y,sigma)   lpf(y,fc) / hpf(y,fc) first order RC along the X axis (time)\n"
                        "Fits:     polyfit(y,order[,x1,x2])   logfit(y,order[,x1,x2]) (against log10 x);  inf = no limit\n"
                        "Edges:    rise(y)  fall(y)  (10-90 %; rise(y,20,80) = 20-80 %)   overshoot(y)  undershoot(y)  lowlevel(y)  highlevel(y)\n"
                        "Numbers accept SI suffixes: 1k  2.2meg  10u  4.7n  (m = milli, meg = mega).\n"
                        "Constants: pi  e  j  x = freq = f = t (the X axis: Hz / seconds)  omega (=2*pi*x).   Works on every .step run.")
            ttk.Label(rf, text=help_txt, foreground="gray", justify="left").pack(anchor="w", pady=(10, 0))
            # -- polynomial fit of the expression ---------------------------------------------
            fitf = ttk.LabelFrame(dlg, text="Polynomial fit of the expression above  (order 1 = straight line)")
            fitf.pack(fill="x", padx=8, pady=(4, 2))
            order_v, x1_v, x2_v, xs_v = tk.StringVar(value="1"), tk.StringVar(), tk.StringVar(), tk.StringVar(value="Linear X")
            fr = ttk.Frame(fitf)
            fr.pack(fill="x", padx=4, pady=(4, 2))
            ttk.Label(fr, text="Order:").pack(side="left")
            ttk.Entry(fr, textvariable=order_v, width=4).pack(side="left", padx=(2, 10))
            ttk.Label(fr, text="X from:").pack(side="left")
            ttk.Entry(fr, textvariable=x1_v, width=10).pack(side="left", padx=(2, 6))
            ttk.Label(fr, text="to:").pack(side="left")
            ttk.Entry(fr, textvariable=x2_v, width=10).pack(side="left", padx=(2, 10))
            ttk.Combobox(fr, textvariable=xs_v, values=["Linear X", "Log10(X)  (slope per decade)"],
                         state="readonly", width=26).pack(side="left", padx=2)
            fr2 = ttk.Frame(fitf)
            fr2.pack(fill="x", padx=4, pady=2)
            fit_txt = tk.Text(fitf, height=6, wrap="word", font=("TkFixedFont", 9))

            def fit_args():
                try:
                    order = int(float(order_v.get().replace(",", ".")))
                except ValueError:
                    raise ValueError("Fit order: type a whole number, e.g. 1 or 2")
                lo = parse_level(x1_v.get()) if x1_v.get().strip() else None
                hi = parse_level(x2_v.get()) if x2_v.get().strip() else None
                return order, lo, hi, xs_v.get().startswith("Log")

            def fit_expr(residual=False):
                expr = expr_v.get().strip()
                if not expr:
                    raise ValueError("Type the expression to fit first, e.g. V(ot) or db(V(ot)/V(oi))")
                order, lo, hi, logx = fit_args()
                args = str(order)
                if lo is not None or hi is not None:
                    args += ", %s, %s" % ("-inf" if lo is None else f"{lo:.12g}", "inf" if hi is None else f"{hi:.12g}")
                f = f"{'logfit' if logx else 'polyfit'}({expr}, {args})"
                return f"({expr}) - {f}" if residual else f

            def visible_range():
                try:
                    lo, hi = sorted(self.xy.plotter.ax.get_xlim())
                except Exception:
                    err_v.set("No graph to take the X range from")
                    return
                x1_v.set(f"{lo:.6g}")
                x2_v.set(f"{hi:.6g}")

            def show_fit():
                try:
                    order, lo, hi, logx = fit_args()
                    if not expr_v.get().strip():
                        raise ValueError("Type the expression to fit first, e.g. V(ot) or db(V(ot)/V(oi))")
                    _, out, _ = evaluate_math(self.data, expr_v.get())
                    txt = "\n".join(fit_report(x, y, order, lo, hi, logx, prefix=f"[{t}]" if t else "")
                                    for t, x, y in out)
                except Exception as e:
                    err_v.set(str(e))
                    return
                err_v.set("")
                fit_txt.config(state="normal")
                fit_txt.delete("1.0", "end")
                fit_txt.insert("1.0", txt)

            def add_fit(residual=False):
                try:
                    e = fit_expr(residual)
                except Exception as ex:
                    err_v.set(str(ex))
                    return
                do_add(expr=e)

            ttk.Button(fr2, text="Use visible X range", command=visible_range).pack(side="left")
            ttk.Button(fr2, text="Show coefficients", command=show_fit).pack(side="left", padx=6)
            ttk.Button(fr2, text="Add fit curve", command=lambda: add_fit(False)).pack(side="left")
            ttk.Button(fr2, text="Add residual (y - fit)", command=lambda: add_fit(True)).pack(side="left", padx=6)
            fit_txt.pack(fill="x", padx=4, pady=(2, 4))
            # -- rise / fall time ----------------------------------------------------------------
            edgef = ttk.LabelFrame(dlg, text="Rise / fall time of the expression above  (0 % and 100 % = the two signal levels)")
            edgef.pack(fill="x", padx=8, pady=(4, 2))
            pc_v, lowl_v, highl_v = tk.StringVar(value="10 % - 90 %"), tk.StringVar(), tk.StringVar()
            ex1_v, ex2_v = tk.StringVar(), tk.StringVar()
            e1 = ttk.Frame(edgef)
            e1.pack(fill="x", padx=4, pady=(4, 2))
            ttk.Combobox(e1, textvariable=pc_v, values=["10 % - 90 %", "20 % - 80 %"], state="readonly",
                         width=11).pack(side="left")
            ttk.Label(e1, text="  0 % level:").pack(side="left")
            ttk.Entry(e1, textvariable=lowl_v, width=10).pack(side="left", padx=2)
            ttk.Label(e1, text="100 % level:").pack(side="left")
            ttk.Entry(e1, textvariable=highl_v, width=10).pack(side="left", padx=2)
            e2 = ttk.Frame(edgef)
            e2.pack(fill="x", padx=4, pady=2)
            ttk.Label(e2, text="Empty levels = automatic (most visited values; overshoot / ringing ignored).   X from:").pack(side="left")
            ttk.Entry(e2, textvariable=ex1_v, width=9).pack(side="left", padx=2)
            ttk.Label(e2, text="to:").pack(side="left")
            ttk.Entry(e2, textvariable=ex2_v, width=9).pack(side="left", padx=2)
            e3 = ttk.Frame(edgef)
            e3.pack(fill="x", padx=4, pady=2)
            edge_txt = tk.Text(edgef, height=7, wrap="none", font=("TkFixedFont", 9))

            def edge_pcts():
                lo, hi = (0.2, 0.8) if pc_v.get().startswith("20") else (0.1, 0.9)
                return lo, hi

            def edge_args():
                low = parse_level(lowl_v.get()) if lowl_v.get().strip() else None
                high = parse_level(highl_v.get()) if highl_v.get().strip() else None
                x1 = parse_level(ex1_v.get()) if ex1_v.get().strip() else None
                x2 = parse_level(ex2_v.get()) if ex2_v.get().strip() else None
                return low, high, x1, x2

            def edge_run():
                if not expr_v.get().strip():
                    raise ValueError("Type the signal expression first, e.g. V(out)")
                lo, hi = edge_pcts()
                low, high, x1, x2 = edge_args()
                xname, out, _ = evaluate_math(self.data, expr_v.get())
                unit = "s" if xname.lower() == "time" else ""
                res = []
                for t, x, y in out:
                    try:
                        res.append((t, x, y, edge_analysis(x, y, lo, hi, low, high, x1, x2)))
                    except ValueError as e:
                        res.append((t, x, y, str(e)))
                return res, lo, hi, unit

            def edge_measure():
                try:
                    res, lo, hi, unit = edge_run()
                except Exception as e:
                    err_v.set(str(e))
                    return
                err_v.set("")
                txt = "\n".join((edge_report(r, lo, hi, unit, prefix=f"[{t}]" if t else "") if isinstance(r, dict)
                                 else f"[{t}]  {r}" if t else r) for t, _, _, r in res)
                edge_txt.config(state="normal")
                edge_txt.delete("1.0", "end")
                edge_txt.insert("1.0", txt)

            def edge_cursor_levels():
                pl = self.xy.plotter
                if pl.cursors[0] is None or pl.cursors[1] is None:
                    err_v.set("Place cursors A and B first (tick Cursors, or right-click the graph): "
                              "A = on the 0 % level, B = on the 100 % level")
                    return
                try:
                    _, out, _ = evaluate_math(self.data, expr_v.get())
                    _, x, y = out[0]
                    o = np.argsort(x)
                    ya, yb = (float(np.interp(c, np.asarray(x)[o], np.real(np.asarray(y))[o])) for c in pl.cursors)
                except Exception as e:
                    err_v.set(str(e))
                    return
                lowl_v.set(f"{ya:.6g}")
                highl_v.set(f"{yb:.6g}")
                err_v.set("")
                edge_measure()

            def edge_visible():
                try:
                    lo, hi = sorted(self.xy.plotter.ax.get_xlim())
                except Exception:
                    return
                ex1_v.set(f"{lo:.6g}")
                ex2_v.set(f"{hi:.6g}")

            def edge_clear():
                lowl_v.set("")
                highl_v.set("")
                ex1_v.set("")
                ex2_v.set("")

            def edge_mark():
                try:
                    res, lo, hi, unit = edge_run()
                except Exception as e:
                    err_v.set(str(e))
                    return
                pl = self.xy.plotter
                ax = pl.ax
                for a in getattr(self, "_edge_art", []):
                    try:
                        a.remove()
                    except Exception:
                        pass
                self._edge_art = art = []
                xl, yl = ax.get_xlim(), ax.get_ylim()
                for t, x, y, r in res[:6]:
                    if not isinstance(r, dict):
                        continue
                    for lvl, c in ((r["low"], "#777777"), (r["high"], "#777777"), (r["t_lo"], "#e07000"), (r["t_hi"], "#e07000")):
                        art.append(ax.axhline(lvl, color=c, lw=0.9, ls=":", zorder=5))
                    for ta, tb, _ in r["rises"] + r["falls"]:
                        art.extend(ax.plot([ta, tb], [r["t_lo"], r["t_hi"]] if (ta, tb) in [(q[0], q[1]) for q in r["rises"]]
                                           else [r["t_hi"], r["t_lo"]], "o", color="#e07000", ms=5, zorder=6))
                ax.set_xlim(xl)
                ax.set_ylim(yl)
                self.xy.canvas.draw_idle()
                err_v.set("")

            ttk.Button(e3, text="Measure", command=edge_measure).pack(side="left")
            ttk.Button(e3, text="Levels from cursors A (0 %) / B (100 %)", command=edge_cursor_levels).pack(side="left", padx=6)
            ttk.Button(e3, text="Use visible X range", command=edge_visible).pack(side="left")
            ttk.Button(e3, text="Mark on graph", command=edge_mark).pack(side="left", padx=6)
            ttk.Button(e3, text="Automatic", command=edge_clear).pack(side="left")
            edge_txt.pack(fill="x", padx=4, pady=(2, 4))
            ttk.Label(dlg, textvariable=err_v, foreground="#c00000", wraplength=720, justify="left").pack(anchor="w", padx=8)

            def do_add(close=False, expr=None):
                expr = expr_v.get() if expr is None else expr
                try:
                    nm = add_math(self.data, name_v.get(), expr, side_v.get())
                except Exception as e:
                    err_v.set(str(e))
                    return
                self.math_defs = [d for d in self.math_defs if d[0] != nm] + [(nm, expr, side_v.get())]
                self.circ_math.setdefault(self.circ_key, {})[nm] = (expr, side_v.get())
                err_v.set("")
                self._refresh_names(select=nm)
                vl.delete(0, "end")
                for x in plottable_names(self.data):
                    vl.insert("end", x)
                k = 1
                while f"M{k}" in self.data.deps:
                    k += 1
                name_v.set(f"M{k}")
                if close:
                    dlg.destroy()

            bt = ttk.Frame(dlg)
            bt.pack(fill="x", padx=8, pady=8)
            ttk.Button(bt, text="Add variable", command=do_add).pack(side="left")
            ttk.Button(bt, text="Add and close", command=lambda: do_add(True)).pack(side="left", padx=6)
            ttk.Button(bt, text="Close", command=dlg.destroy).pack(side="right")
            ent.bind("<Return>", lambda e: do_add())
            ent.focus_set()

        # -- drawing ------------------------------------------------------------
        def get_z0(self):
            try:
                z = float(self.z0var.get().replace(",", "."))
                return z if z > 0 else 50.0
            except ValueError:
                return 50.0

        def smith_kind(self):
            return {0: "A", 1: "G", 2: "Z", 3: "Y"}.get(SMITH_KINDS.index(self.skind.get()), "A")

        def selected_panels(self):
            return [k for k, _ in PANEL_CHOICES if self.panel_vars[k].get()] or ["Auto"]

        def _auto_panels(self):
            """Complex selection -> dB + Phase;  real selection (e.g. voltage vs time) -> Real.
            Only changes the check boxes when the kind of data changes, so manual choices stay."""
            if not self.data:
                return
            sel = self.selected_names() or self.file_order[:1]
            kind = "complex" if any(np.iscomplexobj(self.data.deps[n][1]) for n in sel) else "real"
            if kind == self.last_kind:
                return
            self.last_kind = kind
            want = ("dB", "Phase [deg]") if kind == "complex" else ("Real",)
            for k, v in self.panel_vars.items():
                v.set(k in want)

        def on_select(self):
            self._apply_mode()
            self._auto_panels()
            self.replot()

        def selected_names(self):
            """Selected variables in file order (the plot order), including those hidden by the filter."""
            return [n for n in self.file_order if n in self.sel]

        def _visible_names(self):
            """Names matching the filter, plus every selected name (so a selected signal can always be unselected)."""
            keep = set(filter_names(self.file_order, self.filter_v.get())) | set(self.sel)
            return sorted((n for n in self.file_order if n in keep), key=variable_sort_key)

        def _fill_list(self):
            """Fill the list: sorted (named nodes first), only names matching the filter; keep the selection."""
            self.lb.delete(0, "end")
            self._shown = self._visible_names()
            for i, n in enumerate(self._shown):
                self.lb.insert("end", n)
                if n in self.sel:
                    self.lb.selection_set(i)

        def on_list_select(self):
            """The list shows only part of the variables when a filter is set: update just those."""
            picked = {self._shown[i] for i in self.lb.curselection()}
            self.sel = (self.sel - set(self._shown)) | picked
            self.on_select()

        def select_all(self):                  # all shown variables (the filter limits it)
            self.sel |= set(self._shown)
            self._fill_list()
            self.on_select()

        def select_none(self):                 # all shown variables (no filter: everything)
            self.sel -= set(self._shown)
            self._fill_list()
            self.on_select()

        def _apply_mode(self):
            """Switch the menus between AC (frequency) and TRAN (time-domain) according to the selection."""
            sel = self.selected_names() or self.file_order[:1]       # nothing selected: the file's first variable decides
            if not sel or not self.data:
                return
            tm = all(self.data.deps[n][0][0].lower() == "time" for n in sel)
            if tm == self.time_mode:
                return
            self.time_mode = tm
            self._fresh_view = True
            self._reset_cursors()
            if tm:
                self.ac_opts.pack_forget()
                self.ac_bar.pack_forget()
                self.tr_bar.pack(side="left")
                self.nb.select(self.f_xy)
                self.nb.tab(self.f_sm, state="hidden")
            else:
                self.tr_bar.pack_forget()
                self.ac_bar.pack(side="left")
                self.ac_opts.pack(side="left", before=self.grid_cb)
                self.nb.tab(self.f_sm, state="normal")
            self._place_meas()

        def _place_meas(self):
            if self.time_mode and self.show_meas.get():
                self.meas_frame.pack(side="bottom", fill="x", padx=6, pady=(0, 2), before=self.body)
                self.update_measure()
            else:
                self.meas_frame.pack_forget()

        def _on_xlim(self, ax):
            self.update_measure()

        def update_measure(self):
            if not (self.time_mode and self.show_meas.get()):
                return
            pl = self.xy.plotter
            x0, x1 = pl.ax.get_xlim()
            fmt = EngFormatter(places=4, sep="")
            self.meas.delete(*self.meas.get_children())
            for label, x, y, _ in pl.curves:
                m = measure(x, y, x0, x1)
                if m is not None:
                    self.meas.insert("", "end", values=(label,) + tuple(fmt(m[k]) for k in ("min", "max", "pkpk", "mean", "rms")))
            self.meas.configure(height=max(1, min(len(pl.curves), 6)))

        def show_op(self, path, rows):
            dlg = tk.Toplevel(self.root)
            dlg.title("Operating point - " + os.path.basename(path))
            dlg.geometry("420x320")
            dlg.transient(self.root)
            ttk.Label(dlg, text="This file holds a single operating point (nothing to plot):").pack(anchor="w", padx=8, pady=6)
            tv = ttk.Treeview(dlg, columns=("n", "v", "t"), show="headings", height=10)
            for c, h, w in (("n", "Variable", 140), ("v", "Value", 140), ("t", "Type", 100)):
                tv.heading(c, text=h)
                tv.column(c, width=w, anchor="w" if c != "v" else "e")
            for nm, v, t in rows:
                unit = "A" if "current" in t else "V" if t == "voltage" else ""
                tv.insert("", "end", values=(nm, EngFormatter(unit=unit, places=5, sep="")(v), t))
            tv.pack(fill="both", expand=True, padx=8, pady=(0, 8))
            ttk.Button(dlg, text="Close", command=dlg.destroy).pack(pady=(0, 8))

        def _reset_cursors(self):
            self.xy.plotter.cursors = [None, None]
            self.cur_on.set(False)
            self.cur_frame.pack_forget()

        def toggle_cursors(self):
            pl = self.xy.plotter
            if self.cur_on.get():
                if pl.cursors == [None, None]:
                    pl.default_cursors()
            else:
                pl.clear_cursors()
            self.xy.canvas.draw_idle()
            self.show_cursors(pl)

        def show_cursors(self, pl):
            """Cursor table: X of A and B, and the Y value of every curve at A, B and the difference."""
            head, rows = pl.cursor_table()
            if not head:
                self.cur_on.set(False)
                self.cur_frame.pack_forget()
                return
            self.cur_on.set(True)
            if not self.cur_frame.winfo_ismapped():
                self.cur_frame.pack(side="bottom", fill="x", padx=6, pady=(0, 2), before=self.body)
            self.cur_head.set(head)
            sel = self.cur_tab.selection()
            self.cur_tab.delete(*self.cur_tab.get_children())
            for i, r in rows:
                self.cur_tab.insert("", "end", iid=str(i), values=r)
            if sel and self.cur_tab.exists(sel[0]):
                self.cur_tab.selection_set(sel[0])
            self.cur_tab.configure(height=max(1, min(len(rows), 6)))

        def jump(self, kind):
            pl = self.xy.plotter
            kids = self.cur_tab.get_children()
            sel = self.cur_tab.selection()
            iid = sel[0] if sel else (kids[0] if kids else None)
            if iid is None:
                return
            x = pl.find_extreme(int(iid), kind)
            if x is None:
                return
            pl.set_cursor(0 if self.jump_c.get() == "A" else 1, x)
            self.xy.canvas.draw_idle()
            self.show_cursors(pl)

        def go(self, step):
            """Move the cursor to the previous (-1) / next (+1) special point of the selected curve."""
            pl = self.xy.plotter
            kids = self.cur_tab.get_children()
            sel = self.cur_tab.selection()
            iid = sel[0] if sel else (kids[0] if kids else None)
            if iid is None:
                return
            kind, level, ref_x = self.go_kind.get(), None, None
            c = 0 if self.jump_c.get() == "A" else 1
            txt = self.go_level.get().strip()
            if kind == "Level crossing" or (txt and kind in GO_DROP + ("Peaks", "Valleys")):
                try:
                    level = parse_level(txt)
                except ValueError as e:
                    self.status.set(str(e))
                    return
            if kind == "Drop from other cursor":
                ref_x = pl.cursors[1 - c]
            xs, note = pl.go_points(int(iid), kind, level, ref_x)
            if not xs:
                self.status.set(f"{kind}: {note}")
                return
            if kind == "Rise 10-90 %":                       # both cursors: A at the start, B at the end of the edge
                pl.cursors = [xs[0], xs[1]]
                pl.draw_cursors()
                msg = f"{note}:  Δx = {pl.xfmt(abs(xs[1] - xs[0]))}"
            else:
                x0 = pl.cursors[c]
                eps = 1e-9 * max(abs(xs[-1] - xs[0]), abs(xs[0]), 1e-300)
                if len(xs) == 1 or x0 is None:
                    k = 0 if step > 0 else len(xs) - 1
                elif step > 0:
                    k = next((i for i, v in enumerate(xs) if v > x0 + eps), 0)
                else:
                    k = next((i for i in range(len(xs) - 1, -1, -1) if xs[i] < x0 - eps), len(xs) - 1)
                pl.set_cursor(c, xs[k])
                msg = f"{kind}: point {k + 1} of {len(xs)} at {pl.xfmt(xs[k])}  |  {note}"
            self.xy.canvas.draw_idle()
            self.show_cursors(pl)
            self.status.set(msg)

        def show_delta(self, plotter):
            t = plotter.delta_text()
            base = self.HINT_T if self.time_mode else self.HINT
            self.status.set((t + "      |      " if t else "") + base)

        def apply_ylim(self):
            """Y min / Y max boxes: limit the dB graphs, or every XY graph when none of them is in dB.
            An empty box keeps the automatic limit.  -> text for the status line ('' when all is well)."""
            lo_t, hi_t = self.ymin_v.get().strip(), self.ymax_v.get().strip()
            if not (lo_t or hi_t):
                return ""
            try:
                lo = float(lo_t) if lo_t else None
                hi = float(hi_t) if hi_t else None
            except ValueError:
                return "  |  Y min / Y max: type plain numbers, e.g. -20 and 15"
            if lo is not None and hi is not None and lo >= hi:
                return "  |  Y min must be smaller than Y max"
            axes = self.xy.plotter.axes
            for ax in [a for a in axes if a.get_ylabel().startswith("dB")] or axes:
                if ax.get_yscale() == "log" and ((lo is not None and lo <= 0) or (hi is not None and hi <= 0)):
                    continue
                ax.set_ylim(bottom=lo, top=hi)
            return ""

        def replot(self):
            if not self.data:
                return
            fresh, self._fresh_view = self._fresh_view, False      # a new file / another mode starts unzoomed
            keep_xy = None if fresh else self.xy.capture_view()
            keep_sm = None if fresh else self.smith.capture_view()
            ysig = (self.ymin_v.get().strip(), self.ymax_v.get().strip())
            keep_y = ysig == self._ysig                           # new Y min / Y max: let them decide Y
            self._ysig = ysig
            names = self.selected_names()
            self.xy.plotter.density = self.data.density
            self.xy.plotter.legend_mode = self.legend_v.get()
            self.smith.plotter.legend_mode = self.legend_v.get()
            if self.time_mode:
                self.xy.plotter.plot_time(self.data, names, self.layout.get(), self.grid.get(), self.split.get())
                self.xy.plotter.ax.callbacks.connect("xlim_changed", self._on_xlim)
                ynote = self.apply_ylim()
                self.xy.plotter.draw_cursors()
                self.show_cursors(self.xy.plotter)
                self.xy.mark_auto()
                self.xy.refresh()
                self.xy.restore_view(keep_xy, keep_y)
                self.update_measure()
                self.status.set(self.HINT_T + ynote)
                return
            self.xy.plotter.plot(self.data, names, self.selected_panels(), self.logx.get(),
                                 self.logy.get(), self.grid.get(), self.unwrap.get(), self.split.get(),
                                 self.by_family.get())
            skipped = self.smith.plotter.plot(self.data, names, self.smith_kind(),
                                              self.get_z0(), self.grid.get(), self.sgrid.get(),
                                              self.smith_sep.get())
            ynote = self.apply_ylim()
            self.xy.plotter.draw_cursors()
            self.show_cursors(self.xy.plotter)
            self.xy.mark_auto()
            self.smith.mark_auto()
            self.xy.refresh()
            self.smith.refresh()
            self.xy.restore_view(keep_xy, keep_y)
            self.smith.restore_view(keep_sm)
            note = f"  |  Smith skips real-valued: {', '.join(skipped)}" if skipped else ""
            self.status.set(self.HINT + note + ynote)

        def clear_markers(self):
            self.xy.clear_markers()
            self.smith.clear_markers()
            self.show_delta(self.xy.plotter)

    root = tk.Tk()
    if sys.platform == "win32":            # own taskbar identity (not grouped under python.exe)
        try:
            import ctypes
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("raviv.rf_viewer")
        except Exception:
            pass
    try:                                   # window / taskbar icon, embedded in this file
        root.iconphoto(True, tk.PhotoImage(data=ICON_PNG_B64))
    except Exception:
        pass
    ico = os.path.join(os.path.dirname(os.path.abspath(__file__)), "rf_viewer.ico")
    if sys.platform == "win32" and os.path.isfile(ico):
        try:
            root.iconbitmap(ico)
        except Exception:
            pass
    app = App(root)
    root.app = app
    if path:
        app.load(path)
    else:
        root.after(200, app.open_file)
    root.mainloop()


if __name__ == "__main__":
    argv = sys.argv[1:]
    if "--compare" in argv:
        COMPARE[0] = True
        argv.remove("--compare")
    if "--select" in argv:
        i = argv.index("--select")
        PRESELECT.extend(s.strip() for s in (argv[i + 1] if i + 1 < len(argv) else "").split(",") if s.strip())
        del argv[i:i + 2]
    arg = argv[0] if argv else None
    if arg and not os.path.isfile(arg):
        print(f"File not found: {arg}")
        sys.exit(1)
    run_gui(arg)
