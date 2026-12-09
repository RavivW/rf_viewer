"""
Convert a 3-port Touchstone file (.s3p) to a 2-port file (.s2p).

The two kept ports (default 1 and 2) keep their S-parameters; the removed port
is terminated in a resistor:
  * default: matched termination (R = Z0, i.e. simply dropping the row/column)
  * optional: any real resistance R (ohm); R very large = open, R = 0 = short

Requirements (once, while online):
    pip install scikit-rf

Usage:
    python s3p_to_s2p.py                          -> file-open dialog, keeps ports 1,2, port 3 matched
    python s3p_to_s2p.py file.s3p                 -> same, for the given file
    python s3p_to_s2p.py file.s3p --term 100      -> port 3 terminated with 100 ohm
    python s3p_to_s2p.py file.s3p --keep 1 3      -> keep ports 1 and 3 (port 2 is terminated)
    python s3p_to_s2p.py file.s3p -o out.s2p      -> choose output file name

The output is saved next to the input file as <name>_2port.s2p unless -o is given.
"""
import argparse
import os
import sys

import numpy as np
import skrf as rf


def pick_file():
    import tkinter as tk
    from tkinter import filedialog

    root = tk.Tk()
    root.withdraw()
    root.attributes("-topmost", True)
    path = filedialog.askopenfilename(
        title="Select a 3-port Touchstone file",
        filetypes=[("Touchstone 3-port", "*.s3p"), ("All files", "*.*")],
    )
    root.destroy()
    return path


def reduce_to_two_port(ntw, keep, term_ohm=None):
    """Return a 2-port network keeping ports `keep` (0-based pair) of a 3-port.

    The third port is terminated in term_ohm (None -> matched to its own Z0).
    """
    if ntw.nports != 3:
        raise ValueError(f"Expected a 3-port file, got {ntw.nports} ports")
    if len(set(keep)) != 2 or not all(0 <= k < 3 for k in keep):
        raise ValueError("--keep needs two different ports from 1,2,3")

    removed = ({0, 1, 2} - set(keep)).pop()
    order = list(keep) + [removed]  # reorder so the removed port is last

    s = ntw.s[:, order][:, :, order]
    z0 = ntw.z0[:, order]

    z0_removed = z0[:, 2]  # per-frequency reference impedance of the removed port
    if term_ohm is None:
        gamma = np.zeros(len(ntw.f), dtype=complex)  # matched: Gamma = 0
    else:
        r = float(term_ohm)
        gamma = (r - z0_removed) / (r + z0_removed)

    # Closed-form termination of the last port with reflection coefficient gamma:
    #   S'ij = Sij + Si3 * S3j * gamma / (1 - S33 * gamma)
    k = (gamma / (1 - s[:, 2, 2] * gamma))[:, None, None]
    s2 = s[:, :2, :2] + k * s[:, :2, 2][:, :, None] * s[:, 2, :2][:, None, :]
    out = rf.Network(frequency=ntw.frequency, s=s2, z0=z0[:, :2])

    out.name = os.path.splitext(os.path.basename(ntw.name or "network"))[0] + "_2port"
    return out


def main():
    ap = argparse.ArgumentParser(description="3-port .s3p -> 2-port .s2p")
    ap.add_argument("file", nargs="?", help="input .s3p file (dialog if omitted)")
    ap.add_argument("--keep", nargs=2, type=int, default=[1, 2], metavar=("A", "B"),
                    help="ports to keep, 1-based (default: 1 2)")
    ap.add_argument("--term", type=float, default=None,
                    help="termination of the removed port in ohm (default: matched Z0)")
    ap.add_argument("-o", "--output", help="output .s2p path")
    a = ap.parse_args()

    path = a.file or pick_file()
    if not path:
        print("No file selected.")
        return 1
    if not os.path.isfile(path):
        print(f"File not found: {path}")
        return 1

    ntw = rf.Network(path)
    keep = [p - 1 for p in a.keep]
    out = reduce_to_two_port(ntw, keep, a.term)

    if a.output:
        out_path = a.output
    else:
        base = os.path.splitext(path)[0]
        out_path = base + "_2port.s2p"
    out_dir = os.path.dirname(os.path.abspath(out_path))
    out_name = os.path.splitext(os.path.basename(out_path))[0]

    out.frequency.unit = "ghz"
    out.write_touchstone(filename=out_name, dir=out_dir, form="ri")

    removed = ({0, 1, 2} - set(keep)).pop() + 1
    term_txt = "matched (Z0)" if a.term is None else f"{a.term:g} ohm"
    print(f"Input : {path}  ({ntw.nports} ports, {len(ntw.f)} points, "
          f"{ntw.f[0] / 1e9:.4g}-{ntw.f[-1] / 1e9:.4g} GHz)")
    print(f"Kept ports: {a.keep[0]}, {a.keep[1]} ; port {removed} terminated: {term_txt}")
    print(f"Output: {os.path.join(out_dir, out_name)}.s2p")
    return 0


if __name__ == "__main__":
    sys.exit(main())
