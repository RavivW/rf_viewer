# rf_viewer - rules for Claude

This repository is the single source of truth for `rf_viewer.py` (a Python tkinter + matplotlib results viewer
for QSPICE / LTspice / Qucs-S / openEMS data). The user (Raviv) works on it from more than one Claude account
and from his own computer, so the files must never diverge.

## Start of every session
- Read `rf_viewer.py` from this repository before changing anything. Never work from an uploaded or remembered
  copy: it may be older and would silently drop features (this happened once: Port loads and the S / Y / Z
  graphs were lost).
- If the user uploads a copy that differs from the repository, compare them and ask which one is newer.

## Making a change
- One change at a time, tested before it is delivered (headless: `xvfb-run -a python3 ...`, with
  `tk.Tk.mainloop` replaced by a function that inspects the window; sample files are the user's uploads).
- Raise `VERSION` at the top of `rf_viewer.py` (format `YYYY-MM-DD a`, then `b`, `c` ...) on every change.
- The user prefers complete, ready-to-use files, not patches: also send the full `rf_viewer.py` with SendUserFile.
- Never remove a function or feature unless asked. Compare the list of `def` / `class` names before and after.

## End of every session
- Commit with a short message that says what changed, and `git push origin main`.
- Tell the user to run `git pull` in `C:\dev\rf_viewer`.

## Language
- The user writes Hebrew with English technical terms: answer in Hebrew, keep terms like Cursor, Reload, `.step` in English.
