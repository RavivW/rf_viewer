# rf_viewer

Results viewer for circuit and RF simulations: XY graphs and a Smith chart, in one Python file (tkinter + matplotlib).

## Reads
- QSPICE `.qraw` (AC, TRAN, NOISE, `.step`)
- LTspice `.raw` (AC, TRAN, NOISE, `.op`, `.step`; step values are taken from the `.log` next to it)
- Qucs-S `.dat`, ngspice `.dat.ngspice`
- CSV / text, e.g. openEMS results

## Install and run
```
pip install matplotlib numpy
python rf_viewer.py              (file-open dialog)
python rf_viewer.py file.raw     (open a file directly)
```
tkinter comes with the normal Python installer. Keep `rf_viewer.ico` next to the script for the window icon.

## Main features
- Cursors A/B with the values of all curves and the delta; "Go to" special points: max, min, dB drop from max / start / the other cursor (-3 dB by default), peaks, valleys, level / zero crossing, rise time 10-90 %
- Variable list sorted (named nodes first, automatic nodes after), with a filter box; nothing is selected on open
- Noise: integral between the cursors, cumulative rms curve (QSPICE)
- Separate Y axes for voltage and current; engineering tick labels (m, u, n, k, M, G)
- Math window (expressions on results, e.g. `db(V(ot)/V(oi))`, `integ(I(C1))`)
- Left drag on a graph: dashed zoom rectangle (click without drag = marker; toolbar Back/Home undo the zoom)
- Starting the drag exactly on a cursor line moves the cursor; Shift+drag zooms there. Selected signals always stay in the variable list, even when the filter hides them
- Right click brings back a cursor that is outside the zoomed view (the off-screen one moves first)
- The zoom is kept when signals are added or removed, on Reload, and when options change; a new file or switching between AC and TRAN starts unzoomed (toolbar Home = full view)
- Home Assistant CSV: "entity_id,state,last_changed" history exports and sheet tables with a text / date first column open now (time axis d hh:mm:ss, or row number when the file has only a date)
- QSPICE noise: I(INOISE_SPECTRUM) gets [rtHz] and [cum rms]; GAIN_ohm = V(onoise)/I(inoise) is added automatically; "Noise contributors..." ranks every resistor / transistor (density at f or rms in a band, optionally input-referred)
- Math variables follow the circuit: defined on the AC file they are there when you open the NOISE / TRAN file of the same schematic (expressions that do not fit an analysis are skipped there and kept for the others)
- Instrument ".dat" text exports with several x;y traces (e.g. R&S spectrum analyzer: Trace;N; Values;401;): every trace opens as its own variable, empty lines ignored
- Rise / fall time (Math): functions rise, fall, overshoot, undershoot, lowlevel, highlevel and a "Rise / fall time" panel (10-90 % or 20-80 %); the 0 % and 100 % levels are automatic (time-weighted histogram, overshoot ignored) or typed / taken from cursors A and B
- Math filters: `median`, `hampel` (spike removal), `savgol`, `gauss`, `lpf` / `hpf`; polynomial fit (`polyfit`, `logfit`) with a Fit panel showing the equation, R2 and slope per decade
- Y min / Y max boxes for the XY graphs, automatic S11 / S21 Math variables on open (AUTO_MATH), Eye / TDECQ button (needs eye_view.py)
- Eye / TDECQ window: `eye_view.py`, `eye_tdecq.py`, `tdecq.py` (keep the three next to `rf_viewer.py`; the TDECQ calculation needs the Python that comes with Keysight ADS, the eye diagrams do not)
- Eye from complex S21: tick 1-4 S21 curves and press "Eye diagram..." (PRBS7...31 NRZ / PAM4 pattern, TDECQ / TDEC, OMA and ER); needs `eye_s21.py` and scipy
- Circuit names (`CIRCUIT_NAMES` in `rf_viewer.py`) rename the traces of the compared circuits; `--compare` lists only the dB S21 / S11 of the circuits
- Command line: `rf_viewer.py file --select "S21_out,V(out)"` ticks those variables on open; `--compare` as above
- Matched filter SNR ("Matched filter SNR..."): VI (ideal pulse, CSV) + VO (TRAN) + receiver noise density (NOISE, V/sqrt(Hz)) -> S, N, SNR in dB per run (a .step file gives one run per step), plus the optimum SNR (filter matched to VO and the noise) as a reference; "Save graphs as CSV..." writes one CSV per graph; CSV files saved from a .step run (columns `name [FC=100]`) work too; needs `matched_snr.py`
- FFT of TRAN data with windows and THD (zoom, and cursors A / B with a value table)
- CSV files whose X column is time are recognised from the header (`Time`, `t (ns)`, a units line such as `second`), or choose the unit in "X unit (CSV)" (s / ms / us / ns / ps); they get the TRAN tools (FFT, measurements table, eye)
- Port loads (R, L, C) on S-parameter files, separate S / Y / Z graphs
- Save selected variables (including Math results) as CSV: "Save selected as CSV..." under the variable list
- Live files: Reload, or "Auto reload" while the simulator is writing
- Wheel zoom: Ctrl = X only, Shift = Y only, or the "Wheel zoom" selector

## Files
- `rf_viewer.py` – the viewer (the `VERSION` line at the top is shown in the window title)
- `matched_snr.py` – matched-filter SNR window
- `eye_view.py`, `eye_s21.py`, `eye_tdecq.py`, `tdecq.py` – eye diagram / TDECQ windows (from TRAN data or from complex S21)
- `csv_tool.py` – stand-alone editor for time-domain CSV files that SPICE cannot read (negative time): one graph per Y column, markers (click) define ranges / pulses; Y arithmetic, zero inside / outside the ranges, split pulses into graphs, crop, add zeros at the start / end, idle level and automatic pulse detection; several graphs can be shown together (overlay or stacked); saves CSV with the time starting at 0 and the original steps (`python csv_tool.py [file.csv]`)
- `s3p_to_s2p.py` – converts a 3-port Touchstone file to 2-port
- `rf_viewer.ico` – icon

## Start
Double-click `run_rf_viewer.bat`: it runs `git pull` and then starts the viewer (a result file can be dropped on it).

## Working with this repository
Raise `VERSION` in `rf_viewer.py` on every change, then:
```
git add .
git commit -m "what changed"
git push
```
