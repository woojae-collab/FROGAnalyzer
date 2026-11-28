FROGAnalyzer - Python version 1.0.0
===================================

The Python version of the MATLAB program FROGAnalyzer, for the
characterization of ultrashort pulses by FROG (frequency-resolved
optical gating). It runs without MATLAB. Version 1.0.0 has the window
of the MATLAB program v1.0.0 and calculates in the same way; the version
number is that of the MATLAB program whose functions it has.

   1. What is in it
   2. Install (once): Windows, macOS
   3. First steps with the demo data
   4. Mouse in the plots
   5. Differences from the MATLAB program
   6. Where numbers can differ from the MATLAB program
   7. How it was checked
   8. If something goes wrong; removing; other systems; folders


1. What is in it
----------------
  - Geometries: SHG, PG, TG (E1 or E3 delayed; E2 delayed), SD, THG,
    XFROG (SFG, DFG, polarization gate) with a Gaussian reference pulse
    or one loaded from an exported field.
  - Data tab: load a trace (first row and first column hold the axes;
    delays in fs, ps or as stage position; wavelengths in nm or
    frequencies in THz), background subtraction, crop range. "Find
    trace" picks the wavelength range of the signal that changes with
    delay, so raw spectrometer data over e.g. 170-900 nm with scattered
    fundamental light can be loaded as they are; the range can also be
    dragged or set by two clicks on the image of the raw data. The
    wavelength fields show the part of the range in use: they narrow
    when the Grid tab makes the frequency window of the grid smaller,
    and the range that was set comes back when the window grows.
    Optional: the measured spectrum of the pulse (raw data with dark
    level are fine) and the XFROG reference.
  - Grid tab: N x N Fourier grid, chosen from the data whenever the crop
    range changes; automatic noise threshold; noise filters (median
    filter of low values, Fourier low-pass filter, corner suppression;
    all off by default); frequency-marginal
    correction with the measured spectrum (SHG; only where the marginal
    is above a set percentage of its peak, 2 % by default, with the
    factor kept between 1/x and x, x = 10 by default).
  - Retrieve tab: COPRA (all geometries) and PCGPA (SHG, PG, TG with E1
    or E3 delayed, XFROG), multi-start, second run from the
    time-reversed result (PG, TG, SD, THG), spectral constraint with the
    measured spectrum, fit of the zero delay (PG, TG, SD, THG),
    live display of the run (retrieved trace, difference, pulse,
    spectrum and convergence, up to 20 pictures a second), reversal of
    the SHG time direction, export of the results (five text files) and
    a picture of the window (PNG or PDF).
  - Simulator tab: test pulses (chirp up to fourth order, self-phase
    modulation, double pulse, noise); after a retrieval the true pulse
    is drawn dashed and the error of the field is listed.
  - Plots: zoom with the mouse as in TRSpecAnalyzer (wheel; drag with
    the right button for a rectangle; drag with the left button to move
    a zoomed plot; double click to reset). The measured trace, the
    retrieved trace and their difference are zoomed together. A right
    click copies or saves the picture of a plot.


2. Install (once): Windows, macOS
---------------------------------
  Windows
  1. Install Python 3.13, 64-bit, from https://www.python.org/downloads/
     and tick "Add python.exe to PATH" on the first page of the
     installer. (3.12 works too.)
  2. Double-click install_windows.bat. It makes a folder .venv inside
     this folder and downloads three packages into it (numpy,
     matplotlib, PySide6). This needs internet and takes a few minutes.
     Nothing outside this folder is changed.
  3. Double-click run_windows.bat. The black window that opens with the
     program shows its messages; it closes when the program is closed.

  macOS
  1. Install Python 3.13 for macOS from https://www.python.org/downloads/
  2. Double-click install_mac.command. If macOS refuses to open it
     ("unidentified developer"), right-click it, choose Open, and
     confirm once. It makes the folder .venv like on Windows.
  3. Double-click run_mac.command.

  From a terminal (any system with Python 3.10 or later):
     python -m pip install -r requirements.txt
     python -m froggui                 (the program)
     python -m froggui data.csv        (the program, loading a trace)
     python -m froggui --selftest      (check of the numerical core)


3. First steps with the demo data
---------------------------------
  The folder demo (next to the folders matlab and python) holds
    frog_shg_fullrange_demo.csv   SHG-FROG trace of a chirped 800 nm
                                  pulse (TL 30 fs, GDD 300 fs^2,
                                  TOD 6000 fs^3) as a spectrometer
                                  records it over 170-900 nm, with dark
                                  level, noise, scattered fundamental and
                                  a zero delay that is off by 13.7 fs
    pulse_spectrum_800nm_demo.csv spectrum of the same pulse, 200-1000 nm
    frog_shg_800nm_demo.csv       the same kind of trace, already cut to
                                  the SHG region
  1. Data tab, "Load trace...", open frog_shg_fullrange_demo.csv. The
     status line reports the trace at about 386-416 nm; the wavelength
     range becomes about 370-432 nm; the Grid tab shows N = 128, a
     trace center of about 400.1 nm and a zero delay of about 13.7 fs.
  2. Retrieve tab, "Run". The FROG error G comes out near 1e-3 and the
     table lists GDD near +300 fs^2. If it lists about -300 fs^2, press
     "Reverse time (SHG twin)": SHG-FROG cannot tell the direction of
     time.
  3. Optional: Data tab, "Load spectrum...", open
     pulse_spectrum_800nm_demo.csv; the frequency-marginal correction is
     switched on (Grid tab). Run again, with and without "Use the
     measured spectrum in the retrieval".


4. Mouse in the plots
---------------------
  - Image of the raw data (Data tab): drag up or down to select the
    wavelength range, or click its two edges one after the other. Esc
    cancels a selection.
  - The other plots: the wheel zooms around the pointer (Shift: only
    the x-axis, Ctrl: only the y-axis); a drag with the right button
    zooms into a rectangle; a drag with the left button moves a zoomed
    plot; a double click shows the whole plot again.
  - Right click on a plot: Copy picture, Save picture as... (PNG, PDF,
    SVG), Reset view, and a short help on the mouse.
  - The measured trace, the retrieved trace and their difference are
    zoomed together.


5. Differences from the MATLAB program
--------------------------------------
  - Zoom: the MATLAB program has the wheel, a drag to move, a double
    click and the right-click menu, but no rectangle zoom and no linked
    zoom of the three traces; it can show the toolbar of each plot
    ("Show toolbar" in the right-click menu).
  - While a retrieval runs, the geometry and the Data, Grid and
    Simulator tabs are locked; Stop stays active.
  - The first line of the exported files says "(Python)".


6. Where numbers can differ from the MATLAB program
---------------------------------------------------
  The algorithms, the preprocessing and all numbers that do not depend
  on chance are the same; the self test checks 98 of them against the
  same reference values as FROGAnalyzer.selfTest in MATLAB. Different
  are the random numbers: the initial guesses of the multi-start, the
  random order of the delays in COPRA and the noise of the simulator.
  Two runs on the same trace therefore end at slightly different
  fields (as two runs in MATLAB do); the differences lie within the
  accuracy that the noise of the trace allows.


7. How it was checked
---------------------
  - Self test: python -m froggui --selftest (98 checks).
  - All nine geometries: noise-free simulated traces are retrieved to a
    field error near 1e-8.
  - The demo data: GDD 301 fs^2 (true 300), TOD 5900 fs^3 (true 6000),
    FWHM 37.4 fs (true 37.0); with a PG trace loaded from a file, the
    zero-delay fit gives -0.05 fs (true 0).
  - The window was run with the work flow above, the mouse selection
    (drag, two clicks, Esc), Stop, export and the pictures.


8. If something goes wrong; removing; other systems; folders
------------------------------------------------------------
  - Error messages appear in a dialog; the black window (Windows) or the
    terminal (macOS) shows more details. Please copy that text and send
    it along.
  - Removing: delete this folder. Nothing was installed elsewhere.
  - Linux: install Python 3.10 or later and use the commands of
    section 2.
  - Folders: frog (the numerical core: retrieval algorithms,
    preprocessing, simulation, self test), froggui (the window and the
    work flow).


License: MIT (see LICENSE).  Author: Woojae Kim, ULS Lab, Department of
Chemistry, Yonsei University.  The code was written with Claude Code.
