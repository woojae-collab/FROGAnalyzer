# Changelog

Version numbers are major.minor.patch:

- patch (1.0.x): bug fixes and changes of wording
- minor (1.x.0): new features
- major (x.0.0): changes that break older exported files or the way the
  program is used

The version of a copy of the program is shown in the title of its main
window and returned by `FROGAnalyzer.Version`.

## 1.0.0 (2026-11-27)

First release, as a MATLAB program (`matlab/FROGAnalyzer.m`) and a Python
version with the same window and functions (`python`).

- Geometries: SHG, PG, TG (E1 or E3 delayed; E2 delayed), SD, THG and
  XFROG (SFG, DFG, polarization gate). The XFROG reference pulse is a
  Gaussian of given wavelength, duration and GDD, or a field exported by
  the program.
- Data tab: traces from text files (delays in the first row or column;
  delays in fs, ps or as a stage position; wavelengths in nm or
  frequencies in THz). Background from the edge delays, the corners or a
  constant. `Find trace` sets the wavelength range to the signal that
  changes with delay, so raw spectrometer data with dark level and
  scattered fundamental light can be loaded as they are; the range can
  also be dragged or set by two clicks on the image of the raw data. The
  wavelength fields show the part of the range in use. Optional: the
  measured spectrum of the pulse, with automatic removal of its dark
  level.
- Grid tab: N x N Fourier grid (N = 64 to 1024) chosen from the data
  (the trace fills at most a third of each axis), with area-preserving
  binning and a report of the windows, the coverage and the largest
  value on the border. Automatic noise threshold (3 x noise) or a typed
  one; Jacobian from per-nm to per-frequency intensity; symmetrization
  in delay (SHG). Noise filters, all off by default: median filter of
  values below a level, Fourier low-pass filter and corner suppression.
  Frequency-marginal correction of SHG traces with the measured spectrum,
  only above a set part of the peak of the marginal (2 %) and with the
  factor kept between 1/x and x (x = 10).
- Retrieve tab: COPRA (all geometries) and PCGPA (SHG, PG, TG with E1 or
  E3 delayed, XFROG), started from several initial guesses. A second run
  from the time-reversed result for PG, TG, SD and THG. Spectral
  constraint with the measured spectrum. Fit of the zero delay for PG,
  TG, SD and THG. Live display of the run (up to 20 pictures a second,
  at most about half of the run time). Reversal of the SHG time
  direction.
- Results: FROG error G, duration and transform limit (FWHM), center
  wavelength, spectral width in nm and THz, time-bandwidth product, GDD,
  TOD and FOD; for simulated traces the error of the field.
- Simulator tab: test pulses (Gaussian or sech², chirp up to fourth
  order, self-phase modulation, a second pulse, additive and signal
  noise) in every geometry; a simulated trace can be saved as a data
  file.
- Plots: zoom with the mouse wheel, move by dragging, back to the full
  view by a double click; a right-click menu to copy or save the picture
  of a plot (MATLAB: also to show the axes toolbar). The plot boxes keep
  equal widths and line up. Spectral axis in THz or nm: on the frequency
  axis the plots show intensity per unit frequency, on the wavelength
  axis intensity per unit wavelength (Jacobian c/λ²).
- Export: five text files (field in time, spectrum, measured and
  retrieved trace, summary) and a picture of the window (PNG or PDF).
  The trace files follow the spectral axis: signal frequency (THz), or
  signal wavelength (nm) with intensity per unit wavelength.
- Self test of the numerical core (98 reference values):
  `FROGAnalyzer.selfTest` in MATLAB, `python -m froggui --selftest` in
  Python.
