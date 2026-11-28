FROGAnalyzer demo data
======================

A synthetic SHG-FROG measurement of a chirped 800 nm pulse with known
answers, for a first run of FROGAnalyzer. Everything in this folder is
simulated; it contains no measurement.

The pulse: center 800 nm, transform limit 30 fs (FWHM), GDD +300 fs^2,
TOD +6000 fs^3; its duration is 37.0 fs (FWHM).


Files
-----
frog_shg_fullrange_demo.csv    the trace as a spectrometer records it:
                               2048 wavelengths over 170-900 nm x 161
                               delays (-226.3 to 253.7 fs, step 3 fs),
                               with dark level, noise, scattered
                               fundamental at 800 nm and a zero delay
                               that is off by 13.7 fs
frog_shg_800nm_demo.csv        the same kind of trace, already cut to the
                               SHG region (1024 wavelengths over
                               377.8-424.9 nm x 161 delays)
pulse_spectrum_800nm_demo.csv  the spectrum of the same pulse,
                               200-1000 nm, with a dark level (two
                               columns: wavelength in nm, intensity)


Steps and the numbers to expect
-------------------------------
Random numbers (initial guesses, the order of the delays in COPRA) make
two runs end at slightly different numbers.

1. Data tab, "Load trace...": open frog_shg_fullrange_demo.csv.
   The status line reports the trace at about 386-416 nm, and the
   wavelength range becomes about 370-432 nm.
2. Grid tab: N = 128, trace center about 400.1 nm, zero delay about
   13.7 fs.
3. Data tab, "Load spectrum...": open pulse_spectrum_800nm_demo.csv.
   The frequency-marginal correction is switched on (Grid tab); the two
   curves of "Frequency marginal check" agree.
4. Retrieve tab, "Run".

   Quantity           Expected            True value
   FROG error G       about 0.001         -
   Duration (FWHM)    37.4 fs             37.0 fs
   GDD                +301 fs^2           +300 fs^2
   TOD                about +5900 fs^3    +6000 fs^3

   If the table shows GDD near -300 fs^2, press "Reverse time (SHG
   twin)": SHG-FROG cannot tell the direction of time.

5. Optional: in the Simulator tab, "Generate trace" with the default
   settings makes a trace of a similar pulse (GDD +300 fs^2, no TOD) whose
   true field is known; after "Run" the results table also lists the error of
   the retrieved field.

The user manuals in the folder docs describe every step in detail.
