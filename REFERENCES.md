# References

FROGAnalyzer brings established methods for the measurement of
ultrashort pulses by FROG together in one program. This file names, part
by part, the publications these methods rest on. Where the program goes
its own way (for example in the automatic choice of the grid, `Find
trace`, or the limits of the frequency-marginal correction), the manual
and [`CHANGELOG.md`](CHANGELOG.md) describe what it does.

If a result of the program goes into a publication, please consider
citing the papers of the method beside FROGAnalyzer itself (see *How to
cite* in [`README.md`](README.md)).

## FROG: the technique, the geometries and the conventions

The definition of the trace, the signal fields of the geometries, the
phase convention (positive GDD = up-chirp), the FROG error G and the
ambiguities (for SHG-FROG: E(t) and E\*(−t)).

1. R. Trebino, *Frequency-Resolved Optical Gating: The Measurement of
   Ultrashort Laser Pulses* (Kluwer Academic Publishers, Boston, 2002).
2. R. Trebino, K. W. DeLong, D. N. Fittinghoff, J. N. Sweetser,
   M. A. Krumbügel, B. A. Richman and D. J. Kane, "Measuring ultrashort
   laser pulses in the time-frequency domain using frequency-resolved
   optical gating," *Rev. Sci. Instrum.* **68**, 3277–3295 (1997).
   https://frog.gatech.edu/Pubs/Trebino-FROGreview-RSI-1997.pdf
3. D. J. Kane and R. Trebino, "Characterization of arbitrary femtosecond
   pulses using frequency-resolved optical gating," *IEEE J. Quantum
   Electron.* **29**, 571 (1993). https://doi.org/10.1109/3.199311
4. K. W. DeLong and R. Trebino, "Comparison of ultrashort-pulse
   frequency-resolved-optical-gating traces for three common beam
   geometries," *J. Opt. Soc. Am. B* **11**, 1595 (1994).
   https://www.frog.gatech.edu/Pubs/DeLong-ComparisonFROGgeoms-JOSAB-1994.pdf

## SHG-FROG and the frequency marginal

The SHG geometry, its time-direction ambiguity, and the frequency
marginal of an SHG trace as the autoconvolution of the pulse spectrum,
which the program uses to check and correct the spectral response.

5. K. W. DeLong, R. Trebino, J. Hunter and W. E. White,
   "Frequency-resolved optical gating with the use of second-harmonic
   generation," *J. Opt. Soc. Am. B* **11**, 2206 (1994).
   https://doi.org/10.1364/JOSAB.11.002206

## Retrieval algorithms

COPRA (common pulse retrieval algorithm): the default algorithm of the
program, for all geometries, with its local and global stages.

6. N. C. Geib, M. Zilk, T. Pertsch and F. Eilenberger, "Common pulse
   retrieval algorithm: a fast and universal method to retrieve
   ultrashort pulses," *Optica* **6**, 495–505 (2019).
   https://doi.org/10.1364/OPTICA.6.000495

PCGPA (principal components generalized projections algorithm).

7. D. J. Kane, "Recent progress toward real-time measurement of
   ultrashort laser pulses," *IEEE J. Quantum Electron.* **35**,
   421–431 (1999).
8. D. J. Kane, "Principal components generalized projections: a review,"
   *J. Opt. Soc. Am. B* **25**, A120 (2008).
   https://doi.org/10.1364/JOSAB.25.00A120

## Noise and the noise filters

The effect of noise on FROG retrievals and the filters the program
offers (Fourier low-pass filtering, corner suppression; the median
filter of low values follows the same aim).

9. D. N. Fittinghoff, K. W. DeLong, R. Trebino and C. L. Ladera, "Noise
   sensitivity in frequency-resolved optical-gating measurements of
   ultrashort pulses," *J. Opt. Soc. Am. B* **12**, 1955 (1995).
   https://frog.gatech.edu/Pubs/Fittinghoff-NoiseFROG-JOSAB1995.pdf

## Values of the FROG error G

The rough guide for acceptable values of G quoted in the manual.

10. "Real-time measurement of ultrashort laser pulses," U.S. Patent
    7,130,052.
    https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/7130052
