# FROGAnalyzer

An app for the characterization of ultrashort laser pulses by
frequency-resolved optical gating (FROG). It retrieves the intensity and
phase of a pulse from a measured FROG trace, and it simulates FROG traces
of test pulses.

It is available in two versions with the same functions:

- **MATLAB**: a single file, [`matlab/FROGAnalyzer.m`](matlab/FROGAnalyzer.m)
- **Python**: the folder [`python`](python); it runs without MATLAB

![Main window after a retrieval of the demo data](docs/main_window.png)

*The main window after a retrieval of the demo data
(`demo/frog_shg_fullrange_demo.csv`, synthetic): measured and retrieved
trace and their difference, the pulse in time, its spectrum, the
convergence and the results.*

## Requirements

- MATLAB version: MATLAB R2020b or later, no additional toolboxes
- Python version: Python 3.10 or later (3.13 recommended) on Windows or
  macOS. The install script downloads the packages it needs (numpy,
  matplotlib, PySide6)

## Getting started with the MATLAB version

1. Download `matlab/FROGAnalyzer.m` (or clone this repository) and put it in a
   folder on the MATLAB path.
2. In MATLAB, run

   ```matlab
   FROGAnalyzer
   ```

3. Press `Load trace...` in the Data tab and open
   `demo/frog_shg_fullrange_demo.csv`, then press `Run` in the Retrieve
   tab. [`demo/README_demo.txt`](demo/README_demo.txt) gives the steps and
   the numbers to expect.

`FROGAnalyzer.selfTest` checks the numerical core against 98 reference
values.

## Getting started with the Python version

1. Download the file `FROGAnalyzer_python_v<version>.zip` attached to the
   [latest release](https://github.com/woojae-collab/FROGAnalyzer/releases/latest)
   and unpack it. It holds the program and the demo data. (In a clone of
   this repository the program is in the folder `python` and the demo data
   in `demo`.)
2. Install Python 3.13 from [python.org](https://www.python.org/downloads/).
3. Windows: double-click `install_windows.bat` once, then start the program
   with `run_windows.bat`. macOS: `install_mac.command` once, then
   `run_mac.command`.

[`python/README.txt`](python/README.txt)
([한국어](python/README_KO.txt)) has the details: the mouse actions in the
plots, the differences from the MATLAB version, and how the two versions
were compared. The user manuals below describe the windows of both
versions.

## Data format

Text files (CSV / DAT / TXT; comma, tab or space delimited), the same
layout as for [TRSpecAnalyzer](https://github.com/woojae-collab/TRSpecAnalyzer):

```
corner , t1 , t2 , ... , tN        first row    : delays
l1     , intensity matrix (M x N)  first column : wavelengths or frequencies
...
lM     ,
```

The transposed layout (delays in rows) can be chosen as well. Delays in
fs, ps or as a stage position (um, mm); wavelengths in nm or frequencies
in THz. Raw spectrometer data over a wide range, with dark level and
scattered fundamental light, can be loaded as they are. The measured
spectrum of the pulse (optional) is a file with two columns: wavelength
(nm) and intensity.

## What it does

**Geometries**

- SHG, PG, TG (E1 or E3 delayed; E2 delayed), SD and THG FROG
- XFROG (SFG, DFG, polarization gate) with a known reference pulse:
  Gaussian, or a field exported by the program

**Preparing the trace**

- Background subtraction (edge delays, corners or a constant) and crop
  range; `Find trace` picks the wavelength range of the signal that
  changes with delay
- N x N Fourier grid (N = 64 to 1024) chosen from the data, with
  area-preserving binning and a report of how much of the grid the trace
  fills
- Automatic noise threshold; noise filters after Fittinghoff et al.
  (median filter of low values, Fourier low-pass filter, corner
  suppression)
- Frequency-marginal correction of SHG traces with the measured spectrum

**Retrieval**

- COPRA (all geometries) and PCGPA (SHG, PG, TG with E1 or E3 delayed,
  XFROG), started from several initial guesses
- A second run from the time-reversed result for PG, TG, SD and THG
- Spectral constraint with the measured spectrum
- Fit of the zero delay for the geometries whose traces are not
  symmetric in delay
- Live display of the run
- Results: FROG error G, duration and transform limit (FWHM), center
  wavelength, spectral width, time-bandwidth product, GDD, TOD and FOD
- Reversal of the time direction of SHG results (E(t) and E\*(−t))

**Simulator**

- Test pulses with chirp up to fourth order, self-phase modulation, a
  second pulse and noise, in every geometry; after a retrieval the true
  pulse is drawn for comparison and the error of the field is listed

Results are exported as text files (field in time, spectrum, measured and
retrieved trace, summary); the window or a single plot can be saved as a
picture.

## Documentation

| | PDF | Word |
|---|---|---|
| User manual (English) | [PDF](docs/FROGAnalyzer_User_Manual_EN.pdf) | [docx](docs/FROGAnalyzer_User_Manual_EN.docx) |
| 사용 설명서 (한국어) | [PDF](docs/FROGAnalyzer_User_Manual_KO.pdf) | [docx](docs/FROGAnalyzer_User_Manual_KO.docx) |

## Demo data

The [`demo`](demo) folder holds a synthetic SHG-FROG measurement of a
chirped 800 nm pulse with known answers (transform limit 30 fs,
GDD +300 fs², TOD +6000 fs³). Nothing in it is a measurement.

| File | Contents |
|---|---|
| `frog_shg_fullrange_demo.csv` | the trace as a spectrometer records it over 170–900 nm: dark level, noise, scattered fundamental at 800 nm, zero delay off by 13.7 fs |
| `frog_shg_800nm_demo.csv` | the same kind of trace, already cut to the SHG region |
| `pulse_spectrum_800nm_demo.csv` | the spectrum of the same pulse, 200–1000 nm, with a dark level |

`demo/README_demo.txt` gives the steps and the numbers to expect, so the
program can be checked on your own installation.

## Versions

The version number (major.minor.patch) is shown in the title of the main
window and returned by `FROGAnalyzer.Version`. It is also written into the
first lines of exported files. Changes are listed in
[CHANGELOG.md](CHANGELOG.md), and the released versions stay available
under [Releases](https://github.com/woojae-collab/FROGAnalyzer/releases).
The Python version carries the number of the MATLAB version whose
functions it has. When you report results, please state the version you
used.

## 한국어 안내

FROGAnalyzer는 FROG(frequency-resolved optical gating) trace에서 초단
레이저 펄스의 세기와 위상을 복원하고, 시험용 펄스의 FROG trace를
시뮬레이션하는 프로그램입니다. `matlab` 폴더의 `FROGAnalyzer.m` 파일 하나만 있으면 되고,
MATLAB R2020b 이상에서 추가 toolbox 없이 실행됩니다. 자세한 사용법은
[한국어 사용 설명서](docs/FROGAnalyzer_User_Manual_KO.pdf)를 보세요.

MATLAB 없이 쓸 수 있는 Python판도 `python` 폴더에 있습니다. 기능은
MATLAB판과 같고, 설치와 사용법은 [Python판 안내](python/README_KO.txt)에
있습니다.

## Feedback

Questions and bug reports are welcome under *Issues*. For a bug report,
the text of the error message and, if possible, the data file that
reproduces the problem help most.

## References

The methods of the program are established ones. The publications they
rest on are listed, part by part, in [REFERENCES.md](REFERENCES.md).

## How to cite

If FROGAnalyzer was useful for your work, please cite it and state the
version you used:

> Kim, W. FROGAnalyzer: ultrashort-pulse characterization by
> frequency-resolved optical gating (MATLAB and Python versions),
> version 1.0.0. https://github.com/woojae-collab/FROGAnalyzer

GitHub shows the same citation under *Cite this repository*
([CITATION.cff](CITATION.cff)).

## Author

Woojae Kim, ULS Lab, Department of Chemistry, Yonsei University.
The code was written with Claude Code.

## License

MIT License. See [LICENSE](LICENSE).
