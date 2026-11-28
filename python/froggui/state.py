"""State and work flow of FROGAnalyzer without the window: a port of the
methods of FROGAnalyzer.m that do not draw. Method names follow the MATLAB
program. The values of the controls are kept in self.p (names as in the
table DEFAULTS); the window (app.FROGAnalyzer) shows them and writes them.

Everything here also runs without Qt (headless tests)."""
import datetime
import os
import re
import time
import types

import numpy as np

from frog.core import (C_NM_FS, GEOMETRIES, time_axis, freq_axis, ft, copra,
                       pcgpa, initial_guess, start_kinds, time_reversed)
from frog import preprocess as pp
from frog.analysis import (pulse_parameters, normalize_field, field_error,
                           time_reverse)
from frog.simulate import make_pulse, simulate_trace, trace_to_wavelength
from frog.pipeline import fit_zero_delay

VERSION = "1.0.0"            # the MATLAB version whose functions this has
VERSION_DATE = "2026-11-27"
C = C_NM_FS

GEOM_ITEMS = [("shg", "SHG-FROG"), ("pg", "PG-FROG"),
              ("tg1", "TG-FROG (E1 or E3 delayed)"),
              ("tg2", "TG-FROG (E2 delayed)"), ("sd", "SD-FROG"),
              ("thg", "THG-FROG"), ("xsfg", "XFROG (SFG)"),
              ("xdfg", "XFROG (DFG)"), ("xpg", "XFROG (polarization gate)")]

# values of the controls, as when the MATLAB program starts
DEFAULTS = dict(
    geom="shg",
    # Data tab
    layout="wlrows", delayUnit="fs", specUnit="nm", flipDelay=False,
    bg="edge", bgEdge=3, bgConst=0.0,
    cropD1=0.0, cropD2=0.0, cropW1=0.0, cropW2=0.0,
    refSrc="gauss", refWl=800.0, refFwhm=35.0, refGdd=0.0, rawScale="lin",
    # Grid tab
    N=128, dt=4.0, centerWl=400.0, tau0=0.0, jacobian=True, autoThr=True,
    thr=0.0, clip=False, sym=False, margCorr=False, margLevel=2.0, margMax=10.0,
    median=False, medLevel=5.0, lowpass=False, lpRadius=0.5, corner=False, cornerD=100.0,
    # Retrieve tab
    algo="copra", iters=300, starts=6, trial=20, cont=False, twin=True,
    specOn=False, specW=0.5, live=True,
    specAxis="wl", scale="lin", phaseThr=1.0, center=True,
    # Simulator tab
    simWl=800.0, simFwhm=30.0, simShape="gauss", simGdd=300.0, simTod=0.0,
    simFod=0.0, simSpm=0.0, simDblAmp=0.0, simDblSep=80.0, simDblPhase=0.0,
    simN=128, simAutoDt=True, simDt=4.0, simNoiseAdd=0.0, simNoiseMult=0.0)


class FrogError(Exception):
    """An error with a message for the user (error() in the MATLAB
    program); the window shows it in a dialog."""


def ui_text(s):
    """Superscript markup -> Unicode for labels and table cells
    (FROGAnalyzer.uiText): 'fs^2' -> 'fs' + superscript 2."""
    return (s.replace("^2", "²").replace("^3", "³")
             .replace("^4", "⁴"))


# ---------------------------------------------------------------------
# files
# ---------------------------------------------------------------------
def _number(tok):
    tok = tok.strip().strip('"').strip("'")
    if not tok:
        return np.nan
    try:
        return float(tok)
    except ValueError:
        return np.nan


def read_numeric_file(path):
    """Numeric matrix from a text file (readNumericFile): comma, tab,
    semicolon or space separated; text after % is a comment; cells that
    are not numbers are NaN; rows and columns without any number are
    left out."""
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.split("%", 1)[0].strip()
            if not line:
                continue
            if "," in line:
                parts = line.split(",")
            elif "\t" in line:
                parts = line.split("\t")
            elif ";" in line:
                parts = line.split(";")
            else:
                parts = re.split(r"\s+", line)
            rows.append([_number(t) for t in parts])
    if not rows:
        raise FrogError("No numbers found in %s." % path)
    n = max(len(r) for r in rows)
    M = np.full((len(rows), n), np.nan)
    for i, r in enumerate(rows):
        M[i, :len(r)] = r
    M = M[np.any(np.isfinite(M), axis=1)]
    if M.size == 0:
        raise FrogError("No numbers found in %s." % path)
    M = M[:, np.any(np.isfinite(M), axis=0)]
    return M


def guess_layout(M):
    """'wlrows' (first column = wavelengths), 'delayrows' or None if the
    file does not tell (FROGAnalyzer.guessLayout)."""
    r = M[0, 1:]
    r = r[np.isfinite(r)]
    c = M[1:, 0]
    c = c[np.isfinite(c)]
    if r.size == 0 or c.size == 0:
        return None

    def looks_wl(v):
        return bool(np.all(v > 0) and v.min() > 0.1 * v.max())
    if looks_wl(c) and not looks_wl(r):
        return "wlrows"
    if looks_wl(r) and not looks_wl(c):
        return "delayrows"
    return None


def _fmt(v):
    if np.isnan(v):
        return "NaN"
    if np.isinf(v):
        return "Inf" if v > 0 else "-Inf"
    return "%.8g" % v


def write_table(path, names, M, header_lines):
    """Text file: comment lines (%), a line of column names and the
    matrix, tab separated (FROGAnalyzer.writeTable)."""
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for h in header_lines:
            fh.write("% " + h + "\n")
        if names:
            fh.write("% " + "\t".join(names) + "\n")
        for row in np.atleast_2d(M):
            fh.write("\t".join(_fmt(v) for v in row) + "\n")


def unwrap_from_peak(p, w):
    k = int(np.argmax(w))
    out = np.empty_like(p)
    out[k:] = np.unwrap(p[k:])
    out[:k + 1] = np.unwrap(p[k::-1])[::-1]
    return out - out[k]


def raw_display(I, mode):
    """Image of the raw data for the color scale (rawDisplay): 'lin' as
    loaded (automatic range), 'sqrt' or 'log' (3 decades) of the data
    above their 5 % quantile, normalized to the peak."""
    if mode == "lin":
        return I, None
    v = np.sort(I.ravel())
    base = v[max(0, int(np.floor(0.05 * v.size + 0.5)) - 1)]
    D = np.maximum(I - base, 0.0)
    pk = D.max()
    if pk > 0:
        D = D / pk
    if mode == "sqrt":
        return np.sqrt(D), (0.0, 1.0)
    return np.log10(np.maximum(D, 1e-3)), (-3.0, 0.0)


# ---------------------------------------------------------------------
# the state
# ---------------------------------------------------------------------
class AppState:
    Version = VERSION
    VersionDate = VERSION_DATE

    def __init__(self):
        self.p = types.SimpleNamespace(**DEFAULTS)
        self.rng = np.random.default_rng()
        # raw data
        self.source = "none"           # 'none' | 'file' | 'sim'
        self.rawFile = ""
        self.rawDelay = None
        self.rawWl = None
        self.rawI = None
        self.rawIsFreq = False
        self.fileLabel = "No file loaded"
        # optional data
        self.specFile = ""
        self.specWl = None
        self.specI = None
        self.refFile = ""
        self.refT = None
        self.refI = None
        self.refPhi = None
        # retrieval grid
        self.N = 128
        self.dt = 4.0
        self.f0sig = None
        self.tauG = None
        self.fG = None
        self.cropW = None               # wavelength range set by the user (nm)
        self.Tbase = None
        self.T = None
        self.margData = None
        self.gridInfo = ["No trace."]
        # result
        self.clearResult()
        self.truth = None
        self.allowReversal = True
        # run state
        self.running = False
        self.stopFlag = False
        self.runLabel = ""
        self.status = ""

    # -----------------------------------------------------------------
    # geometry and carriers
    # -----------------------------------------------------------------
    def geomInfo(self):
        return GEOMETRIES[self.p.geom]          # (base, sign, harmonic)

    def geomName(self):
        return dict(GEOM_ITEMS)[self.p.geom]

    def isXfrog(self):
        return self.geomInfo()[0] == "x"

    def fundamentalCarrier(self):
        """Carrier frequency (1/fs) of the pulse from the center of the
        trace grid."""
        geom = self.p.geom
        harm = self.geomInfo()[2]
        fref = C / self.p.refWl
        if geom == "xsfg":
            return self.f0sig - fref
        if geom == "xdfg":
            return self.f0sig + fref
        return self.f0sig / harm

    def signalCarrier(self, f0):
        geom = self.p.geom
        harm = self.geomInfo()[2]
        fref = C / self.p.refWl
        if geom == "xsfg":
            return f0 + fref
        if geom == "xdfg":
            return f0 - fref
        return f0 * harm

    def onGeometryChanged(self):
        self.p.center = not self.isXfrog()
        if self.Tbase is not None:
            self.finalizeGrid(True)

    # -----------------------------------------------------------------
    # loading the trace
    # -----------------------------------------------------------------
    def loadTraceFile(self, path, guessLayout=True):
        M = read_numeric_file(path)
        if M.shape[0] < 4 or M.shape[1] < 4:
            raise FrogError("The data matrix is too small (at least 4 x 4).")
        if guessLayout:
            lay = guess_layout(M)
            if lay:
                self.p.layout = lay
        if self.p.layout == "wlrows":
            d = M[0, 1:]
            wl = M[1:, 0]
            I = M[1:, 1:].T
        else:
            d = M[1:, 0]
            wl = M[0, 1:]
            I = M[1:, 1:]
        okD = np.isfinite(d)
        okW = np.isfinite(wl)
        if np.count_nonzero(okD) < 3 or np.count_nonzero(okW) < 3:
            raise FrogError("The first row or the first column of the file "
                            "holds no numbers.")
        d = d[okD]
        wl = wl[okW]
        I = I[np.ix_(okD, okW)]
        I = np.where(np.isfinite(I), I, 0.0)
        unit = self.p.delayUnit
        if unit == "ps":
            d = d * 1e3
        elif unit == "um":
            d = d * (2e3 / C)
        elif unit == "mm":
            d = d * (2e6 / C)
        if self.p.flipDelay:
            d = -d
        isFreq = self.p.specUnit == "thz"
        if isFreq:
            if np.any(wl <= 0):
                raise FrogError("Frequencies must be positive.")
            wl = C / (wl * 1e-3)
        elif np.any(wl <= 0):
            raise FrogError('Wavelengths must be positive. Check "File '
                            'layout" in the Data tab.')
        d, idd = np.unique(d, return_index=True)
        I = I[idd, :]
        wl, iw = np.unique(wl, return_index=True)
        I = I[:, iw]
        self.source = "file"
        self.rawFile = path
        self.rawDelay = d
        self.rawWl = wl
        self.rawI = I
        self.rawIsFreq = isFreq
        self.truth = None
        name = os.path.basename(path)
        self.fileLabel = "%s  (%d delays x %d wavelengths)" % (name, d.size, wl.size)
        self.setCropFull()
        msg = self.applyFindTrace()
        self.autoGridFromRaw(True)
        self.regrid()
        return "Loaded %s. %s" % (name, msg)

    def onFileOptionChanged(self):
        if self.source == "file" and self.rawFile:
            return self.loadTraceFile(self.rawFile, False)
        return None

    def setCropFull(self):
        if self.rawI is None:
            return
        self.p.cropD1 = float(self.rawDelay.min())
        self.p.cropD2 = float(self.rawDelay.max())
        self.setCropW(self.rawWl.min(), self.rawWl.max())

    def setCropW(self, w1, w2):
        """New wavelength range set by the user (typed, dragged, Find
        trace, reset); the fields show it until the next grid."""
        w1, w2 = sorted((float(w1), float(w2)))
        self.cropW = (w1, w2)
        self.p.cropW1, self.p.cropW2 = w1, w2

    def onCropWTyped(self):
        """A value typed into the wavelength range: the two fields as they
        stand are the new range."""
        self.setCropW(self.p.cropW1, self.p.cropW2)
        self.onCropChanged()

    def usedCropW(self):
        """The part of the set wavelength range that is used: within the
        data and the frequency window of the grid."""
        w = getattr(self, "cropW", None) or tuple(sorted((self.p.cropW1, self.p.cropW2)))
        w1, w2 = w
        if self.rawWl is not None:
            w1, w2 = max(w1, float(self.rawWl.min())), min(w2, float(self.rawWl.max()))
        fpos = self.fG[self.fG > 0] if self.fG is not None else np.array([])
        if fpos.size >= 2:
            w1, w2 = max(w1, C / fpos.max()), min(w2, C / fpos.min())
        return w1, w2

    def onResetCrop(self):
        self.setCropFull()
        self.onCropChanged()

    def onCropChanged(self):
        """A new crop range: choose the grid again from the data."""
        if self.source != "file" or self.rawI is None:
            return
        self.autoGridFromRaw(True)
        self.regrid()

    def onFindTrace(self):
        if self.source != "file" or self.rawI is None:
            raise FrogError("Load a trace first.")
        msg = self.applyFindTrace()
        self.onCropChanged()
        return msg

    def applyFindTrace(self):
        """Set the wavelength range to the band found by find_trace; keep
        the range if nothing is found. Returns a message."""
        r = pp.find_trace(self.rawWl, self.rawI, 6.0, 0.5)
        if r is None:
            return ("Find trace: no signal that changes with delay was "
                    "found; the full wavelength range is used.")
        self.setCropW(r["range"][0], r["range"][1])
        msg = ("Trace found at %.1f - %.1f nm; wavelength range set to "
               "%.1f - %.1f nm." % (r["band"][0], r["band"][1],
                                    r["range"][0], r["range"][1]))
        if r["others"]:
            parts = ["%.0f - %.0f nm" % (a, b) for a, b in r["others"]]
            msg += " Weaker signal left out: " + ", ".join(parts) + "."
        return msg

    def croppedRaw(self):
        p = self.p
        d1, d2 = sorted((p.cropD1, p.cropD2))
        # the range set by the user (the fields may show less)
        w1, w2 = getattr(self, "cropW", None) or sorted((p.cropW1, p.cropW2))
        kd = (self.rawDelay >= d1) & (self.rawDelay <= d2)
        kw = (self.rawWl >= w1) & (self.rawWl <= w2)
        if np.count_nonzero(kd) < 4 or np.count_nonzero(kw) < 4:
            raise FrogError("The crop range holds fewer than 4 delays or "
                            "wavelengths.")
        return self.rawDelay[kd], self.rawWl[kw], self.rawI[np.ix_(kd, kw)]

    def rawInFrequency(self):
        """Cropped, background-subtracted raw data on a frequency axis."""
        d, wl, I = self.croppedRaw()
        I = pp.subtract_background(I, self.p.bg, self.p.bgEdge, self.p.bgConst)
        f, If = pp.to_frequency(wl, I, self.p.jacobian and not self.rawIsFreq)
        return d, f, If

    # -----------------------------------------------------------------
    # optional data: spectrum and XFROG reference
    # -----------------------------------------------------------------
    def loadSpectrumFile(self, path):
        M = read_numeric_file(path)
        if M.shape[1] < 2 or M.shape[0] < 3:
            raise FrogError("The spectrum file needs two columns: wavelength "
                            "(nm) and intensity.")
        M = M[np.all(np.isfinite(M[:, :2]), axis=1)]
        if M.shape[0] < 3:
            raise FrogError("The spectrum file needs two columns: wavelength "
                            "(nm) and intensity.")
        wl, k = np.unique(M[:, 0], return_index=True)
        S = M[k, 1]
        if np.any(wl <= 0):
            raise FrogError("Wavelengths must be positive.")
        S, base = pp.clean_spectrum(S, 5.0, 0.25)
        if not np.any(S > 0):
            raise FrogError("The spectrum holds no signal.")
        self.specWl = wl
        self.specI = S
        self.specFile = path
        nz = np.nonzero(S > 0)[0]
        msg = ("Loaded spectrum %s (baseline %.3g subtracted, signal "
               "%.1f - %.1f nm)." % (os.path.basename(path), base,
                                     wl[nz[0]], wl[nz[-1]]))
        if self.geomInfo()[0] == "shg":
            self.p.margCorr = True
            msg += " Frequency-marginal correction switched on (Grid tab)."
        if self.Tbase is not None:
            self.finalizeGrid(True)
        return msg

    def clearSpectrum(self):
        if self.specWl is None:
            return None
        self.specWl = None
        self.specI = None
        self.specFile = ""
        self.p.specOn = False
        self.p.margCorr = False
        if self.Tbase is not None:
            self.finalizeGrid(True)
        return ("Spectrum removed; frequency-marginal correction and "
                "spectral constraint switched off.")

    def spectrumAmp(self, N, dt):
        """Square root of the loaded spectrum (per unit frequency) on the
        frequency grid of the field."""
        f = self.fundamentalCarrier() + freq_axis(N, dt)
        fS = C / self.specWl
        SS = self.specI * self.specWl ** 2 / C
        o = np.argsort(fS)
        Sg = np.interp(f, fS[o], SS[o], left=0.0, right=0.0)
        amp = np.sqrt(np.maximum(Sg, 0.0))
        if not np.any(amp > 0):
            raise FrogError("The loaded spectrum does not overlap the "
                            "frequency range of the grid. Check the trace "
                            "center (Grid tab).")
        return amp

    def retrievalOptions(self):
        """Options of the algorithms, with the spectral constraint if it
        is switched on."""
        if self.p.specOn and self.specWl is not None:
            return dict(spec_amp=self.spectrumAmp(self.N, self.dt),
                        spec_weight=float(self.p.specW))
        return dict(spec_amp=None, spec_weight=1.0)

    def loadReferenceFile(self, path):
        M = read_numeric_file(path)
        if M.shape[1] < 3 or M.shape[0] < 3:
            raise FrogError("The reference file needs three columns: time "
                            "(fs), intensity and phase (rad).")
        M = M[np.isfinite(M[:, 0]) & np.isfinite(M[:, 1])]
        t, k = np.unique(M[:, 0], return_index=True)
        self.refT = t
        self.refI = np.maximum(M[k, 1], 0.0)
        ph = M[k, 2]
        self.refPhi = np.where(np.isfinite(ph), ph, 0.0)
        self.refFile = path
        self.p.refSrc = "file"
        self.onReferenceChanged()
        return "Loaded reference %s." % os.path.basename(path)

    def onReferenceChanged(self):
        if self.isXfrog():
            self.clearResult()

    def referenceField(self, N, dt):
        """Reference pulse of an XFROG measurement on the grid; None for
        the other geometries."""
        if not self.isXfrog():
            return None
        t = time_axis(N, dt)
        if self.p.refSrc == "file":
            if self.refT is None:
                raise FrogError("XFROG needs a reference pulse: load one in "
                                "the Data tab or choose the Gaussian "
                                "reference.")
            amp = np.interp(t, self.refT, np.sqrt(self.refI), left=0.0, right=0.0)
            ph = np.interp(t, self.refT, self.refPhi, left=0.0, right=0.0)
            Eref = amp * np.exp(-1j * ph)
        else:
            Eref = make_pulse(N, dt, fwhm_tl=self.p.refFwhm, gdd=self.p.refGdd)
        if np.max(np.abs(Eref)) == 0:
            raise FrogError("The reference pulse is zero on the time grid.")
        return Eref

    # -----------------------------------------------------------------
    # grid
    # -----------------------------------------------------------------
    def onPrepChanged(self):
        if self.source == "file":
            self.regrid()
        elif self.source == "sim":
            self.syncGridControls()
            self.finalizeGrid(True)

    def onGridSizeChanged(self):
        if self.source == "file":
            self.autoGridFromRaw(False)
        self.onPrepChanged()

    def onAutoGrid(self):
        if self.source != "file":
            self.syncGridControls()
            return
        self.autoGridFromRaw(True)
        self.regrid()

    def syncGridControls(self):
        """Write the grid of the current trace back to the controls."""
        if self.f0sig is None:
            return
        self.p.N = int(self.N)
        self.p.dt = float(self.dt)
        self.p.centerWl = C / self.f0sig
        if self.source == "sim":
            self.p.tau0 = 0.0

    def autoGridFromRaw(self, chooseN):
        d, f, If = self.rawInFrequency()
        if np.max(If) <= 0:
            raise FrogError("The trace has no positive values after "
                            "background subtraction.")
        Nsel = None if chooseN else int(self.p.N)
        N, dt, f0, tau0 = pp.auto_setup(d, f, If, Nsel, 1 / 3, 0.01)
        if N > 1024:
            N, dt, _, _ = pp.auto_setup(d, f, If, 1024, 1 / 3, 0.01)
        self.p.N = int(N)
        self.p.dt = float(dt)
        self.p.centerWl = C / f0
        self.p.tau0 = float(tau0)

    def regrid(self):
        """Raw data -> trace on the N x N grid."""
        if self.source != "file" or self.rawI is None:
            return
        d, f, If = self.rawInFrequency()
        N = int(self.p.N)
        dt = float(self.p.dt)
        f0 = C / self.p.centerWl
        Tb, tg, fg = pp.resample_to_grid(d, f, If, N, dt, f0, self.p.tau0)
        if np.max(Tb) <= 0:
            raise FrogError("The trace is empty on this grid. Check the time "
                            "step and the trace center (or press Auto grid).")
        self.N, self.dt, self.f0sig = N, dt, f0
        self.tauG, self.fG, self.Tbase = tg, fg, Tb
        # the Data tab shows the part of the wavelength range in use
        u = self.usedCropW()
        if u[1] > u[0]:
            self.p.cropW1, self.p.cropW2 = u
        self.finalizeGrid(True)

    def filterTrace(self, T):
        """Noise filters of the Grid tab on a grid trace (rows: delay):
        median filter of low values, Fourier low-pass filter, corner
        suppression (Fittinghoff et al., JOSA B 12, 1955 (1995))."""
        p = self.p
        if p.median:
            T = pp.median_low(T, p.medLevel / 100.0)
        if p.lowpass:
            T = pp.lowpass_trace(T, p.lpRadius)
        if p.corner:
            T = pp.corner_suppress(T, p.cornerD / 100.0)
        return T

    def cleanGridTrace(self, Tb):
        """Base grid trace -> trace for the retrieval: noise filters,
        marginal correction (SHG), peak 1, negative values, threshold,
        symmetrization (SHG). Also returns the data of the marginal check."""
        Tb = self.filterTrace(Tb)
        base = self.geomInfo()[0]
        md = None
        if base == "shg" and self.specWl is not None:
            fS = C / self.specWl
            SS = self.specI * self.specWl ** 2 / C
            marg, ac = pp.shg_marginal_check(np.maximum(Tb, 0), self.fG,
                                             self.f0sig, fS, SS)
            md = dict(marg=marg, ac=ac)
            if self.p.margCorr:
                # corrected only where the marginal is above the set
                # percentage of its peak; factor between 1/x and x
                corr = np.ones_like(marg)
                k = marg > self.p.margLevel / 100.0 * marg.max()
                corr[k] = ac[k] / marg[k]
                fm = max(float(self.p.margMax), 1.0)
                corr = np.clip(corr, 1.0 / fm, fm)
                Tb = Tb * corr[None, :]
        Tb = pp.clean_trace(Tb, self.p.clip, self.p.thr / 100.0)
        if self.p.sym and base == "shg":
            Tb = pp.symmetrize_delay(Tb)
        return Tb, md

    def finalizeGrid(self, clearRes):
        if self.p.autoThr:
            # noise of the filtered trace
            self.p.thr = min(100.0 * pp.auto_threshold(self.filterTrace(self.Tbase)), 100.0)
        self.T, self.margData = self.cleanGridTrace(self.Tbase)
        if clearRes:
            self.clearResult()
        self.gridInfo = self.updateGridInfo()

    def updateGridInfo(self):
        if self.T is None:
            return ["No trace."]
        N, dt = self.N, self.dt
        df = 1 / (N * dt)
        fpos = self.fG[self.fG > 0]
        L = ["Grid: %d x %d" % (N, N),
             "Time / delay window: %.4g fs, step %.4g fs" % (N * dt, dt),
             "Frequency window: %.4g THz, step %.4g THz" % (1e3 / dt, 1e3 * df)]
        if fpos.size:
            L.append("Signal wavelengths: %.1f - %.1f nm" % (C / fpos.max(), C / fpos.min()))
        if np.any(self.fG <= 0):
            L.append("Warning: the frequency window reaches zero frequency "
                     "(time step too small).")
        Tp = np.maximum(self.T, 0)
        mt, mf = Tp.sum(1), Tp.sum(0)
        L.append("Trace above 1 %% of its marginals: %.0f %% of the delay "
                 "axis, %.0f %% of the frequency axis"
                 % (100 * np.count_nonzero(mt >= 0.01 * mt.max()) / N,
                    100 * np.count_nonzero(mf >= 0.01 * mf.max()) / N))
        ef = pp.edge_fraction(Tp)
        L.append("Largest value on the border: %.2g %% of the peak" % (100 * ef))
        if ef > 0.01:
            L.append("Warning: the trace is cut off by the grid (larger N, "
                     "or another time step).")
        if self.source == "file":
            d, wl, _ = self.croppedRaw()
            dd = float(np.median(np.diff(d)))
            L.append("Data: %d delays (step %.4g fs), %d wavelengths (step "
                     "%.3g nm)" % (d.size, dd, wl.size, np.median(np.diff(wl))))
            if dd > 1.5 * dt:
                L.append("Note: the measured delay step is larger than dt; "
                         "the delay axis is interpolated.")
            if d.max() - d.min() < 0.5 * N * dt:
                L.append("Note: the measured delays cover less than half of "
                         "the delay window; outside it the trace is taken "
                         "as zero.")
        else:
            L.append("Data: simulated trace")
        return L

    # -----------------------------------------------------------------
    # retrieval
    # -----------------------------------------------------------------
    def clearResult(self):
        self.Eraw = None
        self.E = None
        self.G = np.nan
        self.mu = np.nan
        self.Tret = None
        self.hist = None
        self.params = None
        self.fieldErr = np.nan
        self.runLabel = ""

    def _iter(self, it, Gk, Ecur, stage, nTot, label, live, progress):
        if progress is not None:
            if progress(it, Gk, Ecur, stage, nTot, label, live):
                self.stopFlag = True
        return self.stopFlag

    def runRetrieval(self, E0=None, allowTwin=True, progress=None):
        """Retrieval with the settings of the Retrieve tab. E0: field to
        start from (None: new guesses, or the current result if
        'Continue' is on). progress(it, G, E, stage, nTot, label, live)
        is called after every iteration and returns True to stop."""
        p = self.p
        geom = p.geom
        base = self.geomInfo()[0]
        algo = p.algo
        if algo == "pcgpa" and base in ("sd", "thg"):
            raise FrogError("PCGPA is offered for SHG, PG, TG (E1 or E3 "
                            "delayed) and XFROG. Use COPRA for this geometry.")
        nIter = int(round(p.iters))
        nSt = int(round(p.starts))
        nTr = int(round(p.trial))
        Eref = self.referenceField(self.N, self.dt)
        opt = self.retrievalOptions()
        Tm, tau, dt = self.T, self.tauG, self.dt
        t0 = time.time()

        def runAlgo(Es, n, cb, trial):
            if algo == "pcgpa":
                return pcgpa(Tm, dt, geom, Es, n, Eref=Eref, callback=cb, **opt)
            return copra(Tm, tau, dt, geom, Es, n, Eref=Eref,
                         mode="local" if trial else "auto", rng=self.rng,
                         callback=cb, **opt)

        if E0 is None and p.cont and self.Eraw is not None and self.Eraw.size == self.N:
            E0 = self.Eraw
        if E0 is not None and np.size(E0) != self.N:
            E0 = None
        if E0 is None:
            kinds = start_kinds(nSt, opt["spec_amp"] is not None)
            if len(kinds) == 1:
                E0 = initial_guess(Tm, tau, dt, kinds[0], self.rng, opt["spec_amp"])
            else:
                bestG = np.inf
                for k, kd in enumerate(kinds):
                    if self.stopFlag:
                        break
                    Ek = initial_guess(Tm, tau, dt, kd, self.rng, opt["spec_amp"])
                    lbl = "Guess %d of %d, iteration" % (k + 1, len(kinds))
                    rk = runAlgo(Ek, nTr, lambda it, Gk, Ec, st, lbl=lbl:
                                 self._iter(it, Gk, Ec, st, nTr, lbl, False, progress),
                                 True)
                    if rk["G"] < bestG:
                        bestG, E0 = rk["G"], rk["E"]
                if E0 is None:
                    E0 = initial_guess(Tm, tau, dt, "gauss", self.rng)
        if self.stopFlag:
            nIter = 0
        res = runAlgo(E0, nIter, lambda it, Gk, Ec, st:
                      self._iter(it, Gk, Ec, st, nIter, "Iteration", True, progress),
                      False)
        nDone = len(res["history"]) - 1
        if (allowTwin and p.twin and not self.stopFlag and nIter > 0
                and base in ("pg", "sd", "thg")):
            # PG, TG, SD, THG: the time-reversed pulse gives a similar
            # trace; try it and keep the better one
            res2 = runAlgo(time_reversed(res["E"]), nIter, lambda it, Gk, Ec, st:
                           self._iter(it, Gk, Ec, st, nIter,
                                      "Time-reversed start, iteration", False, progress),
                           False)
            nDone += len(res2["history"]) - 1
            if res2["G"] < res["G"]:
                res = res2
        self.Eraw = res["E"]
        self.G = float(res["G"])
        self.mu = float(res["mu"])
        self.Tret = res["T"]
        self.hist = np.asarray(res["history"], dtype=float)
        self.allowReversal = True
        self.postProcess()
        word = "Stopped" if self.stopFlag else "Done"
        self.runLabel = "%s: G = %.3g  (%d iterations, %.1f s)" % (
            word, self.G, nDone, time.time() - t0)
        msg = "Retrieval finished: FROG error G = %.4g." % self.G
        if self.source == "file" and base not in ("shg", "x"):
            msg += (' For this geometry "Fit zero delay" refines the zero '
                    'of the delay axis.')
        return msg

    def checkFitZeroDelay(self):
        """None if the zero-delay fit can run, else (message, title)."""
        base = self.geomInfo()[0]
        if self.source != "file":
            return ("The zero delay is fitted for a trace loaded from a "
                    "file. A simulated trace has its zero delay at zero.")
        if base == "shg":
            return ("An SHG-FROG trace is symmetric in delay: its zero delay "
                    'is the center of the trace, which "Auto grid" has '
                    "already set.")
        if base == "x":
            return ("For XFROG another zero delay only moves the pulse in "
                    "time relative to the reference.")
        if self.Eraw is None:
            return "Run a retrieval first."
        return None

    def fitZeroDelayRun(self, progress=None, fitProgress=None):
        """Up to three passes: search for the zero delay with the current
        field, then retrieve again on the new grid trace.
        fitProgress(pass, k, tau0, G) returns True to stop."""
        why = self.checkFitZeroDelay()
        if why:
            raise FrogError(why)
        geom = self.p.geom
        tauFirst = self.p.tau0
        for npass in range(1, 4):
            d, f, If = self.rawInFrequency()
            N, dt, f0 = self.N, self.dt, self.f0sig

            def make_trace(x):
                return self.cleanGridTrace(pp.resample_to_grid(d, f, If, N, dt, f0, x)[0])[0]

            def cb(k, x, Gk, npass=npass):
                if fitProgress is not None and fitProgress(npass, k, x, Gk):
                    self.stopFlag = True
                return self.stopFlag
            opt = self.retrievalOptions()
            tauPrev = self.p.tau0
            tauBest, Ebest, _ = fit_zero_delay(make_trace, self.tauG, dt, geom,
                                               self.Eraw, tauPrev, 2 * dt, 7, 60,
                                               0.02 * dt, None, callback=cb, **opt)
            self.p.tau0 = float(tauBest)
            self.regrid()
            self.runRetrieval(Ebest, False, progress)
            if self.stopFlag or abs(tauBest - tauPrev) < 0.05 * dt:
                break
        return ("Zero delay: %.4g fs (before: %.4g fs). FROG error G = %.4g."
                % (self.p.tau0, tauFirst, self.G))

    def postProcess(self):
        """Displayed field (trivial ambiguities removed) and its numbers."""
        if self.Eraw is None:
            self.E = None
            self.params = None
            self.fieldErr = np.nan
            return
        isShg = self.geomInfo()[0] == "shg"
        if self.truth is not None and self.truth.size == self.Eraw.size:
            err, Ea = field_error(self.Eraw, self.truth, self.dt,
                                  isShg and self.allowReversal)
            self.E = Ea
            self.fieldErr = float(err)
        else:
            self.E = normalize_field(self.Eraw, self.dt, self.p.center)
            self.fieldErr = np.nan
        self.params = pulse_parameters(self.E, self.dt, self.fundamentalCarrier(),
                                       thr=max(self.p.phaseThr, 0.01) / 100.0,
                                       order=4)

    def onReverseTime(self):
        if self.Eraw is None:
            return None
        if self.geomInfo()[0] != "shg":
            raise FrogError("Only SHG-FROG has the ambiguity of the direction "
                            "of time.")
        self.Eraw = time_reverse(self.Eraw)
        self.allowReversal = False
        self.postProcess()
        return None

    # -----------------------------------------------------------------
    # simulator
    # -----------------------------------------------------------------
    def simPulseSpec(self):
        p = self.p
        return dict(fwhm_tl=p.simFwhm, shape=p.simShape, gdd=p.simGdd,
                    tod=p.simTod, fod=p.simFod, spm=p.simSpm,
                    double_amp=p.simDblAmp, double_sep=p.simDblSep,
                    double_phase=p.simDblPhase)

    def simulate(self):
        p = self.p
        geom = p.geom
        N = int(p.simN)
        spec = self.simPulseSpec()
        f0 = C / p.simWl
        if p.simAutoDt:
            # time step for which the trace fills the delay and the
            # frequency axis equally
            dt = spec["fwhm_tl"] / 6
            for _ in range(5):
                Ek = make_pulse(N, dt, **spec)
                Tk, _ = simulate_trace(Ek, dt, geom, time_axis(N, dt),
                                       self.referenceField(N, dt))
                _, dt, _ = pp.auto_grid(time_axis(N, dt), freq_axis(N, dt), Tk,
                                        N, 1 / 3, 0.01)
            p.simDt = float(dt)
        else:
            dt = float(p.simDt)
        Et = make_pulse(N, dt, **spec)
        tau = time_axis(N, dt)
        Eref = self.referenceField(N, dt)
        Ts, _ = simulate_trace(Et, dt, geom, tau, Eref, p.simNoiseAdd / 100,
                               p.simNoiseMult / 100, self.rng)
        f0s = self.signalCarrier(f0)
        if f0s <= 0:
            raise FrogError("The signal frequency is not positive. Check the "
                            "wavelengths of pulse and reference.")
        self.source = "sim"
        self.rawFile = ""
        self.rawI = self.rawDelay = self.rawWl = None
        self.fileLabel = "Simulated trace"
        self.N, self.dt, self.f0sig = N, dt, f0s
        self.tauG = tau
        self.fG = f0s + freq_axis(N, dt)
        self.Tbase = Ts
        self.truth = Et
        self.syncGridControls()
        self.finalizeGrid(True)
        ef = pp.edge_fraction(np.maximum(self.T, 0))
        if ef > 0.01 and p.simNoiseAdd == 0:
            return ("Simulated trace: %.1f %% of the peak on the border of the "
                    "grid - use a larger N." % (100 * ef))
        return "Simulated %s trace, %d x %d, dt = %.4g fs." % (geom.upper(), N, N, dt)

    def saveSimulated(self, path):
        """The trace as a spectrometer would record it (wavelength axis,
        intensity per nm) in the data file format of this program."""
        if self.Tbase is None:
            raise FrogError("Generate or load a trace first.")
        wl, Iw = trace_to_wavelength(np.maximum(self.Tbase, 0), self.fG, 512, 1e-4)
        M = np.zeros((wl.size + 1, self.tauG.size + 1))
        M[0, 1:] = self.tauG
        M[1:, 0] = wl
        M[1:, 1:] = Iw.T                   # rows = wavelengths, columns = delays
        np.savetxt(path, M, delimiter=",", fmt="%.10g")
        return "Saved %s." % os.path.basename(path)

    # -----------------------------------------------------------------
    # results and export
    # -----------------------------------------------------------------
    def resultRows(self):
        rows = []
        if self.T is None:
            return rows
        rows.append(("Geometry", self.geomName()))
        rows.append(("Grid", "%d x %d, dt = %.4g fs" % (self.N, self.N, self.dt)))
        if self.E is None or self.params is None:
            return rows
        q = self.params
        rows += [("FROG error G", "%.4g" % self.G),
                 ("Duration (FWHM)", "%.4g fs" % q["fwhm_t"]),
                 ("Transform limit (FWHM)", "%.4g fs" % q["fwhm_tl"]),
                 ("Center wavelength", "%.5g nm" % q["wl_center"]),
                 ("Spectral width (FWHM)", "%.4g nm  (%.4g THz)" % (q["fwhm_wl"], 1e3 * q["fwhm_f"])),
                 ("Time-bandwidth product", "%.3f" % q["tbp"]),
                 ("GDD", "%+.4g fs^2" % q["gdd"]),
                 ("TOD", "%+.4g fs^3" % q["tod"]),
                 ("FOD", "%+.4g fs^4" % q["fod"])]
        if np.isfinite(self.fieldErr):
            rows.append(("Field error (true pulse)", "%.3g" % self.fieldErr))
        return rows

    def headerLines(self):
        src = self.rawFile or "simulated trace"
        now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        return ["FROGAnalyzer v%s (Python), %s" % (self.Version, now),
                "source: %s" % src,
                "geometry: %s, grid %d x %d, dt = %.6g fs, G = %.4g"
                % (self.p.geom, self.N, self.N, self.dt, self.G)]

    def exportResults(self, path):
        """Five text files <base>_time, _spectrum, _trace_measured,
        _trace_retrieved and _summary (.txt)."""
        if self.E is None:
            raise FrogError("Run a retrieval first.")
        base = os.path.splitext(path)[0]
        N = self.N
        t = time_axis(N, self.dt)
        I = np.abs(self.E) ** 2
        ph = unwrap_from_peak(-np.angle(self.E), I)
        hl = self.headerLines()
        write_table(base + "_time.txt", ["time_fs", "intensity", "phase_rad", "real", "imag"],
                    np.c_[t, I / I.max(), ph, self.E.real, self.E.imag], hl)
        f = self.fundamentalCarrier() + freq_axis(N, self.dt)
        Ef = ft(self.E)
        Sf = np.abs(Ef) ** 2
        ps = unwrap_from_peak(-np.angle(Ef), Sf)
        wl = np.full(f.shape, np.nan)
        wl[f > 0] = C / f[f > 0]
        write_table(base + "_spectrum.txt",
                    ["frequency_THz", "wavelength_nm", "intensity_per_THz", "phase_rad"],
                    np.c_[1e3 * f, wl, Sf / Sf.max(), ps], hl)
        # The traces follow "Spectral axis": signal frequency (THz), or
        # signal wavelength (nm) with intensity per unit wavelength.
        useWl = self.useWavelength()
        for name, Tg in (("_trace_measured.txt", self.T),
                         ("_trace_retrieved.txt", self.mu * self.Tret)):
            xs, Tx, note = pp.trace_for_export(self.fG, Tg, useWl)
            M = np.zeros((N + 1, N + 1))
            M[0, 0] = np.nan
            M[0, 1:] = self.tauG
            M[1:, 0] = xs
            M[1:, 1:] = Tx.T
            write_table(base + name, [], M, hl + [note])
        with open(base + "_summary.txt", "w", encoding="utf-8", newline="\n") as fh:
            for h in hl:
                fh.write(h + "\n")
            for a, b in self.resultRows():
                fh.write("%-34s %s\n" % (a + ":", b))
            fh.write("%-34s %s\n" % ("Phase convention:",
                                     "E(t) = sqrt(I) exp(-i phi), E(w) = sqrt(S) exp(-i varphi)"))
        return "Exported %s_*.txt (5 files)." % base

    # -----------------------------------------------------------------
    # display helpers
    # -----------------------------------------------------------------
    def useWavelength(self):
        return self.p.specAxis == "wl"

    def perNmWeight(self):
        """Factor per grid frequency that turns intensity per unit
        frequency into intensity per unit wavelength (c / lambda^2 =
        f^2 / c), scaled so that the measured trace keeps its peak.
        Zero where the frequency is not positive."""
        fa = np.asarray(self.fG, dtype=float)
        g = np.zeros(fa.shape)
        ok = fa > 0
        g[ok] = fa[ok] ** 2 / C
        if self.T is not None:
            k = (self.T * g[None, :]).max()
            if k > 0:
                g = g * (self.T.max() / k)
        return g

    def traceLimits(self):
        """Plot range of the traces. Delay: where the trace is above 0.2 %
        of its delay marginal, with a margin. Spectral axis: for measured
        data the wavelength range set in the Data tab (the part of it that
        holds data and lies on the grid); for a simulated trace, where the
        trace is above 0.2 % of its frequency marginal, with a margin.
        Returns (delay range, spectral range or None)."""
        Tp = np.maximum(self.T, 0)
        mt, mf = Tp.sum(1), Tp.sum(0)
        it = np.nonzero(mt >= 2e-3 * mt.max())[0]
        jf = np.nonzero(mf >= 2e-3 * mf.max())[0]
        N = self.N
        m4 = int(np.floor(0.04 * N + 0.5))
        i1, i2 = max(it[0] - m4 - 1, 0), min(it[-1] + m4 + 1, N - 1)
        j1, j2 = max(jf[0] - m4 - 1, 0), min(jf[-1] + m4 + 1, N - 1)
        xl = (self.tauG[i1], self.tauG[i2])
        fa = self.fG[j1:j2 + 1]
        fa = fa[fa > 0]
        if self.source == "file" and self.rawWl is not None and np.count_nonzero(self.fG > 0) >= 2:
            w1, w2 = self.usedCropW()
            if w2 > w1:
                fa = np.array([C / w2, C / w1])
        if fa.size == 0:
            return xl, None
        if self.useWavelength():
            return xl, (C / fa.max(), C / fa.min())
        return xl, (1e3 * fa.min(), 1e3 * fa.max())
