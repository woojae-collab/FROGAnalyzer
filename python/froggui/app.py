"""Window of FROGAnalyzer: port of createGUI and of the drawing methods of
FROGAnalyzer.m. Method names follow the MATLAB program; the work flow
itself is in state.AppState."""
import math
import os
import time
import traceback

import numpy as np
from matplotlib import colormaps
from matplotlib.colors import ListedColormap
from matplotlib import ticker
from PySide6 import QtCore, QtGui, QtWidgets

from frog.core import FrogModel, frog_error, time_axis, freq_axis, ft
from frog.analysis import normalize_field, fwhm

from .state import (AppState, FrogError, GEOM_ITEMS, VERSION, C, raw_display,
                    ui_text, unwrap_from_peak)
from .widgets import FONT_PT, NumEdit, PlotCanvas, alert, tip

CI = (0.00, 0.35, 0.70)          # intensity
CP = (0.80, 0.30, 0.10)          # phase
CS = (0.10, 0.55, 0.10)          # measured spectrum
TURBO = colormaps["turbo"]
_a = np.linspace(0, 1, 128)
DIVERGING = ListedColormap(np.vstack([np.c_[_a, _a, np.ones(128)],
                                      np.c_[np.ones(128), _a[::-1], _a[::-1]]]))
N_ITEMS = [(n, "%d" % n) for n in (64, 128, 256, 512, 1024)]
# Live display of a run ("Show the run live", Retrieve tab):
LIVE_INTERVAL = 0.05          # s, shortest time from the start of one picture
                              # to the next (20 a second)
LIVE_SHARE = 0.5              # largest share of the run time the pictures may take
LIVE_MAX_PAUSE = 0.3          # s, longest pause after a picture


# Smallest margins (pixels: left, right, top, bottom) around the plot boxes
# on the right; they grow, for all plots alike, when the labels need room.
PLOT_MARGINS = (58, 60, 28, 44)
CONV_MARGINS = (26, 40)             # top, bottom of the convergence plot


def _liveRange(a, b, minSpan, lim=None):
    """Range shown in a live plot: [a, b] with 20 % room on each side, so
    that small changes need no new axes (clipped to lim)."""
    span = max(b - a, minSpan)
    m = 0.5 * (a + b)
    lo, hi = m - 0.7 * span, m + 0.7 * span
    if lim is not None:
        lo, hi = max(lo, lim[0]), min(hi, lim[1])
    return lo, hi


def _rangeOk(cur, a, b, minSpan):
    """True if the shown range cur holds [a, b] and is not much wider."""
    return cur[0] <= a and b <= cur[1] and (cur[1] - cur[0]) <= 3.0 * max(b - a, minSpan)


def _specRange(x, S):
    """Range of a spectrum plot: where S >= 2e-3, with 20 % on each side."""
    k = np.nonzero(S >= 2e-3)[0]
    if k.size:
        xa, xb = x[k].min(), x[k].max()
        if xb > xa:
            return xa - 0.2 * (xb - xa), xb + 0.2 * (xb - xa)
    return None


class MainWindow(QtWidgets.QMainWindow):
    """Top-level window; a close stops a running retrieval."""

    def __init__(self, app):
        super().__init__()
        self.app = app

    def closeEvent(self, ev):
        self.app.stopFlag = True
        ev.accept()



class Form(QtWidgets.QWidget):
    """Content of a tab: rows in a grid with the columns {150, 1x, 1x}
    (the uigridlayout of the MATLAB tabs)."""

    def __init__(self, owner):
        super().__init__()
        self.o = owner
        self.g = QtWidgets.QGridLayout(self)
        self.g.setContentsMargins(8, 8, 8, 8)
        self.g.setHorizontalSpacing(6)
        self.g.setVerticalSpacing(4)
        self.g.setColumnMinimumWidth(0, 150)
        self.g.setColumnStretch(0, 0)
        self.g.setColumnStretch(1, 1)
        self.g.setColumnStretch(2, 1)
        self.r = -1

    def row(self):
        self.r += 1
        return self.r

    def label(self, text, r, col=0, span=1, right=True, bold=False, gray=False):
        lb = QtWidgets.QLabel(ui_text(text))
        if right:
            lb.setAlignment(QtCore.Qt.AlignmentFlag.AlignRight | QtCore.Qt.AlignmentFlag.AlignVCenter)
        if bold:
            f = lb.font()
            f.setBold(True)
            lb.setFont(f)
        if gray:
            lb.setStyleSheet("color: rgb(77, 77, 77);")
        self.g.addWidget(lb, r, col, 1, span)
        return lb

    def num(self, text, key, fmt, limits, handler, tipText, integer=False):
        r = self.row()
        self.label(text, r)
        w = NumEdit(getattr(self.o.p, key), fmt, limits, tipText, integer=integer)
        w.valueChanged.connect(lambda v, k=key, h=handler, i=integer: self.o.setParam(k, int(v) if i else v, h))
        self.g.addWidget(w, r, 1, 1, 2)
        self.o.ctl[key] = w
        return w

    def drop(self, text, key, items, handler, tipText):
        r = self.row()
        self.label(text, r)
        w = QtWidgets.QComboBox()
        for data, name in items:
            w.addItem(ui_text(name), data)
        if tipText:
            w.setToolTip(tip(tipText))
        w.currentIndexChanged.connect(lambda i, k=key, w=w, h=handler: self.o.setParam(k, w.itemData(i), h))
        self.g.addWidget(w, r, 1, 1, 2)
        self.o.ctl[key] = w
        return w

    def pair(self, text, k1, k2, handler, tipText):
        r = self.row()
        self.label(text, r)
        for col, key in ((1, k1), (2, k2)):
            w = NumEdit(getattr(self.o.p, key), "%.6g", tooltip=tipText)
            w.valueChanged.connect(lambda v, k=key, h=handler: self.o.setParam(k, v, h))
            self.g.addWidget(w, r, col)
            self.o.ctl[key] = w

    def checkNum(self, text, key, numKey, fmt, limits, handler, tipText):
        """Checkbox (columns 1-2) with a number (column 3)."""
        r = self.row()
        w = QtWidgets.QCheckBox(text)
        w.setToolTip(tip(tipText))
        w.toggled.connect(lambda b, k=key, h=handler: self.o.setParam(k, bool(b), h))
        self.g.addWidget(w, r, 0, 1, 2)
        self.o.ctl[key] = w
        e = NumEdit(getattr(self.o.p, numKey), fmt, limits, tipText)
        e.valueChanged.connect(lambda v, k=numKey, h=handler: self.o.setParam(k, v, h))
        self.g.addWidget(e, r, 2)
        self.o.ctl[numKey] = e
        return w, e

    def check(self, text, key, handler, tipText=None):
        r = self.row()
        w = QtWidgets.QCheckBox(text)
        if tipText:
            w.setToolTip(tip(tipText))
        w.toggled.connect(lambda b, k=key, h=handler: self.o.setParam(k, bool(b), h))
        self.g.addWidget(w, r, 0, 1, 3)
        self.o.ctl[key] = w
        return w

    def button(self, text, slot, r=None, col=0, span=3, tipText=None, bold=False):
        r = self.row() if r is None else r
        b = QtWidgets.QPushButton(text)
        if bold:
            f = b.font()
            f.setBold(True)
            b.setFont(f)
        if tipText:
            b.setToolTip(tip(tipText))
        b.clicked.connect(slot)
        self.g.addWidget(b, r, col, 1, span)
        return b

    def header(self, text):
        return self.label(text, self.row(), 0, 3, right=False, bold=True)

    def widget(self, w, stretch=True, height=None):
        r = self.row()
        if height:
            w.setFixedHeight(height)
        self.g.addWidget(w, r, 0, 1, 3)
        if stretch:
            self.g.setRowStretch(r, 1)
        return w

    def finish(self):
        """Empty row at the bottom that takes the free space."""
        r = self.row()
        self.g.setRowStretch(r, 1)


class FROGAnalyzer(AppState):
    """The program: state plus window. With headless=True no dialog is
    shown (messages are kept in lastMessage; testPath stands in for the
    file dialogs)."""

    def __init__(self, headless=False):
        super().__init__()
        self.headless = headless
        self.lastMessage = None
        self.testPath = None
        self.lastDir = ""
        self.ctl = {}
        self.dragRaw = False
        self.dragY0 = np.nan
        self.dragY1 = np.nan
        self.hDragBand = None
        self.axRaw = None
        self._syncing = False
        self.createGUI()
        self.syncWidgets()
        self.drawAll()
        self.drawRaw()
        self.setStatus("Load a trace (Data tab) or generate one (Simulator tab).")

    # ==================================================================
    # messages, dialogs, actions
    # ==================================================================
    def alert(self, message, title="FROGAnalyzer"):
        self.lastMessage = (title, message)
        if not self.headless:
            alert(self.fig, message, title)

    def setStatus(self, text):
        self.status = text or ""
        self.lblStatus.setText(self.status)

    def act(self, fn, title="Error"):
        """Run a step of the work flow; show its message in the status
        line and an error in a dialog; then show the new state."""
        msg = None
        try:
            msg = fn()
        except FrogError as err:
            self.alert(str(err), title)
        except Exception as err:          # a bug: show where it happened
            tb = traceback.extract_tb(err.__traceback__)
            where = ("\n\n(In %s, line %d)" % (tb[-1].name, tb[-1].lineno)) if tb else ""
            self.alert("%s%s" % (err, where), title)
            traceback.print_exc()
        self.refresh()
        if isinstance(msg, str) and msg:
            self.setStatus(msg)
        return msg

    def setParam(self, key, value, handler):
        if self._syncing:
            return
        setattr(self.p, key, value)
        if handler is not None:
            self.act(handler)
        else:
            self.syncWidgets()

    def openFile(self, title, filters):
        if self.headless or self.testPath:
            return self.testPath
        fn, _ = QtWidgets.QFileDialog.getOpenFileName(
            self.fig, title, self.lastDir or os.getcwd(), filters)
        if fn:
            self.lastDir = os.path.dirname(fn)
        return fn or None

    def saveFile(self, title, default, filters):
        if self.headless or self.testPath:
            return self.testPath
        start = os.path.join(self.lastDir or os.getcwd(), default)
        fn, _ = QtWidgets.QFileDialog.getSaveFileName(self.fig, title, start, filters)
        if fn:
            self.lastDir = os.path.dirname(fn)
        return fn or None

    # ==================================================================
    # GUI construction (createGUI)
    # ==================================================================
    def createGUI(self):
        self.fig = MainWindow(self)
        self.fig.setWindowTitle("FROG Analyzer v%s (Python)" % VERSION)
        central = QtWidgets.QWidget()
        self.fig.setCentralWidget(central)
        gl = QtWidgets.QGridLayout(central)
        gl.setContentsMargins(8, 8, 8, 6)
        gl.setHorizontalSpacing(8)
        gl.setVerticalSpacing(4)

        # ---- left column: geometry + tabs ----
        left = QtWidgets.QWidget()
        left.setFixedWidth(410)
        lv = QtWidgets.QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 0, 0)
        lv.setSpacing(6)
        top = QtWidgets.QHBoxLayout()
        lb = QtWidgets.QLabel("Geometry:")
        f = lb.font()
        f.setBold(True)
        lb.setFont(f)
        lb.setFixedWidth(75)
        top.addWidget(lb)
        dd = QtWidgets.QComboBox()
        for data, name in GEOM_ITEMS:
            dd.addItem(name, data)
        dd.setToolTip(tip("Nonlinear process of the measurement. TG: E1 and E3 are "
                          "the two beams that enter the signal without complex "
                          "conjugation, E2 the conjugated one."))
        dd.currentIndexChanged.connect(lambda i: self.setParam("geom", dd.itemData(i), self.onGeometryChanged))
        self.ctl["geom"] = dd
        self.ddGeom = dd
        top.addWidget(dd, 1)
        lv.addLayout(top)
        self.tabs = QtWidgets.QTabWidget()
        lv.addWidget(self.tabs, 1)
        self.pageData = self.buildDataTab()
        self.pageGrid = self.buildGridTab()
        self.pageRetrieve = self.buildRetrieveTab()
        self.pageSim = self.buildSimTab()
        for page, name in ((self.pageData, "Data"), (self.pageGrid, "Grid"),
                           (self.pageRetrieve, "Retrieve"), (self.pageSim, "Simulator")):
            self.tabs.addTab(page, name)
        gl.addWidget(left, 0, 0)

        # ---- right column: plots ----
        right = QtWidgets.QWidget()
        rg = QtWidgets.QGridLayout(right)
        rg.setContentsMargins(0, 0, 0, 0)
        rg.setSpacing(6)
        # The same left and right margins for all six plots, so that
        # their plot boxes have the same width and line up in columns;
        # the right margin leaves room for the second y axis of the
        # pulse and spectrum plots.
        m = PLOT_MARGINS
        self.cMeas = PlotCanvas(margins=m)
        self.cRet = PlotCanvas(margins=m)
        self.cRes = PlotCanvas(margins=m)
        self.cTime = PlotCanvas(margins=m)
        self.cSpec = PlotCanvas(margins=m)
        self.cConv = PlotCanvas(margins=(m[0], m[1]) + CONV_MARGINS, minSize=(160, 90))
        # the three traces are zoomed together; a zoom may need other margins
        tr = (self.cMeas, self.cRet, self.cRes)
        for c in tr:
            c.linked = [o for o in tr if o is not c]
        for c in tr + (self.cTime, self.cSpec, self.cConv):
            c.onView = lambda c=c: self.alignPlots([c] + c.linked)
        rg.addWidget(self.cMeas, 0, 0)
        rg.addWidget(self.cRet, 0, 1)
        rg.addWidget(self.cRes, 0, 2)
        # below the traces: the pulse above the spectrum, both two columns
        # wide; on the right the convergence and the table of results
        rg.addWidget(self.cTime, 1, 0, 1, 2)
        rg.addWidget(self.cSpec, 2, 0, 1, 2)
        rb = QtWidgets.QWidget()
        rbl = QtWidgets.QVBoxLayout(rb)
        rbl.setContentsMargins(0, 0, 0, 0)
        rbl.setSpacing(4)
        rbl.addWidget(self.cConv, 1)
        self.tblRes = QtWidgets.QTableWidget(0, 2)
        self.tblRes.setHorizontalHeaderLabels(["Quantity", "Value"])
        self.tblRes.verticalHeader().setVisible(False)
        self.tblRes.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.tblRes.setAlternatingRowColors(True)
        self.tblRes.horizontalHeader().setStretchLastSection(True)
        self.tblRes.setColumnWidth(0, 175)
        self.tblRes.verticalHeader().setDefaultSectionSize(22)
        self.tblRes.setFixedHeight(292)
        rbl.addWidget(self.tblRes, 0)
        rg.addWidget(rb, 1, 2, 2, 1)
        rg.setRowStretch(0, 100)
        rg.setRowStretch(1, 60)
        rg.setRowStretch(2, 60)
        for k in range(3):
            rg.setColumnStretch(k, 1)
        gl.addWidget(right, 0, 1)
        gl.setColumnStretch(1, 1)
        gl.setRowStretch(0, 1)

        self.lblStatus = QtWidgets.QLabel("")
        self.lblStatus.setStyleSheet("color: rgb(64, 64, 64);")
        gl.addWidget(self.lblStatus, 1, 0, 1, 2)

        QtGui.QShortcut(QtGui.QKeySequence("Esc"), self.fig,
                        activated=self.cancelRawSelection)

        screen = QtGui.QGuiApplication.primaryScreen()
        w, h = 1520, 880
        if screen is not None:
            av = screen.availableGeometry()
            w = min(w, av.width() - 40)
            h = min(h, av.height() - 80)
        self.fig.resize(w, h)

    def buildDataTab(self):
        F = Form(self)
        F.button("Load trace...", lambda: self.act(self.onLoadTrace, "Load trace"))
        r = F.row()
        self.lblFile = F.label("No file loaded", r, 0, 3, right=False, gray=True)
        F.drop("File layout:", "layout",
               [("wlrows", "Wavelength rows, delay columns"),
                ("delayrows", "Delay rows, wavelength columns")],
               self.onFileOptionChanged,
               "First row and first column of the file hold the two axes. Default: "
               "first row = delays, first column = wavelengths.")
        F.drop("Delay unit:", "delayUnit",
               [("fs", "fs"), ("ps", "ps"), ("um", "um (stage position)"),
                ("mm", "mm (stage position)")], self.onFileOptionChanged,
               "Stage position: delay = 2 x / c (beam folded once by the delay stage).")
        F.drop("Spectral unit:", "specUnit", [("nm", "nm"), ("thz", "THz")],
               self.onFileOptionChanged,
               "nm: intensity per unit wavelength (spectrometer). THz: intensity per "
               "unit frequency.")
        F.check("Reverse the delay axis", "flipDelay", self.onFileOptionChanged,
                "Use if the gate beam arrives earlier for larger delay values in the file.")
        F.drop("Background:", "bg",
               [("edge", "Edge delays (per wavelength)"), ("corner", "Corners (one value)"),
                ("constant", "Constant"), ("none", "None")], self.onPrepChanged,
               "Edge delays: for each wavelength the mean of the first and last delays "
               "of the crop range is subtracted (dark spectrum, stray light of the "
               "single beams).")
        F.num("Edge delays (number):", "bgEdge", "%d", (1, 1000), self.onPrepChanged,
              "Number of delays at each end used for the background.", integer=True)
        F.num("Constant value:", "bgConst", "%.6g", (-np.inf, np.inf), self.onPrepChanged,
              "Used with Background = Constant.")
        F.pair("Delay range (fs):", "cropD1", "cropD2", self.onCropChanged,
               "Crop range of the delay axis.")
        F.pair("Wavelength range (nm):", "cropW1", "cropW2", self.onCropWTyped,
               "Crop range of the wavelength axis. It shows the part in use, within the "
               "data and the frequency window of the grid, so that it narrows when the "
               "Grid tab makes the window smaller; the range you set is kept and comes "
               "back when the window grows again. It can also be dragged up or down on "
               "the image of the raw data, or set there by two clicks.")
        r = F.row()
        F.button("Find trace", lambda: self.act(self.onFindTrace, "Find trace"), r, 0, 1,
                 "Sets the wavelength range to the signal that changes with delay (the "
                 "FROG trace); light that does not change with delay, such as scattered "
                 "fundamental, is left out. Done on loading as well.")
        F.button("Reset crop range", lambda: self.act(self.onResetCrop), r, 1, 2,
                 "Full delay and wavelength range of the file.")
        F.header("Optional")
        r = F.row()
        F.button("Load spectrum...", lambda: self.act(self.onLoadSpectrum, "Spectrum"), r, 0, 1,
                 "Spectrum of the pulse measured with a spectrometer: two columns, "
                 "wavelength (nm) and intensity (raw data with dark level are fine). "
                 "Drawn with the retrieved spectrum; for SHG it switches on the "
                 "frequency-marginal correction (Grid tab); it can be used as a "
                 "constraint in the retrieval (Retrieve tab).")
        self.lblSpec = F.label("none", r, 1, 1, right=False, gray=True)
        F.button("Clear spectrum", lambda: self.act(self.clearSpectrum), r, 2, 1,
                 "Remove the loaded spectrum; the frequency-marginal correction and "
                 "the spectral constraint are switched off.")
        F.drop("XFROG reference:", "refSrc",
               [("gauss", "Gaussian (parameters below)"), ("file", "File (exported E(t))")],
               self.onReferenceChanged,
               "Reference (gate) pulse of an XFROG measurement. File: a *_time.txt file "
               "written by \"Export results\".")
        F.num("Ref. wavelength (nm):", "refWl", "%.6g", (1, 1e6), self.onReferenceChanged,
              "Center wavelength of the reference pulse.")
        F.num("Ref. duration (fs):", "refFwhm", "%.6g", (1e-3, 1e9), self.onReferenceChanged,
              "Transform-limited duration (FWHM) of the Gaussian reference pulse.")
        F.num("Ref. GDD (fs^2):", "refGdd", "%.6g", (-np.inf, np.inf), self.onReferenceChanged,
              "Group delay dispersion of the Gaussian reference pulse.")
        r = F.row()
        F.button("Load reference...", lambda: self.act(self.onLoadReference, "Reference"), r, 0, 1)
        self.lblRef = F.label("none", r, 1, 2, right=False, gray=True)
        F.drop("Image scale:", "rawScale",
               [("lin", "Linear"), ("sqrt", "Square root"), ("log", "Logarithmic (3 decades)")],
               None,
               "Color scale of the image of the raw data. Square root or logarithmic "
               "shows a weak trace next to strong scattered light.")
        self.ctl["rawScale"].currentIndexChanged.connect(lambda i: self.drawRaw())
        self.cRaw = PlotCanvas(margins=(56, 14, 26, 42), minSize=(200, 160))
        self.cRaw.mpl_connect("button_press_event", self.onRawDown)
        self.cRaw.mpl_connect("motion_notify_event", self.onRawMotion)
        self.cRaw.mpl_connect("button_release_event", self.onRawUp)
        F.widget(self.cRaw, stretch=True)
        return F

    def buildGridTab(self):
        F = Form(self)
        F.drop("Grid size N:", "N", N_ITEMS, self.onGridSizeChanged,
               "The trace is put on an N x N grid. A change of N sets the time step "
               "again from the data.")
        F.num("Time step dt (fs):", "dt", "%.5g", (1e-6, 1e9), self.onPrepChanged,
              "Delay step and time step of the grid. Frequency range of the grid = 1 / dt.")
        F.num("Trace center (nm):", "centerWl", "%.6g", (1, 1e6), self.onPrepChanged,
              "Wavelength at the center of the frequency axis of the grid (signal "
              "wavelength, e.g. the second harmonic for SHG).")
        F.num("Zero delay (fs):", "tau0", "%.6g", (-np.inf, np.inf), self.onPrepChanged,
              "Delay value of the file that becomes delay zero.")
        r = F.row()
        F.button("Auto grid", lambda: self.act(self.onAutoGrid), r, 1, 2,
                 "Choose N, dt, the trace center and the zero delay from the data.")
        F.check("Convert per nm to per frequency (Jacobian)", "jacobian", self.onPrepChanged,
                "Multiplies by lambda^2 / c when the wavelength axis is changed into a "
                "frequency axis.")
        F.check("Automatic threshold (3 x noise)", "autoThr", self.onPrepChanged,
                "The noise is estimated from the negative values that remain after "
                "background subtraction; values of the trace below three times the "
                "noise are set to zero. Switch off to type a threshold.")
        F.num("Threshold (% of peak):", "thr", "%.4g", (0, 100), self.onPrepChanged,
              "Values below this fraction of the peak are set to zero.")
        F.check("Set negative values to zero", "clip", self.onPrepChanged,
                "Usually off: negative values left by the noise keep the fit unbiased; "
                "a threshold removes them anyway.")
        F.check("Symmetrize in delay (SHG only)", "sym", self.onPrepChanged,
                "Averages the trace with its mirror image in delay. An SHG-FROG trace "
                "is symmetric.")
        # noise filters of the grid trace (Fittinghoff et al., JOSA B 12, 1955
        # (1995)); applied in this order: median, low-pass, corner suppression
        F.checkNum("Median filter (3 x 3) below (%):", "median", "medLevel", "%.3g",
                   (0, 100), self.onPrepChanged,
                   "Values below this percentage of the peak are replaced by the "
                   "median of their 3 x 3 neighborhood: removes isolated noise spikes "
                   "in the wings and leaves the trace itself unchanged.")
        F.checkNum("Fourier low-pass filter, radius:", "lowpass", "lpRadius", "%.3g",
                   (0.01, 1), self.onPrepChanged,
                   "2D Fourier filter of the grid trace: only spatial frequencies "
                   "within this fraction of the Nyquist frequency are kept. Smaller "
                   "values remove more noise but smooth fine structure (use larger "
                   "values for low noise).")
        F.checkNum("Corner suppression, diameter (%):", "corner", "cornerD", "%.3g",
                   (10, 400), self.onPrepChanged,
                   "Multiplies the trace by a round super-Gaussian window centered on "
                   "the grid, half height at this diameter (100 % = the edges of the "
                   "grid): pulls the noise at the edges and corners to zero. Distorts "
                   "the trace if the window reaches it.")
        F.check("Frequency-marginal correction (SHG, needs spectrum)", "margCorr",
                self.onPrepChanged,
                "Scales every frequency of the trace so that its frequency marginal "
                "equals the autoconvolution of the loaded pulse spectrum (corrects for "
                "the spectral response of crystal and spectrometer).")
        F.num("Correct above (%):", "margLevel", "%.3g", (0, 100), self.onPrepChanged,
              "Only frequencies where the frequency marginal of the trace is above "
              "this percentage of its peak are corrected; the others are left as "
              "measured (with few counts the ratio would mostly amplify noise).")
        F.num("Largest factor:", "margMax", "%.3g", (1, 1e6), self.onPrepChanged,
              "The correction factor is kept between 1/x and x. Inside the corrected "
              "range, where the autoconvolution of the loaded spectrum is zero, the "
              "factor is 1/x.")
        self.txtInfo = QtWidgets.QPlainTextEdit()
        self.txtInfo.setReadOnly(True)
        F.widget(self.txtInfo, stretch=False, height=160)
        self.cMarg = PlotCanvas(margins=(56, 14, 26, 42), minSize=(200, 140))
        F.widget(self.cMarg, stretch=True)
        return F

    def buildRetrieveTab(self):
        F = Form(self)
        F.drop("Algorithm:", "algo", [("copra", "COPRA"), ("pcgpa", "PCGPA")], None,
               "COPRA: local stage, then least-squares (global) stage; all geometries. "
               "PCGPA: principal components generalized projections (SHG, PG, TG with "
               "E1 or E3 delayed, XFROG).")
        F.num("Iterations:", "iters", "%d", (0, 1e6), None,
              "Number of iterations of the main run.", integer=True)
        F.num("Initial guesses:", "starts", "%d", (1, 100), None,
              "Multi-start: each initial guess (flat phase first, then random phases) "
              "is iterated \"Trial iterations\" times and the best one goes on. "
              "THG-FROG needs more guesses (10 or more).", integer=True)
        F.num("Trial iterations:", "trial", "%d", (1, 10000), None,
              "Iterations for each initial guess.", integer=True)
        F.check("Continue from the current result", "cont", None,
                "Start from the retrieved field instead of new guesses.")
        F.check("Also start from the time-reversed result", "twin", None,
                "PG, TG, SD and THG: the time-reversed pulse gives a similar trace, and "
                "the search can end there. A second run starts from the time-reversed "
                "result and is kept if its FROG error is smaller. Not used for SHG "
                "(same trace) and XFROG.")
        F.check("Use the measured spectrum in the retrieval", "specOn", None,
                "Spectral constraint: after every iteration the spectral amplitude of "
                "the pulse is pulled to the spectrum loaded in the Data tab (by the "
                "weight below), and the first initial guess is its transform-limited "
                "pulse. Helps most for PG, TG, SD and THG and for noisy traces; the "
                "spectrum must be that of the same pulse, with a good wavelength "
                "calibration.")
        F.num("Spectrum weight:", "specW", "%.3g", (0, 1), None,
              "0: the measured spectrum is not used; 1: the spectral amplitude is "
              "replaced by the measured one in every iteration.")
        F.check("Show the run live (traces, pulse, convergence)", "live", None,
                "During a run the retrieved trace, the difference to the measured "
                "trace, the pulse, the spectrum and the convergence follow the run "
                "(best field so far, up to 20 pictures a second; the pictures take "
                "up to about half of the run time). Switch off for the fastest run.")
        r = F.row()
        self.btnRun = F.button("Run", self.onRun, r, 0, 2, bold=True)
        self.btnStop = F.button("Stop", self.onStop, r, 2, 1)
        self.btnStop.setEnabled(False)
        r = F.row()
        self.lblRun = F.label("", r, 0, 3, right=False)
        self.btnFitTau0 = F.button(
            "Fit zero delay", self.onFitZeroDelay,
            tipText="PG, TG, SD and THG traces are not symmetric in delay, so the "
                    "center of the trace is only a first estimate of the zero delay. "
                    "This button looks for the zero delay with the smallest FROG error, "
                    "starting from the current result, and writes it to the Grid tab.")
        F.header("Display")
        F.drop("Spectral axis:", "specAxis", [("wl", "Wavelength (nm)"), ("f", "Frequency (THz)")],
               None, "Spectral axis of all plots.")
        F.drop("Trace scale:", "scale",
               [("lin", "Linear"), ("sqrt", "Square root"), ("log", "Logarithmic (3 decades)")],
               None, "Color scale of the two traces.")
        for k in ("specAxis", "scale"):
            self.ctl[k].currentIndexChanged.connect(lambda i: self.drawAll())
        F.num("Phase shown above (%):", "phaseThr", "%.4g", (0, 100), self.onDisplayOptionChanged,
              "The phase is drawn where the intensity exceeds this fraction of its "
              "peak. The same limit is used for the polynomial fit of the spectral "
              "phase (GDD, TOD, FOD).")
        F.check("Center the pulse at t = 0", "center", self.onDisplayOptionChanged,
                "Self-referenced FROG does not give the arrival time. Switch off for "
                "XFROG, where the time is relative to the reference pulse.")
        F.button("Reverse time (SHG twin)", lambda: self.act(self.onReverseTime, "Reverse time"),
                 tipText="SHG-FROG gives the same trace for E(t) and E*(-t). This button "
                         "changes to the other one (opposite sign of the spectral phase).")
        F.header("Export")
        F.button("Export results...", lambda: self.act(self.onExport, "Export"),
                 tipText="Text files: field in time, spectrum, measured and retrieved "
                         "trace (on the \"Spectral axis\" chosen above), summary.")
        F.button("Save picture of the window...", lambda: self.act(self.onSavePicture, "Save picture"))
        F.finish()
        return F

    def buildSimTab(self):
        F = Form(self)
        F.num("Center wavelength (nm):", "simWl", "%.6g", (1, 1e6), None,
              "Center wavelength of the test pulse.")
        F.num("TL duration (fs):", "simFwhm", "%.6g", (1e-3, 1e9), None,
              "Duration (FWHM) of the pulse without any phase (transform limit).")
        F.drop("Pulse shape:", "simShape", [("gauss", "Gaussian"), ("sech2", "sech^2")], None,
               "Shape of the transform-limited pulse.")
        F.num("GDD (fs^2):", "simGdd", "%.6g", (-np.inf, np.inf), None, "Positive: up-chirp.")
        F.num("TOD (fs^3):", "simTod", "%.6g", (-np.inf, np.inf), None, "Third-order dispersion.")
        F.num("FOD (fs^4):", "simFod", "%.6g", (-np.inf, np.inf), None, "Fourth-order dispersion.")
        F.num("SPM peak phase (rad):", "simSpm", "%.6g", (-np.inf, np.inf), None,
              "Self-phase modulation applied after the spectral phase: nonlinear phase "
              "at the peak of the pulse.")
        F.num("Replica amplitude:", "simDblAmp", "%.6g", (0, 100), None,
              "Field amplitude of a second pulse relative to the first.")
        F.num("Replica delay (fs):", "simDblSep", "%.6g", (-np.inf, np.inf), None,
              "Time of the second pulse.")
        F.num("Replica phase (rad):", "simDblPhase", "%.6g", (-np.inf, np.inf), None,
              "Phase of the second pulse.")
        F.drop("Grid size N:", "simN", N_ITEMS, None,
               "Size of the N x N grid of the simulated trace.")
        F.check("Choose the time step automatically", "simAutoDt", None)
        F.num("Time step dt (fs):", "simDt", "%.5g", (1e-6, 1e9), None,
              "Used if the automatic choice is switched off.")
        F.num("Additive noise (%):", "simNoiseAdd", "%.4g", (0, 100), None,
              "Gaussian noise at every point of the trace; rms value in percent of the "
              "peak of the trace.")
        F.num("Signal noise (%):", "simNoiseMult", "%.4g", (0, 100), None,
              "Noise that grows with the square root of the signal (rms value at the "
              "peak of the trace).")
        F.button("Generate trace", lambda: self.act(self.simulate, "Simulator"), bold=True)
        F.button("Save trace as data file...", lambda: self.act(self.onSaveSimulated, "Simulator"),
                 tipText="Writes the trace as a spectrometer would record it (wavelength "
                         "axis, intensity per nm) in the data file format of this program.")
        r = F.row()
        note = F.label("The geometry at the top is used. For XFROG the reference pulse "
                       "comes from the Data tab. After a retrieval the true pulse is drawn "
                       "dashed.", r, 0, 3, right=False, gray=True)
        note.setWordWrap(True)
        note.setAlignment(QtCore.Qt.AlignmentFlag.AlignTop | QtCore.Qt.AlignmentFlag.AlignLeft)
        F.finish()
        return F

    # ==================================================================
    # showing the state in the controls
    # ==================================================================
    def syncWidgets(self):
        self._syncing = True
        try:
            for key, w in self.ctl.items():
                v = getattr(self.p, key)
                w.blockSignals(True)
                if isinstance(w, NumEdit):
                    w.setValue(v)
                elif isinstance(w, QtWidgets.QComboBox):
                    i = w.findData(v)
                    if i >= 0:
                        w.setCurrentIndex(i)
                elif isinstance(w, QtWidgets.QCheckBox):
                    w.setChecked(bool(v))
                w.blockSignals(False)
            self.ctl["thr"].setEnabled(not self.p.autoThr)
            self.ctl["margLevel"].setEnabled(bool(self.p.margCorr))
            self.ctl["margMax"].setEnabled(bool(self.p.margCorr))
            self.ctl["medLevel"].setEnabled(bool(self.p.median))
            self.ctl["lpRadius"].setEnabled(bool(self.p.lowpass))
            self.ctl["cornerD"].setEnabled(bool(self.p.corner))
            hasSpec = self.specWl is not None
            self.ctl["specOn"].setEnabled(hasSpec)
            self.ctl["specW"].setEnabled(hasSpec)
            self.lblFile.setText(self.fileLabel)
            self.lblSpec.setText(os.path.basename(self.specFile) if self.specFile else "none")
            self.lblSpec.setToolTip(self.specFile)
            self.lblRef.setText(os.path.basename(self.refFile) if self.refFile else "none")
            self.lblRun.setText(self.runLabel)
            self.txtInfo.setPlainText("\n".join(self.gridInfo))
            busy = self.running
            for w in (self.ddGeom, self.pageData, self.pageGrid, self.pageSim):
                w.setEnabled(not busy)
            self.btnRun.setEnabled(not busy)
            self.btnFitTau0.setEnabled(not busy)
            self.btnStop.setEnabled(busy)
        finally:
            self._syncing = False

    def refresh(self):
        self.syncWidgets()
        self.drawAll()
        self.drawRaw()

    # ==================================================================
    # Data tab
    # ==================================================================
    def onLoadTrace(self):
        fn = self.openFile("Load FROG trace",
                           "Data files (*.csv *.dat *.txt);;All files (*)")
        if not fn:
            return None
        return self.loadTraceFile(fn, True)

    def onLoadSpectrum(self):
        fn = self.openFile("Load pulse spectrum (wavelength in nm, intensity)",
                           "Data files (*.csv *.dat *.txt);;All files (*)")
        if not fn:
            return None
        return self.loadSpectrumFile(fn)

    def onLoadReference(self):
        fn = self.openFile("Load reference pulse (time in fs, intensity, phase in rad)",
                           "Data files (*.txt *.csv *.dat);;All files (*)")
        if not fn:
            return None
        return self.loadReferenceFile(fn)

    # ---- mouse selection of the wavelength range on the raw image ----
    def _rawY(self, ev):
        ax = self.axRaw
        if ev.inaxes is ax and ev.ydata is not None:
            y = ev.ydata
        else:
            y = ax.transData.inverted().transform((ev.x, ev.y))[1]
        return float(min(max(y, self.rawWl.min()), self.rawWl.max()))

    def onRawDown(self, ev):
        """A wavelength range is selected by dragging up or down, or by
        two clicks."""
        if self.rawI is None or self.running or self.axRaw is None:
            return
        if ev.inaxes is not self.axRaw or ev.button != 1:
            return
        y = self._rawY(ev)
        if self.dragRaw:
            self.dragY1 = y
            self.finishRawSelection()
            return
        self.dragRaw = True
        self.dragY0 = self.dragY1 = y
        self.showDragBand()
        self.setStatus("Drag to the other edge of the wavelength range, or release "
                       "and click it (Esc cancels).")

    def onRawMotion(self, ev):
        if not self.dragRaw or self.axRaw is None:
            return
        self.dragY1 = self._rawY(ev)
        self.showDragBand()

    def onRawUp(self, ev):
        if not self.dragRaw:
            return
        if abs(self.dragY1 - self.dragY0) >= self.minCropSpan():
            self.finishRawSelection()                  # end of a drag
        else:
            self.setStatus("Click the other edge of the wavelength range (Esc cancels).")

    def finishRawSelection(self):
        self.dragRaw = False
        self.hideDragBand()
        w1, w2 = sorted((self.dragY0, self.dragY1))
        if not (w2 - w1 >= self.minCropSpan()):
            self.setStatus("Selection too narrow; the wavelength range is unchanged.")
            return
        self.setCropW(w1, w2)
        self.act(self.onCropChanged)
        self.setStatus("Wavelength range set to %.1f - %.1f nm." % (w1, w2))

    def cancelRawSelection(self):
        if not self.dragRaw:
            return
        self.dragRaw = False
        self.hideDragBand()
        self.setStatus("Selection cancelled.")

    def minCropSpan(self):
        return 5 * float(np.median(np.diff(self.rawWl)))

    def showDragBand(self):
        h = self.hDragBand
        if h is None:
            return
        x = (self.rawDelay.min(), self.rawDelay.max())
        y0, y1 = self.dragY0, self.dragY1
        h.set_data([x[0], x[1], x[1], x[0], x[0]], [y0, y0, y1, y1, y0])
        self.cRaw.draw_idle()

    def hideDragBand(self):
        if self.hDragBand is not None:
            self.hDragBand.set_data([], [])
            self.cRaw.draw_idle()

    # ==================================================================
    # Retrieve tab
    # ==================================================================
    def runBusy(self, fn):
        self.running = True
        self.stopFlag = False
        self._live = dict(model=None, t=0.0, hist=[], label=None)
        self.syncWidgets()
        # the table holds the numbers of the last result: leave only the
        # grid until the new result is there
        self.fillTable(gridOnly=True)
        QtWidgets.QApplication.processEvents()
        msg = None
        try:
            msg = fn()
        except FrogError as err:
            self.alert(str(err), "Error")
        except Exception as err:
            traceback.print_exc()
            self.alert(str(err), "Error")
        finally:
            self.running = False
        if not self.fig.isVisible() and not self.headless:
            return None
        self.refresh()
        if msg:
            self.setStatus(msg)
        return msg

    def onRun(self):
        if self.running:
            return
        if self.T is None:
            self.alert("Load or simulate a trace first.", "No trace")
            return
        self.runBusy(lambda: self.runRetrieval(None, True, self.progress))

    def onStop(self):
        self.stopFlag = True

    def onFitZeroDelay(self):
        if self.running:
            return
        why = self.checkFitZeroDelay()
        if why:
            self.alert(why, "Fit zero delay")
            return
        self.runBusy(lambda: self.fitZeroDelayRun(self.progress, self.fitProgress))

    def progress(self, it, G, E, stage, nTot, label, live):
        """Called by the algorithms after every iteration (G and E: the
        best so far). Shows the iteration and, if "Show the run live" is
        on, the retrieved trace, the difference, the pulse, the spectrum
        and the convergence up to 20 times a second."""
        lv = getattr(self, "_live", None)
        if lv is None:
            lv = self._live = dict(model=None, t=0.0, hist=[], label=None)
        newRun = label != lv["label"] or it <= 1
        if newRun:
            # a new run (guess, main run, time-reversed start, or a pass of
            # the zero-delay fit, after which the grid changes)
            lv["label"] = label
            lv["hist"] = []
            lv["model"] = None
        lv["hist"].append(G)
        lv["nTot"] = nTot
        shown = False
        if newRun or it % 5 == 0 or it == nTot:
            self.lblRun.setText("%s %d of %d:  G = %.3g  (%s)" % (label, it, nTot, G, stage))
            shown = True
        if self.p.live and E is not None:
            # a picture at most every LIVE_INTERVAL (start to start), and
            # after each picture a pause that keeps the pictures below
            # LIVE_SHARE of the run time: with LIVE_SHARE = 0.5 the pause is
            # as long as the picture took (but never longer than
            # LIVE_MAX_PAUSE, after a picture that had to set up new axes)
            now = time.perf_counter()
            rest = min(lv.get("cost", 0.0) * (1 - LIVE_SHARE) / LIVE_SHARE, LIVE_MAX_PAUSE)
            if now - lv.get("start", -1e9) >= LIVE_INTERVAL and now - lv["t"] >= rest:
                lv["start"] = now
                self.drawLiveFrame(E, lv)
                QtWidgets.QApplication.processEvents()
                lv["t"] = time.perf_counter()
                lv["cost"] = lv["t"] - now
                shown = False
        if shown:
            QtWidgets.QApplication.processEvents()
        return self.stopFlag

    def fitProgress(self, npass, k, x, G):
        self.lblRun.setText("Zero delay, pass %d, step %d:  %.4g fs,  G = %.3g" % (npass, k, x, G))
        QtWidgets.QApplication.processEvents()
        return self.stopFlag

    def onDisplayOptionChanged(self):
        self.postProcess()

    def onExport(self):
        if self.E is None:
            raise FrogError("Run a retrieval first.")
        fn = self.saveFile("Export results (base name of the files)", "frog_result.txt",
                           "Text files (*.txt)")
        if not fn:
            return None
        return self.exportResults(fn)

    def onSavePicture(self):
        fn = self.saveFile("Save picture of the window", "frog_result.png",
                           "PNG image (*.png);;PDF file (*.pdf)")
        if not fn:
            return None
        pix = self.fig.grab()
        if fn.lower().endswith(".pdf"):
            wr = QtGui.QPdfWriter(fn)
            wr.setPageSize(QtGui.QPageSize(QtCore.QSizeF(pix.width(), pix.height()),
                                           QtGui.QPageSize.Unit.Point))
            wr.setPageMargins(QtCore.QMarginsF(0, 0, 0, 0))
            wr.setResolution(72)
            painter = QtGui.QPainter(wr)
            painter.drawPixmap(0, 0, pix)
            painter.end()
        elif not pix.save(fn):
            raise FrogError("Cannot write %s." % fn)
        return "Saved %s." % os.path.basename(fn)

    # ==================================================================
    # Simulator tab
    # ==================================================================
    def onSaveSimulated(self):
        if self.Tbase is None:
            raise FrogError("Generate or load a trace first.")
        fn = self.saveFile("Save trace as data file", "frog_trace.csv", "CSV file (*.csv)")
        if not fn:
            return None
        return self.saveSimulated(fn)

    # ==================================================================
    # drawing
    # ==================================================================
    def drawAll(self):
        self.drawTraces()
        self.drawTime(self.E, True)
        self.drawSpectrum(self.E, True)
        self.drawConvergence()
        self.drawMarginal()
        self.fillTable()
        self.alignPlots()

    def alignPlots(self, changed=None):
        """The plot boxes on the right keep common margins, so that they
        line up; the margins grow, for all plots alike, when the tick
        labels, axis labels or titles of a plot need more room than
        PLOT_MARGINS (long numbers would push the label of an axis off
        the picture). changed: the canvases whose labels may have changed
        (None: all); the room of the others is taken from the last call."""
        main = (self.cMeas, self.cRet, self.cRes, self.cTime, self.cSpec)
        m = list(PLOT_MARGINS)
        mc = list(CONV_MARGINS)
        room = self.__dict__.setdefault("_labelRoom", {})
        for c in main + (self.cConv,):
            if changed is None or c in changed or id(c) not in room:
                try:
                    room[id(c)] = [int(math.ceil(v + 3)) for v in c.labelRoom()]
                except Exception:
                    room.pop(id(c), None)
            n = room.get(id(c))
            if n is None:
                continue
            m[0], m[1] = max(m[0], n[0]), max(m[1], n[1])
            if c is self.cConv:
                mc = [max(mc[0], n[2]), max(mc[1], n[3])]
            else:
                m[2], m[3] = max(m[2], n[2]), max(m[3], n[3])
        for c in main:
            self._setMargins(c, tuple(m))
        self._setMargins(self.cConv, (m[0], m[1], mc[0], mc[1]))

    @staticmethod
    def _setMargins(c, m):
        if tuple(c.margins) != tuple(m):
            c.margins = m
            c._place()
            c.draw_idle()

    def drawLiveFrame(self, Ecur, lv):
        """Picture of the run: trace of the best field so far, its
        difference to the measured trace, pulse, spectrum, convergence."""
        if lv["model"] is None:
            lv["model"] = FrogModel(self.N, self.dt, self.tauG, self.p.geom,
                                    self.referenceField(self.N, self.dt))
        Tc = lv["model"].trace(Ecur)
        if self.T is None or Tc.shape != self.T.shape:
            return
        G, mu, _ = frog_error(self.T, Tc)
        ch = [self.liveTrace(self.cRet, mu * Tc, False, "Retrieved trace (G = %.3g)" % G),
              self.liveTrace(self.cRes, self.T - mu * Tc, True, "Measured - retrieved")]
        En = normalize_field(Ecur, self.dt, self.p.center)
        ch.append(self.liveCurves(self.cTime, En, "time"))
        ch.append(self.liveCurves(self.cSpec, En, "spec"))
        ch.append(self.liveConvergence(lv["hist"], lv.get("nTot", 0)))
        if any(ch):
            # plots drawn anew: the labels may need other margins (not
            # measured after a mere change of range, which would slow the
            # pictures down; drawAll aligns all plots at the end of the run)
            cs = (self.cRet, self.cRes, self.cTime, self.cSpec, self.cConv)
            self.alignPlots([c for c, k in zip(cs, ch) if k])

    def liveTrace(self, c, Tin, isDiff, title):
        """Show a trace in canvas c; if the canvas already holds an image
        of a trace, only its values and the title are drawn again (fast)."""
        if c.mesh is None:
            ax = c.reset()
            self.showTrace(c, Tin, isDiff)
            self._title(ax, title)
            c.restoreKept()
            c.copyView(self.cMeas)
            c.beginLive([c.mesh, ax.title])
            return True
        D, cmap, vmin, vmax = self.traceDisplay(Tin, isDiff)
        c.mesh.set_array(self.meshArray(D))
        c.mesh.set_clim(vmin, vmax)
        self._title(c.ax, title)
        if c.isLive:
            c.updateLive()
        else:
            c.beginLive([c.mesh, c.ax.title])
        return False

    def liveCurves(self, c, En, kind):
        """Pulse (kind "time") or spectrum ("spec") of the run under way:
        the curves get the new values as long as they fit in the axes;
        otherwise the plot is drawn again, with some room around them."""
        d = self.pulseCurves(En) if kind == "time" else self.liveSpectrum(En)
        if d is None:
            return False
        x, y, ph, xr, xmin = d
        p = ph[np.isfinite(ph)]
        cv = c.curves
        if c.isLive and cv is not None and cv["I"].get_xdata().size == x.size:
            cv["I"].set_ydata(y)
            cv["P"].set_ydata(ph)
            okX = xr is None or _rangeOk(c.ax.get_xlim(), xr[0], xr[1], xmin)
            okP = p.size == 0 or _rangeOk(c.ax2.get_ylim(), p.min(), p.max(), 2.0)
            if okX and okP:
                c.updateLive()
                return False
            # the curves left the axes: new range, one full drawing
            if not okX:
                c.ax.set_xlim(*_liveRange(xr[0], xr[1], xmin, (x.min(), x.max())))
            if not okP:
                c.ax2.set_ylim(*_liveRange(p.min(), p.max(), 2.0))
            c.draw_idle()
            return False
        if kind == "time":
            self.drawTime(En, False)
        else:
            self.drawSpectrum(En, False)
        cv = c.curves
        if cv is None:
            return True
        if xr is not None:
            c.ax.set_xlim(*_liveRange(xr[0], xr[1], xmin, (x.min(), x.max())))
        if p.size:
            c.ax2.set_ylim(*_liveRange(p.min(), p.max(), 2.0))
        c.beginLive([cv["I"], cv["P"]])
        return True

    def liveSpectrum(self, En):
        f = self.fundamentalCarrier() + freq_axis(En.size, self.dt)
        ok = f > 0
        if np.count_nonzero(ok) < 3:
            return None
        x, S, ph = self.spectrumCurves(En, f, ok, self.useWavelength(), self.p.phaseThr / 100)
        return x, S, ph, _specRange(x, S), (x.max() - x.min()) / 50

    def liveConvergence(self, hist, nTot):
        """Lowest G so far of the run under way, on a log axis whose
        range is set anew only when the curve leaves it."""
        h = np.asarray(hist, dtype=float)
        if h.size < 2:
            return False
        best = np.minimum.accumulate(h)
        if not best.min() > 0:
            self.drawConvergence(h)
            return True
        it = np.arange(best.size)
        c = self.cConv
        cv = c.curves
        if c.isLive and cv is not None:
            newRun = best.size < cv["I"].get_xdata().size
            cv["I"].set_data(it, best)
            lo, hi = c.ax.get_ylim()
            if (not newRun and lo <= best.min() and best.max() <= hi
                    and it[-1] <= c.ax.get_xlim()[1]):
                c.updateLive()
                return False
            # a new run, or the line left the axes: new range, one full drawing
            c.ax.set_xlim(0, max(nTot - 1, it[-1], 1))
            c.ax.set_ylim(best.min() / 4, best.max() * 1.5)
            c.draw_idle()
            return False
        ax = c.reset()
        self._labels(ax, "Iteration", "FROG error G")
        line, = ax.semilogy(it, best, "-", color=CI, lw=1.3)
        ax.set_xlim(0, max(nTot - 1, it[-1], 1))
        ax.set_ylim(best.min() / 4, best.max() * 1.5)
        # plain tick labels (0.002, 0.005, 0.01): quick to draw, unlike
        # the power-of-ten labels, which are typeset anew for every range
        ax.yaxis.set_major_locator(ticker.LogLocator(subs=(1.0, 2.0, 5.0)))
        ax.yaxis.set_major_formatter(ticker.FuncFormatter(lambda v, pos: "%g" % v))
        ax.yaxis.set_minor_formatter(ticker.NullFormatter())
        ax.grid(True, axis="y", which="major", lw=0.4, color="0.85")
        self._title(ax, "Convergence (best G so far)")
        c.curves = dict(I=line)
        c.beginLive([line])
        return True

    @staticmethod
    def _title(ax, text):
        ax.set_title(text, fontsize=FONT_PT + 1, fontweight="bold", pad=5)

    @staticmethod
    def _labels(ax, xl, yl):
        ax.set_xlabel(xl, fontsize=FONT_PT)
        ax.set_ylabel(yl, fontsize=FONT_PT)

    def drawTraces(self):
        cs = (self.cMeas, self.cRet, self.cRes)
        ttl = ("Measured trace", "Retrieved trace", "Measured - retrieved")
        for c, t in zip(cs, ttl):
            ax = c.reset()
            self._title(ax, t)
            ax.set_xlabel("Delay (fs)", fontsize=FONT_PT)
        if self.T is not None:
            self.showTrace(self.cMeas, self.T, False)
            self._title(self.cMeas.ax, "Measured trace (%d x %d)" % (self.N, self.N))
            if self.Tret is not None:
                self.showTrace(self.cRet, self.mu * self.Tret, False)
                self._title(self.cRet.ax, "Retrieved trace (G = %.3g)" % self.G)
                self.showTrace(self.cRes, self.T - self.mu * self.Tret, True)
        # a zoom is kept when the traces are drawn again with the same
        # ranges, and the three traces are zoomed alike
        self.cMeas.restoreKept()
        for c in (self.cRet, self.cRes):
            c.restoreKept()
            c.copyView(self.cMeas)
        for c in cs:
            c.draw_idle()

    def traceDisplay(self, Tin, isDiff):
        """Values, colormap and color range of a trace image. On a
        wavelength axis the trace is shown as intensity per unit
        wavelength, scaled so that the measured trace has peak 1."""
        if self.useWavelength():
            Tin = Tin * self.perNmWeight()[None, :]
        if isDiff:
            cl = np.abs(Tin).max()
            cl = cl if cl > 0 else 1.0
            return Tin, DIVERGING, -cl, cl
        sc = self.p.scale
        if sc == "sqrt":
            return np.sqrt(np.maximum(Tin, 0)), TURBO, 0, 1
        if sc == "log":
            return np.log10(np.maximum(Tin, 1e-3)), TURBO, -3, 0
        return Tin, TURBO, 0, 1

    def meshArray(self, D):
        """Values of a trace (delay x frequency) as the image shows them."""
        if self.useWavelength():
            ok = self.fG > 0
            return D[:, ok][:, ::-1].T
        return D.T

    def showTrace(self, c, Tin, isDiff):
        """Image of a grid trace in canvas c (rows: delay) against delay
        and wavelength or frequency."""
        ax = c.ax
        fa = self.fG
        D, cmap, vmin, vmax = self.traceDisplay(Tin, isDiff)
        if self.useWavelength():
            wl = C / fa[fa > 0]
            c.mesh = ax.pcolormesh(self.tauG, wl[::-1], self.meshArray(D), cmap=cmap,
                                   vmin=vmin, vmax=vmax, shading="nearest", rasterized=True)
            self._labels(ax, "Delay (fs)", "Signal wavelength (nm)")
        else:
            c.mesh = ax.pcolormesh(self.tauG, 1e3 * fa, self.meshArray(D), cmap=cmap,
                                   vmin=vmin, vmax=vmax, shading="nearest", rasterized=True)
            self._labels(ax, "Delay (fs)", "Signal frequency (THz)")
        xl, yl = self.traceLimits()
        if xl[1] > xl[0]:
            ax.set_xlim(*xl)
        if yl is not None and yl[1] > yl[0]:
            ax.set_ylim(*yl)

    def drawRaw(self):
        c = self.cRaw
        ax = c.reset()
        self.axRaw = ax
        self.hDragBand = None
        self.dragRaw = False
        if self.rawI is None:
            self._title(ax, "Data as loaded")
            self._labels(ax, "Delay (fs)", "Wavelength (nm)")
            c.draw_idle()
            return
        D, crange = raw_display(self.rawI, self.p.rawScale)
        d, wl = self.rawDelay, self.rawWl
        dd = (d[-1] - d[0]) / max(d.size - 1, 1)
        dw = (wl[-1] - wl[0]) / max(wl.size - 1, 1)
        kw = dict(vmin=crange[0], vmax=crange[1]) if crange else {}
        ax.imshow(D.T, origin="lower", aspect="auto", cmap=TURBO, interpolation="nearest",
                  extent=(d[0] - dd / 2, d[-1] + dd / 2, wl[0] - dw / 2, wl[-1] + dw / 2), **kw)
        p = self.p
        ax.plot([p.cropD1, p.cropD2, p.cropD2, p.cropD1, p.cropD1],
                [p.cropW1, p.cropW1, p.cropW2, p.cropW2, p.cropW1], "w--", lw=1.2)
        self.hDragBand, = ax.plot([], [], "-", color="w", lw=1.8)
        ax.set_xlim(d.min(), d.max())
        ax.set_ylim(wl.min(), wl.max())
        self._title(ax, "Raw data - drag or click twice to crop")
        self._labels(ax, "Delay (fs)", "Wavelength (nm)")
        c.draw_idle()

    def drawTime(self, Ein, withTruth):
        c = self.cTime
        ax = c.reset(twin=Ein is not None)
        self._title(ax, "Pulse in time")
        ax.set_xlabel("Time (fs)", fontsize=FONT_PT)
        if Ein is None:
            c.draw_idle()
            return
        ax2 = c.ax2
        d = self.pulseCurves(Ein)
        if d is None:
            c.draw_idle()
            return
        t, In, ph, _, _ = d
        I = np.abs(Ein) ** 2
        pk = I.max()
        thr = self.p.phaseThr / 100
        hasTruth = withTruth and self.truth is not None and self.truth.size == Ein.size
        lI, = ax.plot(t, In, "-", color=CI, lw=1.5)
        if hasTruth:
            It = np.abs(self.truth) ** 2
            ax.plot(t, It / It.max(), "--", color="k", lw=1)
        ax.set_ylim(0, 1.05)
        lP, = ax2.plot(t, ph, "-", color=CP, lw=1.2)
        c.curves = dict(I=lI, P=lP)
        if hasTruth:
            It = np.abs(self.truth) ** 2
            pt = unwrap_from_peak(-np.angle(self.truth), It)
            pt[It < thr * It.max()] = np.nan
            ax2.plot(t, pt, "--", color=(0.35, 0.35, 0.35), lw=1)
        k = np.nonzero(I >= 1e-3 * pk)[0]
        if hasTruth:
            It = np.abs(self.truth) ** 2
            k = np.union1d(k, np.nonzero(It >= 1e-3 * It.max())[0])
        if k.size:
            span = t[k[-1]] - t[k[0]]
            x1 = max(t[k[0]] - 0.15 * span - self.dt, t[0])
            x2 = min(t[k[-1]] + 0.15 * span + self.dt, t[-1])
            if x2 > x1:
                ax.set_xlim(x1, x2)
        self._yy(ax, ax2, "Intensity (norm.)", "Phase (rad)")
        w = fwhm(t, I)
        if withTruth and np.isfinite(w):
            self._title(ax, "Pulse in time (FWHM %.4g fs)" % w)
        c.draw_idle()

    def pulseCurves(self, Ein):
        """Time axis, intensity (peak 1), phase (blank where the intensity
        is below the threshold), the time range to show (or None) and the
        smallest width of that range."""
        t = time_axis(Ein.size, self.dt)
        I = np.abs(Ein) ** 2
        pk = I.max()
        if not pk > 0:
            return None
        ph = unwrap_from_peak(-np.angle(Ein), I)
        ph[I < self.p.phaseThr / 100 * pk] = np.nan
        k = np.nonzero(I >= 1e-3 * pk)[0]
        xr = None
        if k.size:
            span = t[k[-1]] - t[k[0]]
            x1 = max(t[k[0]] - 0.15 * span - self.dt, t[0])
            x2 = min(t[k[-1]] + 0.15 * span + self.dt, t[-1])
            if x2 > x1:
                xr = (x1, x2)
        return t, I / pk, ph, xr, 8 * self.dt

    @staticmethod
    def _yy(ax, ax2, yl1, yl2):
        ax.set_ylabel(yl1, fontsize=FONT_PT, color=CI)
        ax2.set_ylabel(yl2, fontsize=FONT_PT, color=CP)
        ax.tick_params(axis="y", colors=CI)
        ax2.tick_params(axis="y", colors=CP, labelsize=FONT_PT, direction="in")
        ax2.spines["left"].set_color(CI)
        ax2.spines["right"].set_color(CP)

    def spectrumCurves(self, Ein, f, ok, useWl, thr):
        Ef = ft(Ein)
        Sf = np.abs(Ef) ** 2
        ph = unwrap_from_peak(-np.angle(Ef), Sf)
        ph[Sf < thr * Sf.max()] = np.nan
        if useWl:
            x = C / f[ok]
            S = Sf[ok] * f[ok] ** 2
        else:
            x = 1e3 * f[ok]
            S = Sf[ok]
        if S.max() > 0:
            S = S / S.max()
        return x, S, ph[ok]

    def drawSpectrum(self, Ein, withTruth):
        c = self.cSpec
        ax = c.reset(twin=Ein is not None)
        self._title(ax, "Spectrum")
        useWl = self.useWavelength()
        ax.set_xlabel("Wavelength (nm)" if useWl else "Frequency (THz)", fontsize=FONT_PT)
        if Ein is None:
            c.draw_idle()
            return
        ax2 = c.ax2
        f = self.fundamentalCarrier() + freq_axis(Ein.size, self.dt)
        ok = f > 0
        if np.count_nonzero(ok) < 3:
            self._title(ax, "Spectrum (carrier frequency not positive)")
            c.draw_idle()
            return
        thr = self.p.phaseThr / 100
        x, S, ph = self.spectrumCurves(Ein, f, ok, useWl, thr)
        hasTruth = withTruth and self.truth is not None and self.truth.size == Ein.size
        lI, = ax.plot(x, S, "-", color=CI, lw=1.5)
        if hasTruth:
            xt, St, _ = self.spectrumCurves(self.truth, f, ok, useWl, thr)
            ax.plot(xt, St, "--", color="k", lw=1)
        if self.specWl is not None:
            if useWl:
                ax.plot(self.specWl, self.specI / self.specI.max(), ":", color=CS, lw=1.5)
            else:
                Sf = self.specI * self.specWl ** 2
                ax.plot(1e3 * C / self.specWl, Sf / Sf.max(), ":", color=CS, lw=1.5)
        ax.set_ylim(0, 1.05)
        lP, = ax2.plot(x, ph, "-", color=CP, lw=1.2)
        c.curves = dict(I=lI, P=lP)
        if hasTruth:
            xt, _, pt = self.spectrumCurves(self.truth, f, ok, useWl, thr)
            ax2.plot(xt, pt, "--", color=(0.35, 0.35, 0.35), lw=1)
        xr = _specRange(x, S)
        if xr is not None:
            ax.set_xlim(*xr)
        self._yy(ax, ax2, "Spectral intensity (norm.)", "Spectral phase (rad)")
        if self.specWl is not None:
            self._title(ax, "Spectrum (dotted: measured spectrum)")
        c.draw_idle()

    def drawConvergence(self, hist=None):
        """Lowest G reached so far, of the result (hist None) or of the
        run under way (live)."""
        c = self.cConv
        ax = c.reset()
        self._title(ax, "Convergence")
        self._labels(ax, "Iteration", "FROG error G")
        h = self.hist if hist is None else hist
        if h is not None and h.size >= 2:
            # the lowest G reached so far (it ends at the G of the result)
            best = np.minimum.accumulate(h)
            lo, hi = best.min(), best.max()
            it = np.arange(best.size)
            if lo > 0 and hi / lo >= 10:
                ax.semilogy(it, best, "-", color=CI, lw=1.3)
            else:
                # less than a decade: linear axis with the common factor
                # in the axis label (a factor above the axis would push the
                # title off), and at least +-3 % around the values, so that
                # the tick labels stay short (as in the MATLAB version)
                e = int(np.floor(np.log10(hi))) if hi > 0 else 0
                if -1 <= e <= 2:
                    e = 0
                y = best / 10.0 ** e
                ax.plot(it, y, "-", color=CI, lw=1.3)
                cy = 0.5 * (y.max() + y.min())
                half = max(0.55 * (y.max() - y.min()), 0.03 * abs(cy))
                if half > 0:
                    ax.set_ylim(cy - half, cy + half)
                ax.ticklabel_format(axis="y", style="plain", useOffset=False)
                if e != 0:
                    ax.set_ylabel(r"FROG error G ($\times 10^{%d}$)" % e, fontsize=FONT_PT)
            ax.set_xlim(0, best.size - 1)
            ax.grid(True, axis="y", which="major", lw=0.4, color="0.85")
            self._title(ax, "Convergence (best G so far)")
        c.draw_idle()

    def drawMarginal(self):
        c = self.cMarg
        ax = c.reset()
        self._title(ax, "Frequency marginal of the trace")
        if self.T is None:
            c.draw_idle()
            return
        fa = self.fG
        ok = fa > 0
        m = np.maximum(self.T, 0).sum(0)
        useWl = self.useWavelength()
        # per unit wavelength on a wavelength axis, as the trace images
        g = self.perNmWeight() if useWl else np.ones(m.shape)
        m = m * g
        if m.max() > 0:
            m = m / m.max()
        x = C / fa[ok] if useWl else 1e3 * fa[ok]
        ax.plot(x, m[ok], "-", color=CI, lw=1.5, label="Trace")
        if self.margData is not None:
            a = np.asarray(self.margData["ac"]).ravel() * g
            if a.max() > 0:
                a = a / a.max()
            ax.plot(x, a[ok], "--", color=CP, lw=1.3, label="Spectrum autoconvolution")
            ax.legend(fontsize=FONT_PT - 1, loc="best")
            self._title(ax, "Frequency marginal check (SHG)")
        k = np.nonzero(m[ok] >= 2e-3)[0]
        if k.size > 1:
            xa, xb = x[k].min(), x[k].max()
            if xb > xa:
                ax.set_xlim(xa - 0.15 * (xb - xa), xb + 0.15 * (xb - xa))
        self._labels(ax, "Signal wavelength (nm)" if useWl else "Signal frequency (THz)",
                     "Marginal (norm.)")
        c.draw_idle()

    def fillTable(self, gridOnly=False):
        rows = [r for r in self.resultRows() if r[0] != "Geometry"]
        if gridOnly:
            rows = rows[:1]
        self.tblRes.setRowCount(len(rows))
        for i, (a, b) in enumerate(rows):
            self.tblRes.setItem(i, 0, QtWidgets.QTableWidgetItem(a))
            self.tblRes.setItem(i, 1, QtWidgets.QTableWidgetItem(ui_text(b)))
