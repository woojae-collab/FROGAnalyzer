"""Small building blocks of the window: light theme, numeric field, plot
canvas with fixed margins (like MATLAB's uiaxes), message boxes. The
theme and the numeric field are those of the Python version of
TRSpecAnalyzer."""
import html
import math
import os
import sys

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6 import QtCore, QtGui, QtWidgets

from . import zoom as zm

FONT_PT = 9                       # font size inside the plots
WINDOW_BG = (240, 240, 240)
WINDOW_BG_MPL = tuple(c / 255 for c in WINDOW_BG)


def tip(text):
    """Tooltip text that wraps (Qt wraps rich text only)."""
    return "<qt>" + html.escape(text) + "</qt>"


def prepareEnvironment():
    """Settings that must be made before the QApplication exists."""
    if sys.platform == "win32":
        os.environ.setdefault("QT_QPA_PLATFORM", "windows:darkmode=0")


def applyLightTheme(qapp):
    """Fusion style with a fixed light palette, so that the program looks
    the same whatever theme the system uses."""
    try:
        qapp.styleHints().setColorScheme(QtCore.Qt.ColorScheme.Light)
    except Exception:                 # Qt older than 6.8
        pass
    qapp.setStyle("Fusion")
    pal = QtGui.QPalette()
    C = QtGui.QColor
    R = QtGui.QPalette.ColorRole
    G = QtGui.QPalette.ColorGroup
    colors = {
        R.Window: WINDOW_BG, R.WindowText: (20, 20, 20),
        R.Base: (255, 255, 255), R.AlternateBase: (245, 245, 245),
        R.Text: (20, 20, 20), R.Button: (240, 240, 240),
        R.ButtonText: (20, 20, 20), R.BrightText: (255, 255, 255),
        R.ToolTipBase: (255, 255, 225), R.ToolTipText: (20, 20, 20),
        R.Highlight: (0, 120, 215), R.HighlightedText: (255, 255, 255),
        R.PlaceholderText: (130, 130, 130),
        R.Light: (255, 255, 255), R.Midlight: (202, 202, 202),
        R.Mid: (184, 184, 184), R.Dark: (159, 159, 159),
        R.Shadow: (118, 118, 118),
        R.Link: (0, 0, 255), R.LinkVisited: (128, 0, 128),
    }
    if hasattr(R, "Accent"):
        colors[R.Accent] = (0, 120, 215)
    for role, rgb in colors.items():
        for grp in (G.Active, G.Inactive, G.Disabled):
            pal.setColor(grp, role, C(*rgb))
    for role in (R.WindowText, R.Text, R.ButtonText):
        pal.setColor(G.Disabled, role, C(150, 150, 150))
    pal.setColor(G.Disabled, R.Highlight, C(170, 170, 170))
    qapp.setPalette(pal)


class NumEdit(QtWidgets.QLineEdit):
    """Numeric edit field: holds a float, shows it with a format, and
    reports a change only for a number inside the limits (anything else
    is put back). Stands in for MATLAB's numeric uieditfield."""

    valueChanged = QtCore.Signal(float)

    def __init__(self, value=0.0, fmt="%.4g", limits=(-math.inf, math.inf),
                 tooltip=None, parent=None, integer=False):
        super().__init__(parent)
        self._int = bool(integer)
        self._fmt = "%d" if integer else fmt
        self._lo, self._hi = limits
        self._value = float(value)
        self._shown = ""
        self.setAlignment(QtCore.Qt.AlignmentFlag.AlignRight |
                          QtCore.Qt.AlignmentFlag.AlignVCenter)
        if tooltip:
            self.setToolTip(tip(tooltip))
        self.editingFinished.connect(self._commit)
        self._show()

    def value(self):
        return self._value

    def setValue(self, v):
        """Set the value from the program (no signal)."""
        self._value = float(v)
        self._show()

    def _show(self):
        v = self._value
        if math.isnan(v):
            s = "NaN"
        elif math.isinf(v):
            s = "Inf" if v > 0 else "-Inf"
        else:
            s = (self._fmt % v).strip()
        self._shown = s
        self.setText(s)
        self.setCursorPosition(0)

    def _commit(self):
        txt = self.text().strip()
        if txt == self._shown:
            return
        try:
            v = float(txt)
        except ValueError:
            v = math.nan
        if math.isnan(v) or v < self._lo or v > self._hi:
            if math.isfinite(self._lo) or math.isfinite(self._hi):
                msg = "Value must be a number between %g and %g." % (self._lo, self._hi)
            else:
                msg = "Value must be a number."
            QtWidgets.QToolTip.showText(
                self.mapToGlobal(QtCore.QPoint(0, self.height())), msg, self)
            self._show()
            return
        if self._int:
            v = float(round(v))
        self._value = v
        self._show()
        self.valueChanged.emit(v)

    def enter(self, text):
        """Type a value and confirm it (used by the tests)."""
        self.setText(str(text))
        self._commit()


ZOOM_HELP = (
    "Mouse wheel: zoom in and out at the pointer.\n"
    "    Shift + wheel, or the wheel over the numbers of the x-axis: "
    "only the x-axis.\n"
    "    Ctrl + wheel, or the wheel over the numbers of the y-axis: "
    "only the y-axis.\n"
    "Drag with the right button: zoom into the rectangle.\n"
    "Drag with the left button: move the zoomed plot. Where a click "
    "already means something (the raw data in the Data tab), press the "
    "wheel and drag instead.\n"
    "Double click, or \"Reset view\" in this menu: back to the full view. "
    "Turning the wheel back as far as it goes does the same.\n\n"
    "The measured trace, the retrieved trace and their difference are "
    "zoomed together. A zoomed plot stays zoomed when the program draws "
    "it again with the same range (e.g. after a run); it returns to the "
    "full view when other data, another grid or another range are set.")


class PlotCanvas(FigureCanvasQTAgg):
    """One plot with margins fixed in pixels (as a MATLAB uiaxes in a
    grid layout). reset(twin) clears it and makes the axes (and a second
    y axis on the right). Zoom and pan with the mouse as in TRSpecAnalyzer
    (module zoom): the wheel zooms, a drag with the right button zooms
    into a rectangle, a drag with the left or the middle button moves a
    zoomed plot, a double click resets; a right click offers to copy or
    save the picture and to reset the view."""

    def __init__(self, margins=(58, 16, 28, 44), zoom=True, minSize=(160, 110)):
        fig = Figure(facecolor=WINDOW_BG_MPL, dpi=100)   # fixed, whatever matplotlibrc says
        super().__init__(fig)
        self.margins = margins            # left, right, top, bottom (px)
        self.zoom = zoom
        self.ax = None
        self.ax2 = None
        self.liveArtists = []             # artists redrawn by updateLive
        self._liveBg = None
        self._liveCid = None
        # zoom (module zoom)
        self.xGroups = []
        self.yGroups = []
        self.zoomLinks = []
        self.linked = []                  # canvases zoomed together with this one
        self.onView = None                # called after the user changed the view
        self.ownsLeft = False             # the owner uses the left button itself
        self._kept = None                 # zoom of the axes before reset()
        self._drag = None
        self._band = None
        self.setMinimumSize(*minSize)
        self.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding,
                           QtWidgets.QSizePolicy.Policy.Expanding)
        # (the menu opens when the right button is let go without a drag)
        self.setContextMenuPolicy(QtCore.Qt.ContextMenuPolicy.PreventContextMenu)
        self.mpl_connect("button_press_event", self._press)
        self.mpl_connect("motion_notify_event", self._hover)
        self.mpl_connect("button_release_event", self._release)
        self._ready = True
        self.reset()

    def mpl_connect(self, s, func):
        if s == "button_press_event" and getattr(self, "_ready", False):
            self.ownsLeft = True
        return super().mpl_connect(s, func)

    def sizeHint(self):
        return self.minimumSize()

    def minimumSizeHint(self):
        return self.minimumSize()

    def reset(self, twin=False):
        self.endLive()
        # the zoom of the old axes comes back if the new ones get the same
        # ranges (the same plot drawn again)
        kept = [zm._view_copy(a) for a in self.axesList()]
        if any(k is not None for k in kept):
            self._kept = kept
        self.mesh = None                  # image of a trace (updated live)
        self.curves = None                # lines of the plot (updated live)
        self.figure.clf()
        self.ax = self.figure.add_axes([0.1, 0.1, 0.8, 0.8])
        self.ax2 = self.ax.twinx() if twin else None
        styleAxes(self.ax, box=not twin)
        if twin:
            styleAxes(self.ax2, box=False)
        self._place()
        return self.ax

    def axesList(self):
        return [a for a in (self.ax, self.ax2) if a is not None]

    # ---- live pictures: only some artists are drawn again (blitting) ----
    @property
    def isLive(self):
        return bool(self.liveArtists)

    def beginLive(self, artists):
        """Draw the plot once without the given artists and keep it as
        the background; updateLive then draws only these artists on it,
        which is many times faster than drawing the whole plot."""
        self.endLive()
        self.liveArtists = [a for a in artists if a is not None]
        for a in self.liveArtists:
            a.set_animated(True)
        self._liveCid = self.mpl_connect("draw_event", self._onLiveDraw)
        self.draw_idle()

    def _onLiveDraw(self, ev):
        # every full drawing (also after a resize or a zoom) renews the
        # background and puts the live artists on it
        self._liveBg = self.copy_from_bbox(self.figure.bbox)
        for a in self.liveArtists:
            self.figure.draw_artist(a)

    def updateLive(self):
        if self._liveBg is None:
            self.draw_idle()            # not drawn yet: a full drawing is due
            return
        self.restore_region(self._liveBg)
        for a in self.liveArtists:
            self.figure.draw_artist(a)
        self.blit(self.figure.bbox)

    def endLive(self):
        if self._liveCid is not None:
            self.mpl_disconnect(self._liveCid)
            self._liveCid = None
        for a in self.liveArtists:
            a.set_animated(False)
        self.liveArtists = []
        self._liveBg = None

    def _place(self):
        w = max(self.width(), 10)
        h = max(self.height(), 10)
        l, r, t, b = self.margins
        if self.ax2 is not None:
            r = max(r, 60)
        pos = [l / w, b / h, max(w - l - r, 5) / w, max(h - t - b, 5) / h]
        for a in self.axesList():
            a.set_position(pos)

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        self._place()
        self.draw_idle()

    def draw(self):
        try:
            self.restoreKept()
            zm.apply(self)
        except Exception:
            if os.environ.get("FROG_DEBUG"):
                raise
        super().draw()

    def restoreKept(self):
        """Put back the zoom that the axes had before reset(), if the new
        axes show the same ranges (called before every drawing)."""
        kept, self._kept = self._kept, None
        if not kept:
            return
        for a, k in zip(self.axesList(), kept):
            if k is None or a.__dict__.get("_view") is not None:
                continue
            lim = [tuple(a.get_xlim()), tuple(a.get_ylim())]
            if (a.get_xscale(), a.get_yscale()) == k["scales"] and \
                    zm._same(lim[0], k["home"][0]) and zm._same(lim[1], k["home"][1]):
                z = zm._state(a)
                z["x"], z["y"] = k["x"], k["y"]

    def sizePt(self):
        w, h = self.figure.get_size_inches()
        return w * 72.0, h * 72.0

    def labelRoom(self):
        """Room (pixels: left, right, top, bottom) that the tick labels,
        axis labels and title need around the plot box."""
        r = self.get_renderer()
        box = self.ax.get_window_extent(r)
        x0, y0, x1, y1 = box.x0, box.y0, box.x1, box.y1
        for a in self.axesList():
            b = a.get_tightbbox(r)
            if b is None:
                continue
            x0, y0 = min(x0, b.x0), min(y0, b.y0)
            x1, y1 = max(x1, b.x1), max(y1, b.y1)
        k = self.devicePixelRatioF() or 1.0
        return ((box.x0 - x0) / k, (x1 - box.x1) / k, (y1 - box.y1) / k, (box.y0 - y0) / k)

    # ---- zoom and pan ----------------------------------------------
    def _group(self, ax):
        """ax and the axes on the same box (the phase axis of a pulse or
        spectrum plot): they are zoomed with it (their own y-axis by the
        same part of the plot)."""
        return [ax] + [o for o in self.figure.axes if o is not ax and
                       zm.zoomable(o) and o.bbox.bounds == ax.bbox.bounds]

    def _changed(self):
        """After the user changed the view: show it, zoom the linked
        canvases alike, tell the owner."""
        self.draw_idle()
        for c in self.linked:
            c.copyView(self)
        if self.onView is not None:
            self.onView()

    def copyView(self, other):
        """Take over the zoom of the axes of another canvas where they show
        the same ranges."""
        changed = False
        for a, b in zip(self.axesList(), other.axesList()):
            zb = b.__dict__.get("_view")
            za = a.__dict__.get("_view")
            home = zb["home"] if zb is not None else [tuple(b.get_xlim()), tuple(b.get_ylim())]
            ha = za["home"] if za is not None else [tuple(a.get_xlim()), tuple(a.get_ylim())]
            if not (zm._same(ha[0], home[0]) and zm._same(ha[1], home[1])):
                continue
            if zb is None or (zb["x"] is None and zb["y"] is None):
                if za is not None:
                    zm._drop(a, True)
                    changed = True
                continue
            z = zm._state(a)
            z["x"], z["y"] = zb["x"], zb["y"]
            changed = True
        if changed:
            zm.apply(self)
            self.draw_idle()

    def wheelEvent(self, event):
        d = event.angleDelta()
        steps = (d.y() or d.x()) / 120.0
        x, y = self.mouseEventCoords(event)
        if self.zoom and steps and self.wheelAt(x, y, steps, event.modifiers()):
            event.accept()
        else:
            event.ignore()

    def wheelAt(self, x, y, steps, mods=None):
        """Wheel turned by steps notches at the pixel (x, y) of the figure.
        True if a plot was zoomed."""
        ax, mode = zm.axesAt(self, x, y)
        if ax is None:
            return False
        if mode == "xy" and mods is not None:
            if mods & QtCore.Qt.KeyboardModifier.ShiftModifier:
                mode = "x"
            elif mods & QtCore.Qt.KeyboardModifier.ControlModifier:
                mode = "y"
        steps = max(-5.0, min(5.0, float(steps)))
        f = zm.STEP ** (-steps)
        g = self._group(ax)
        zm.zoomAt(self, ax, x, y, f, mode)
        if "y" in mode:
            for o in g[1:]:
                zm.zoomAt(self, o, x, y, f, "y")
        self._changed()
        return True

    def resetView(self, ax=None):
        """Full view of ax (and the axes on its box), or of all axes."""
        done = False
        for a in (self._group(ax) if ax is not None else [None]):
            done = zm.reset(self, a) or done
        if done:
            self._changed()
        return done

    def _qpos(self, ev):
        g = getattr(ev, "guiEvent", None)
        if g is not None and hasattr(g, "position"):
            return g.position().toPoint()
        r = self.devicePixelRatioF() or 1.0
        return QtCore.QPoint(int(round(ev.x / r)), int(round(self.height() - ev.y / r)))

    def _press(self, ev):
        if self._drag is not None:
            return
        ax, mode = zm.axesAt(self, ev.x, ev.y)
        if ev.button == 3:
            self._drag = {"kind": "box", "x0": ev.x, "y0": ev.y,
                          "ax": ax if (mode == "xy" and self.zoom) else None,
                          "pos": self._qpos(ev), "moved": False}
            return
        if not self.zoom or (ev.button == 1 and self.ownsLeft):
            return
        if ev.button not in (1, 2) or ax is None or mode != "xy":
            return
        if ev.dblclick:
            if ev.button == 1:
                self.resetView(ax)
            return
        if zm.isZoomed(ax):
            self._drag = {"kind": "pan", "x0": ev.x, "y0": ev.y, "button": ev.button,
                          "st": [zm.panStart(self, a) for a in self._group(ax)]}
            self.setCursor(QtCore.Qt.CursorShape.ClosedHandCursor)

    def _hover(self, ev):
        d = self._drag
        if d is None:
            return
        if d["kind"] == "pan":
            for i, st in enumerate(d["st"]):
                zm.panBy(self, st, ev.x - d["x0"] if i == 0 else 0.0, ev.y - d["y0"])
            self._changed()
            return
        if d["ax"] is None:
            return
        if abs(ev.x - d["x0"]) > 4 or abs(ev.y - d["y0"]) > 4:
            d["moved"] = True
        if d["moved"]:
            if self._band is None:
                self._band = QtWidgets.QRubberBand(QtWidgets.QRubberBand.Shape.Rectangle, self)
            r = self.devicePixelRatioF() or 1.0
            b = d["ax"].bbox
            box = QtCore.QRect(
                QtCore.QPoint(int(round(b.x0 / r)), int(round(self.height() - b.y1 / r))),
                QtCore.QPoint(int(round(b.x1 / r)), int(round(self.height() - b.y0 / r))))
            rect = QtCore.QRect(d["pos"], self._qpos(ev)).normalized()
            self._band.setGeometry(rect.intersected(box))
            self._band.show()

    def _release(self, ev):
        d = self._drag
        if d is None:
            return
        if d["kind"] == "pan":
            if ev.button != d["button"]:
                return
            self._drag = None
            self.unsetCursor()
            return
        if ev.button != 3:
            return
        self._drag = None
        if self._band is not None:
            self._band.hide()
        if d["moved"] and d["ax"] is not None:
            mode = ("x" if abs(ev.x - d["x0"]) >= 5 else "") + \
                ("y" if abs(ev.y - d["y0"]) >= 5 else "")
            if mode:
                g = self._group(d["ax"])
                zm.zoomTo(self, d["ax"], d["x0"], d["y0"], ev.x, ev.y, mode)
                if "y" in mode:
                    for o in g[1:]:
                        zm.zoomTo(self, o, d["x0"], d["y0"], ev.x, ev.y, "y")
                self._changed()
        elif not d["moved"]:
            self._menu(d["pos"])

    # ---- right-click menu ------------------------------------------
    def _menu(self, pos):
        m = QtWidgets.QMenu(self)
        aCopy = m.addAction("Copy picture")
        aSave = m.addAction("Save picture as...")
        aReset = aHelp = None
        if self.zoom:
            m.addSeparator()
            aReset = m.addAction("Reset view")
            aReset.setEnabled(zm.anyZoomed(self))
            aHelp = m.addAction("Zoom with the mouse...")
        act = m.exec(self.mapToGlobal(pos))
        if act is None:
            return
        if act is aCopy:
            QtWidgets.QApplication.clipboard().setPixmap(self.grab())
        elif act is aSave:
            fn, _ = QtWidgets.QFileDialog.getSaveFileName(
                self, "Save picture", "figure.png",
                "PNG image (*.png);;PDF file (*.pdf);;SVG file (*.svg)")
            if fn:
                try:
                    self.figure.savefig(fn, dpi=200, facecolor="white")
                except Exception as err:
                    QtWidgets.QMessageBox.warning(self, "Save picture",
                                                  "Could not save the picture:\n%s" % err)
        elif act is aReset:
            self.resetView()
        elif act is aHelp:
            QtWidgets.QMessageBox.information(self, "Zoom and pan", ZOOM_HELP)


def styleAxes(ax, box=True):
    """Tick style of all plots: ticks inside, box (ticks on all sides)."""
    ax.tick_params(labelsize=FONT_PT, length=3.5, width=0.6, direction="in",
                   top=box, right=box)
    for sp in ax.spines.values():
        sp.set_linewidth(0.6)
    ax.set_facecolor("white")


def alert(parent, message, title="FROGAnalyzer"):
    QtWidgets.QMessageBox.warning(parent, title, message)
