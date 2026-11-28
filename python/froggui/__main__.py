"""Start the program:  python -m froggui  [data file]
Self test of the numerical core:  python -m froggui --selftest"""
import os
import sys
import traceback


def selftest():
    from frog import selftest as st
    from .state import VERSION
    ok = st.run(VERSION)
    return 0 if ok else 1


def main(argv=None):
    argv = list(sys.argv if argv is None else argv)
    if "--selftest" in argv[1:]:
        return selftest()
    from PySide6 import QtWidgets
    from .app import FROGAnalyzer
    from .widgets import applyLightTheme, prepareEnvironment

    prepareEnvironment()
    qapp = QtWidgets.QApplication.instance() or QtWidgets.QApplication(argv)
    applyLightTheme(qapp)

    def showError(etype, value, tb):
        text = "".join(traceback.format_exception(etype, value, tb))
        sys.stderr.write(text)
        try:
            box = QtWidgets.QMessageBox()
            box.setIcon(QtWidgets.QMessageBox.Icon.Critical)
            box.setWindowTitle("FROGAnalyzer - unexpected error")
            box.setText("An unexpected error occurred. The program keeps running; "
                        "the details below help to find the cause.")
            box.setDetailedText(text)
            box.exec()
        except Exception:
            pass

    sys.excepthook = showError
    app = FROGAnalyzer()
    app.fig.show()
    files = [a for a in argv[1:] if not a.startswith("--")]
    if files and os.path.isfile(files[0]):
        app.act(lambda: app.loadTraceFile(files[0], True), "Load trace")
    return qapp.exec()


if __name__ == "__main__":
    sys.exit(main())
