#!/usr/bin/env python3
"""The case set-up window of STEER: a form over tools/make_steer_case.py and tools/check_steer_inputs.py.

    python tools/steer_gui.py                  a starter case
    python tools/steer_gui.py case.yaml        open a case file
    python tools/steer_gui.py case.yaml --run-and-close      open it, press Run, close when the run ends

It needs PySide6, pyqtgraph, numpy and PyYAML (pip install PySide6 pyqtgraph numpy pyyaml). The form has one
field per key of the case description; Check draws the domain, Write case writes the case folder (as
make_steer_case.py) and checks its decks, Run runs steer step by step and plots the residuals. docs/case_setup.rst
describes the window. A frozen build (steer_gui.spec, PyInstaller) looks for steer beside its own exe first.

--run-and-close tests an installed window: the exit status is 0 when every step ended with status 0, 1 when one did
not, and 2 when no run started (the case was refused, or steer was not found). The case folder must be new.
"""
import os
import sys


def _paths():
    """The folder of the steer_case, steer_input_checker and steer_window packages, and the frozen exe's folder."""
    if getattr(sys, "frozen", False):
        return getattr(sys, "_MEIPASS", os.path.dirname(sys.executable)), os.path.dirname(sys.executable)
    return os.path.dirname(os.path.abspath(__file__)), None


def say(text):
    """To stderr, which a windowed frozen build does not have."""
    if sys.stderr is not None:
        sys.stderr.write(text)


def _run_and_close(app, window):
    """--run-and-close: press Run once the window shows, and leave with the run's outcome."""
    from PySide6 import QtCore

    ended = []

    def start():
        window.run_case()
        if not window.runner.running() and not ended:
            say("steer_gui.py: no run started: %s\n" % window.statusBar().currentMessage())
            app.exit(2)

    def finished(ok, message):
        ended.append(ok)                         # may come inside run_case: every direction finished before
        QtCore.QTimer.singleShot(0, lambda: app.exit(0 if ok else 1))
    window.unattended = True                     # no question or message box
    window.runner.finished.connect(finished)
    QtCore.QTimer.singleShot(0, start)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    run = "--run-and-close" in argv
    if run:
        argv.remove("--run-and-close")
        if not argv:
            say("steer_gui.py: --run-and-close needs a case file\n")
            return 2
    tools, frozen_dir = _paths()
    sys.path.insert(0, tools)
    try:
        from PySide6 import QtCore, QtWidgets
        import pyqtgraph  # noqa: F401
    except ImportError as err:
        say("steer_gui.py: %s; install PySide6 and pyqtgraph (pip install PySide6 pyqtgraph numpy pyyaml)\n" % err)
        return 2
    from steer_window.window import MainWindow
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv[:1])
    app.setApplicationName("STEER case set-up")
    window = MainWindow(argv[0] if argv else None, frozen_dir=frozen_dir)
    window.show()
    if run:
        _run_and_close(app, window)
    code = app.exec()
    # The window goes while Python still runs: a layout event left for Python's own shutdown can crash in Qt.
    window.hide()
    window.deleteLater()
    QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
    return code


if __name__ == "__main__":
    sys.exit(main())
