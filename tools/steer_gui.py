#!/usr/bin/env python3
"""The STEER window: projects, their settings, the run and the wind over the site.

    python tools/steer_gui.py

It needs PySide6, numpy and PyYAML (pip install PySide6 numpy pyyaml), and matplotlib for its plots. A project is a
folder in the working folder the window asks for; its case.yaml also runs without the window (tools/make_steer_case.py). docs/case_setup.rst describes
the window. A frozen build (steer_gui.spec, PyInstaller) looks for steer beside its own exe first.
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


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv:
        asked = argv[0] in ("-h", "--help")
        say(__doc__ if asked else "steer_gui.py takes no arguments (%s): it opens on your projects. A case file runs with "
            "make_steer_case.py.\n" % " ".join(argv))
        return 0 if asked else 2
    tools, frozen_dir = _paths()
    sys.path.insert(0, tools)
    try:
        from PySide6 import QtCore, QtWidgets
    except ImportError as err:
        say("steer_gui.py: %s; install PySide6 (pip install PySide6 numpy pyyaml)\n" % err)
        return 2
    from steer_window.window import MainWindow
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv[:1])
    app.setApplicationName("STEER")
    window = MainWindow(frozen_dir=frozen_dir)
    window.show()
    code = app.exec()
    # The window goes while Python still runs: a layout event left for Python's own shutdown can crash in Qt.
    window.hide()
    window.deleteLater()
    QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
    return code


if __name__ == "__main__":
    sys.exit(main())
