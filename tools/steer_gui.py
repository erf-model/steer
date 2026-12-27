#!/usr/bin/env python3
"""The STEER window: projects, their settings, the run and the wind over the site.

    python tools/steer_gui.py
    python tools/steer_gui.py --run-and-close PROJECT_FOLDER      open it, press Run, close when the run ends

It needs PySide6, numpy and PyYAML (pip install PySide6 numpy pyyaml), and matplotlib for its plots. A project is a
folder in the working folder the window asks for; its case.yaml also runs without the window (tools/make_steer_case.py). docs/case_setup.rst describes
the window. A frozen build (steer_gui.spec, PyInstaller) looks for steer beside its own exe first.

--run-and-close tests an installed window. It uses none of the user's window settings and changes none. It saves
window_map.png and window_plots.png in the project folder. The exit status is 0 when the run ended steady (or
was a quick estimate) and the window drew the map and a slice, 1 when it did not end so, 2 when no run started and 3 when
the result was not drawn.
"""
import os
import sys
import tempfile


def _paths():
    """The folder of the steer_case, steer_input_checker and steer_window packages, and the frozen exe's folder."""
    if getattr(sys, "frozen", False):
        return getattr(sys, "_MEIPASS", os.path.dirname(sys.executable)), os.path.dirname(sys.executable)
    return os.path.dirname(os.path.abspath(__file__)), None


def say(text):
    """To stderr, which a windowed frozen build does not have."""
    if sys.stderr is not None:
        sys.stderr.write(text)


def _run_and_close(app, window, folder):
    """--run-and-close: open the project, press Run, and leave with the outcome."""
    import traceback

    from PySide6 import QtCore

    from steer_window import project as project_mod
    page, begun, waits = window.steady_page, [], []

    def leave(code, why=""):
        if why:
            say("steer_gui.py: %s\n" % why)
        app.exit(code)

    def guarded(work):
        def call(*given):
            try:
                work(*given)
            except Exception:                        # Qt would go on without it, and the window never close
                leave(3, traceback.format_exc())
        return call

    def start():
        project = project_mod.load(folder)
        if project.error or project.kind not in project_mod.BUILT:
            leave(2, "%s cannot be opened: %s" % (folder, project.error or "this window runs no project of type " + project.kind))
            return
        window.run.ended.connect(over)
        window.open_project(project, "run")
        page.start()                                 # what the Run button does
        look.start(100)

    def started():
        if begun or window.run.running():
            look.stop()
        elif page._ground_task is None:              # else Run waits for the map's terrain
            look.stop()
            leave(2, "no run started: %s" % " ".join(window.run.why_not(page.project.folder)))

    def over(project):
        begun.append(project)                        # at once: started() may be next
        settle.start(100)

    def ended():
        project, why = begun[0], window.run.why_not(folder)      # a run that fails early gives the last result back
        if why or project.status not in ("steady", "quick"):
            settle.stop()
            leave(1, "the run ended: %s" % (" ".join(why) or "%s %s" % (project.status, project.message)))
            return
        waits.append(1)
        if (page._ground_timer.isActive() or page._ground_task is not None) and len(waits) < 300:
            return                                   # the map's terrain is on its way
        settle.stop()
        page.go("results")
        app.processEvents()
        mapped = page.map.field is not None
        saved = window.grab().save(os.path.join(folder, "window_map.png"))
        page.look("plots")
        app.processEvents()
        plotted = page.plots._drawn is not None
        saved = window.grab().save(os.path.join(folder, "window_plots.png")) and saved
        if mapped and plotted and saved:
            leave(0)
        else:
            leave(3, "the result was not drawn: %s" % (
                page.none.text() if page._results is None else page.caption.text() if not mapped else
                page.plots.error.text() or "no matplotlib" if not plotted else "the pictures were not saved in " + folder))
    look, settle = QtCore.QTimer(window), QtCore.QTimer(window)
    look.timeout.connect(guarded(started))
    settle.timeout.connect(guarded(ended))
    QtCore.QTimer.singleShot(0, guarded(start))


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    folder = None
    if len(argv) == 2 and argv[0] == "--run-and-close":
        folder, argv = os.path.abspath(argv[1]), []
    elif "--run-and-close" in argv:
        say("steer_gui.py: --run-and-close needs one project folder and nothing else\n")
        return 2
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
    if folder is None:
        return _show(app, MainWindow(frozen_dir=frozen_dir), None)
    with tempfile.TemporaryDirectory() as own:       # not the user's settings
        store = QtCore.QSettings(os.path.join(own, "window.ini"), QtCore.QSettings.IniFormat)
        store.setValue("folder", os.path.dirname(folder))
        return _show(app, MainWindow(frozen_dir=frozen_dir, store=store), folder)


def _show(app, window, folder):
    from PySide6 import QtCore
    window.show()
    if folder is not None:
        _run_and_close(app, window, folder)
    code = app.exec()
    # The window goes while Python still runs: a layout event left for Python's own shutdown can crash in Qt.
    window.hide()
    window.deleteLater()
    QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
    return code


if __name__ == "__main__":
    sys.exit(main())
