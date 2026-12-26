# PyInstaller spec of the case set-up window (tools/steer_gui.py) and the command-line tools beside it, as one folder.
#
#     cd tools
#     pyinstaller --noconfirm steer_gui.spec          # dist/steer_gui/steer_gui(.exe), make_steer_case(.exe), ...
#
# Put the CPU steer.exe (or steer) in dist/steer_gui/ beside steer_gui.exe: the window and make_steer_case --run look
# for steer there first when run.executable is not given. rasterio is left out: GeoTIFF terrain goes through the
# builder's own reader. So are eccodes and netCDF4 (forecast files). Tests/inputs_reference (the deck checker's key
# table) is carried along. packaging/windows/ makes the Windows installer from this folder (docs/packaging.rst).
# -*- mode: python ; coding: utf-8 -*-
import os

HERE = os.path.abspath(SPECPATH)  # noqa: F821  (set by PyInstaller)
PATHS = [HERE, os.path.join(HERE, "..", "extern_erf")]    # extern_erf: erf_plotfile, which steer_library imports
DATAS = [(os.path.join(HERE, "..", "Tests", "inputs_reference"), "Tests")]
LEFT_OUT = ["rasterio", "eccodes", "netCDF4", "scipy", "tkinter", "matplotlib", "PyQt5", "PyQt6", "PySide2"]
UTF8 = [("X utf8", None, "OPTION")]      # redirected output in UTF-8, not in the code page of the system
CONSOLE_TOOLS = ("make_steer_case", "make_steer_library", "check_steer_inputs", "fetch_terrain")

window = Analysis(  # noqa: F821
    [os.path.join(HERE, "steer_gui.py")],
    pathex=PATHS,
    binaries=[],
    datas=DATAS,
    hiddenimports=["make_steer_case", "steer_case", "steer_input_checker", "steer_window", "steer_window.window",
                   "steer_window.form", "steer_window.layout", "steer_window.mapview", "steer_window.runner",
                   "steer_window.logparse", "steer_window.runplan", "steer_window.values", "steer_window.librarytab",
                   "steer_library", "steer_library.ensemble", "steer_library.grids", "erf_plotfile", "yaml", "numpy"],
    hookspath=[],
    runtime_hooks=[],
    excludes=LEFT_OUT,
    noarchive=False,
)
parts = [EXE(PYZ(window.pure), window.scripts, [], exclude_binaries=True, name="steer_gui",  # noqa: F821
             console=False, upx=False),                    # --windowed
         window.binaries, window.datas]
for tool in CONSOLE_TOOLS:
    a = Analysis(  # noqa: F821
        [os.path.join(HERE, tool + ".py")],
        pathex=PATHS,
        binaries=[],
        datas=DATAS,
        hiddenimports=["steer_input_checker", "steer_window.console", "erf_plotfile"],
        hookspath=[],
        runtime_hooks=[],
        excludes=LEFT_OUT + ["PySide6", "shiboken6", "pyqtgraph"],
        noarchive=False,
    )
    parts += [EXE(PYZ(a.pure), a.scripts, UTF8, exclude_binaries=True, name=tool, console=True,  # noqa: F821
                  upx=False),
              a.binaries, a.datas]
coll = COLLECT(*parts, name="steer_gui", upx=False)  # noqa: F821  (--onedir)
