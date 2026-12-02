# PyInstaller spec of the case set-up window (tools/steer_gui.py): a one-folder, windowed build.
#
#     cd tools
#     pyinstaller --noconfirm steer_gui.spec          # dist/steer_gui/steer_gui(.exe)
#
# Put the CPU steer.exe (or steer) in dist/steer_gui/ beside steer_gui.exe: the frozen window looks for steer there
# first when run.executable is not given. rasterio is left out: GeoTIFF terrain goes through the builder's own
# reader. Tests/inputs_reference (the deck checker's key table) is carried along. docs/case_setup.rst describes
# the build.
# -*- mode: python ; coding: utf-8 -*-
import os

HERE = os.path.abspath(SPECPATH)  # noqa: F821  (set by PyInstaller)

a = Analysis(  # noqa: F821
    [os.path.join(HERE, "steer_gui.py")],
    pathex=[HERE],
    binaries=[],
    datas=[(os.path.join(HERE, "..", "Tests", "inputs_reference"), "Tests")],
    hiddenimports=["make_steer_case", "steer_case", "steer_input_checker", "steer_window", "steer_window.window",
                   "steer_window.form", "steer_window.layout", "steer_window.mapview", "steer_window.runner",
                   "steer_window.logparse", "steer_window.runplan", "steer_window.values", "steer_window.librarytab",
                   "steer_library", "steer_library.ensemble", "steer_library.grids", "yaml", "numpy"],
    hookspath=[],
    runtime_hooks=[],
    excludes=["rasterio", "tkinter", "matplotlib", "PyQt5", "PyQt6", "PySide2"],
    noarchive=False,
)
pyz = PYZ(a.pure)  # noqa: F821
exe = EXE(  # noqa: F821
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="steer_gui",
    console=False,                    # --windowed
    upx=False,
)
coll = COLLECT(  # noqa: F821
    exe,
    a.binaries,
    a.datas,
    name="steer_gui",                  # --onedir
    upx=False,
)
