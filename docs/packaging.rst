Windows installer
=================

A test build of STEER for Windows is made in GitHub Actions. It holds the CPU solver, the STEER window and the
command-line tools, so no compiler and no Python are needed. It is not signed.

Install
-------

1. On GitHub, open **Actions**, **Windows installer**, choose the branch ``main``, open the latest run with a
   green tick, and download
   ``steer-windows-installer`` (a GitHub account is needed; the file is kept for 30 days, after
   which a maintainer starts the workflow again).
2. Unzip it and start ``STEER-<version>-test-<commit>-windows-x64.exe``. Windows may warn that the publisher is unknown.
   A managed computer may refuse it.
3. It installs for the current user, in ``%LOCALAPPDATA%\Programs\STEER``, and does not ask for administrator rights.
   It needs 64-bit Windows 10 or later.

The Start menu gets **STEER** (the window, :doc:`case_setup`, which asks for a folder for your projects) and **STEER command
prompt**. A small first case for the command line is copied to ``Documents\STEER\example``. Removing STEER from the
Windows settings removes the programs. Files in ``Documents\STEER`` and your
projects (``STEER projects`` in your user folder, unless you chose another) stay.

Command line
------------

``run.sh`` is a bash script, so on Windows ``--run`` runs a case. In the STEER command prompt:

.. code-block:: bat

   cd example
   make_steer_case hill.yaml --overwrite --run
   make_steer_library build hill_run --heights 10 50
   make_steer_library query hill_run --direction 275 --speed 8 --height 10 --grids out

``--run`` writes the case and runs the steps of ``run.sh`` in order, each with its output in ``log.txt``. It uses
``run.executable``, ``run.ranks``, ``run.mpi_launcher`` and ``run.resume``, so a direction that finished with the same
decks is skipped (``--set run.resume=false`` runs it again). When the case does not give ``run.executable``, the
``steer.exe`` of the package runs, on one rank; it refuses ``run.ranks`` above 1. The exit status is 0 when every step
(with ``terrain.smooth_retries``, its last retry) ended with status 0, 1 when the deck checker found an error, or a warning with ``--strict`` (nothing runs), 2 when the
case was refused, and 3 when a step failed or did not start. Status 0 does not say that the wind is steady: a run that
stopped at ``solver.max_iterations`` or diverged is named in a last line, ``warning: not steady``, except a column run at its limit: only its table is used. With
``terrain.smooth_retries`` a failed run is tried again on smoother ground, as in ``run.sh`` (:doc:`case_setup`). The option
works on every system.

``make_steer_case``, ``make_steer_library``, ``check_steer_inputs``,
``fetch_terrain`` and ``steer`` take the same arguments as the scripts they are made from.

Limits
------

- One core per run: this build has no MPI. It has no GPU build either.
- GeoTIFF terrain goes through the built-in reader (uncompressed or LZW strips). A LANDFIRE GeoTIFF and the forecast
  commands need packages that are left out; a FARSITE ``.lcp`` file works.
- ``steer_plot.py`` (the window draws its plots with it), ``make_forecast_runs.py``, ``make_station_run.py``, ``make_hrrr_case.py`` and ``make_hrrr_hours.py`` are not in the package as commands.
- It has not been tried on a managed laptop, on Windows on Arm or without a network.

How it is built
---------------

``.github/workflows/windows-installer.yml`` runs by hand, and on a pull request or a merge that changes
``packaging/`` or the packed Python tools. It has two jobs:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Job
     - What it does
   * - Build the installer
     - Builds ``steer.exe`` with MSVC, with FFTW and the C runtime linked in, and checks that it needs only Windows' own
       libraries. Runs
       ``test_steer_package`` and the tests of ``test_steer_window`` that need no window. The others start a stand-in for
       steer that Windows cannot run. Packs the window and the tools with PyInstaller
       (``tools/steer_gui.spec``), adds the licence texts (``packaging/windows/collect_licenses.py``) and makes the
       installer with Inno Setup (``packaging/windows/steer.iss``).
   * - Install and run on a new machine
     - Runs ``packaging/windows/test_installer.ps1`` on another machine, with only Windows' own folders on ``PATH``:
       installs, runs the example from the command line, compares the wind of both
       directions with a macOS build (0.02 m/s and 0.1 degrees at the centre, 0.05 m/s behind the hill) and the inflow
       profile with the log law (2 % at 10 m, 0.5 % at 50 m). Then the window opens a project over the same hill, runs it and draws the
       map and a slice (``steer_gui.exe --run-and-close``); the wind of that run is not compared with numbers. The package is then removed. The installer is offered
       for download only when this passes. Pictures of the window are kept with the run.

The machines are Windows Server, and their user is an administrator. The test checks that the package is listed for the
user only.

Licences
--------

STEER is under the BSD 3-Clause licence. ``steer.exe`` holds `FFTW <https://www.fftw.org>`_ (GNU GPL, version 2 or later),
so this binary is passed on under the GNU GPL. The window uses `Qt for Python <https://doc.qt.io/qtforpython-6/>`_ (GNU
LGPL, version 3) and `matplotlib <https://matplotlib.org>`_. The package lists all of its parts in ``THIRD_PARTY.txt`` and holds their licence texts. We thank their
authors.
