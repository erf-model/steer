"""Copy the licence texts of what the Windows package holds into one folder, and write VERSION.txt.

    python packaging/windows/collect_licenses.py OUT_DIR --fftw COPYRIGHT_FILE --fftw-version V --version V --commit SHA

OUT_DIR gets LICENSE.txt, DISCLAIMER.txt, THIRD_PARTY.txt, VERSION.txt and licenses/. It stops when a package has no
licence text, so a package is not passed on without one. PySide6 and shiboken6 carry none in their wheels; theirs
(LGPL 3, which refers to GPL 3) are in packaging/windows/licenses/.
"""
import argparse
import glob
import importlib.metadata
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
WITH_TEXT = ("numpy", "PyYAML", "matplotlib", "contourpy", "cycler", "fonttools", "kiwisolver", "packaging", "pillow",
             "pyparsing", "python-dateutil", "six", "pyinstaller")
WITHOUT_TEXT = ("PySide6_Essentials", "shiboken6")
WORDS = ("licen", "copying", "notice")


def license_files(name):
    """[(text file of the installed package, its path in the package)] that look like licence texts."""
    dist = importlib.metadata.distribution(name)
    return [(str(dist.locate_file(f)), str(f)) for f in dist.files or ()
            if any(w in os.path.basename(str(f)).lower() for w in WORDS) and not str(f).lower().endswith((".py", ".pyc"))]


def python_license():
    """The licence text of the running Python (LICENSE.txt beside python.exe on Windows)."""
    for folder in (sys.base_prefix, os.path.dirname(os.__file__)):
        for path in sorted(glob.glob(os.path.join(folder, "LICENSE*"))):
            return path
    return None


def collect(out, fftw, fftw_version, version, commit):
    folder = os.path.join(out, "licenses")
    os.makedirs(folder, exist_ok=True)
    texts = [(fftw, "FFTW.txt"), (os.path.join(ROOT, "external", "amrex", "LICENSE"), "AMReX.txt"),
             (os.path.join(ROOT, "extern_erf", "LICENSE.md"), "ERF.txt"),
             (python_license(), "Python.txt")]
    texts += [(path, os.path.basename(path)) for path in sorted(glob.glob(os.path.join(HERE, "licenses", "*.txt")))]
    lines = ["STEER %s, test build" % version, "commit %s" % commit, "FFTW %s" % fftw_version,
             "Python %s" % sys.version.split()[0]]
    for name in WITH_TEXT:
        found = license_files(name)
        if not found:
            raise SystemExit("collect_licenses.py: %s: no licence text in the installed package" % name)
        texts += [(path, "%s-%s" % (name, rel.replace("\\", "/").split("/", 1)[-1].replace("/", "-")))
                  for path, rel in found]
    for path, name in texts:
        if path is None or not os.path.isfile(path) or os.path.getsize(path) == 0:
            raise SystemExit("collect_licenses.py: %s: no licence text (%s)" % (name, path))
        shutil.copyfile(path, os.path.join(folder, name))
    lines += ["%s %s" % (name, importlib.metadata.version(name)) for name in WITH_TEXT + WITHOUT_TEXT]
    for source, name in (("LICENSE", "LICENSE.txt"), ("DISCLAIMER.md", "DISCLAIMER.txt")):
        with open(os.path.join(ROOT, source), encoding="utf-8") as handle:
            text = handle.read()
        # a byte-order mark: Inno Setup reads a file without one in the system's code page
        with open(os.path.join(out, name), "w", encoding="utf-8-sig", newline="\n") as handle:
            handle.write(text)
    shutil.copyfile(os.path.join(HERE, "THIRD_PARTY.txt"), os.path.join(out, "THIRD_PARTY.txt"))
    with open(os.path.join(out, "VERSION.txt"), "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("out")
    parser.add_argument("--fftw", required=True, help="FFTW's licence text (vcpkg: share/fftw3/copyright)")
    for name in ("--fftw-version", "--version", "--commit"):
        parser.add_argument(name, required=True)
    a = parser.parse_args(argv)
    collect(a.out, a.fftw, a.fftw_version, a.version, a.commit)
    return 0


if __name__ == "__main__":
    sys.exit(main())
