"""Reader for Tests/inputs_reference, the list of every STEER input.

The file is generated from docs/inputs.rst (tools/input_reference.py --write)
and the CTest input_reference_current keeps it equal to the keys read in
Source/, so it is the authority for which keys exist and what their defaults
are. Its layout:

    # ====...
    # mesh                      <- section banner: the namespace
    # ====...
    #
    # mesh.n_cell =    # required
    #     Three integers >= 1: cells in x, y and z.
    #
    # bc.inflow_ustar = 0.4    # m/s
    #     ...

A key of each nest is listed once, as nest.<name>.lo (template).
Several key lines may share one indented text block. A note of ``required``
means the key has no default; ``none`` (or a dash) that it is off or empty
unless given.
"""
import os
import re
import sys

_KEY = re.compile(r"^# ([A-Za-z_][A-Za-z0-9_]*\.(?:<name>\.)?[A-Za-z0-9_]+) =(.*)$")
_BANNER = re.compile(r"^# =+$")


class RefKey:
    """One key of the reference."""

    def __init__(self, key, default, note, section, line):
        self.key = key
        self.default = default      # the text after '=', before the note ('' when there is none)
        self.note = note            # the text after the '#' of the key line
        self.section = section
        self.line = line
        self.text = ""              # the indented block below the key line(s)

    @property
    def namespace(self):
        return self.key.split(".", 1)[0]

    @property
    def required(self):
        return self.note.startswith("required")

    def __repr__(self):
        return "RefKey(%s = %s)" % (self.key, self.default)


class Reference:
    """Every key of Tests/inputs_reference."""

    def __init__(self, path=""):
        self.path = path
        self.keys = {}
        self.sections = []

    def has(self, key):
        return template(key) in self.keys

    def default(self, key):
        """The default as a list of tokens ([] when the key has none or is unknown)."""
        ref = self.keys.get(template(key))
        return ref.default.split() if ref is not None else []

    def namespace_keys(self, namespace):
        return [k for k in self.keys if k.startswith(namespace + ".")]

    def text(self, key):
        key = template(key)
        return self.keys[key].text if key in self.keys else ""


def template(key):
    """The reference's name of a key: nest.<name>.lo for nest.hill.lo (a key of each nest); others unchanged."""
    parts = key.split(".")
    if len(parts) == 3 and parts[0] == "nest":
        return "nest.<name>." + parts[2]
    return key


def default_reference_path():
    """Tests/inputs_reference of the repository, or the copy a frozen build carries (tools/steer_gui.spec)."""
    bundle = getattr(sys, "_MEIPASS", None) if getattr(sys, "frozen", False) else None
    if bundle is not None:
        return os.path.join(bundle, "Tests", "inputs_reference")
    here = os.path.dirname(os.path.abspath(__file__))
    return os.path.normpath(os.path.join(here, "..", "..", "Tests", "inputs_reference"))


def parse_reference_text(text, path=""):
    ref = Reference(path)
    lines = text.splitlines()
    section = ""
    group = []      # the key lines waiting for their text block
    block = []
    i = 0

    def close():
        body = " ".join(s.strip() for s in block).strip()
        for k in group:
            k.text = body
        del group[:]
        del block[:]

    while i < len(lines):
        line = lines[i]
        if _BANNER.match(line) and i + 2 < len(lines) and _BANNER.match(lines[i + 2]):
            close()
            section = lines[i + 1][2:].strip()
            ref.sections.append(section)
            i += 3
            continue
        m = _KEY.match(line)
        if m:
            if block:
                close()
            rest = m.group(2)
            default, _, note = rest.partition("#")
            k = RefKey(m.group(1), default.strip(), note.strip(), section, i + 1)
            ref.keys[k.key] = k
            group.append(k)
        elif line.startswith("#     ") and group:
            block.append(line[1:])
        elif group and block:
            close()
        i += 1
    close()
    return ref


_CACHE = {}


def load_reference(path=None):
    """The reference at `path` (default: Tests/inputs_reference of this repository), read once per path."""
    path = os.path.abspath(path or default_reference_path())
    if path not in _CACHE:
        with open(path, "r", encoding="utf-8") as fh:
            _CACHE[path] = parse_reference_text(fh.read(), path)
    return _CACHE[path]
