"""A number with a unit: ``20 ft``, ``15 mph``, ``12kts``. Heights and speeds are metres and m/s everywhere in the tools;
a unit written after a number is converted where the number is read, so nothing after the reader sees another unit.

    value(text, "m")         a length: m or ft
    value(text, "m/s")       a speed: m/s (or mps), mph, km/h (or kph), kts
    length(text), speed(text)   the same as argparse types
    joined(text)             the text with no space between a number and its unit

The case description takes them in every key whose unit is m or m/s (schema.py), the command lines in their height
and speed options.
"""
import argparse
import re

FOOT = 0.3048                                         # m, international
UNITS = {"m": {"m": 1.0, "ft": FOOT},
         "m/s": {"m/s": 1.0, "mps": 1.0, "mph": 1609.344 / 3600.0, "km/h": 1.0 / 3.6, "kph": 1.0 / 3.6,
                 "kts": 1852.0 / 3600.0}}
_NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
_QUANTITY = re.compile(r"(%s)\s*([A-Za-z][A-Za-z/]*)" % _NUMBER)
_SPACED = re.compile(r"(\d\.?)[ \t]+(%s)(?![\w/])" % "|".join(sorted((re.escape(u) for k in UNITS.values() for u in k),
                                                               key=len, reverse=True)))


def choices(kind):
    """The units of a kind ('m' or 'm/s'), in words."""
    return ", ".join(UNITS[kind])


def value(text, kind):
    """The number of ``text`` in m or m/s (``kind``), or None when it is not a number with a unit of that kind."""
    match = _QUANTITY.fullmatch(text.strip())
    if match is None or match.group(2) not in UNITS[kind]:
        return None
    return float(match.group(1)) * UNITS[kind][match.group(2)]


def joined(text):
    """``text`` with '20 ft' as '20ft', so that a list may be split at its spaces."""
    return _SPACED.sub(r"\1\2", text)


def _option(text, kind):
    try:
        return float(text)
    except ValueError:
        pass
    x = value(text, kind)
    if x is None:
        raise argparse.ArgumentTypeError("%r is not a number, or a number and one of %s" % (text, choices(kind)))
    return x


def length(text):
    """An option in m: '10', '10m' or '20ft'."""
    return _option(text, "m")


def speed(text):
    """An option in m/s: '8', '15mph', '29km/h' or '12kts'."""
    return _option(text, "m/s")
