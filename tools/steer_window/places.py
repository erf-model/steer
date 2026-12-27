"""Looking up a place by name (no Qt): OpenStreetMap's Nominatim, asked once per search the user makes.

Its usage policy (https://operations.osmfoundation.org/policies/nominatim/) asks for at most one request a second, a
name for the program and the attribution below, and refuses autocompletion: the window asks when the user presses Find or
Return, never while they type. Only the text of the search is sent.
"""
import http.client
import json
import re
import threading
import time
import urllib.error
import urllib.parse
import urllib.request

from . import settings

URL = "https://nominatim.openstreetmap.org/search?"
AGENT = "STEER-case-window/1.0"
ATTRIBUTION = "Place names © OpenStreetMap contributors"
LIMIT = 5
TIMEOUT = 20
SPACING = 1.0               # s between two searches
MAX_TEXT = 200
_lock = threading.Lock()
_last = [None]


class LookupFailed(Exception):
    """The search gave no answer; the text says why."""


def _opener(request, timeout):
    return urllib.request.urlopen(request, timeout=timeout)


def find(name, opener=None, wait=time.sleep, clock=time.monotonic):
    """[(display name, lat, lon)] of a name, the best match first; empty when nothing matches."""
    name = re.sub(r"\s+", " ", name).strip()
    if not name:
        raise LookupFailed("Type a place, or a latitude and a longitude.")
    if len(name) > MAX_TEXT:
        raise LookupFailed("The name of the place is too long.")
    query = urllib.parse.urlencode({"q": name, "format": "jsonv2", "limit": LIMIT, "accept-language": "en"})
    request = urllib.request.Request(URL + query, headers={"User-Agent": AGENT})
    with _lock:
        if _last[0] is not None:
            left = min(SPACING, SPACING - (clock() - _last[0]))
            if left > 0.0:
                wait(left)
        try:
            response = (opener or _opener)(request, TIMEOUT)
            try:
                data = response.read()
            finally:
                response.close()
        except (urllib.error.URLError, http.client.HTTPException, OSError):
            raise LookupFailed("The place search did not answer. Check the internet connection, or type a latitude and "
                               "a longitude.") from None
        finally:
            _last[0] = clock()
    out = []
    try:
        for row in json.loads(data.decode("utf-8")):
            lat, lon = settings.number(row["lat"]), settings.number(row["lon"])
            if lat is None or lon is None or settings.check_point(lat, lon).error:
                continue
            out.append((short_name(str(row["display_name"])), round(lat, 5), round(lon, 5)))
    except (ValueError, KeyError, TypeError):
        raise LookupFailed("The place search sent an answer that cannot be read. Type a latitude and a longitude.") from None
    return out


def short_name(name):
    """A display name without the postcode, at most its first two and last two parts."""
    parts = [p.strip() for p in name.split(",") if p.strip() and not re.fullmatch(r"[\d -]+", p.strip())]
    if len(parts) > 4:
        parts = parts[:2] + parts[-2:]
    return ", ".join(parts)
