"""UTC to local time: --utc-offset (one number for the whole forecast) or --time-zone (a region's clock, which changes
between summer and winter time on its own day).

    zone = zone_of(utc_offset, name)     a tzinfo; refuses none, both, and a name that is not known
    local(when, zone)                    a UTC time (naive datetime) on that clock (naive)
    text(zone)                           'UTC-7 h' or 'America/Denver time'
    check(times, zone)                   refuses times between which the clock changes

When the clock goes back an hour comes twice, and when it goes forward one is left out. A file with local times only
(.atm, a schedule) shows neither, and the time between two of its lines is then wrong by an hour, so check() refuses
it; one offset over the whole forecast avoids it.
"""
import datetime

from .index import LibraryError

TIME = "%Y-%m-%dT%H:%M"


def zone_of(utc_offset, name):
    if (utc_offset is None) == (name is None):
        raise LibraryError("--utc-offset, --time-zone: give one of the two, for the local times")
    if name is None:
        if not (-12.0 <= utc_offset <= 14.0 and (4.0 * utc_offset).is_integer()):
            raise LibraryError("--utc-offset: %g; hours from -12 to 14, in quarters" % utc_offset)
        return datetime.timezone(datetime.timedelta(hours=utc_offset))
    try:
        import zoneinfo
    except ImportError:
        raise LibraryError("--time-zone: needs Python 3.9 or later; give --utc-offset")
    try:
        return zoneinfo.ZoneInfo(name)
    except (KeyError, ValueError, OSError):
        hint = "a name as America/Denver"
        if not zoneinfo.available_timezones():
            hint = "this computer has no table of time zones (python -m pip install tzdata adds one)"
        raise LibraryError("--time-zone: %r is not known; %s, or give --utc-offset" % (name, hint))


def local(when, zone):
    return when.replace(tzinfo=datetime.timezone.utc).astimezone(zone).replace(tzinfo=None)


def text(zone):
    if isinstance(zone, datetime.timezone):
        return "UTC%+g h" % (zone.utcoffset(None).total_seconds() / 3600.0)
    return "%s time" % zone.key


def check(times, zone):
    def ahead(when):
        return (local(when, zone) - when).total_seconds() / 3600.0
    for when in times:
        first, shift = ahead(times[0]), ahead(when)
        if shift != first:
            raise LibraryError("--time-zone %s: the clock goes %s during these hours (before %s), and a file of local times "
                               "does not show it; give one clock for all of them, --utc-offset %g or %g"
                               % (zone, "forward" if shift > first else "back", local(when, zone).strftime(TIME), first, shift))
