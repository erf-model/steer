"""The stations of a fit as a KML file for Google Earth (fit --station-kml), written with the standard library.

    write(path, stations, result, geo, units, title)     one placemark per station, [path]
    read(path)                                           [dict name, lon, lat, and the placemark's data]

A placemark stands on the ground at the station and holds, as its description and as KML data: the height of the
measurement (m above the ground, or the vegetation), the measured speed and the direction it comes from, and the library's from the fit.
Speeds are in the units of the station file, directions in degrees clockwise from true north (the fit's are from grid
north; the angle between the two is added at each station). A calm has no direction. A station left out of the fit is
not in the file.
"""
import math

from steer_case import geo as utm

from .index import LibraryError
from .kmz import UNIT_TEXT, _esc

NAMESPACE = "http://www.opengis.net/kml/2.2"


def check(geo):
    """Refuses a case that does not stand on the map."""
    if geo.zone is None:
        raise LibraryError("--station-kml: a KML is in longitude and latitude, known only for a case whose centre is "
                           "given as domain.center_lat_lon")


def _wind(u, v, factor, gamma):
    """(speed in the units, direction text from true north) of a wind along the grid's axes (m/s)."""
    speed = math.hypot(u, v)
    if speed == 0.0:
        return speed, ""
    tenth = round(math.degrees(math.atan2(-u, -v)) + gamma, 1) % 360.0
    return speed * factor, "%.1f" % tenth


def write(path, stations, result, geo, units, title="", above="ground"):
    """stations: [stations.Station]; result: the stations.Fit to them; units: one of stations.UNITS;
    above: what the heights are above."""
    from .stations import UNITS
    check(geo)
    factor, unit = 1.0 / UNITS[units], UNIT_TEXT[units]
    out = ['<?xml version="1.0" encoding="UTF-8"?>\n<kml xmlns="%s">\n<Document>\n<name>%s</name>\n'
           % (NAMESPACE, _esc(title or "Stations"))]
    for s, u, v in zip(stations, result.u, result.v):
        east, north = s.x + geo.origin[0], s.y + geo.origin[1]
        lat, lon = (float(a) for a in utm.utm_to_latlon(east, north, geo.zone, geo.south))
        gamma = float(utm.grid_convergence(lat, lon, geo.zone))
        measured, came_from = _wind(s.u, s.v, factor, gamma)
        fitted, fitted_from = _wind(u, v, factor, gamma)

        def words(speed, direction):
            return "%.1f %s%s" % (speed, unit, " from %s degrees" % direction if direction else ", calm")
        out.append("<Placemark><name>%s</name><description>%s</description><ExtendedData>"
                   % (_esc(s.name), _esc("%g m above the %s\nmeasured: %s\nSTEER, fitted: %s\n(directions from true north)"
                                         % (s.height, above, words(measured, came_from), words(fitted, fitted_from)))))
        for name, value in (("height_m", "%g" % s.height), ("units", unit), ("speed", "%.3f" % measured),
                            ("direction", came_from), ("fit_speed", "%.3f" % fitted), ("fit_direction", fitted_from)):
            out.append('<Data name="%s"><value>%s</value></Data>' % (name, value))
        out.append("</ExtendedData><Point><altitudeMode>clampToGround</altitudeMode><coordinates>%.7f,%.7f,0</coordinates>"
                   "</Point></Placemark>\n" % (lon, lat))
    out.append("</Document>\n</kml>\n")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("".join(out))
    return [path]


def read(path):
    """The placemarks of a file of write(), as dicts of text with lon and lat as numbers."""
    import xml.etree.ElementTree as ET
    ns = "{%s}" % NAMESPACE
    out = []
    for mark in ET.parse(path).getroot().iter(ns + "Placemark"):
        got = {d.get("name"): d.find(ns + "value").text or "" for d in mark.iter(ns + "Data")}
        lon, lat = mark.find(ns + "Point").find(ns + "coordinates").text.split(",")[:2]
        out.append(dict(got, name=mark.find(ns + "name").text, lon=float(lon), lat=float(lat)))
    return out
