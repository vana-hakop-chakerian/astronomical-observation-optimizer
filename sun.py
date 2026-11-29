"""Simple Sun-position model (shared by both parts of the project).

Time axis: hours from LOCAL SOLAR MIDNIGHT (t = 0), so the Sun transits at t = 12.
Approximations (accurate to a few minutes, enough for this project):
  * solar declination:  -23.44 deg * cos(360/365 * (N + 10))
  * solar right ascension: (N - 80) * 24 / 365.25 hours  (0 h at the March equinox)
  * the equation of time is neglected.
"""
import math

from astronomy import altitude_deg

SUN_TRANSIT_T = 12.0


def sun_declination_deg(day_of_year):
    return -23.44 * math.cos(math.radians(360.0 / 365.0 * (day_of_year + 10)))


def sun_ra_hours(day_of_year):
    return ((day_of_year - 80) * 24.0 / 365.25) % 24.0


def sun_altitude_deg(t, latitude_deg, day_of_year):
    """Altitude of the Sun at t hours from local solar midnight."""
    return altitude_deg(t, latitude_deg, sun_declination_deg(day_of_year), SUN_TRANSIT_T)


def object_transit_time(ra_hours, day_of_year):
    """Time of the object's meridian transit, in hours from local solar midnight,
    wrapped into [-12, 12).  Transit happens when LST = RA, i.e. (RA - RA_sun)
    hours after solar noon."""
    t = 12.0 + (ra_hours - sun_ra_hours(day_of_year))
    return (t + 12.0) % 24.0 - 12.0
