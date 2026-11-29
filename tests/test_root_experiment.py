import math
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import root_experiment as rx
from astronomy import altitude_deg
from observability import find_boundary_crossings
from sun import sun_declination_deg, sun_altitude_deg, object_transit_time, sun_ra_hours


# ---------- exact values and crossings
def test_exact_crossing_has_altitude_equal_to_h_min():
    t = rx.exact_crossing(-20.0)
    assert altitude_deg(t, rx.LAT, -20.0) == pytest.approx(rx.H_MIN, abs=1e-9)


def test_exact_crossing_none_when_never_crosses():
    assert rx.exact_crossing(60.0) is None      # always above 10 deg
    assert rx.exact_crossing(-70.0) is None     # never above 10 deg


@pytest.mark.parametrize("dec", [-30, -20, -10, 0, 20, 40])
def test_bisection_crossings_match_analytic(dec):
    c = find_boundary_crossings(lambda t: altitude_deg(t, rx.LAT, dec), rx.H_MIN, -12, 12)
    e = rx.exact_crossing(dec)
    assert c[0] == pytest.approx(-e, abs=1e-6)
    assert c[1] == pytest.approx(e, abs=1e-6)


def test_altitude_rate_matches_finite_difference():
    t, h = 2.0, 1e-6
    fd = (altitude_deg(t + h, rx.LAT, -20.0) - altitude_deg(t - h, rx.LAT, -20.0)) / (2 * h)
    assert rx.altitude_rate(t, -20.0) == pytest.approx(fd, abs=1e-5)


# ---------- the three root finders on the real problem
@pytest.mark.parametrize("method", ["bisection", "newton", "secant"])
def test_all_methods_find_the_crossing(method):
    root, it, ev, xs = rx.run(method, -20.0, 1e-10)
    assert root == pytest.approx(rx.exact_crossing(-20.0), abs=1e-8)
    assert ev == len(xs) and it > 0


def test_newton_and_secant_need_fewer_iterations_than_bisection():
    its = {m: rx.run(m, -20.0, 1e-10)[1] for m in ("bisection", "newton", "secant")}
    assert its["newton"] < its["secant"] < its["bisection"]


def test_newton_order_is_about_two():
    ex = rx.exact_crossing(-20.0)
    errs = [abs(x - ex) for x in rx.run("newton", -20.0, 1e-12)[3]]
    assert rx.estimate_order(errs)[-1] == pytest.approx(2.0, abs=0.2)


def test_secant_order_is_about_golden_ratio():
    ex = rx.exact_crossing(-20.0)
    errs = [abs(x - ex) for x in rx.run("secant", -20.0, 1e-12)[3]]
    assert rx.estimate_order(errs)[-1] == pytest.approx(1.618, abs=0.15)


def test_bisection_halves_the_bracket_each_step():
    # iterations needed for tolerance tol on [0, 12]:  about log2(6 / tol)
    it = rx.run("bisection", -20.0, 1e-6)[1]
    assert it == pytest.approx(math.log2(6 / 1e-6), abs=2)


def test_newton_fails_at_transit_where_derivative_is_zero():
    with pytest.raises(ValueError):
        rx.run("newton", -20.0, 1e-10, start=0.0)


# ---------- sun model and windows
def test_sun_declination_at_solstices():
    assert sun_declination_deg(355) == pytest.approx(-23.44, abs=0.05)   # ~21 Dec
    assert sun_declination_deg(172) == pytest.approx(23.44, abs=0.05)    # ~21 Jun


def test_sun_noon_altitude():
    # altitude at solar noon = 90 - |lat - dec|
    day = 349
    expected = 90 - abs(rx.LAT - sun_declination_deg(day))
    assert sun_altitude_deg(12.0, rx.LAT, day) == pytest.approx(expected, abs=1e-6)


def test_object_with_sun_ra_transits_at_noon():
    day = 100
    assert object_transit_time(sun_ra_hours(day), day) == pytest.approx(-12.0, abs=1e-9) \
        or object_transit_time(sun_ra_hours(day), day) == pytest.approx(12.0, abs=1e-9)


def test_intersect():
    assert rx.intersect([(0, 5), (8, 10)], [(3, 9)]) == [(3, 5), (8, 9)]
    assert rx.intersect([(0, 1)], [(2, 3)]) == []


def test_orion_window_is_inside_night_and_above_10_degrees():
    ra, dec = rx.TARGETS["M42 Orion Nebula"]
    t_tr, obj, night, comb = rx.windows_for(ra, dec)
    assert comb
    for a, b in comb:
        mid = (a + b) / 2
        assert altitude_deg(mid, rx.LAT, dec, t_tr) >= rx.H_MIN
        assert sun_altitude_deg(mid, rx.LAT, rx.DAY_OF_YEAR) < -18.0
