import os, sys
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from pipeline import best_exposure


@pytest.mark.parametrize("dec", [-20, 0, 20, 40])
def test_best_start_is_centred_on_transit(dec):
    r = best_exposure(40.335, dec, 2.0)
    assert r["t_start"] == pytest.approx(-1.0, abs=1e-3)
    a, b = r["window"]
    assert a <= r["t_start"] and r["t_start"] + 2.0 <= b + 1e-9


def test_window_matches_analytic_crossing():
    # cos H = (sin h_min - sin(phi) sin(delta)) / (cos(phi) cos(delta)),  t = H / 15
    import math
    phi, d = math.radians(40.335), math.radians(-20.0)
    c = (math.sin(math.radians(10)) - math.sin(phi) * math.sin(d)) / (math.cos(phi) * math.cos(d))
    half = math.degrees(math.acos(c)) / 15.0
    r = best_exposure(40.335, -20.0, 2.0)
    assert r["window"][0] == pytest.approx(-half, abs=1e-5)
    assert r["window"][1] == pytest.approx(half, abs=1e-5)


def test_exposure_longer_than_window_raises():
    with pytest.raises(ValueError):
        best_exposure(40.335, -20.0, 8.0)


def test_never_observable_raises():
    with pytest.raises(ValueError):
        best_exposure(40.335, -70.0, 1.0)


def test_agrees_with_fixed_interval_search():
    from experiment import optimize
    r = best_exposure(40.335, 20.0, 2.0)
    t, J, _ = optimize(20.0, 2.0, "simpson")
    assert r["t_start"] == pytest.approx(t, abs=1e-4)
    assert r["J"] == pytest.approx(J, abs=1e-6)


# ---------- with astronomical night
def test_night_pipeline_centred_when_transit_inside_window():
    from pipeline import best_exposure_night
    r = best_exposure_night(40.335, 5.588, -5.39, 349, 2.0)      # M42, transit near midnight
    assert r["centred_on_transit"]
    assert r["t_start"] == pytest.approx(r["t_transit"] - 1.0, abs=1e-3)


def test_night_pipeline_pinned_to_window_edge_when_clipped():
    from pipeline import best_exposure_night
    r = best_exposure_night(40.335, 0.712, 41.27, 349, 2.0)      # M31, transit before night starts
    assert not r["centred_on_transit"]
    assert r["t_start"] == pytest.approx(r["window"][0], abs=1e-6)
    # the pinned start is better than any later start inside the window
    from objective import make_objective
    J = make_objective(2.0, 40.335, 41.27, r["t_transit"])
    assert r["J"] >= J(r["t_start"] + 0.5)


def test_night_pipeline_too_long_exposure_raises():
    from pipeline import best_exposure_night
    with pytest.raises(ValueError):
        best_exposure_night(40.335, 5.588, -5.39, 349, 15.0)
