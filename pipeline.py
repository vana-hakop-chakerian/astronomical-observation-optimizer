"""Connects the two parts of the project.

1. Observable window (root finding): observability.observable_intervals finds the
   times when the object is above the minimum altitude.
2. Optimal exposure (integration + optimization): golden-section search maximizes
   J(t_s) over the start times for which the WHOLE exposure fits in the window.
"""
from astronomy import altitude_deg
from airmass import DEFAULT_K, DEFAULT_MIN_ALT
from objective import make_objective
from observability import observable_intervals
from optimization import golden_section_search


def best_exposure(latitude_deg, declination_deg, duration, t_transit=0.0,
                  k=DEFAULT_K, h_min=DEFAULT_MIN_ALT, method="simpson", n=200,
                  tol=1e-6, t_range=(-12.0, 12.0)):
    """Return a dict with the observable window, optimal start time and J.

    Raises ValueError if the object is never observable or the exposure does
    not fit inside any observable window.
    """
    def altitude(t):
        return altitude_deg(t, latitude_deg, declination_deg, t_transit)

    windows = observable_intervals(altitude, h_min, t_range[0], t_range[1])
    windows = [(a, b) for a, b in windows if b - a >= duration]
    if not windows:
        raise ValueError("no observable window is long enough for this exposure")
    a, b = max(windows, key=lambda w: w[1] - w[0])      # longest usable window

    J = make_objective(duration, latitude_deg, declination_deg, t_transit,
                       k, h_min, method, n)
    if b - duration - a < tol:                           # exposure fills the window
        return {"window": (a, b), "t_start": a, "J": J(a)}
    t_opt, J_opt = golden_section_search(J, a, b - duration, tol)
    return {"window": (a, b), "t_start": t_opt, "J": J_opt}




# ---------------------------------------------------------------------------
# Full model: object above h_min AND Sun below -18 deg (astronomical night)
# ---------------------------------------------------------------------------
def _intersect(A, B):
    out = []
    for a0, a1 in A:
        for b0, b1 in B:
            lo, hi = max(a0, b0), min(a1, b1)
            if hi > lo:
                out.append((lo, hi))
    return out


def best_exposure_night(latitude_deg, ra_hours, declination_deg, day_of_year, duration,
                        k=DEFAULT_K, h_min=DEFAULT_MIN_ALT, method="simpson", n=200,
                        tol=1e-6):
    """Best exposure start when the object must be above h_min and the Sun below
    -18 deg for the whole exposure.  Time is in hours from local solar midnight.

    Returns a dict with the chosen window, the start time t_start, the object's
    transit time and J.  If the best unconstrained start (centred on transit) is
    outside the window, the optimum is pinned to the window edge.
    """
    from sun import sun_altitude_deg, object_transit_time

    t_tr = object_transit_time(ra_hours, day_of_year)
    obj = observable_intervals(lambda t: altitude_deg(t, latitude_deg, declination_deg, t_tr),
                               h_min, -18.0, 18.0)
    night = observable_intervals(lambda t: -sun_altitude_deg(t, latitude_deg, day_of_year),
                                 18.0, -18.0, 18.0)
    windows = [(a, b) for a, b in _intersect(_intersect(obj, night), [(-12.0, 12.0)])
               if b - a >= duration]
    if not windows:
        raise ValueError("no night-time observable window is long enough for this exposure")

    J = make_objective(duration, latitude_deg, declination_deg, t_tr, k, h_min, method, n)
    best = None
    for a, b in windows:
        if b - duration - a < tol:
            t_opt, J_opt = a, J(a)
        else:
            t_opt, J_opt = golden_section_search(J, a, b - duration, tol)
        if best is None or J_opt > best["J"]:
            best = {"window": (a, b), "t_start": t_opt, "J": J_opt, "t_transit": t_tr,
                    "centred_on_transit": abs(t_opt + duration / 2 - t_tr) < 1e-3}
    return best


def _clock(t):
    t %= 24
    return f"{int(t):02d}:{int(round((t - int(t)) * 60)) % 60:02d}"


if __name__ == "__main__":
    print("Minimum-altitude window only (Byurakan, T = 2 h, transit at t = 0):")
    for dec in (-20, 0, 20, 40):
        r = best_exposure(40.335, dec, 2.0)
        print(f"  dec {dec:+3d}: window {r['window'][0]:+.3f}..{r['window'][1]:+.3f} h, "
              f"best start {r['t_start']:+.4f} h, J = {r['J']:.6f}")

    print("\nWith astronomical night (15 December, local solar time):")
    for name, ra, dec in (("M31 Andromeda", 0.712, 41.27), ("M42 Orion Nebula", 5.588, -5.39)):
        r = best_exposure_night(40.335, ra, dec, 349, 2.0)
        print(f"  {name}: transit {_clock(r['t_transit'])}, window {_clock(r['window'][0])}-{_clock(r['window'][1])}, "
              f"best start {_clock(r['t_start'])}, J = {r['J']:.4f}, centred on transit: {r['centred_on_transit']}")
