"""Week 3 (root finding part): convergence comparison, boundary crossing times,
observable intervals.

Run:  python root_experiment.py       (matplotlib needed for the plots)
Outputs go to results/ (files starting with root_).
"""
import csv
import math
import os

from astronomy import altitude_deg
from observability import find_boundary_crossings, observable_intervals
from root_finding import bisection, newton, secant
from sun import sun_altitude_deg, object_transit_time

OUT = "results"
LAT = 40.335        # Byurakan Observatory (deg N)
H_MIN = 10.0        # minimum altitude (deg)
NIGHT = 18.0        # astronomical night: Sun below -18 deg
DAY_OF_YEAR = 349   # 15 December  (change to the date the team agreed on)
TARGETS = {         # name: (right ascension in hours, declination in degrees)
    "M31 Andromeda Galaxy": (0.712, 41.27),
    "M42 Orion Nebula": (5.588, -5.39),
}
W = 15.0            # Earth rotation, degrees per hour


def write_csv(name, header, rows):
    with open(os.path.join(OUT, name), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


# ---------------------------------------------------------------- exact values
def exact_crossing(dec, lat=LAT, h_min=H_MIN):
    """Analytic positive crossing time (hours after transit), or None.
    cos H = (sin h_min - sin(lat) sin(dec)) / (cos(lat) cos(dec))"""
    p, d = math.radians(lat), math.radians(dec)
    c = (math.sin(math.radians(h_min)) - math.sin(p) * math.sin(d)) / (math.cos(p) * math.cos(d))
    if abs(c) > 1:
        return None
    return math.degrees(math.acos(c)) / W


def altitude_rate(t, dec, lat=LAT):
    """dh/dt in degrees per hour (derivative needed by Newton's method)."""
    p, d = math.radians(lat), math.radians(dec)
    H = math.radians(W * t)
    s = math.sin(p) * math.sin(d) + math.cos(p) * math.cos(d) * math.cos(H)
    cos_h = math.sqrt(max(1e-300, 1 - s * s))
    ds = -math.cos(p) * math.cos(d) * math.sin(H) * math.radians(W)
    return math.degrees(ds / cos_h)


# ---------------------------------------------------------------- run a method
def run(method, dec, tol, start=None):
    """Run one root finder on g(t) = altitude(t) - h_min. Returns
    (root, iterations, evaluations, iterates)."""
    xs = []

    def g(t):
        xs.append(t)
        return altitude_deg(t, LAT, dec) - H_MIN

    def dg(t):
        return altitude_rate(t, dec)

    if method == "bisection":
        a, b = start or (0.0, 12.0)
        root, it = bisection(g, a, b, tol=tol)
    elif method == "newton":
        root, it = newton(g, dg, start if start is not None else 3.0, tol=tol)
    else:
        x0, x1 = start or (2.0, 3.0)
        root, it = secant(g, x0, x1, tol=tol)
    return root, it, len(xs), xs


def estimate_order(errors):
    """Order p from consecutive errors: ln(e2/e1) / ln(e1/e0)."""
    e = [x for x in errors if 1e-13 < x < 1]
    ps = [math.log(e[i + 1] / e[i]) / math.log(e[i] / e[i - 1])
          for i in range(1, len(e) - 1) if e[i] != e[i - 1]]
    return ps


# ---------------------------------------------------------------- intervals
def intersect(A, B):
    out = []
    for a0, a1 in A:
        for b0, b1 in B:
            lo, hi = max(a0, b0), min(a1, b1)
            if hi > lo:
                out.append((lo, hi))
    return out


def windows_for(ra, dec, day=DAY_OF_YEAR, lat=LAT):
    t_tr = object_transit_time(ra, day)
    # search a 36 h range so a window is not cut at the edge, then clip to [-12, 12]
    obj = observable_intervals(lambda t: altitude_deg(t, lat, dec, t_tr), H_MIN, -18, 18)
    night = observable_intervals(lambda t: -sun_altitude_deg(t, lat, day), NIGHT, -18, 18)
    clip = [(-12.0, 12.0)]
    obj, night = intersect(obj, clip), intersect(night, clip)
    return t_tr, obj, night, intersect(obj, night)


def clock(t):
    """Hours from solar midnight -> 'HH:MM' local solar time."""
    t %= 24
    return f"{int(t):02d}:{int(round((t - int(t)) * 60)) % 60:02d}"


def main():
    os.makedirs(OUT, exist_ok=True)
    DEC = -20.0     # test object for the convergence study
    ex = exact_crossing(DEC)
    print(f"Exact crossing time (dec={DEC}, h_min={H_MIN}): {ex:.12f} h after transit")

    # ---- 1. convergence vs tolerance
    rows = []
    for tol in (1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12):
        for m in ("bisection", "newton", "secant"):
            root, it, ev, _ = run(m, DEC, tol)
            rows.append((m, tol, it, ev, abs(root - ex)))
    write_csv("root_convergence.csv", ["method", "tol", "iterations", "function_evals", "abs_error"], rows)
    print("\nmethod       tol     iters  evals   abs error")
    for r in rows:
        print(f"{r[0]:10s} {r[1]:8.0e} {r[2]:6d} {r[3]:6d}   {r[4]:.2e}")

    # ---- 2. error history and order
    hist, orders = {}, []
    for m in ("bisection", "newton", "secant"):
        _, _, _, xs = run(m, DEC, 1e-12)
        errs = [abs(x - ex) for x in xs]
        hist[m] = errs
        if m == "bisection":
            pts = [(k, math.log(e)) for k, e in enumerate(errs) if e > 1e-13]
            mk = sum(k for k, _ in pts) / len(pts)
            my = sum(y for _, y in pts) / len(pts)
            slope = sum((k - mk) * (y - my) for k, y in pts) / sum((k - mk) ** 2 for k, _ in pts)
            rate = math.exp(slope)
            orders.append((m, "linear", round(rate, 3)))
            print(f"\nbisection: linear convergence, error shrinks by a factor {rate:.2f} per iteration (theory: 0.5)")
        else:
            ps = estimate_order(errs)
            p = ps[-1] if ps else float("nan")
            orders.append((m, p, ""))
            print(f"{m}: estimated order p = {p:.2f}  (theory: {'2' if m=='newton' else '1.618'})")
    write_csv("root_orders.csv", ["method", "order_or_type", "error_factor_per_iteration"], orders)

    # ---- 3. sensitivity to the starting point
    sens = []
    for x0 in (0.0, 1.0, 2.0, 3.0, 5.0, 7.0, 9.0, 11.0):
        for m, start in (("newton", x0), ("secant", (x0, x0 + 0.5))):
            try:
                root, it, ev, _ = run(m, DEC, 1e-10, start)
                status = ("correct root" if abs(root - ex) < 1e-6 else
                          "diverged (root far away)" if abs(root) > 24 else f"other valid crossing ({root:.3f})")
                sens.append((m, x0, status, it))
            except (ValueError, RuntimeError) as e:
                sens.append((m, x0, "FAILED: " + str(e)[:40], ""))
    write_csv("root_start_sensitivity.csv", ["method", "start", "result", "iterations"], sens)
    print("\nstart-point sensitivity:")
    for r in sens:
        print(f"  {r[0]:7s} start {r[1]:5.1f}: {r[2]} {r[3]}")

    # ---- 4. boundary crossing times
    cross = []
    for dec in (-30, -20, -10, 0, 20, 40, 60, -70):
        c = find_boundary_crossings(lambda t, d=dec: altitude_deg(t, LAT, d), H_MIN, -12, 12)
        e = exact_crossing(dec)
        ivs = observable_intervals(lambda t, d=dec: altitude_deg(t, LAT, d), H_MIN, -12, 12)
        dur = sum(b - a for a, b in ivs)
        cross.append((dec, ", ".join(f"{x:+.4f}" for x in c) or "none",
                      f"{e:.4f}" if e else "n/a", f"{dur:.3f}"))
    write_csv("root_crossings.csv", ["dec_deg", "crossings_found_h", "analytic_h", "hours_observable"], cross)
    print("\n dec  crossings (h from transit)   analytic   hours above 10 deg")
    for r in cross:
        print(f"{r[0]:4d}  {r[1]:28s} {r[2]:>8s}   {r[3]:>8s}")

    # ---- 5. observable windows with astronomical night
    win_rows = []
    print(f"\nDay {DAY_OF_YEAR}, lat {LAT}: windows in hours from local solar midnight")
    for name, (ra, dec) in TARGETS.items():
        t_tr, obj, night, comb = windows_for(ra, dec)
        print(f"{name}: transit {clock(t_tr)}")
        print("   object above 10 deg :", [(clock(a), clock(b)) for a, b in obj])
        print("   astronomical night  :", [(clock(a), clock(b)) for a, b in night])
        print("   observable (both)   :", [(clock(a), clock(b), round(b - a, 2)) for a, b in comb])
        win_rows.append((name, clock(t_tr),
                         "; ".join(f"{clock(a)}-{clock(b)}" for a, b in obj),
                         "; ".join(f"{clock(a)}-{clock(b)}" for a, b in night),
                         "; ".join(f"{clock(a)}-{clock(b)}" for a, b in comb),
                         round(sum(b - a for a, b in comb), 3)))
    write_csv("root_windows.csv", ["target", "transit", "object_above_10deg", "astronomical_night",
                                    "observable", "observable_hours"], win_rows)
    make_plots(hist, ex)


def make_plots(hist, ex):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # fig 1: error history
    fig, a = plt.subplots(figsize=(6.5, 4))
    for m, mk in (("bisection", "o-"), ("newton", "s-"), ("secant", "^-")):
        e = [max(x, 1e-17) for x in hist[m]]
        a.semilogy(range(1, len(e) + 1), e, mk, label=m.capitalize())
    a.set(title="Convergence to the crossing time (dec = -20, h_min = 10)", xlabel="function evaluation / iterate", ylabel="absolute error")
    a.set_ylim(1e-16, 20); a.grid(alpha=.3, which="both"); a.legend()
    fig.tight_layout(); fig.savefig(f"{OUT}/root_fig1_convergence.png", dpi=160); plt.close(fig)

    # fig 2: crossing time vs declination
    decs = [d / 2 for d in range(-80, 99)]
    xs = [(d, exact_crossing(d)) for d in decs]
    fig, a = plt.subplots(figsize=(6.5, 4))
    a.plot([d for d, c in xs if c], [c for d, c in xs if c])
    for dec in (-30, -20, -10, 0, 20, 40):
        c = find_boundary_crossings(lambda t, d=dec: altitude_deg(t, LAT, d), H_MIN, -12, 12)
        a.plot([dec], [c[-1]], "ro")
    a.set(title="Half-width of the observable window vs declination", xlabel="declination (deg)", ylabel="hours from transit to 10 deg crossing")
    a.grid(alpha=.3); fig.tight_layout(); fig.savefig(f"{OUT}/root_fig2_crossings.png", dpi=160); plt.close(fig)

    # fig 3: windows
    fig, ax = plt.subplots(1, len(TARGETS), figsize=(6.2 * len(TARGETS), 4), sharey=True)
    ts = [-12 + 0.05 * i for i in range(481)]
    for a, (name, (ra, dec)) in zip(ax, TARGETS.items()):
        t_tr, obj, night, comb = windows_for(ra, dec)
        a.plot(ts, [altitude_deg(t, LAT, dec, t_tr) for t in ts], label="object")
        a.plot(ts, [sun_altitude_deg(t, LAT, DAY_OF_YEAR) for t in ts], label="Sun", c="orange")
        a.axhline(H_MIN, ls="--", c="gray"); a.axhline(-NIGHT, ls=":", c="gray")
        for lo, hi in comb:
            a.axvspan(lo, hi, color="green", alpha=.2)
        a.set(title=f"{name}", xlabel="hours from local solar midnight")
        a.grid(alpha=.3)
    ax[0].set_ylabel("altitude (deg)"); ax[0].legend()
    fig.suptitle(f"Observable window (green): object above {H_MIN:.0f} deg and Sun below -{NIGHT:.0f} deg, day {DAY_OF_YEAR}")
    fig.tight_layout(); fig.savefig(f"{OUT}/root_fig3_windows.png", dpi=160); plt.close(fig)


if __name__ == "__main__":
    main()
