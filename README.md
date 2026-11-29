# Astronomical Observation Optimizer

Optimizing the observation time of an astronomical object using numerical methods.

Given an observer's location and an object's coordinates, this project finds **when** the object can be observed (minimum altitude and astronomical night) and the **best time to start an exposure** (maximum integrated observation quality).

## Team
| Member | Part | Methods |
|---|---|---|
| Vana Hakop Chakerian | Optimal observation time | Numerical integration (Trapezoidal Rule, Simpson's Rule), optimization (Golden-Section Search) |
| Angelina Nersesyan | Observable time interval | Root finding (Bisection, Newton, Secant), observability constraints |

## How the two parts fit together
1. **Observable window (Angelina).** Root-finding solves `altitude(t) − h_min = 0` to find when the object crosses the minimum altitude. Combined with astronomical night (Sun below −18°), this gives the observable time window.
2. **Optimal exposure (Vana).** Inside that window, numerical integration computes the total observation quality `J(t_s) = ∫ Q(h(t)) dt` over an exposure of length `T`, and Golden-Section Search finds the start time `t_s` that maximizes it.
3. **`pipeline.py`** connects both: `best_exposure(...)` (minimum altitude only) and `best_exposure_night(...)` (minimum altitude **and** astronomical night).

## Mathematical model
| Quantity | Formula |
|---|---|
| Hour angle | H(t) = 15° · (t − t_transit), t in hours |
| Altitude | sin h = sin φ sin δ + cos φ cos δ cos H |
| Airmass (Kasten–Young 1989) | X(h) = 1 / (sin h + 0.50572 (h + 6.07995)^−1.6364) |
| Quality | Q(h) = 10^(−0.4 k (X(h) − 1)) if h ≥ h_min, else 0 |
| Objective | J(t_s) = ∫ from t_s to t_s + T of Q(h(t)) dt |
| Boundary crossing | altitude(t) − h_min = 0 (exact: cos H = (sin h_min − sin φ sin δ) / (cos φ cos δ)) |
| Astronomical night | Sun altitude < −18° |

Assumptions: k = 0.20 mag/airmass, h_min = 10°, no refraction, weather or moon. Sun position uses a simple model (declination `−23.44° cos(360/365 (N+10))`, right ascension `(N−80)·24/365.25` h, equation of time neglected; accurate to a few minutes). Observatory: Byurakan, Armenia (φ = 40.335° N).

## Project structure
```
.
├── astronomy.py          # Altitude of an object (latitude, declination, hour angle)
├── airmass.py            # Kasten-Young airmass and observation quality Q(h)
├── integration.py        # Composite Trapezoidal Rule and Composite Simpson's Rule
├── optimization.py       # Golden-Section Search
├── objective.py          # Objective function J(t_s) with selectable integration method
├── root_finding.py       # Bisection, Newton's method, Secant method
├── observability.py      # Minimum altitude, astronomical night, observable intervals
├── sun.py                # Sun declination, right ascension and altitude (shared)
├── pipeline.py           # Connects both parts: observable window -> best exposure start
├── main_demo.py          # Quick demo
├── experiment.py         # Week 3 experiment (Vana): integration error, optimization
├── root_experiment.py    # Week 3 experiment (Angelina): root finding, crossings, windows
├── results/              # Figures (PNG) and tables (CSV) from the two experiments
├── tests/
│   ├── test_methods.py
│   ├── test_week3.py
│   ├── test_root_finding.py
│   ├── test_observability.py
│   ├── test_root_experiment.py
│   └── test_pipeline.py
├── requirements.txt
└── README.md
```

## Getting started
```bash
git clone https://github.com/vana-hakop-chakerian/astronomical-observation-optimizer.git
cd astronomical-observation-optimizer
pip install -r requirements.txt
python -m pytest -v          # 93 tests
python experiment.py         # integration / optimization results -> results/
python root_experiment.py    # root-finding / window results      -> results/ (root_*)
python pipeline.py           # combined result
```

## Results: Optimal observation time (Vana)
Declinations −20° to +60°, exposures T = 1–4 h. Reference integrals use Simpson with n = 131 072.

| Test | Trapezoidal order | Simpson order |
|---|---|---|
| Smooth integrand | 2.00 | 3.99 |
| 10° altitude cutoff inside the exposure | 0.92 | 1.17 |

- Both rules match theory on smooth data (O(h²), O(h⁴)). Simpson with n = 16 is as accurate as the trapezoidal rule with n = 1024. A discontinuity in Q at the cutoff reduces both to about first order.
- Golden-Section Search gives t_s\* = −T/2 (exposure centred on transit) in 37 evaluations of J, the same answer as a brute-force scan of about 1000 evaluations.
- The accuracy of t_s\* stops improving near 1e-7 because J is flat near its maximum (error ≈ √ε_machine).
- The best achievable quality is highest when the declination is close to the latitude.

Figures: `results/fig1…fig4`. Tables: `convergence_*.csv`, `optimization_results.csv`, `tolerance_study.csv`.

## Results: Observable time interval (Angelina)
Test problem: crossing time of the 10° limit for an object at δ = −20° (exact value 3.768784 h after transit).

**Convergence (tolerance 1e-6):**
| Method | Iterations | Function evaluations | Error | Observed convergence |
|---|---|---|---|---|
| Bisection | 24 | 26 | 7.0e-7 | linear, error halves each step (factor 0.50) |
| Newton | 4 | 4 | 4.4e-16 | quadratic (p = 2.00) |
| Secant | 5 | 6 | 1.1e-12 | superlinear (p = 1.62, theory 1.618) |

- Newton and Secant need far fewer iterations than Bisection; Secant needs no derivative.
- **Robustness:** Bisection always converges once the root is bracketed. Newton fails at the transit point (derivative = 0). Secant started at t = 0 diverged and from t = 11 converged to a different crossing. Newton converged to the correct root from every other start tried.

**Boundary crossing times (Bisection, latitude 40.335°):**
| Declination | Crossings (h from transit) | Analytic | Hours above 10° |
|---|---|---|---|
| −30° | ±2.7416 | 2.7416 | 5.48 |
| −20° | ±3.7688 | 3.7688 | 7.54 |
| −10° | ±4.5068 | 4.5068 | 9.01 |
| 0° | ±5.1221 | 5.1221 | 10.24 |
| +20° | ±6.2547 | 6.2547 | 12.51 |
| +40° | ±7.6351 | 7.6351 | 15.27 |
| +60° | none (always above 10°) | n/a | 24 |
| −70° | none (never above 10°) | n/a | 0 |

**Observable windows with astronomical night (15 December, local solar time):**
| Target | Transit | Astronomical night | Observable (object > 10° and night) |
|---|---|---|---|
| M31 Andromeda Galaxy | 19:02 | 18:17–05:43 | 18:17–02:47 (8.5 h) |
| M42 Orion Nebula | 23:55 | 18:17–05:43 | 19:07–04:43 (9.6 h) |

Figures: `results/root_fig1_convergence.png`, `root_fig2_crossings.png`, `root_fig3_windows.png`. Tables: `root_*.csv`.

## Combined result: best exposure start (T = 2 h)
| Target | Window | Best start | J | Note |
|---|---|---|---|---|
| M42 Orion Nebula | 19:07–04:43 | 22:55 | 1.8413 | exposure centred on transit (23:55) |
| M31 Andromeda Galaxy | 18:17–02:47 | 18:17 | 1.9972 | transit (19:02) is early in the night, so the optimum is pinned to the start of the window |

Without the night constraint the optimum is always centred on transit (t_s\* = −T/2). Adding astronomical night breaks the symmetry and makes the optimization non-trivial.

## Limitations
- No refraction, weather, moon or twilight beyond the −18° Sun condition.
- Simple Sun model (a few minutes of error, equation of time neglected).
- Constant extinction coefficient; one night and one observatory.

## Current Status
| Component | Status |
|---|---|
| Altitude model, airmass, quality function, objective | Done, tested |
| Trapezoidal and Simpson integration | Done, tested |
| Golden-Section Search | Done, tested |
| Bisection, Newton, Secant | Done, tested |
| Observability constraints and intervals | Done, tested |
| Final experiment with a real target and observatory | Done |
| Error comparison, convergence comparison, plots and tables | Done |
| Combined pipeline (observable window + optimal exposure) | Done, tested |
| Final report | Done |
