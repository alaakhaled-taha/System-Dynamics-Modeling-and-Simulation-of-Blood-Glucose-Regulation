# System Dynamics Modeling and Simulation of Blood Glucose Regulation

**Course:** SBE4140 Biomedical Modeling and Simulation | **Framework:** System Dynamics
**Team:** 4 members (everyone codes) | **Status:** selection email sent (Bergman et al. 1979 named as the peer-reviewed publication)

This file is the working plan: what we model, the exact equations, the parameters, the numerical methods, every experiment, who does what, and the checks that must pass. Items marked **[VERIFY]** must be checked against the original PDF before they go into the report.

---

## Progress (updated 2026-12-19)

- [x] **Pushed to GitHub:** the Euler solver, the three models (L1, L2, L3), and Euler results for all three models (`code/euler_run.py`, `results/euler_metrics.csv`, `figures/fig_euler_L1.png`, `fig_euler_L2.png`, `fig_euler_L3.png`)
- [x] `params.py`: nominal parameters and scenario definitions
- [x] `models.py`: L1 (1 stock), L2 (3 stocks), L3 (7 stocks), input builders, closed-form meal
- [x] `solvers.py`: Euler (pushed); RK2 and the reference solver (done locally, not pushed yet)
- [x] `metrics.py`, `plots.py`
- [x] Tests: toy problem, equilibrium, signs, non-negativity, mass balance, E0 consistency, convergence (all pass locally)
- [x] Euler runs on every scenario at h = 0.1, 1 and 5 min (L1, L2, L3)
- [x] E1 to E5 and E8 (done locally with Euler and RK2, not pushed yet)
- [x] CLD and stock-and-flow diagrams (done locally, not pushed yet)
- [x] Report draft `report/main.tex`, all sections (not pushed yet)
- [ ] RK2, reference solver, accuracy study (E5) and Euler-vs-RK2 results: push
- [ ] E6 sensitivity (`sensitivity.py` not written yet)
- [ ] E7 Monte Carlo (bonus)
- [ ] Verification checklist (Section 13) and reference check
- [ ] Slides and rehearsals

---

## 0. The idea in five lines

1. Base structure: the **Bergman minimal model** (glucose G, remote insulin action X, plasma insulin I).
2. Refinement: add a **two-stage meal absorption** and a **two-stage subcutaneous insulin** model, following **Omwenga et al. 2023** (*Mathematics* 11(2):306), which extends Bergman in system-dynamics form.
3. Simplification: freeze insulin action to get a **glucose-only** model.
4. Solve with **Euler** and **RK2**, compare against a high-accuracy reference solver.
5. Run healthy / Type 2 / Type 1 scenarios, then sensitivity analysis and (bonus) Monte Carlo.

We combine ideas from several papers. This is allowed, but the report must contain a **source table** (Section 3) that says which equation and parameter came from where, and which parts are our own choices.

---

## 1. Problem formulation

**Question.** How does the body bring blood glucose back to its basal level after a glucose load (IV bolus or a meal), and how does this change with insulin resistance (Type 2) or insulin deficiency (Type 1, with and without injected insulin)?

| | Items |
|---|---|
| **Inputs** | glucose bolus (IVGTT), meal carbohydrate `D_meal(t)`, injected insulin `I_in(t)`, parameters (insulin sensitivity `p3`, secretion `gamma`, beta-cell factor `phi`) |
| **Outputs** | `G(t)` mg/dL, `I(t)` and `I_pi(t)` µU/mL, peak glucose, time to return to baseline, undershoot |
| **Scenarios** | healthy, Type 2 (insulin resistance), Type 1 (no insulin, basal only, basal + bolus) |

**Assumptions** (list these in the report):

| # | Assumption |
|---|---|
| A1 | Plasma glucose is one well-mixed pool with a fixed distribution volume `Vg` |
| A2 | The basal state (`Gb`, `Ib`) is an equilibrium of the model |
| A3 | Insulin acts on glucose with a delay, through a remote compartment `X` |
| A4 | Beta cells secrete in proportion to glucose above a threshold `h`; basal secretion is lumped into `n*Ib` |
| A5 | Meal absorption is two linear stages with the same time constant `rho_m`; fraction `Cab` is absorbed |
| A6 | Subcutaneous insulin passes through two linear stages before reaching plasma |
| A7 | Body weight and parameters are constant during a run (no circadian effects) |
| A8 | No exercise, stress, glucagon, or renal glucose loss (future work) |
| A9 | Runs are deterministic, except the optional noise in Monte Carlo |

---

## 2. Conventions (everyone must follow these)

| Quantity | Symbol | Unit |
|---|---|---|
| Time | `t` | min |
| Plasma glucose | `G` | mg/dL |
| Remote insulin action | `X` | 1/min |
| Plasma insulin (endogenous) | `I` | µU/mL |
| SC insulin depot / plasma insulin from injection | `I_si`, `I_pi` | µU/mL (= mU/L) |
| Meal absorption stages | `GA1`, `GA2` | mg/dL (concentration equivalent) |
| Meal carbohydrate rate | `D_meal(t)` | mg/min |
| Injected insulin rate | `I_in(t)` | mU/min |
| Glucose distribution volume | `Vg = Vol_gd * W` | dL |

Conversions: `mmol/L = mg/dL / 18` (glucose), `1 mU/L = 1 µU/mL`, `1 U = 1000 mU`, `1 g = 1000 mg`.
Omwenga uses mmol/L for glucose. **Convert once, in `params.py`, and log every conversion.**

---

## 3. Source map (goes into the report as a table)

| Part of our model | Source | Notes |
|---|---|---|
| Overall structure (G, X, I) | Bergman et al. 1979 | declared publication in the email |
| Insulin secretion `gamma`, `h` | Toffolo et al. 1980; Bergman et al. 1981 | **[VERIFY]** exact form |
| Two-stage SC insulin, eqs. (3)-(4) | Omwenga et al. 2023 | we drop the exercise and stress terms |
| Two-stage meal, eqs. (7)-(8) | Omwenga et al. 2023 | we rewrite them in mg/dL to fix units |
| Parameter ranges | Omwenga et al. 2023, Table 1 | ranges, not single values |
| Virtual patients, Monte Carlo idea | Alonso-Bastida et al. 2022 | |
| CLD to stock-and-flow method | Lin, Palopoli, Dadwal 2020 | |
| Simplified level idea | Bolie 1961 | |
| Meal closed form (check) | Hovorka-type model; same form as Kanderian et al. 2009, eq. 5 | used as a verification test |

**Our own choices (state them openly):** secretion form without the `t` factor, unit conversion, the beta-cell factor `phi`, the combined 7-state model, and the corrected sign in the glucose equation (Section 13).

---

## 4. Models

### 4.1 Causal loop diagram (CLD)

```
Loop B1 (main, balancing, delayed):
  Glucose G (+)--> Insulin secretion (+)--> Plasma insulin I (+)--> Insulin action X (+)--> Glucose uptake (-)--> G
                                                       delay (remote compartment)

Loop B2 (fast, balancing, insulin independent):
  Glucose above basal (+)--> Glucose effectiveness p1 (-)--> G

Loop B3 (balancing): Insulin I (+)--> Insulin clearance n*I (-)--> I

External inputs:   Meal --> absorption stages --> G (+)
                   Injection --> SC depot --> plasma insulin --> X (+) --> G (-)
```

Polarity check: each loop that contains an odd number of negative links is balancing. All three are balancing, which is why glucose returns to its basal level.
In the report: draw this CLD, then show how each variable becomes a stock (G, X, I, ...) and each arrow becomes a flow (Section 4.5), as in Lin et al. 2020.

### 4.2 Level L1: simplified (glucose only, 1 stock)

Insulin action is frozen at a constant average `Xbar`:

```
dG/dt = -k_eff * (G - Gb) + Ra(t)            k_eff = p1 + Xbar
```

- `Xbar` is calibrated so that L1 matches L2's decay rate (start with 0.01 to 0.02 1/min, then fit).
- IVGTT: use the initial condition `G(0) = Gb + dG0`, with `Ra = 0`.
- Meal: `Ra(t) = Cab * D * t * exp(-t/rho_m) / (Vg * rho_m^2)` for a single instant meal at t = 0. This is the closed form of the two-stage chain in Section 4.4.

### 4.3 Level L2: base (Bergman minimal model, 3 stocks)

```
dG/dt = -(p1 + X) * G + p1 * Gb
dX/dt = -p2 * X + p3 * (I - Ib)
dI/dt = -n * I + phi * ( n * Ib + gamma * max(G - h, 0) )
```

- `phi` is the beta-cell function factor: `phi = 1` healthy, `phi = 0` Type 1. With `phi = 1` the last equation equals the usual `-n (I - Ib) + gamma (G - h)+`.
- Secretion form: the original Bergman/Toffolo form multiplies `gamma (G - h)+` by time `t` since the challenge (the unit of `gamma` in the literature is (µU/mL)/min²/(mg/dL), which shows the `t` factor). We drop it so repeated meals work. This means **our `gamma` is not comparable to the literature value** and must be calibrated (Section 5). **[VERIFY]** the original form.
- Set `h = Gb` for the first version, so the basal state is an equilibrium (see 4.7).

### 4.4 Level L3: refined (7 stocks)

```
dG/dt   = -(p1 + X) * G + p1 * Gb + GA2 / rho_m
dX/dt   = -p2 * X + p3 * (I + I_pi - Ib)
dI/dt   = -n * I + phi * ( n * Ib + gamma * max(G - h, 0) )

dI_si/dt = ( I_in(t) / Icl - I_si ) / rho1          # SC depot
dI_pi/dt = ( I_si - I_pi ) / rho2                   # plasma insulin from injection

dGA1/dt = Cab * D_meal(t) / Vg - GA1 / rho_m        # stage 1
dGA2/dt = ( GA1 - GA2 ) / rho_m                     # stage 2, Ra = GA2 / rho_m
```

How this maps to Omwenga et al. 2023:

| Ours | Omwenga | Change |
|---|---|---|
| `I_si`, `I_pi` | eqs. (3), (4): `I_si`, `I_pi` | set stress `s = 0` and exercise term `I_ir = 0` |
| `GA1`, `GA2` | eqs. (7), (8) | rewritten in mg/dL so the units are consistent |
| `X` | eq. (5): `I_e`, with `Tdr` and `Ss` | `p2 = Tdr`, `p3 = Tdr * Ss`; ours uses a deviation `(I - Ib)` |
| glucose equation | eq. (6) | **we keep Bergman's `-X*G` form**; see Section 13 |

Checks that the parameter mapping is sensible (these use the paper's ranges):
- `p2 = Tdr` is in 0.0081 to 0.0223 1/min, and Bergman's 0.0123 falls inside.
- `p3 = p2 * Ss` gives 1.2e-6 to 2.1e-5 with `p2 = 0.0123`, and Bergman's 4.9e-6 falls inside.
- `p1 * Gb = 2.9` mg/dL/min is inside the paper's endogenous glucose production range 0.6 to 3.45.

Total insulin driving X is `I + I_pi` (endogenous plus injected). For Type 1 (`phi = 0`) a **basal infusion** `I_in,b = Ib * Icl` keeps `I_pi` at `Ib` in steady state, so the model stays at equilibrium.

### 4.5 Stock-and-flow listing (use this to draw the diagrams)

| Stock | Inflows | Outflows |
|---|---|---|
| `G` glucose | endogenous production `p1*Gb`, meal appearance `GA2/rho_m` | insulin-independent uptake `p1*G`, insulin-dependent uptake `X*G` |
| `X` insulin action | `p3*(I + I_pi - Ib)` (when positive) | decay `p2*X` |
| `I` plasma insulin | basal secretion `phi*n*Ib`, stimulated secretion `phi*gamma*(G-h)+` | clearance `n*I` |
| `I_si` SC depot | injection `I_in/(Icl*rho1)` | transfer `I_si/rho1` |
| `I_pi` plasma (injected) | transfer `I_si/rho2` | transfer/clearance `I_pi/rho2` |
| `GA1` gut stage 1 | ingestion `Cab*D_meal/Vg` | `GA1/rho_m` |
| `GA2` gut stage 2 | `GA1/rho_m` | `GA2/rho_m` |

Draw L1 (1 stock), L2 (3 stocks), L3 (7 stocks) as three nested diagrams: L3 contains L2 contains L1's structure.

### 4.6 Input functions

```
IVGTT:       G(0) = Gb + dG0,   dG0 = dose / Vg   (0.33 g/kg and 1.9 dL/kg give about 174 mg/dL; we use 170)

Meal:        D_meal(t) = (grams*1000 / dur)   for t0 <= t < t0 + dur,  else 0
             default: 50 g, t0 = 30 min, dur = 15 min

Insulin:     I_in(t) = I_in_b  +  bolus_rate   for t_b <= t < t_b + 5,
             I_in_b = Ib * Icl   (basal, Type 1 runs only)
             default bolus: 8 U = 8000 mU over 5 min  ->  1600 mU/min
```

Meal and bolus times are multiples of 5 min, so they sit on the grid for h = 0.1, 1 and 5 min.

### 4.7 Initial conditions and equilibria

| Case | Initial state `[G, X, I, I_si, I_pi, GA1, GA2]` |
|---|---|
| Healthy, meal | `[Gb, 0, Ib, 0, 0, 0, 0]` |
| Healthy, IVGTT | `[Gb + dG0, 0, Ib, 0, 0, 0, 0]` |
| Type 1, basal infusion | `[Gb, 0, 0, Ib, Ib, 0, 0]` with `phi = 0`, `I_in = Ib*Icl` |
| Type 1, no insulin | `[Gb, 0, 0, 0, 0, 0, 0]`, `phi = 0`, `I_in = 0` |

The equilibrium test: `f(0, y*, p) = 0` for each row with no meal or bolus. It holds when `h >= Gb`.

### 4.8 Scenario definitions

| Scenario | Model | Parameter changes from nominal |
|---|---|---|
| Healthy IVGTT | L1, L2 | none |
| Type 2 IVGTT | L2 | `p3 * (0.15 to 0.4)` |
| Healthy meal | L3 | none |
| Type 2 meal | L3 | `p3 * 0.3`, `gamma * 0.6` (tune so recovery is clearly slower) |
| Type 1, no insulin | L3 | `phi = 0`, `I_in = 0` |
| Type 1, basal only | L3 | `phi = 0`, `I_in = Ib*Icl` |
| Type 1, basal + bolus | L3 | `phi = 0`, basal plus 8 U bolus at t = 25 min |

### 4.9 Code sketch of the L3 right-hand side

```python
def L3(t, y, p):
    G, X, I, Isi, Ipi, GA1, GA2 = y
    D, Iin = p["D_meal"](t), p["I_in"](t)
    dG   = -(p["p1"] + X)*G + p["p1"]*p["Gb"] + GA2/p["rho_m"]
    dX   = -p["p2"]*X + p["p3"]*(I + Ipi - p["Ib"])
    dI   = -p["n"]*I + p["phi"]*(p["n"]*p["Ib"] + p["gamma"]*max(G - p["h"], 0.0))
    dIsi = (Iin/p["Icl"] - Isi)/p["rho1"]
    dIpi = (Isi - Ipi)/p["rho2"]
    dGA1 = p["Cab"]*D/p["Vg"] - GA1/p["rho_m"]
    dGA2 = (GA1 - GA2)/p["rho_m"]
    return np.array([dG, dX, dI, dIsi, dIpi, dGA1, dGA2])
```

---

## 5. Parameters (`params.py`)

Nominal starting values. They are **starting points, not validated values**: p1, p2, p3, n, Gb, Ib are typical minimal-model values widely quoted in the literature **[VERIFY against Bergman 1981 / Toffolo 1980]**; `gamma`, `rho_m`, `rho1`, `rho2`, `Icl` are our choices inside the Omwenga ranges.

| Symbol | Meaning | Nominal | Unit | Range / source |
|---|---|---|---|---|
| `Gb` | basal glucose | 92 | mg/dL | typical healthy fasting value |
| `Ib` | basal insulin | 11 | µU/mL | typical |
| `h` | secretion threshold | = `Gb` | mg/dL | needed for equilibrium (4.7) |
| `p1` | glucose effectiveness | 0.0317 | 1/min | minimal-model literature |
| `p2` | decay of insulin action | 0.0123 | 1/min | Omwenga `Tdr`: 0.0081 to 0.0223 |
| `p3` | insulin action gain | 4.92e-6 | (µU/mL)^-1 min^-2 | `p2*Ss`: 1.2e-6 to 2.1e-5 |
| `n` | insulin clearance | 0.2659 | 1/min | minimal-model literature |
| `gamma` | secretion gain (no-`t` form) | 0.09 | (µU/mL)/min per mg/dL | **calibrated by us** |
| `phi` | beta-cell factor | 1 / 0 | - | healthy / Type 1 |
| `W` | body weight | 70 | kg | assumption |
| `Vol_gd` | distribution volume | 1.9 | dL/kg | Omwenga range 1.93 to 4.14; many models use about 1.9 **[VERIFY]** |
| `Cab` | carbohydrate bioavailability | 0.9 | - | Omwenga (fixed) |
| `rho_m` | meal absorption time constant | 60 | min | Omwenga fixes 107; typical models use 40 to 60; tune 30 to 107 |
| `rho1` | SC depot time constant | 80 | min | Omwenga 40 to 131 |
| `rho2` | SC to plasma time constant | 40 | min | Omwenga 10 to 70 |
| `Icl` | insulin clearance from SC | 1.0 | L/min | Omwenga 0.54 to 2.01 |

`params.py` holds one dictionary per scenario, with a comment on every value giving its source or "our choice".

**Calibration targets** (healthy, to tune `gamma`, `rho_m`, `Xbar`):
- IVGTT: peak plasma insulin of 40 to 80 µU/mL, glucose back within 10% of baseline in 60 to 120 min, small or no undershoot.
- Meal (50 g): peak glucose below about 160 mg/dL, peak 60 to 120 min after the meal starts.

---

## 6. Numerical methods

State vector `y`, step `h`, grid `t_k = t0 + k*h`.

**Euler (order 1)**
```
y_{k+1} = y_k + h * f(t_k, y_k)
```

**RK2, midpoint (order 2)**
```
k1 = f(t_k, y_k)
k2 = f(t_k + h/2, y_k + (h/2) * k1)
y_{k+1} = y_k + h * k2
```
(If you prefer Heun's method, say so in the report. Pick one and use it everywhere.)

**Reference solver:** `scipy.integrate.solve_ivp(method="LSODA" or "DOP853", rtol=1e-10, atol=1e-10, max_step=0.5, t_eval=t_grid)`. It is used only as ground truth, not as a third method.

**Euler-Maruyama (only for noisy Monte Carlo):**
```
y_{k+1} = y_k + f(t_k, y_k) * h + sigma * sqrt(h) * xi_k,     xi_k ~ N(0, 1)
```

**Error and order:**
```
E_max(h) = max_k | G_k - G_ref(t_k) |            E_rms(h) = sqrt( mean_k (G_k - G_ref(t_k))^2 )
p_obs    = log( E(h1) / E(h2) ) / log( h1 / h2 )
```

Expected: `p_obs` is about 1 for Euler and about 2 for RK2.
Step sizes: `h = 0.1, 0.5, 1, 2, 5` min (the three required ones are 0.1, 1, 5).

**Stability.** For a decay rate `lambda`, both Euler and RK2 are stable for `h*lambda < 2`. The fastest rate here is `n = 0.27`, so `h < 7.5` min. At `h = 5` both are stable but inaccurate. Show this in the report.

**Non-smooth terms.** `max(G - h, 0)` and the pulses for meals and boluses are not smooth, so the observed order can drop below 1 and 2. This is expected. Report it, and keep pulse edges on grid points (all step sizes above divide 5 min).

---

## 7. Experiments

| ID | Name | Models | Setup | Output | Pass / sanity check |
|---|---|---|---|---|---|
| **E1** | Healthy IVGTT | L1, L2 | `dG0 = 170`, 240 min | G, X, I curves; L1 vs L2 overlay | glucose returns near baseline; L2 shows a small undershoot |
| **E2** | Type 2 IVGTT | L2 | `p3 * 0.15 to 0.4` | G curve vs healthy | slower recovery than healthy |
| **E3** | Healthy meal | L3 | 50 g at t = 30, 480 min | G, I, GA1, GA2 | calibration targets in Section 5 |
| **E4** | Type 1 with insulin | L3 | no insulin / basal / basal + 8 U | G curves | no insulin is worst; bolus lowers the peak and may undershoot |
| **E5** | Accuracy study | L2 (and L3) | Euler, RK2 at 5 step sizes vs reference | error vs h on log-log; table of `p_obs` and run time | slopes near 1 and 2, or an explained deviation |
| **E6** | Sensitivity | L3 | each parameter +/-20% | tornado plot of peak glucose and recovery time | ranking is physically sensible |
| **E7** | Monte Carlo (bonus) | L3 | sample parameters, N = 500 to 1000, fixed seed | mean and 5-95% band, histogram of peak | few runs invalid |
| **E8** | Level comparison | L1, L2, L3 | same scenario where possible | one table of peak / recovery / undershoot / states / runtime | shows what each refinement adds |

**Metrics** (computed by one shared function):
```
peak        = max(G)
t_peak      = t at max(G)
t_back      = first time after the peak with |G - Gb| <= 0.10 * Gb    (NaN if never)
undershoot  = max(0, Gb - min(G after the peak))
AUC         = integral of (G - Gb) dt over the run
```

**Reference values from a sanity run** (scipy LSODA, nominal parameters, `rho_m = 60`). Use them only to catch bugs, not as validation; your numbers will differ slightly after calibration:

| Run | Result |
|---|---|
| L2 IVGTT, healthy (`dG0 = 170`) | peak G 262, peak I about 54 µU/mL, within 5% of baseline at about 71 min, minimum G about 87 |
| L3 meal, healthy | peak G about 141 at t about 121 min, within 10% of baseline at about 271 min |
| L3 meal, Type 2 (`p3*0.3`, `gamma*0.6`) | peak about 147 at t about 132 min, within 10% at about 326 min |
| Type 1, no insulin | peak about 164, still about 109 at 480 min |
| Type 1, basal only | peak about 149, ends near 93 |
| Type 1, basal + 8 U bolus | peak about 119, minimum about 85 |

Two observations from that run that must be discussed honestly in the report: (i) the meal peak occurs later than physiology (about 60 min), so `rho_m` and `gamma` need tuning; (ii) untreated Type 1 hyperglycemia is much milder than in reality, because the minimal model keeps a fixed insulin-independent glucose clearance `p1` and fixed endogenous production. This is a known limitation of the structure.

**Consistency test (E0):** L3 with `I_in = 0` must reproduce L2 driven by the closed-form meal `Ra(t) = Cab*D*t*exp(-t/rho_m)/(Vg*rho_m^2)` (convolved over the meal duration). In our sanity run the difference was below 2e-5 mg/dL.

---

## 8. Code structure and tests

```
/code
  params.py        scenario dictionaries, units, sources
  models.py        L1_simple, L2_minimal, L3_meal_insulin, input builders
  solvers.py       euler, rk2, reference, solve(...) dispatcher
  metrics.py       peak, t_peak, t_back, undershoot, AUC
  experiments.py   E1-E4, E8
  accuracy.py      E5
  sensitivity.py   E6, E7
  plots.py         shared style, saves PNG 300 dpi
  run_all.py       python run_all.py  ->  all figures in /figures
  tests/           test_solvers.py  test_models.py  test_inputs.py
/figures  /report  /slides  /refs
```

**Contracts:**
- Model: `f(t, y, p) -> np.ndarray` of the same length as `y`.
- Solver: `solve(f, y0, t_span, h, p, method) -> (t, y)` with `method` in `"euler" | "rk2" | "ref"`.
- Inputs `D_meal(t)` and `I_in(t)` are callables inside `p`, so solvers never change.
- Figure names: `fig_<scenario>_<model>.png`. One font size, one fixed color per scenario.

**Tests (must pass before any experiment is trusted):**

| Test | Check |
|---|---|
| Toy problem | `dy/dt = -k*y` vs `exp(-k*t)`; Euler error shrinks about 10x per 10x smaller h, RK2 about 100x |
| Equilibrium | with no inputs, `f(0, y*, p)` is zero for every row in 4.7 |
| Signs | a glucose bolus raises G then lowers it; larger `p3` lowers the peak or speeds recovery; `phi = 0` slows recovery |
| Non-negativity | `G > 0`, `I >= 0`, `GA1, GA2, I_si, I_pi >= 0` for every run |
| Mass balance | `integral of GA2/rho_m dt` equals `Cab*D_total/Vg` after the meal is absorbed |
| Consistency (E0) | L3 with `I_in = 0` matches L2 with the closed-form meal |
| Convergence | Euler and RK2 approach the reference as h shrinks |

---

## 9. Who does what (everyone codes)

| | **Member 1** | **Member 2** | **Member 3** | **Member 4** |
|---|---|---|---|---|
| **Reads** | Bergman 1979, Toffolo 1980 | Omwenga eqs. (3), (4), (7), (8) | Omwenga Table 1, Alonso-Bastida | Lin 2020, Hovorka/Kanderian meal form |
| **Solver / tool** | Euler | RK2 | reference solver, `accuracy.py` | `metrics.py`, `plots.py`, Monte Carlo |
| **Model** | `params.py`, L1 | L2 | L3 | `run_all.py`, input builders |
| **Experiments** | E1 | E2 | E3, E5 | E4, E6, E7, E8 |
| **Diagrams** | CLD | stock-and-flow L1, L2 | stock-and-flow L3 | scenario and Monte Carlo figures |
| **Report sections** | Abstract, Introduction, Literature review | Model formulation | Numerical methods, accuracy | Results, Conclusion and limitations |
| **Slides** | 1-4 | 5-7 | 8-10 | 11-14 |
| **Extra role** | report merge, references | equation and unit reviewer | repo owner (README, one runnable command) | slides owner |

**Together:** the kickoff, the sensitivity session (E6), cross-review (1 reviews 2, 2 reviews 3, 3 reviews 4, 4 reviews 1), rehearsals, and the contribution statement.

**Handling dependencies:** each person tests on a stub first (toy `f`, hard-coded params), then swaps in the real module. Nobody waits for anybody.

---

## 10. Timeline (rescale to the real deadline)

| Week | Everyone does | Done when |
|---|---|---|
| **1** | Kickoff meeting (units, names, signatures, repo). Fill the equation/parameter table from your paper. Euler, RK2, reference pass the toy test. L2 runs. | One IVGTT plot comes out of `run_all.py` |
| **2** | CLD and stock-and-flow diagrams. L1 and L3 coded. E0 consistency test. E1 to E4 run. | Four scenarios and all diagrams exist |
| **3** | E5 accuracy study. E6 sensitivity session. E7 Monte Carlo if time allows. First drafts of all sections. | All figures final, drafts complete |
| **4** | Merge, trim to 6 pages, plagiarism check, slides, two full rehearsals, final email | Submitted |

---

## 11. Report outline (IEEE, 6 pages)

| Section | Pages | Content |
|---|---|---|
| Abstract | 0.15 | question, models, methods, key result |
| I. Introduction | 0.5 | problem, why it matters, scenarios |
| II. Literature review | 0.75 | Bolie, Bergman, Toffolo, Dalla Man, Kanderian, Omwenga, Alonso-Bastida; one comparison table (states, inputs, what it predicts) |
| III. Model formulation | 1.25 | CLD, stock-and-flow, assumptions A1-A9, L2 and L3 equations, L1 in one line, **source table (Section 3)**, parameter table |
| IV. Numerical methods | 0.75 | Euler, RK2, reference, error metrics, stability, non-smooth terms |
| V. Results and discussion | 1.75 | scenarios E1-E4, accuracy E5, sensitivity E6, Monte Carlo E7, level comparison E8 |
| VI. Conclusion and limitations | 0.4 | findings, limits (Section 7 observations), future work (exercise, stress, glucagon, real patient data) |
| References | 0.45 | verified entries only |

Add a **contribution statement** naming each member's tasks. Write everything in your own words and redraw every figure; the report may be checked for plagiarism.

---

## 12. Slides (20 minutes, about 14 slides)

1 Title and team | 2 Problem | 3 Why it matters | 4 Literature review | 5 Assumptions | 6 CLD | 7 Stock-and-flow, three levels | 8 Equations L2 and L3 | 9 Numerical methods | 10 Accuracy study | 11 Scenarios: healthy, Type 2 | 12 Scenarios: Type 1 | 13 Sensitivity and Monte Carlo | 14 Conclusions, limitations, future work.
Each member presents their own slides (about 5 minutes) and must be able to explain every equation in them.

---

## 13. Verification checklist (before anything is cited)

| # | Check | Why |
|---|---|---|
| 1 | Omwenga eq. (6): the printed form seems to contain `+ I_e * G_p`, i.e. insulin raising glucose, which is the opposite of Bergman (`-X*G`) | probable typo; compare with the PDF, keep `-X*G`, and report the correction |
| 2 | Omwenga unit mix (mmol/L, mg/dL, mg, g/min, dL/kg) | convert once in `params.py` |
| 3 | Omwenga Table 1 units for `Icl`, `rho1`, `rho2`, `Ss`, `Tdr` | needed for the mapping in 4.4 |
| 4 | Bergman/Toffolo: exact secretion form, role of the `t` factor, `gamma` and `h` values | our `gamma` is recalibrated |
| 5 | Nominal `p1, p2, p3, n, Gb, Ib` against Bergman 1981 | they are typical values, not read from the paper here |
| 6 | `Vol_gd` and `rho_m` choices | Omwenga's values are at the edge of typical |
| 7 | Omwenga's validation uses one Type 2 patient and CGM data that is not published, so we cannot reproduce it | compare curve shapes only; say the results are qualitative |
| 8 | All reference entries (authors, pages, DOI) | several were written from memory |

---

## 14. References (verify each entry on the publisher or PubMed page before use)

1. R. N. Bergman, Y. Z. Ider, C. R. Bowden, C. Cobelli, "Quantitative estimation of insulin sensitivity," *Am. J. Physiol.* 236(6):E667-E677, 1979.
2. G. Toffolo, R. N. Bergman, D. T. Finegood, C. R. Bowden, C. Cobelli, "Quantitative estimation of beta cell sensitivity to glucose in the intact organism," *Diabetes* 29:979-990, 1980.
3. R. N. Bergman, L. S. Phillips, C. Cobelli, "Physiologic evaluation of factors controlling glucose tolerance in man," *J. Clin. Invest.* 68:1456-1467, 1981.
4. V. O. Omwenga, V. Madhumati, K. Vinay, S. Srikanta, N. Bhat, "Mathematical modelling of combined intervention strategies for the management and control of plasma glucose of a diabetes mellitus patient: a system dynamic modelling approach," *Mathematics* 11(2):306, 2023. doi:10.3390/math11020306.
5. A. Alonso-Bastida et al., "Dynamic of glucose homeostasis in virtual patients: a comparison between different behaviors," *Int. J. Environ. Res. Public Health* 19(2):716, 2022. doi:10.3390/ijerph19020716.
6. S. S. Kanderian, S. Weinzimer, G. Voskanyan, G. M. Steil, "Identification of intraday metabolic profiles during closed-loop glucose control in individuals with type 1 diabetes," *J. Diabetes Sci. Technol.* 3(5):1047-1057, 2009. doi:10.1177/193229680900300508.
7. C. Dalla Man, R. A. Rizza, C. Cobelli, "Meal simulation model of the glucose-insulin system," *IEEE Trans. Biomed. Eng.* 54(10):1740-1749, 2007.
8. V. W. Bolie, "Coefficients of normal blood glucose regulation," *J. Appl. Physiol.* 16(5):783-788, 1961.
9. G. Lin, M. Palopoli, V. Dadwal, "From causal loop diagrams to system dynamics models in a data-rich ecosystem," in *Leveraging Data Science for Global Health*, Springer, 2020.
