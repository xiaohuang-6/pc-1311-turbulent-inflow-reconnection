# PC-1311 — Partial Computational Result: Inflow-Turbulence Scale and Resistivity Control of 2D MHD Reconnection

**Problem:** Physics Commons **`PC-1311`** (*"How does turbulence in the inflow change the global reconnection rate?"*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-1311`, status: `partially_resolved`, no checking program).

**Claim:** *Partial computational result* (2D incompressible visco-resistive MHD, `Pm = nu/eta = 1`, moderate Lundquist numbers `S_pi = 1.05e4` and `3.14e4`).

---

## 1. Model and Numerical Method (`data/solve.cpp.gz`)

- **Equations:** 2D incompressible visco-resistive MHD in flux-vorticity form (`w = lap phi`, `j = lap psi`, `u = (-d_y phi, d_x phi)`, `B = (-d_y psi, d_x psi)`), units `B_0 = v_A = 1`, doubly periodic domain `L_x = L_y = 2*pi`:
  $$\partial_t \psi = -(u_x B_y - u_y B_x) + \eta \nabla^2 \psi, \qquad \partial_t w = -(u \cdot \nabla) w + (B \cdot \nabla) j + \nu \nabla^2 w, \qquad \nu = \eta.$$
- **Discretization:** Pseudo-spectral FFTW r2c/c2r, 2/3-rule dealiasing (`|k_x| < (2/3)(N/2)`, `|k_y| < (2/3)(N/2)`), SSP-RK3 time integration with adaptive CFL (`cfl = 0.3`, `dt <= 0.02`, `vmax = max(|u_x|+|u_y|+|B_x|+|B_y|)`).
- **Initial condition:** Double Harris sheet `B_x(y) = tanh((y - pi/2)/a) - tanh((y - 3*pi/2)/a) - 1` with `a = 0.1`, seeded with `psi_1 = pert * cos(x) * [exp(-((y-pi/2)/0.5)^2) + exp(-((y-3*pi/2)/0.5)^2)]`, `pert = 1e-3`, `w = 0`. Analytic initial values: `E_m(0) = 0.4681690` (sim `0.4681693`), `E_k(0) = 0`, `F_0 = 3.002959 - 2*pert = 3.000959` (sim `3.00096`).
- **Inflow-only stochastic forcing:** At every step, a random complex stream function `chi` in the shell `k_f - 1 <= |k| <= k_f + 1` (`k_x > 0`, dealiased) is transformed to real space, multiplied by the inflow mask `cos^8(y)` (peaking at `y = 0, pi`, vanishing at the current sheets `y = pi/2, 3*pi/2`), transformed back via `r2c`, normalized by `G = sum w_q k^2 |chi_hat_q|^2` (`w_q = 1` for `k_x = 0, N/2`, `2` otherwise), and injected into `w` via `dw = -k^2 * sqrt(2*eps/G) * sqrt(dt) * chi_hat`. Because `mean(cos^16(y)) = 12870/65536 = 0.19638`, the domain-averaged injection rate is `eps` and the peak local injection rate at `y = 0, pi` is `5.09 * eps`.
- **Reconnection-rate observables:** Unreconnected flux `F(t) = psi_X1(t) - psi_X2(t)` between the principal minimax saddle points searched in `y in [y_c - 1.2, y_c + 1.2]` around `y_c = pi/2, 3*pi/2`, yielding `R(t) = -(1/2) dF/dt`. Primary window rate `R_win = -0.5 * (F(t_end) - F(t_05)) / (t_end - t_05)` where `t_05` is the first time reaching `5%` reconnected flux and `t_end = min(t_30, 60.0)`. Cross-checked independently against:
  - `R_ols`: OLS slope of `-0.5 * F(t)` over `[t_05, t_end]`,
  - `R_ej`: trapezoidal average of `-0.5 * eta * (j_X1 - j_X2)` over `[t_05, t_end]`,
  - `R_late`: secant slope over `[50.0, t_end]`,
  - `R_peak`: max smoothed rate over `+-0.5` time units (never occurring at `t < 1.0` in any of the 396 cases).
- **Upstream diagnostics:** `u_rms,up` (`= M_A,up` since `v_A = 1`) and `dB_rms,up` (after subtracting each row's `x`-mean `B`) are averaged over `[t_05, t_end]` inside the inflow strip `|cos(y)| >= cos(0.5)`. Note that the growing `m = 1` tearing mode itself contributes a non-turbulent background `dB_rms,up = 0.068` (`eta = 3e-4`) and `0.057` (`eta = 1e-4`) even at `eps = 0`.
- **Resolution:**
  - `N = 1024, eta = 3e-4`: `dx = 0.00614`, `S_pi = pi/eta = 10,472`, Sweet–Parker thickness `delta_SP = pi / sqrt(S_pi) = 0.0307` (`5.00 * dx`). Kolmogorov scale `k_max * eta_K`: `glob = 4.38, loc = 2.91` (`eps = 1e-3`); `2.46, 1.64` (`1e-2`); `1.87, 1.24` (`3e-2`); `1.38, 0.92` (`0.1`, locally marginal).
  - `N = 2048, eta = 1e-4`: `dx = 0.00307`, `S_pi = 31,416`, `delta_SP = 0.0177` (`5.78 * dx`). `k_max * eta_K`: `glob = 3.84, loc = 2.56` (`eps = 1e-3`); `2.16, 1.44` (`1e-2`).

---

## 2. Independent Code and Numerical Audit

A line-by-line review of `solve.cpp` plus standalone C++ differential checks (`g++ -O3 -fopenmp`, FFTW 3.3.10.11, `OMP_NUM_THREADS <= 8`) confirmed the following:

| Check | Setup | Result |
|---|---|---|
| Vorticity/flux/current signs & 2/3 dealiasing | Line-by-line inspection of `init()`, `rhs()`, `diag()` | All signs exact (`w = lap phi`, `j = lap psi`, `B_x = -d_y psi`, `-(u.grad)w + (B.grad)j`, `-(u_x B_y - u_y B_x)`) |
| Hermitian symmetry (`k_x = 0` plane) | Post-`force()` and post-`rhs()`, `N = 128` | `max|f(0,j) - conj(f(0,-j))| = 0.000e+00` |
| Parseval identity | Real-space vs spectral `E_k` post-`force()`, `N = 128` | `|E_k,real - E_k,spec| = 1.887e-15` |
| Stochastic forcing power normalization | `eps = 0.05`, `1000` draws, `dt = 0.01`, `N = 128` | `eps_meas = 0.05123`, ratio `1.0246` |
| Energy conservation budget | `eps = 0`, `pert = 0.05`, `N = 128`, `t = 2.0` | `dE = 0.00262245`, `diss = 0.00262246`, `relerr = -2.722e-06` |
| Time-step convergence | Laminar `eta = 3e-4`, `N = 128`, `t = 35.0` | `cfl=0.30, dtmax=0.02`: `R_win = 0.0055827, F_end = 2.7356609`; `0.15, 0.01`: `0.0055816, 2.7356671`; `0.10, 0.005`: `0.0055808, 2.7357265` (`0.034%` spread) |
| Spatial resolution cross-check | Laminar `eta = 3e-4`, `t = 35.0` | `N = 256`: `F(35) = 2.762595, t_05 = 25.40` vs `N = 1024`: `F(35) = 2.7629, t_05 = 25.401` |
| Strong-forcing window-clipping diagnostic | `N = 128`, `k_f = 3`, `eps = 0.1`, `t <= 60` | `n_clip = 0/600` (`max |y_X - y_c| = 0.687 < 1.2`), `n_j_flip = 118/600`, `n_pos_dF = 95`, `max |grad psi|@X = 0.9702` |

**Disclosed minor code/diagnostic findings:**
1. **`nX1`/`nX2`/`nX_mean` comment-vs-code discrepancy:** `solve.cpp` line 166 comments *"local minima of col along x with prominence > 1e-4 * flux scale"*, but line 167 implements `if (c < l && c <= rr) cnt++;` with **no prominence threshold**. Therefore `nX1`/`nX2` are unfiltered local-minimum counts (even hitting `2` briefly in the laminar `N = 2048` control) and are **excluded from all physics claims** below.
2. **Strong-forcing X-point switching (`k_f = 3, eps = 0.1`):** With `M_A,up = 0.969` and `dB_rms,up = 0.898 ~ B_0`, the vertical search window does not clip (`0/600` in the `N = 128` audit), but the tracked minimax saddle experiences frequent `j`-sign flips (`118/600` in the `N = 128` audit) and flux-rebound steps (`nPos_dF` median `53.0` in the `N = 1024` ensemble). Consequently, the trapezoidal flux-balance discrepancy `(R_ej - R_win)/R_win` jumps from `<= 0.0330` across all other `382` complete cases to median `+0.1502` (max `0.3314`) at `k_f = 3, eps = 0.1`. We segregate this regime from the scaling regression and report `R_win`, `R_ols`, `R_ej`, and `R_late` side by side.
3. **Excluded timeouts:** Two cases hit wall-clock budget before `t_end = 60.0`: `results_00.json.gz` (`seed = 610`, `N = 1024, k_f = 3, eps = 0.1, t_end = 41.5`) and `results_07.json.gz` (`seed = 700810`, `N = 1024, k_f = 24, eps = 0.1, t_end = 59.1`). Both remain archived in `data/` and are excluded from all statistics (`396` total = `394` complete + `2` excluded).

---

## 3. Core Verified Findings

### 3.1 Laminar controls and averaging-window sensitivity

Because both laminar controls are still accelerating at `t_end = 60` (`t_peak = 59.9` at `eta = 3e-4`, `t_peak = 60.0` at `eta = 1e-4`, with `frac_end = 0.207` and `0.098` respectively), their effective resistivity exponent `alpha = log(R(3e-4) / R(1e-4)) / log(3)` depends strongly on the averaging window and **cannot** be treated as a steady-state Sweet–Parker verification. We restrict the `alpha ~ 0.50–0.51` agreement strictly to the `[t_05, t_end]` window (`R_win`, `R_ols`, `R_ej`):

| Rate definition / window | Laminar `eta = 3e-4` (`N = 1024`, `n = 1`) | Laminar `eta = 1e-4` (`N = 2048`, `n = 1`) | Ratio | Laminar `alpha` | `k_f = 24, eps = 1e-2` `alpha ± SE` (`n = 19, 2`) |
|---|---:|---:|---:|---:|---:|
| `R_win` (`[t_05, t_end]`) | 0.006823 | 0.003905 | 1.74706 | **0.508** | **0.502 ± 0.007** |
| `R_ols` (`[t_05, t_end]`) | 0.006796 | 0.003919 | 1.73396 | **0.501** | **0.495 ± 0.007** |
| `R_ej` (`[t_05, t_end]`) | 0.006823 | 0.003905 | 1.74705 | **0.508** | **0.504 ± 0.008** |
| `R_late` (`[50.0, t_end]`) | 0.009132 | 0.004163 | 2.19380 | **0.715** | **0.707 ± 0.008** |
| `R_peak` (`±0.5` window) | 0.009949 | 0.004385 | 2.26912 | **0.746** | **0.741 ± 0.003** |
| `R_5–8.5%` (5% to 8.5% flux) | 0.004695 | 0.003778 | 1.24285 | **0.198** | **0.197 ± 0.005** |

On the primary `R_win` window (`t_05 = 25.4, frac_end = 0.207, trap_err = -8.28e-06` at `eta = 3e-4`; `t_05 = 41.6, frac_end = 0.098, trap_err = -2.00e-07` at `eta = 1e-4`), the laminar ratio `1.74706` is within `0.87%` of `sqrt(3) = 1.73205`. However, `R_late` (`0.715`), `R_peak` (`0.746`), and `R_5–8.5%` (`t = 25.4 → 36.6` vs `41.6 → 55.5`, giving `0.198`) depart substantially from `0.500`, and `k_f = 24, eps = 1e-2` tracks the same transient window dependence (`0.197` to `0.741`) rather than recovering a window-independent Sweet–Parker exponent.

### 3.2 Injection wavenumber `k_f` controls enhancement beyond both `eps` and `M_A,up`

**Matched forcing power (`eps = 1e-2`), `R_win`-window effective resistivity exponent `alpha = log(R_win(3e-4)/R_win(1e-4)) / log(3)`:**

| `k_f` | `R(3e-4)` mean ± SEM (`n`) | `R/R_lam` | `R(1e-4)` mean ± SEM (`n`) | `R/R_lam` | `R(3e-4)/R(1e-4)` | `alpha ± SE` (`R_win`) |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0.00873 ± 0.00029 (14) | 1.279 | 0.00779 ± 0.00055 (2) | 1.994 | 1.1205 | **0.104 ± 0.071** |
| 6 | 0.00678 ± 0.00027 (9) | 0.994 | 0.00504 ± 0.00030 (2) | 1.291 | 1.3450 | **0.270 ± 0.066** |
| 12 | 0.00689 ± 0.00007 (14) | 1.009 | 0.00418 ± 0.00016 (2) | 1.069 | 1.6493 | **0.455 ± 0.037** |
| 24 | 0.00683 ± 0.00001 (19) | 1.001 | 0.00393 ± 0.00003 (2) | 1.007 | 1.7361 | **0.502 ± 0.007** |

Because every `eta = 1e-4` forced group has only `n = 2` seeds (giving small Welch–Satterthwaite degrees of freedom `df_WS = 1.51, 2.03, 1.13, 1.09` for `k_f = 3, 6, 12, 24`; at `k_f = 3, eps = 1e-2`, the two runs give `R_win = 0.007238` and `0.008336`, supplying `81.3%` of the variance of `alpha`), we **do not** attach a normal-approximation `sigma` significance level to `alpha(k_f = 3) = 0.104 ± 0.071` vs `0.500` (withdrawing the earlier `> 5 sigma` phrasing), and we interpret the `k_f = 24` value (`0.502 ± 0.007`) only within the `R_win` transient window (see Section 3.1). Across all tested windows, the qualitative ordering `alpha(3) < alpha(6) < alpha(12) < alpha(24)` persists (`R_win`: `0.104, 0.270, 0.455, 0.502`; `R_ols`: `0.116, 0.260, 0.449, 0.495`; `R_ej`: `0.105, 0.268, 0.454, 0.504`; `R_late`: `0.172, 0.426, 0.640, 0.707`; `R_peak`: `0.230, 0.436, 0.657, 0.741`; `R_5–8.5%`: `-0.113, 0.024, 0.170, 0.197`). At fixed `eps = 1e-2` and well-sampled `eta = 3e-4`, Welch `t(k_f = 3 vs 24) = 6.44`.

**Matched upstream Alfvén Mach number (`M_A,up ~ 0.45–0.52`, `eta = 3e-4, N = 1024`, well-sampled `n = 9–17`):**
- `k_f = 3, eps = 1e-2` (`n = 14`, `M_A,up = 0.514`, `dB_up = 0.476`): `R_win = 0.00873 ± 0.00029` (`1.279x` laminar).
- `k_f = 6, eps = 1e-2` (`n = 9`, `M_A,up = 0.447`, `dB_up = 0.427`): `R_win = 0.00678 ± 0.00027` (`0.994x` laminar).
- `k_f = 12, eps = 3e-2` (`n = 13`, `M_A,up = 0.483`, `dB_up = 0.464`): `R_win = 0.00693 ± 0.00014` (`1.015x` laminar).
- `k_f = 24, eps = 1e-1` (`n = 17`, `M_A,up = 0.521`, `dB_up = 0.511`): `R_win = 0.00687 ± 0.00006` (`1.007x` laminar).
- Welch `t(k_f = 3, eps = 1e-2 vs k_f = 24, eps = 1e-1)` is consistent across all five rate definitions: **`6.14`** (`R_win`), `6.53` (`R_ols`), `6.23` (`R_ej`), `3.65` (`R_late`), and `7.70` (`R_peak`).

This well-sampled `eta = 3e-4` matched-`M_A,up` comparison is our strongest scale-dependence result, because it isolates `k_f` from both `eps` and `M_A,up` without relying on the `n = 1–2` `eta = 1e-4` runs. The same ordering is observed in the small-sample `eta = 1e-4, N = 2048` runs around `M_A,up ~ 0.29–0.30`: `k_f = 3, eps = 1e-3` (`1.191x`, `n = 2`), `k_f = 6, eps = 1e-3` (`1.037x`, `n = 2`), `k_f = 24, eps = 1e-2` (`1.007x`, `n = 2`).

### 3.3 Exploratory one-parameter scaling comparison (`37` forced group means, excluding `k_f = 3, eps = 0.1`)

We fit `R_win / R_lam = sqrt(1 + c * X)` by ordinary least squares on `(R_win / R_lam)^2 - 1 = c * X`, test out-of-sample cross-`eta` prediction by fitting `c` only on `eta = 3e-4` (`27` groups) and predicting `eta = 1e-4` (`10` groups), and perform a **leave-one-out check** dropping the single high-leverage `n = 2` group `eta = 1e-4, k_f = 3, eps = 1e-2` (leaving `36` groups total and `9` test groups at `eta = 1e-4`):

| Candidate control parameter `X` | `c` | `R^2` (37 groups) | Cross-`eta` `R^2` (`10` groups) | `R^2` (36, drop `k_f=3, eps=1e-2`) | Cross-`eta` `R^2` (`9`, drop `k_f=3, eps=1e-2`) |
|---|---:|---:|---:|---:|---:|
| `eps / eta` (unweighted, no `k_f`) | `1.816e-3` | `-0.0015` | `-0.2052` | `-0.0068` | `-0.3035` |
| `eps / (k_f * eta)` | `2.616e-2` | `+0.4361` | `+0.1606` | `+0.4778` | `+0.1817` |
| `eps / (k_f^2 * eta)` | `1.412e-1` | `+0.6954` | `+0.4275` | `+0.6796` | `+0.2559` |
| `M_A^2 / eta` (amplitude only, no `k_f`) | `4.148e-4` | `+0.5184` | `+0.4112` | `+0.5578` | `+0.4735` |
| `M_A^2 / (k_f^{0.5} * eta)` | `1.000e-3` | `+0.6976` | `+0.6199` | `+0.7331` | `+0.4426` |
| `M_A^2 / (k_f * eta)` | `2.008e-3` | `+0.7768` | `+0.7102` | `+0.7636` | `+0.2034` |
| `M_A^2 / (k_f^{1.5} * eta)` | `3.694e-3` | `+0.7927` | `+0.7314` | `+0.7064` | `-0.0707` |
| `M_A^2 / (k_f^2 * eta)` | `6.532e-3` | `+0.7786` | `+0.7234` | `+0.6180` | `-0.2982` |

Three cautious conclusions follow from this table:
1. **Unweighted forcing power `eps / eta` fails** (`R^2 = -0.0015`, cross-`eta` `-0.2052`), **but `k_f`-weighted forcing power does not:** `eps / (k_f^2 * eta)` achieves `R^2 = +0.6954` (`~0.70`) on the same 37 groups (cross-`eta` `R^2 = +0.4275`, LOO `+0.2559`; higher `k_f` weights `q = 2.5, 3` reach `R^2 = +0.734, +0.739` with cross-`eta` `+0.476, +0.487`).
2. **Cross-`eta` collapse by `M_A^2 / (k_f^p * eta)` is NOT established:** although `M_A^2 / (k_f^p * eta)` (`p = 1.0, 1.5, 2.0`) gives the highest in-sample `R^2` (`0.777`–`0.793`) and nominal cross-`eta` `R^2` (`0.710`–`0.731`), dropping the single `n = 2` group `eta = 1e-4, k_f = 3, eps = 1e-2` lowers cross-`eta` `R^2` from `0.7102` to **`0.2034`** (`p = 1`), from `0.7314` to **`-0.0707`** (`p = 1.5`), and from `0.7234` to **`-0.2982`** (`p = 2`). Larger ensembles at `eta = 1e-4` (and additional `eta` values) are required to test cross-resistivity scaling.
3. Within the well-sampled **`eta = 3e-4` subset alone (`27` forced groups)**, the same ranking holds in-sample (`eps/eta`: `+0.0555`, `eps/(k_f*eta)`: `+0.5465`, `eps/(k_f^2*eta)`: `+0.7970`, `M_A^2/eta`: `+0.5516`, `M_A^2/(k_f*eta)`: `+0.8835`, `M_A^2/(k_f^{1.5}*eta)`: `+0.8896`, `M_A^2/(k_f^2*eta)`: `+0.8424`), motivating `M_A^2 / (k_f^p * eta)` (`p = 1.0`–`1.5`, with `p = 1` corresponding heuristically to `D_A / eta ~ M_A^2 / (k_f * eta)`) as a candidate organizing variable rather than an established universal collapse. (A free 3-exponent log-log regression on the `10` groups with `R_win/R_lam > 1.05` gives `ln[(R/R_lam)^2 - 1] = -4.04 + 2.06 ln M_A - 1.04 ln k_f - 0.73 ln eta`, `R^2 = 0.632`.)

### 3.4 Strong-forcing saturation (`eta = 3e-4, k_f = 3`)

Increasing `eps` from `0.03` (`M_A,up = 0.693`, `n = 14`) to `0.10` (`M_A,up = 0.969`, `n = 12`) yields no further statistically significant enhancement:
- `R_win`: `0.00896 ± 0.00037` vs `0.00786 ± 0.00046` (Welch `t = +1.87`, dipped slightly by flux-rebound steps).
- `R_ej`: `0.00886 ± 0.00034` vs `0.00909 ± 0.00048` (Welch `t = -0.39`, flat plateau near `0.009`).

---

## 4. Full 40-Group Observable Table (`394` complete runs)

| `N` | `eta` | `kf` | `eps` | `n` | `R_win` mean ± SEM | `R_win` med | `R_ols` | `R_ej` | `R_late` | `M_A,up` | `dB_up` | `R_win / R_lam` | `t05` | `frac_end` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | 3e-04 | 3 | 0e+00 | 1 | 0.00682 ± 0.00000 | 0.00682 | 0.00680 | 0.00682 | 0.00913 | 0.003 | 0.068 | 1.000 | 25.4 | 0.207 |
| 1024 | 3e-04 | 3 | 1e-04 | 12 | 0.00682 ± 0.00001 | 0.00681 | 0.00679 | 0.00680 | 0.00913 | 0.096 | 0.119 | 1.000 | 25.4 | 0.207 |
| 1024 | 3e-04 | 3 | 3e-04 | 13 | 0.00676 ± 0.00002 | 0.00677 | 0.00673 | 0.00671 | 0.00902 | 0.158 | 0.170 | 0.990 | 25.5 | 0.206 |
| 1024 | 3e-04 | 3 | 1e-03 | 14 | 0.00686 ± 0.00007 | 0.00687 | 0.00681 | 0.00678 | 0.00929 | 0.259 | 0.258 | 1.005 | 25.5 | 0.209 |
| 1024 | 3e-04 | 3 | 3e-03 | 14 | 0.00788 ± 0.00017 | 0.00796 | 0.00793 | 0.00774 | 0.01056 | 0.367 | 0.349 | 1.155 | 24.9 | 0.237 |
| 1024 | 3e-04 | 3 | 1e-02 | 14 | 0.00873 ± 0.00029 | 0.00901 | 0.00908 | 0.00854 | 0.01046 | 0.514 | 0.476 | 1.279 | 23.9 | 0.265 |
| 1024 | 3e-04 | 3 | 3e-02 | 14 | 0.00896 ± 0.00037 | 0.00923 | 0.00931 | 0.00886 | 0.00966 | 0.693 | 0.631 | 1.313 | 21.8 | 0.285 |
| 1024 | 3e-04 | 3 | 1e-01 | 12 | 0.00786 ± 0.00046 | 0.00748 | 0.00826 | 0.00909 | 0.00617 | 0.969 | 0.898 | 1.152 | 18.1 | 0.258 |
| 1024 | 3e-04 | 6 | 1e-04 | 7 | 0.00683 ± 0.00000 | 0.00682 | 0.00680 | 0.00682 | 0.00913 | 0.086 | 0.111 | 1.000 | 25.4 | 0.207 |
| 1024 | 3e-04 | 6 | 3e-04 | 8 | 0.00683 ± 0.00001 | 0.00682 | 0.00680 | 0.00681 | 0.00914 | 0.140 | 0.157 | 1.001 | 25.4 | 0.207 |
| 1024 | 3e-04 | 6 | 1e-03 | 9 | 0.00695 ± 0.00004 | 0.00696 | 0.00693 | 0.00690 | 0.00929 | 0.226 | 0.232 | 1.019 | 25.3 | 0.211 |
| 1024 | 3e-04 | 6 | 3e-03 | 9 | 0.00686 ± 0.00007 | 0.00686 | 0.00682 | 0.00679 | 0.00919 | 0.312 | 0.308 | 1.005 | 25.4 | 0.208 |
| 1024 | 3e-04 | 6 | 1e-02 | 9 | 0.00678 ± 0.00027 | 0.00704 | 0.00674 | 0.00669 | 0.00925 | 0.447 | 0.427 | 0.994 | 26.2 | 0.209 |
| 1024 | 3e-04 | 6 | 3e-02 | 9 | 0.00807 ± 0.00023 | 0.00785 | 0.00817 | 0.00790 | 0.01060 | 0.612 | 0.580 | 1.183 | 24.5 | 0.240 |
| 1024 | 3e-04 | 6 | 1e-01 | 8 | 0.00866 ± 0.00042 | 0.00872 | 0.00891 | 0.00852 | 0.00947 | 0.838 | 0.812 | 1.269 | 21.5 | 0.273 |
| 1024 | 3e-04 | 12 | 1e-04 | 12 | 0.00682 ± 0.00000 | 0.00682 | 0.00679 | 0.00682 | 0.00913 | 0.055 | 0.089 | 1.000 | 25.4 | 0.207 |
| 1024 | 3e-04 | 12 | 3e-04 | 13 | 0.00682 ± 0.00000 | 0.00682 | 0.00680 | 0.00682 | 0.00913 | 0.094 | 0.118 | 1.000 | 25.4 | 0.207 |
| 1024 | 3e-04 | 12 | 1e-03 | 14 | 0.00682 ± 0.00001 | 0.00682 | 0.00679 | 0.00681 | 0.00913 | 0.156 | 0.170 | 1.000 | 25.4 | 0.207 |
| 1024 | 3e-04 | 12 | 3e-03 | 14 | 0.00679 ± 0.00002 | 0.00681 | 0.00676 | 0.00675 | 0.00909 | 0.233 | 0.238 | 0.996 | 25.5 | 0.207 |
| 1024 | 3e-04 | 12 | 1e-02 | 14 | 0.00689 ± 0.00007 | 0.00690 | 0.00686 | 0.00683 | 0.00921 | 0.342 | 0.334 | 1.009 | 25.4 | 0.209 |
| 1024 | 3e-04 | 12 | 3e-02 | 13 | 0.00693 ± 0.00014 | 0.00702 | 0.00690 | 0.00684 | 0.00926 | 0.483 | 0.464 | 1.015 | 25.1 | 0.215 |
| 1024 | 3e-04 | 12 | 1e-01 | 13 | 0.00704 ± 0.00026 | 0.00722 | 0.00700 | 0.00688 | 0.00947 | 0.679 | 0.665 | 1.031 | 25.1 | 0.212 |
| 1024 | 3e-04 | 24 | 1e-04 | 17 | 0.00682 ± 0.00000 | 0.00682 | 0.00680 | 0.00682 | 0.00913 | 0.029 | 0.075 | 1.000 | 25.4 | 0.207 |
| 1024 | 3e-04 | 24 | 3e-04 | 18 | 0.00682 ± 0.00000 | 0.00682 | 0.00680 | 0.00682 | 0.00913 | 0.050 | 0.086 | 1.000 | 25.4 | 0.207 |
| 1024 | 3e-04 | 24 | 1e-03 | 19 | 0.00682 ± 0.00000 | 0.00682 | 0.00680 | 0.00682 | 0.00913 | 0.088 | 0.113 | 1.000 | 25.4 | 0.207 |
| 1024 | 3e-04 | 24 | 3e-03 | 19 | 0.00682 ± 0.00000 | 0.00682 | 0.00680 | 0.00682 | 0.00913 | 0.144 | 0.159 | 1.000 | 25.4 | 0.207 |
| 1024 | 3e-04 | 24 | 1e-02 | 19 | 0.00683 ± 0.00001 | 0.00682 | 0.00680 | 0.00680 | 0.00913 | 0.234 | 0.240 | 1.001 | 25.5 | 0.207 |
| 1024 | 3e-04 | 24 | 3e-02 | 19 | 0.00683 ± 0.00002 | 0.00684 | 0.00680 | 0.00678 | 0.00912 | 0.349 | 0.345 | 1.000 | 25.4 | 0.208 |
| 1024 | 3e-04 | 24 | 1e-01 | 17 | 0.00687 ± 0.00006 | 0.00692 | 0.00685 | 0.00673 | 0.00916 | 0.521 | 0.511 | 1.007 | 25.1 | 0.211 |
| 2048 | 1e-04 | 3 | 0e+00 | 1 | 0.00391 ± 0.00000 | 0.00391 | 0.00392 | 0.00391 | 0.00416 | 0.002 | 0.057 | 1.000 | 41.6 | 0.098 |
| 2048 | 1e-04 | 3 | 1e-03 | 2 | 0.00465 ± 0.00004 | 0.00465 | 0.00465 | 0.00460 | 0.00525 | 0.301 | 0.295 | 1.191 | 40.8 | 0.110 |
| 2048 | 1e-04 | 3 | 3e-03 | 1 | 0.00440 ± 0.00000 | 0.00440 | 0.00440 | 0.00434 | 0.00464 | 0.419 | 0.398 | 1.128 | 47.0 | 0.088 |
| 2048 | 1e-04 | 3 | 1e-02 | 2 | 0.00779 ± 0.00055 | 0.00779 | 0.00799 | 0.00761 | 0.00865 | 0.544 | 0.490 | 1.994 | 35.0 | 0.181 |
| 2048 | 1e-04 | 6 | 1e-03 | 2 | 0.00405 ± 0.00006 | 0.00405 | 0.00403 | 0.00402 | 0.00439 | 0.290 | 0.289 | 1.037 | 41.3 | 0.101 |
| 2048 | 1e-04 | 6 | 1e-02 | 2 | 0.00504 ± 0.00030 | 0.00504 | 0.00506 | 0.00498 | 0.00579 | 0.470 | 0.449 | 1.291 | 40.8 | 0.115 |
| 2048 | 1e-04 | 12 | 1e-03 | 2 | 0.00392 ± 0.00000 | 0.00392 | 0.00393 | 0.00390 | 0.00418 | 0.202 | 0.206 | 1.003 | 41.6 | 0.098 |
| 2048 | 1e-04 | 12 | 1e-02 | 2 | 0.00418 ± 0.00016 | 0.00418 | 0.00419 | 0.00414 | 0.00456 | 0.392 | 0.374 | 1.069 | 40.5 | 0.105 |
| 2048 | 1e-04 | 24 | 1e-03 | 2 | 0.00392 ± 0.00000 | 0.00392 | 0.00393 | 0.00392 | 0.00419 | 0.133 | 0.142 | 1.004 | 41.6 | 0.098 |
| 2048 | 1e-04 | 24 | 3e-03 | 2 | 0.00391 ± 0.00001 | 0.00391 | 0.00392 | 0.00390 | 0.00417 | 0.192 | 0.195 | 1.001 | 41.6 | 0.098 |
| 2048 | 1e-04 | 24 | 1e-02 | 2 | 0.00393 ± 0.00003 | 0.00393 | 0.00395 | 0.00391 | 0.00420 | 0.291 | 0.285 | 1.007 | 40.9 | 0.100 |

---

## 5. Literature Context and What This Adds

- **Kulpa-Dybeł, Kowal, Otmianowska-Mazur, Lazarian, & Vishniac (2010)**, *Astronomy & Astrophysics* **514**, A26 (`doi:10.1051/0004-6361/200913218`, `arXiv:0909.1265`): studied 2D compressible, gas-pressure-dominated (`beta = 32`, `c_s = 4`) turbulent reconnection with open inflow/outflow boundaries and solenoidal random forcing driven around the midplane (numerical viscosity, `nu = 0`, in the PD/SD/RD scans). They **already reported** in 2D MHD that (i) the reconnection rate increases with forcing power as `V_r^{TB} ~ P_{inj}^{1/3}` at fixed `k_{inj} = 12` (Sect. 3.2.1), (ii) at fixed forcing power `P_{inj} = 0.1`, the rate scales with injection scale as `V_r^{TB} ~ l_{inj}^{2/3}` across `k_{inj} = 8`–`32` (Sect. 3.2.2; Table 1 model SD, where mean velocity amplitude `<|v|>` simultaneously decreases from `0.116` to `0.040`), and (iii) the resistivity dependence weakens with forcing power (`V_r^{TB} ~ eta_u^{1/3}` at `P_{inj} = 0.01` and `~ eta_u^{1/5}` at `P_{inj} = 0.1`, vs laminar `~ eta_u^{1/2}`, Sect. 3.2.3, model RD) while concluding that 2D turbulent reconnection remains resistivity-dependent and is not fast. **What this adds:** (a) comparing four injection scales (`k_f = 3, 6, 12, 24`) at **matched upstream `M_A,up ~ 0.45–0.52`** (`eta = 3e-4`, `n = 9–17` seeds/group; Welch `t = 6.14` on `R_win`, `6.53` on `R_ols`, `6.23` on `R_ej`, `3.65` on `R_late`, `7.70` on `R_peak` for `k_f = 3, eps = 1e-2` vs `k_f = 24, eps = 1e-1`), separating injection scale from velocity-amplitude co-variation present in fixed-power scans; (b) **inflow-only forcing** (`cos^8(y)` mask vanishing at the current sheets) in incompressible, explicit-dissipation `Pm = nu/eta = 1` pseudo-spectral MHD with multi-seed ensembles at `eta = 3e-4` and cross-checked flux/EMF/window observables; and (c) quantitative comparison of unweighted vs `k_f`-weighted `eps` and `M_A,up^2` control parameters with explicit leave-one-out diagnostics.
- **Loureiro, Uzdensky, Schekochihin, Cowley, & Yousef (2009)**, *MNRAS Lett.* **399**, L146–L150 (`arXiv:0904.0823`): demonstrated in 2D resistive MHD that background turbulence enhances reconnection above a critical forcing power `eps` and weakens the resistivity dependence relative to Sweet–Parker. **What this adds:** varying the *inflow* injection wavenumber `k_f` over a factor of `8` (`3` to `24`) and testing both matched-`M_A,up` ensembles at `eta = 3e-4` and one-parameter scalings on `37` forced groups, showing that unweighted `eps/eta` fails (`R^2 = -0.0015`) whereas `k_f`-weighted `eps/(k_f^2 * eta)` reaches `R^2 = +0.6954` and `M_A,up^2/(k_f^p * eta)` (`p = 1`–`1.5`) reaches `R^2 = 0.777`–`0.793` in-sample (while cross-`eta` collapse remains unestablished due to `n = 1–2` at `eta = 1e-4` and strong leave-one-out leverage of `k_f = 3, eps = 1e-2`).
- **Lazarian & Vishniac (1999)**, *ApJ* **517**, 700–718 (`astro-ph/9811037`, DOI `10.1086/307233`) and **Kowal, Lazarian, Vishniac, & Otmianowska-Mazur (2009)**, *ApJ* **700**, 63–85 (`arXiv:0903.2052`, DOI `10.1088/0004-637X/700/1/63`): 3D stochastic field-line wandering enables fast, resistivity-independent reconnection. **Boundary:** our runs are strictly 2D (no 3D field-line wandering along a guide direction), so the observed enhancement operates strictly through 2D inflow eddy/magnetic perturbations, sheet corrugation, and effective transport.
- **Matthaeus & Lamkin (1986)**, *Phys. Fluids* **29**, 2513–2534 (DOI `10.1063/1.866004`) and **Higashimori, Yokoi, & Hoshino (2013)**, *Phys. Rev. Lett.* **110**, 255001 (`arXiv:1305.6695`): early 2D turbulent reconnection and laminar vs turbulent-reconnection vs turbulent-diffusion regimes.
- **PC-1311 listed sources:** Cassak, Liu, & Shay (2017), *J. Plasma Phys.* **83**, 715830501 (`arXiv:1708.03449`, DOI `10.1017/S0022377817000666`); Ji et al. (2022), *Nat. Rev. Phys.* (`arXiv:2202.09004`); Stawarz et al. (2024), `arXiv:2407.20787`; Agudelo Rueda et al. (2024), *ApJ* **971**, 109 (`arXiv:2408.00894`), who found a scale-dependent amplitude threshold for disrupting plasmoids in 2D collisionless pair-plasma PIC. Also see Comisso & Bhattacharjee (2016), *J. Plasma Phys.* **82**, 595820601 (`arXiv:1609.02998`).

---

## 6. Honest Scope Limits

1. Strictly **2D incompressible resistive MHD** (`Pm = 1`, zero guide field, no Hall or kinetic effects, no 3D field-line wandering).
2. **Pre-asymptotic Lundquist numbers and transient averaging windows:** `S_pi = 1.05e4` and `3.14e4` (only a `3x` factor in `eta`) and finite `t_end = 60` (`R(t)` is still rising in both laminar controls, with `t_peak = 59.9, 60.0` and `frac_end = 0.207, 0.098`). Consequently, the laminar effective exponent ranges from `0.198` (`R_5–8.5%`) to `0.508` (`R_win`) to `0.715` (`R_late`) and `0.746` (`R_peak`), and `k_f = 24, eps = 1e-2` tracks the same window dependence (`0.197` to `0.741`); neither is a steady-state Sweet–Parker benchmark.
3. **Small sample sizes at `eta = 1e-4` and leave-one-out leverage:** `n = 1–2` per group and missing `eps = 3e-2, 1e-1` at `N = 2048` prevent strong significance claims on `alpha(k_f)` (at `k_f = 3, eps = 1e-2`, `n = 2` contributes `81.3%` of the variance, `df_WS = 1.51`; the earlier `> 5 sigma` statement is withdrawn) and prevent establishing cross-`eta` collapse (dropping the single `k_f = 3, eps = 1e-2` group reduces cross-`eta` `R^2` of `M_A^2/(k_f^p * eta)` from `0.710` to `0.203` for `p = 1`, `0.731` to `-0.071` for `p = 1.5`, and `0.723` to `-0.298` for `p = 2`).
4. **Control-parameter and exponent degeneracy:** `M_A^2/(k_f^p * eta)` gives nearly identical in-sample fits for `p = 1.0, 1.5, 2.0` (`R^2 = 0.777, 0.793, 0.779`), and `k_f`-weighted forcing power `eps/(k_f^2 * eta)` also attains `R^2 = 0.695` on the same 37 groups (only unweighted `eps/eta` fails at `R^2 = -0.0015`).
5. **Strong-forcing diagnostic limitation:** `k_f = 3, eps = 0.1` (`M_A,up = 0.969, dB_up = 0.898`) exhibits frequent `j`-sign flips and `+dF` jumps (`trap_err` median `+0.1502`, max `0.3314`), and `k_max * eta_K,loc = 0.92` is slightly marginal in the forcing strip.
6. **Non-prominence-filtered `nX1/nX2`** in `solve.cpp` (lines 166–167) is excluded from all conclusions.
7. **Forcing-strip transport:** Turbulence is injected in `cos^8(y)` strips centered `pi/2` from the current sheets; `M_A,up` and `dB_up` are measured in `|cos(y)| >= cos(0.5)` rather than immediately outside the diffusion region.

---

## 7. Independent Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Pure Python 3 stdlib (no third-party dependencies). Verifies SHA-256 hashes of all 16 gzip-compressed shards and `data/solve.cpp.gz`, checks exact flux identity `F = psi_X1 - psi_X2`, recomputes every case and group observable from raw time series, checks laminar and `k_f = 24` averaging-window sensitivities, matched-`M_A` / matched-`eps` comparisons (including `df_WS`), and 8-model scaling + leave-one-out cross-`eta` `R^2`, and rejects **7/7** in-memory fail-closed tamper tests perturbing real observables. Byte-identical across consecutive runs (`check_output.txt` SHA-256 `2bf2744cfd94ed59601b711e749dfa42754b4caf9d3696268d24337d94f50ea7`).
