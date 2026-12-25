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

### 3.1 Laminar controls match Sweet–Parker scaling

- `eta = 3e-4, N = 1024` (`S_pi = 10,472`): `R_win = 0.006823`, `R_peak = 0.009949`, `t_05 = 25.4`, `frac_end = 0.207`, `trap_err = -8.28e-06`.
- `eta = 1e-4, N = 2048` (`S_pi = 31,416`): `R_win = 0.003905`, `R_peak = 0.004385`, `t_05 = 41.6`, `frac_end = 0.098`, `trap_err = -2.00e-07`.
- Ratio `R_lam(3e-4) / R_lam(1e-4) = 1.74706`, within `0.87%` of the Sweet–Parker prediction `sqrt(3) = 1.73205`.

### 3.2 Injection wavenumber `k_f` controls enhancement beyond both `eps` and `M_A,up`

**Matched forcing power (`eps = 1e-2`), effective resistivity exponent `R_win ~ eta^alpha` (`alpha = log(R(3e-4)/R(1e-4)) / log(3)`):**

| `k_f` | `R(3e-4)` mean ± SEM (`n`) | `R/R_lam` | `R(1e-4)` mean ± SEM (`n`) | `R/R_lam` | `R(3e-4)/R(1e-4)` | `alpha ± SE` |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0.00873 ± 0.00029 (14) | 1.279 | 0.00779 ± 0.00055 (2) | 1.994 | 1.1205 | **0.104 ± 0.071** |
| 6 | 0.00678 ± 0.00027 (9) | 0.994 | 0.00504 ± 0.00030 (2) | 1.291 | 1.3450 | **0.270 ± 0.066** |
| 12 | 0.00689 ± 0.00007 (14) | 1.009 | 0.00418 ± 0.00016 (2) | 1.069 | 1.6493 | **0.455 ± 0.037** |
| 24 | 0.00683 ± 0.00001 (19) | 1.001 | 0.00393 ± 0.00003 (2) | 1.007 | 1.7361 | **0.502 ± 0.007** |

At `k_f = 3`, `alpha = 0.104 ± 0.071` departs from Sweet–Parker (`0.500`) by `> 5 sigma` (while `k_f = 24` recovers exact Sweet–Parker `0.502 ± 0.007`). At fixed `eps = 1e-2` and `eta = 3e-4`, Welch `t(k_f = 3 vs 24) = 6.44`.

**Matched upstream Alfvén Mach number (`M_A,up ~ 0.45–0.52`, `eta = 3e-4, N = 1024`):**
- `k_f = 3, eps = 1e-2` (`n = 14`, `M_A,up = 0.514`, `dB_up = 0.476`): `R_win = 0.00873 ± 0.00029` (`1.279x` laminar).
- `k_f = 6, eps = 1e-2` (`n = 9`, `M_A,up = 0.447`, `dB_up = 0.427`): `R_win = 0.00678 ± 0.00027` (`0.994x` laminar).
- `k_f = 12, eps = 3e-2` (`n = 13`, `M_A,up = 0.483`, `dB_up = 0.464`): `R_win = 0.00693 ± 0.00014` (`1.015x` laminar).
- `k_f = 24, eps = 1e-1` (`n = 17`, `M_A,up = 0.521`, `dB_up = 0.511`): `R_win = 0.00687 ± 0.00006` (`1.007x` laminar).
- Welch `t(k_f = 3, eps = 1e-2 vs k_f = 24, eps = 1e-1) = 6.14`.

The same ordering holds at `eta = 1e-4, N = 2048` around `M_A,up ~ 0.29–0.30`: `k_f = 3, eps = 1e-3` (`1.191x`), `k_f = 6, eps = 1e-3` (`1.037x`), `k_f = 24, eps = 1e-2` (`1.007x`).

### 3.3 One-parameter eddy-diffusivity scaling comparison (`37` forced group means, excluding `k_f = 3, eps = 0.1`)

We fit `R_win / R_lam = sqrt(1 + c * X)` by ordinary least squares on `(R_win / R_lam)^2 - 1 = c * X`, and test out-of-sample cross-`eta` prediction by fitting `c` only on `eta = 3e-4` (`27` groups) and predicting `eta = 1e-4` (`10` groups):

| Candidate control parameter `X` | `c` | `R^2` (`R/R_lam`, 37 groups) | Cross-`eta` `R^2` (`eta = 1e-4`) |
|---|---:|---:|---:|
| `eps / eta` (power only, no `k_f`) | `1.816e-3` | `-0.0015` | `-0.2052` |
| `M_A^2 / eta` (amplitude only, no `k_f`) | `4.148e-4` | `+0.5184` | `+0.4112` |
| `M_A^2 / (k_f^{0.5} * eta)` | `1.000e-3` | `+0.6976` | `+0.6199` |
| `M_A^2 / (k_f * eta)` | `2.008e-3` | `+0.7768` | `+0.7102` |
| `M_A^2 / (k_f^{1.5} * eta)` | `3.694e-3` | `+0.7927` | `+0.7314` |
| `M_A^2 / (k_f^2 * eta)` | `6.532e-3` | `+0.7786` | `+0.7234` |

The `M_A^2 / (k_f * eta)` scaling has a natural physical interpretation as the ratio of an Alfvén-time eddy diffusivity `D_A = u_rms^2 / (k_f v_A) = M_A^2 / k_f` to microscopic resistivity `eta` (with mixing prefactor `c ~ 2e-3`), and far outperforms both `eps/eta` and `M_A^2/eta`. However, `p = 1.0`, `1.5`, and `2.0` in `M_A^2 / (k_f^p * eta)` are statistically close (`R^2 = 0.777`–`0.793`) across only four `k_f` values and two `eta` values, so we do **not** claim a unique exponent `p`. (A free 3-exponent log-log regression on the `10` groups with `R_win/R_lam > 1.05` gives `ln[(R/R_lam)^2 - 1] = -4.04 + 2.06 ln M_A - 1.04 ln k_f - 0.73 ln eta`, `R^2 = 0.632`.)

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

- **Loureiro, Uzdensky, Schekochihin, Cowley, & Yousef (2009)**, *MNRAS Lett.* **399**, L146–L150 (`arXiv:0904.0823`): demonstrated in 2D resistive MHD that background turbulence enhances reconnection above a critical forcing power `eps` and weakens the resistivity dependence relative to Sweet–Parker. **What this adds:** an explicit multi-seed ensemble (`n = 7–19` at `eta = 3e-4`, `n = 1–2` at `eta = 1e-4`) varying the *inflow* injection wavenumber `k_f` over a factor of `8` (`3` to `24`) independently of `eps` and `M_A,up`, directly showing that `eps` alone fails to organize the transition (`R^2 = -0.0015`) whereas scale-weighted `M_A,up^2 / (k_f^p * eta)` (`p = 1`–`1.5`) collapses both `eta` regimes (`R^2 = 0.777`–`0.793`).
- **Lazarian & Vishniac (1999)**, *ApJ* **517**, 700–718 (`astro-ph/9811037`, DOI `10.1086/307233`) and **Kowal, Lazarian, Vishniac, & Otmianowska-Mazur (2009)**, *ApJ* **700**, 63–85 (`arXiv:0903.2052`, DOI `10.1088/0004-637X/700/1/63`): 3D stochastic field-line wandering enables fast, resistivity-independent reconnection. **Boundary:** our runs are strictly 2D (no 3D field-line wandering along a guide direction), so the observed enhancement operates strictly through 2D inflow eddy/magnetic perturbations, sheet corrugation, and effective transport.
- **Matthaeus & Lamkin (1986)**, *Phys. Fluids* **29**, 2513–2534 (DOI `10.1063/1.866004`) and **Higashimori, Yokoi, & Hoshino (2013)**, *Phys. Rev. Lett.* **110**, 255001 (`arXiv:1305.6695`): early 2D turbulent reconnection and laminar vs turbulent-reconnection vs turbulent-diffusion regimes.
- **PC-1311 listed sources:** Cassak, Liu, & Shay (2017), *J. Plasma Phys.* **83**, 715830501 (`arXiv:1708.03449`, DOI `10.1017/S0022377817000666`); Ji et al. (2022), *Nat. Rev. Phys.* (`arXiv:2202.09004`); Stawarz et al. (2024), `arXiv:2407.20787`; Agudelo Rueda et al. (2024), *ApJ* **971**, 109 (`arXiv:2408.00894`), who found a scale-dependent amplitude threshold for disrupting plasmoids in 2D collisionless pair-plasma PIC. Also see Comisso & Bhattacharjee (2016), *J. Plasma Phys.* **82**, 595820601 (`arXiv:1609.02998`).

---

## 6. Honest Scope Limits

1. Strictly **2D incompressible resistive MHD** (`Pm = 1`, zero guide field, no Hall or kinetic effects, no 3D field-line wandering).
2. **Pre-asymptotic Lundquist numbers** (`S_pi = 1.05e4` and `3.14e4`, only a `3x` factor in `eta`) and **finite run time `t_end = 60`** (laminar controls are still rising in `R(t)`, with `frac_end = 0.207` and `0.098`, not steady-state Sweet–Parker or mature plasmoid cascades).
3. **Small sample sizes at `eta = 1e-4`** (`n = 1–2` per group) and **missing `eps = 3e-2, 1e-1` at `N = 2048`**, limiting statistical precision on `alpha(k_f)` and `eta`-scaling exponents.
4. **Exponent degeneracy:** `M_A^2/(k_f^p * eta)` gives nearly identical fits for `p = 1.0, 1.5, 2.0` (`R^2 = 0.777, 0.793, 0.779`).
5. **Strong-forcing diagnostic limitation:** `k_f = 3, eps = 0.1` (`M_A,up = 0.969, dB_up = 0.898`) exhibits frequent `j`-sign flips and `+dF` jumps (`trap_err` median `+0.1502`, max `0.3314`), and `k_max * eta_K,loc = 0.92` is slightly marginal in the forcing strip.
6. **Non-prominence-filtered `nX1/nX2`** in `solve.cpp` (lines 166–167) is excluded from all conclusions.
7. **Forcing-strip transport:** Turbulence is injected in `cos^8(y)` strips centered `pi/2` from the current sheets; `M_A,up` and `dB_up` are measured in `|cos(y)| >= cos(0.5)` rather than immediately outside the diffusion region.

---

## 7. Independent Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Pure Python 3 stdlib (no third-party dependencies). Verifies SHA-256 hashes of all 16 gzip-compressed shards and `data/solve.cpp.gz`, checks exact flux identity `F = psi_X1 - psi_X2`, recomputes every case and group observable from raw time series, checks laminar Sweet–Parker scaling, matched-`M_A` / matched-`eps` comparisons, and scaling-model `R^2`, and rejects **7/7** in-memory fail-closed tamper tests perturbing real observables. Byte-identical across consecutive runs (`check_output.txt` SHA-256 `6f481c6fafd6140f26276eea3d3c371ce8d0c2576223743042515d369f195db8`).
