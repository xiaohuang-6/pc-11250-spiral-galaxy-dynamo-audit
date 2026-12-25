# PC-11250: Complete Audit, Numerical Repair, and DNS-Resolved Analysis

**Submission type:** Partial result (strictly scoped) for `PC-11250` (*Dynamo contributions to magnetic-field growth during spiral-galaxy assembly*).

## 1. Shared `fam00` Solver Lineage

The original C++17 / OpenMP / FFTW3 solver packaged for `PC-11250` (`data/solve.cpp.gz`, decompressed size **14,881 bytes**, `sha256: 098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`) is **byte-identical** to the shared `fam00` 3D pseudospectral solver previously audited in:
- `PC-10640` (`https://github.com/OpenRSI-Foundation/physics-commons/issues/7319`)
- `PC-7947` (`https://github.com/OpenRSI-Foundation/physics-commons/issues/7332`)
- `PC-12231` (`https://github.com/OpenRSI-Foundation/physics-commons/issues/7333`)
- `PC-11217` (`https://github.com/OpenRSI-Foundation/physics-commons/issues/7342`)

For `PC-11250` (`case 11250`), `solve.cpp` sets:
- `magnetic = true`, `linear = false` (Lorentz feedback enabled), `drag = 0`, `kf = 5`, `nu = 0.005`, `eps = 0.25`, `seedB = 0.02`, initial kinetic energy `Ek(0) = 0.35` (`Eb(0) = 2e-4`, `initial = 0.3502`), `T = 35` over 28 samples (`dt <= 0.025`).
- `u = case % 4 in {0, 1, 2, 3}` sets `eta = 0.005 / 2^u`, giving `Pm = nu / eta in {1, 2, 4, 8}`.
- `v = case // 4 in {0, 1}` jointly toggles **both** `helical = (v == 1)` and `2*Omega = f = 5 * v`.

## 2. Numerical & Diagnostic Audit of `solve.cpp`

### 2.1 Verified Soundness of the Core PDE Discretization
- Exact `kz = 0` Hermitian symmetry (`herm_max = 0`), incompressibility (`div_u_max = 3.10e-17`), solenoidal induction (`div_b_max = 2.64e-18`), exact Parseval `<|J|^2>` (`rel_err = 2.75e-15`), exact maximal positive kinetic helicity injection (`H_k / (2 <k> E_k) = 1` for helical forcing), and correct induction sign `curl(u x B)` and magnetic helicity `<A . B> = sum w Re(B_k^* . (i k x B_k)) / k^2`.
- Ideal-MHD (`nu = eta = eps = 0`, `n = 24, T = 0.5`) Williamson RK3 integration (`maxdt = 0.02 -> 0.01`) conserves both total energy and magnetic helicity at exact third order:
  - `|dE|: 4.492e-7 -> 5.670e-8` (ratio **`7.922x`**, theoretical `8.0x`)
  - `|dHm|: 1.503e-7 -> 1.883e-8` (ratio **`7.982x`**, theoretical `8.0x`)

### 2.2 Defect #1 (Shared `fam00`, Fixed): 1st-Order Forward-Euler Dissipation Integrals
In `solve.cpp` line 193, `vis`, `res`, and `fric` are accumulated only at `stage == 0` with forward Euler (`dt * nu * k^2 * |u_k|^2`). Although noted in the problem's companion README as first-order integrals, because velocity kicks `perturb(0, eps*dt)` occur at the *end* of each step, `stage == 0` systematically samples velocity at its post-kick peak. Consequently:
- **`512 / 512`** original runs finish at `t = 35` with strictly **positive** `budget_error` (`max|budget_error| = 1.205e-2`, `max_rel = 1.318e-3`).
- Upgrading `vis`, `res`, `fric`, plus new mode-split magnetic energy (`cum_Tb_low/high`, `cum_res_low/high`) and magnetic helicity (`cum_Hm_diss = -2*eta*<J.B>`, `cum_Hm_trans_low`) integrals to matching 3rd-order Williamson (1980) RK3 in `data/solve_fixed.cpp.gz` yields:
  - Deterministic `selftest` (`n = 24, eps = 0, 2*Omega = 5, T = 1.0`): **`51.1x`** total error reduction (`1.078e-3 -> 2.109e-5`), with exact `O(dt^3)` convergence on `dt = 0.02 -> 0.01` (`tot: 8.036x`, `eblow: 8.077x`, `Hm: 8.085x`, `Hm_low: 8.096x`).
  - Differential check against unmodified `solve.cpp` (`n = 24, T = 0.45`): `solve_fixed` with `rk3_diss = false` matches `solve.cpp` to print precision (`|Ek_orig - Ek_fe| = 1.00e-10` Case 0, `4.00e-10` Case 4; `|Hm_low_orig - Hm_low_fe| <= 1.00e-15`; `|budget_error_orig - budget_error_fe| <= 4.00e-13`). Enabling `rk3_diss = true` leaves state variables bit-identical (`|Ek_fe - Ek_rk3| = 0`) while cutting errors by:
    - Case 0 (`2*Omega = 0`): `29.3x` total (`-1.836e-4 -> -6.268e-6`), **`949.5x`** `Eb_low`, `211.1x` `Eb_high`, **`514.3x`** `Hm_low`.
    - Case 4 (`2*Omega = 5`): `4.53x` total (`+1.188e-4 -> -2.620e-5`), **`255.0x`** `Eb_low`, `127.0x` `Eb_high`, **`54.9x`** `Hm_low`.
  - Note on stochastic `dt -> dt/2` tests: halving `maxdt` with random Euler-Maruyama forcing calls `perturb(0, eps*dt)` twice as frequently (altering the stochastic sample path), so true `O(dt^3)` scaling must be evaluated deterministically (`eps = 0`).

### 2.3 Finding #2 (New): Explicit RK3 Coriolis Inertial-Wave Damping (`O((2 Omega)^4 dt^3)`)
Even with 3rd-order RK3 dissipation integrals, rotating runs (`2*Omega = 5`) exhibit strictly **negative** `budget_error ~ -6e-4` over `T = 45` (`A_h0_f5`: `-6.18e-4`, `A_h1_f5`: `-5.79e-4`) — roughly **20–80x larger** than non-rotating runs (`A_h0_f0`: `-3.14e-5`, `A_h1_f0`: `-7.60e-6`). Deterministic tests (`n = 24, eps = 0, T = 2.0, nu = eta = 0.012`) isolate the exact mechanism:
- `2*Omega = 5`: `budget_error = -5.683e-5` (`maxdt = 0.025`) -> `-7.094e-6` (`0.0125`, ratio **`8.010x`**) -> `-8.855e-7` (`0.00625`, ratio **`8.011x`**).
- `2*Omega = 0`: `budget_error = -5.332e-8` (`0.025`) -> `-6.622e-9` (`0.0125`, ratio **`8.053x`**).
- Ratio `(2*Omega = 5) / (2*Omega = 0)` = **`1,065.7x`**, matching the exact linear RK3 stability modulus for pure inertial oscillations `|g(i z)|^2 = 1 - z^4 / 12 + O(z^6)` (`z = omega dt`, `omega = 2*Omega |k_z| / |k|`). Magnetic sub-budgets remain unaffected (`|eblow_budget_error| <= 4e-8`, `|Hm_budget_error| <= 8e-7`). In the original `PC-11250` archive, this negative Coriolis drift partially cancelled the larger positive forward-Euler dissipation bias in Cases 4–7 (explaining why `mean_end_berr` is `+3.3e-3` to `+7.3e-3` in Cases 4–7 vs `+4.8e-3` to `+1.18e-2` in Cases 0–3).

### 2.4 Finding #3 (Shared `fam00` + `PC-11250`-Specific): Integer-Rounded Shell Binning & `|k|^2 = 20` Boundary Leak
1. **Dissipation undercount from `round(|k|)`:** Because spherical shell density scales as `4*pi*r^2`, modes rounded to integer shell `k0` satisfy `E[|k|^2 | round(|k|) = k0] = k0^2 + 5/12 + O(k0^-2) > k0^2`. Exact enumeration gives `mean(round(|k|)^2) / mean(|k|^2) = 0.950864` (**`-4.914%`**) in the `kf = 5` forcing band (374 modes) and `0.959732` (**`-4.027%`**) in the `kf = 4` band (218 modes). Across the 512 original `PC-11250` runs, `2*nu*sum(k^2 Eu_k) / (d(viscous)/dt)` undercounts exact viscous dissipation by **`1.06%–1.85%`** (`0.9815–0.9894`), smaller than `PC-11217`'s `3.7%–7.4%` at `kf = 2, 3` because `5/12` shrinks relative to `k^2` at `kf = 5`. In our exact snapshot diagnostics (`solve_fixed.cpp.gz`, `kf = 4`), `eps_nu_bin / eps_nu_exact = 0.9733–0.9824` (`-1.76%` to `-2.67%`).
2. **`|k|^2 = 20` forcing-band leak into bin `k = 4`:** `solve.cpp` defines `Eb_low` and `Hm_low` using `|k|^2 <= (kf - 0.6)^2 = 19.36` (364 modes, `|k|^2 <= 19`), whereas `Eb_k` and `Tb_k` bin by `round(|k|)`. The **24 modes with `|k|^2 = 20`** (`|k| = 4.472`) satisfy **both** `||k| - 5| = 0.528 <= 0.55` (inside the forcing band!) and `round(|k|) = 4`. Thus `sum(Eb_k[0..4]) / Eb_low = 1.0543–1.0606` (**+5.4% to +6.1%**) across nonhelical Cases 0–3 and **`1.0223–1.0274`** (**+2.2% to +2.7%**) across rotating-helical Cases 4–7 at `t = 35`. `solve_fixed.cpp.gz` fixes this by recording exact mode-split `Tb_low_s2`, `Tb_high_s2`, and cumulative `cum_Tb_low`, `cum_Tb_high`.

### 2.5 Finding #4 (Design Confound): `helical` and `2*Omega` Are Coupled in `PC-11250`
In `solve.cpp` lines 27 and 44, `v = 0` sets `(helical = false, 2*Omega = 0)` (Cases 0–3) while `v = 1` sets `(helical = true, 2*Omega = 5)` (Cases 4–7). The original archive therefore cannot separate the effect of kinetic helicity from the effect of Coriolis rotation.

## 3. Forensic Resolution Audit of the 512-Run Original Archive

All 512/512 runs completed (`failed = 0`, `reached_target = true`, `div_max <= 1.364e-15`). Late-window (`t >= 20`) viscous and ohmic dissipation rates give `k_eta = (eps_nu / nu^3)^(1/4)`, `k_B = k_eta * sqrt(Pm)`, and `k_max = (n - 1) // 3` (`23` for `n = 72`, `31` for `n = 96`). **0 of 16 `(case, n)` groups meet DNS resolution (`k_max/k_eta >= 1.2` and `k_max/k_B >= 1.2`):**

| Case | `n` | `Pm` | `2*Omega` | `k_max/k_eta` | `k_max/k_B` | `tail(k^2 Eb)` | `diss_b(k>k_max)` | `gB[1.25-3.75]` | `gBL[20-35]` | `Eb(35)` | `Eb_low/Eb` | `Hm_low(35)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 72 | 1 | 0 | 0.618 | 0.618 | 1.000 | 0.392 | +0.0480 +/- 0.0027 | +0.0317 | 0.0064 | 0.076 | +0.00000 |
| 0 | 96 | 1 | 0 | 0.832 | 0.832 | 0.959 | 0.230 | +0.0311 +/- 0.0026 | +0.0302 | 0.0051 | 0.083 | -0.00000 |
| 1 | 72 | 2 | 0 | 0.672 | 0.476 | 1.000 | 0.450 | +0.2515 +/- 0.0021 | +0.0079 | 0.0587 | 0.068 | -0.00000 |
| 1 | 96 | 2 | 0 | 0.907 | 0.641 | 1.000 | 0.316 | +0.1768 +/- 0.0020 | +0.0145 | 0.0532 | 0.071 | -0.00001 |
| 2 | 72 | 4 | 0 | 0.669 | 0.335 | 1.000 | 0.520 | +0.4643 +/- 0.0015 | +0.0013 | 0.0899 | 0.051 | +0.00007 |
| 2 | 96 | 4 | 0 | 0.917 | 0.458 | 1.000 | 0.409 | +0.3426 +/- 0.0016 | +0.0040 | 0.0837 | 0.053 | -0.00004 |
| 3 | 72 | 8 | 0 | 0.649 | 0.230 | 1.000 | 0.565 | +0.5936 +/- 0.0014 | +0.0005 | 0.1124 | 0.039 | -0.00001 |
| 3 | 96 | 8 | 0 | 0.890 | 0.315 | 1.000 | 0.479 | +0.4945 +/- 0.0015 | +0.0014 | 0.1038 | 0.041 | -0.00001 |
| 4 | 72 | 1 | 5 | 0.702 | 0.702 | 0.822 | 0.192 | +0.1397 +/- 0.0035 | +0.0479 | 0.1415 | 0.360 | -0.04213 |
| 4 | 96 | 1 | 5 | 0.951 | 0.951 | 0.372 | 0.084 | +0.1292 +/- 0.0034 | +0.0471 | 0.1403 | 0.369 | -0.04326 |
| 5 | 72 | 2 | 5 | 0.690 | 0.488 | 1.000 | 0.305 | +0.3002 +/- 0.0039 | +0.0308 | 0.1470 | 0.275 | -0.03327 |
| 5 | 96 | 2 | 5 | 0.942 | 0.666 | 0.790 | 0.181 | +0.2527 +/- 0.0034 | +0.0320 | 0.1430 | 0.279 | -0.03261 |
| 6 | 72 | 4 | 5 | 0.667 | 0.333 | 1.000 | 0.414 | +0.4702 +/- 0.0045 | +0.0271 | 0.1501 | 0.200 | -0.02360 |
| 6 | 96 | 4 | 5 | 0.914 | 0.457 | 1.000 | 0.297 | +0.3889 +/- 0.0037 | +0.0274 | 0.1423 | 0.198 | -0.02102 |
| 7 | 72 | 8 | 5 | 0.645 | 0.228 | 1.000 | 0.491 | +0.5887 +/- 0.0043 | +0.0246 | 0.1531 | 0.147 | -0.01597 |
| 7 | 96 | 8 | 5 | 0.883 | 0.312 | 1.000 | 0.390 | +0.5140 +/- 0.0038 | +0.0245 | 0.1443 | 0.146 | -0.01434 |

Key forensic findings:
1. **Severe under-resolution and cubic-corner pile-up:** `tail(k^2 Eb) = 1.000` in **13 / 16** groups. Because dealiasing is componentwise (`max(|k_i|) < n/3`), `8.4%–56.5%` of binned Ohmic dissipation sits in anisotropic cube corners with rounded bin `k > k_max` (up to **47.9%** at Case 3, `n = 96`, and **56.5%** at `n = 72`).
2. **Spurious growth-rate inflation at `n = 72`:** Going from `n = 72` to `n = 96`, early kinematic growth rates `gB[1.25-3.75]` drop by **`-35%`** (Case 0), **`-30%`** (Case 1), **`-26%`** (Case 2), **`-17%`** (Case 3), **`-8%`** (Case 4), **`-16%`** (Case 5), **`-17%`** (Case 6), and **`-13%`** (Case 7) — i.e., under-resolved `n = 72` inflates `gB` by **`+8%` to `+54%`**!
3. **Bihelical signature and incomplete saturation at `t = 35`:** Consistent with Brandenburg (2001, `astro-ph/0006186`), positive kinetic helicity forcing generates negative large-scale magnetic helicity (`Hm_low < 0`, `|Hm_low|/(2 Eb_low) = 0.34–0.41`) and positive small-scale helicity (`Hm_high > 0`), whereas nonhelical Cases 0–3 stay at `Hm_low ~ 0` (`|Hm_low|/(2 Eb_low) ~ 0.014`). However, all helical runs (`Cases 4–7`) are **still growing** at `t = 35` (`gBL[20-35] = +0.0245` to `+0.0479`), far short of the resistive saturation timescale `t_res = 1/(2 eta k_1^2) = 100` (`Pm = 1`) to `800` (`Pm = 8`).

## 4. DNS-Resolved `solve_fixed.cpp.gz` Ensemble (40 Runs, 10 Configs, All `k_max/k_eta >= 1.2` and `k_max/k_B >= 1.2`, Min `1.2498`)

All 40 runs (`kf = 4, eps = 0.06, drag = 0, seedB = 0.02, T = 45, 4 paired reps`) pass `failed = 0`, `max_herm_err <= 1e-14`, `max_div_u, max_div_b <= 1e-14`, exact shellwise magnetic-helicity realizability `|Hm_k| <= 2 Eb_k / max(k-0.5, 0.5)`, `|eblow_budget_error| <= 7.42e-8`, and `|Hm_budget_error| <= 1.09e-6`:

| Config | `n` | `Pm` | `2*Omega` | `h` | `lin` | `Re_L` | `Rm_L` | `k_max/k_eta` | `k_max/k_B` | `tail(k^2 Eb)` | `corner_b` | `gB[6-27]` | `gBL[6-27]` | `Eb(45)` | `Eb_low/Eb` | `Hm_low(45)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `A_h0_f0_n64` | 64 | 1 | 0 | 0 | 0 | 14.6 | 14.6 | 1.535 | 1.535 | 0.104 | 0.027 | -0.0621 +/- 0.0026 | -0.0609 | 1.15e-6 | 0.238 | +3.0e-9 |
| `A_h0_f5_n64` | 64 | 1 | 5 | 0 | 0 | 17.2 | 17.2 | 1.527 | 1.527 | 0.050 | 0.011 | -0.0697 +/- 0.0061 | -0.0640 | 3.65e-7 | 0.342 | +3.6e-9 |
| `A_h1_f0_n64` | 64 | 1 | 0 | 1 | 0 | 12.5 | 12.5 | 1.719 | 1.719 | 0.022 | 0.006 | +0.0872 +/- 0.0023 | +0.0953 | 4.14e-2 | 0.495 | -2.37e-2 |
| `A_h1_f5_n64` | 64 | 1 | 5 | 1 | 0 | 20.0 | 20.0 | 1.534 | 1.534 | 0.031 | 0.007 | +0.0372 +/- 0.0042 | +0.0491 | 6.49e-3 | 0.480 | -2.61e-3 |
| `A_h1_f0_kin_n64` | 64 | 1 | 0 | 1 | 1 | 16.6 | 16.6 | 1.544 | 1.544 | 0.086 | 0.021 | +0.0956 +/- 0.0033 | +0.1013 | 9.12e-1 | 0.315 | -2.16e-1 |
| `B_pm2_nl_n64` | 64 | 2 | 5 | 1 | 0 | 11.4 | 22.7 | 1.890 | 1.336 | 0.057 | 0.014 | +0.0199 +/- 0.0067 | +0.0377 | 3.90e-3 | 0.396 | -1.33e-3 |
| `B_pm2_kin_n64` | 64 | 2 | 5 | 1 | 1 | 11.7 | 23.4 | 1.870 | 1.322 | 0.073 | 0.017 | +0.0204 +/- 0.0068 | +0.0382 | 5.24e-3 | 0.378 | -1.57e-3 |
| `B_pm4_h1_f5_n64` | 64 | 4 | 5 | 1 | 0 | 5.9 | 23.6 | 2.550 | 1.275 | 0.047 | 0.012 | -0.0084 +/- 0.0034 | +0.0154 | 4.03e-4 | 0.431 | -1.50e-4 |
| `B_pm4_h0_f0_n64` | 64 | 4 | 0 | 0 | 0 | 5.8 | 23.2 | 2.581 | 1.291 | 0.226 | 0.063 | -0.0141 +/- 0.0030 | -0.0135 | 1.04e-4 | 0.148 | +8.0e-7 |
| `C_h1_f0_n48` | 48 | 1 | 0 | 1 | 0 | 12.1 | 12.1 | 1.250 | 1.250 | 0.142 | 0.043 | +0.0843 +/- 0.0015 | +0.0920 | 3.95e-2 | 0.508 | -2.24e-2 |

Main scientific findings from the resolved runs:
1. **Disentangling the helicity–rotation confound (`A_*`, `Pm = 1`):** Kinetic helicity alone (`h = 1, 2*Omega = 0`) drives the entire `alpha^2` dynamo (`gB = +0.0872`, `Eb(45) = 0.0414`, `Eb_low/Eb = 0.495`). Rotation alone (`h = 0, 2*Omega = 5`) leaves `Hk_rel = 0.000` and decays (`gB = -0.0697`), matching `(h = 0, 2*Omega = 0)` (`-0.0621`). Adding rotation to helical forcing **suppresses** the `alpha^2` growth rate by **`57%`** (`+0.0872 -> +0.0372`, `Eb(45)` drops `6.4x`), consistent with inertial waves / Coriolis decorrelation reducing the effective turbulent correlation time and relative helicity (`Hk_rel: +0.957 -> +0.906`).
2. **Paired kinematic vs. nonlinear Lorentz quenching:** At `Pm = 1, h = 1, 2*Omega = 0`, Lorentz back-reaction cuts `Eb(45)` by **`22.0x`** (`0.9117 -> 0.0414`), suppresses `Ek` (`0.1488 -> 0.0909`), and shifts the magnetic spectrum strongly toward large scales (`Eb_low/Eb: 0.315 -> 0.495`). At `Pm = 2, h = 1, 2*Omega = 5`, where `Eb/Ek` only reaches `3.1%` at `t = 45`, quenching is just beginning (`Eb: 5.24e-3 -> 3.90e-3`, `-25.5%`). (Note: total `Ek + Eb` is intentionally not conserved in `linear = 1` kinematic runs because Lorentz work `-u . (J x B)` is omitted; magnetic energy and helicity sub-budgets still close to `<= 3.6e-8` and `<= 7.4e-7`.)
3. **Scale-by-scale velocity-band induction (`Tb_band_split`):** In `A_h1_f0_n64` during early growth (`t = 15`), `u_force` supplies **`+7.3e-5` (`72%`)** of induction work into `B_low` and `u_low` supplies **`+2.8e-5` (`28%`)**, with `u_high` negligible. At nonlinear saturation (`t = 45`), `u_force -> B_low` remains strongly positive (`+3.73e-3`) while both `u_low` (`-2.96e-4`) and `u_high` (`-9.37e-4`) act as nonlinear drains on `B_low`. By contrast, in rotating `A_h1_f5_n64` at `t = 45`, inverse-cascaded `u_low` provides `+4.66e-4` (`58%`) of the net `B_low` induction work vs `+3.50e-4` (`44%`) from `u_force`.
4. **Low-`Re`, moderate-`Pm` resolved regime (`B_pm4_*`):** At `Re_L = 5.8–5.9, Rm_L = 23.2–23.6, Pm = 4`, the nonhelical small-scale dynamo remains subcritical (`gB = -0.0141 +/- 0.0030`, consistent with the elevated critical `Rm_c` at low `Re`; Schekochihin et al. 2004, `astro-ph/0312046`), whereas helical forcing sustains positive large-scale growth (`gBL = +0.0154 +/- 0.0023`, `Hm_low = -1.50e-4`). Even at `k_max/k_B = 1.29`, the nonhelical `Pm = 4` run retains `tail(k^2 Eb) = 0.226` (`corner_b = 0.063`) because folded fields accumulate energy near `k_B`, highlighting that small-scale dynamos require higher `k_max/k_B` than `alpha^2` dynamos.
5. **Grid convergence once resolved (`C_h1_f0_n48` vs `A_h1_f0_n64`):** Raising `k_max/k_B` from `1.250` (`n = 48`) to `1.719` (`n = 64`) shifts `gB` by only `+3.4%` (`+0.0843 -> +0.0872`, `1.06 sigma`), `gBL` by `+3.6%` (`+0.0920 -> +0.0953`, `0.73 sigma`), `Eb(45)` by `+4.7%`, and `Eb_low(45)` by `+2.3%`, while reducing `corner_b` from `4.29%` to `0.57%` — contrasting sharply with the `8%–54%` shifts in the under-resolved original archive.

## 5. Astrophysical Scope Limitations (What Remains Open)

This submission is strictly a **partial result** and does **not** quantify magnetic-energy budgets during spiral-galaxy assembly (`PC-11250`). The periodic, incompressible (`div u = 0`) box excludes every non-turbulent galactic assembly mechanism named in the problem statement:
- **No gas compression** (`div u = 0`, no supersonic ISM turbulence, shocks, or gravitational collapse/accretion).
- **No bulk shear or differential rotation** (`S = 0`; only spatially uniform Coriolis `2*Omega`, so no `Omega`-effect winding of radial into toroidal field and no `alpha-Omega` dynamo).
- **No disk stratification, galactic boundaries, supernova feedback, or cosmic-ray / ambipolar physics** (so no helicity fluxes to relieve catastrophic resistive quenching; Brandenburg & Ntormousi 2023, `arXiv:2211.03476`; Korpi-Lagg, Mac Low & Gent 2024, `arXiv:2401.04015`).
- **Low-to-moderate `Re_L` (`5.8–20.0`), `Rm_L` (`12.1–23.6`), and `Pm` (`1–4`)**, far from galactic ISM values (`Re >> 1`, `Pm >> 1`) and outside cosmological zoom simulations (Pakmor et al. 2024, `doi:10.1093/mnras/stae112`; Lu et al. 2026, `arXiv:2610.17216`; Ntormousi et al. 2026, `arXiv:2611.25937`; Ugalino et al. 2026, `arXiv:2610.02308`).

## 6. Verified References

All references below were verified via arXiv API or Crossref API during this audit:
1. A. Brandenburg & E. Ntormousi, "Galactic Dynamos," *Annu. Rev. Astron. Astrophys.* **61**, 561–606 (2023), `arXiv:2211.03476`, `doi:10.1146/annurev-astro-071221-052807`.
2. M. J. Korpi-Lagg, M.-M. Mac Low, & F. A. Gent, "Computational approaches to modeling dynamos in galaxies," `arXiv:2401.04015` (2024).
3. R. Pakmor et al., "Magnetic field amplification in cosmological zoom simulations from dwarf galaxies to galaxy groups," *MNRAS* **528**, 2308–2325 (2024), `doi:10.1093/mnras/stae112`.
4. Y. S. Lu, D. Kereš, P. F. Hopkins, & S. B. Ponnada, "Magnetic field evolution in feedback-dominated galaxies," `arXiv:2610.17216` (2026).
5. E. Ntormousi, A. Pallottini, M. Kohandel, & F. Del Sordo, "Magnolia: a highly magnetized galaxy at redshift z ≃ 9," `arXiv:2611.25937` (2026).
6. M. I. Ugalino et al., "Towards robust simulations of the galactic dynamo: a cross-code comparison between Eulerian and Lagrangian schemes," `arXiv:2610.02308` (2026).
7. A. Brandenburg, "The Inverse Cascade and Nonlinear Alpha-Effect in Simulations of Isotropic Helical Hydromagnetic Turbulence," *ApJ* **550**, 824–840 (2001), `astro-ph/0006186`, `doi:10.1086/319783`.
8. A. A. Schekochihin et al., "Simulations of the Small-Scale Turbulent Dynamo," *ApJ* **612**, 276–307 (2004), `astro-ph/0312046`, `doi:10.1086/422547`.
9. F. Rincon, "Dynamo theories," *J. Plasma Phys.* **84**, 205850401 (2019), `arXiv:1903.07829`, `doi:10.1017/S0022377819000539`.
10. S. Tobias, "The Turbulent Dynamo," *J. Fluid Mech.* **912**, P1 (2021), `arXiv:1907.03685`, `doi:10.1017/jfm.2020.1055`.
11. J. H. Williamson, "Low-storage Runge-Kutta schemes," *J. Comput. Phys.* **35**, 48–56 (1980), `doi:10.1016/0021-9991(80)90033-9`.
