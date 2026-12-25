# PC-11250: Spiral-Galaxy Dynamo Budget — `fam00` Solver Audit, RK3 Repair, and DNS-Resolved Periodic-Box Controls

**Submission type:** Partial result (strictly scoped) for [`PC-11250`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11250) (*Dynamo contributions to magnetic-field growth during spiral-galaxy assembly*).

**Shared `fam00` lineage disclosure:** The original `solve.cpp` packaged for `PC-11250` (`sha256: 098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`, 14,881 bytes) is **byte-identical** to the shared `fam00` 3D pseudospectral solver audited in [`PC-10640` (#7319)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7319), [`PC-7947` (#7332)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7332), [`PC-12231` (#7333)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7333), and [`PC-11217` (#7342)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7342).

## Summary of findings

1. **Solver audit & RK3 repair ([`data/solve_fixed.cpp.gz`](data/solve_fixed.cpp.gz)):**
   - Core PDE discretization is exact (`herm_max = 0`, `div_u = 3.1e-17`, `div_b = 2.6e-18`, Parseval `<|J|^2>` error `2.75e-15`, helical forcing `H_k / (2 <k> E_k) = 1.0`, ideal-MHD RK3 drift `7.92x` in energy and `7.98x` in magnetic helicity on `dt -> dt/2`).
   - **Shared `fam00` defect #1 (fixed):** 1st-order forward-Euler cumulative dissipation integrals (`vis`, `res`, `fric`) sampled at post-kick `stage == 0` yield strictly positive `budget_error(t = 35)` in **512 / 512** original runs (`max|budget_error| = 1.205e-2`). Upgrading them (plus mode-split magnetic energy and helicity budgets) to matching 3rd-order Williamson RK3 achieves **`51.1x`** lower error in deterministic `selftest` (`O(dt^3)` ratios `8.04x–8.10x`), **`29.3x` / `949.5x`** total / `Eb_low` reduction on Case 0 (`n = 24`), and **`4.53x` / `255.0x`** on Case 4 (`n = 24`) with bit-identical state evolution.
   - **New Coriolis RK3 finding:** Explicit RK3 damping of inertial oscillations `|g(iz)|^2 = 1 - z^4/12` causes a strictly negative `O((2*Omega)^4 dt^3)` energy drift (`8.010x`, `8.011x` on `dt -> dt/2`), **`1,066x`** larger at `2*Omega = 5` than `2*Omega = 0` (`~ -6e-4` over `T = 45`), partially masking the positive forward-Euler bias in original Cases 4–7.
   - **Binning & boundary findings:** Integer-rounded `Eu_k` (`round(|k|)`) undercounts exact Parseval viscous dissipation by **`1.06%–1.85%`** in the original `kf = 5` archive (`-4.91%` in the `kf = 5` forcing band; `-1.76%` to `-2.67%` in our `kf = 4` snapshot runs). Moreover, **24 forcing-band modes with `|k|^2 = 20`** (`round(4.472) = 4`) leak into `Eb_k[4]` and `Tb_k[4]`, inflating `sum(Eb_k[0..4]) / Eb_low` by **`+5.4% to +6.1%`** (Cases 0–3) and **`+2.2% to +2.7%`** (Cases 4–7).

2. **Forensic audit of the 512-run original archive (`orig_results_0..3.json.gz`):**
   - **0 / 16 `(case, n)` groups are DNS-resolved** (`k_max/k_eta in [0.618, 0.951]`, `k_max/k_B in [0.228, 0.951]`), with `tail(k^2 Eb) = 1.000` in **13 / 16** groups and `8.4%–56.5%` of binned Ohmic dissipation in cubic-corner modes `k > k_max`.
   - Under-resolved `n = 72` runs artificially inflate early kinematic growth rates `gB[1.25-3.75]` by **`+8% to +54%`** relative to `n = 96`.
   - Helical-rotating Cases 4–7 exhibit the expected bihelical `alpha^2` signature (`Hm_low < 0`, `Hm_high > 0`), **but remain unsaturated at `t = 35`** (`gBL[20-35] = +0.0245` to `+0.0479`).

3. **DNS-resolved `solve_fixed.cpp.gz` controls (40 runs, 10 configs, all `k_max/k_eta >= 1.2`, `k_max/k_B >= 1.2`, min `1.2498`):**
   - **2x2 factorial (`Pm = 1, n = 64`) disentangling the original `(helical, 2*Omega)` confound:** Helicity alone drives the `alpha^2` dynamo (`gB = +0.0872 ± 0.0023`, `Eb(45) = 0.0414`, `Eb_low/Eb = 0.495`). Rotation alone decays (`gB = -0.0697 ± 0.0061`, `Hk_rel = 0.000`). Combining rotation with helicity **suppresses** `gB` by **`57%`** (`+0.0372 ± 0.0042`, `Eb(45) = 0.0065`).
   - **Paired kinematic vs. nonlinear quenching:** Lorentz feedback reduces `Eb(45)` by **`22.0x`** (`0.9117 -> 0.0414`) at `Pm = 1, h = 1, 2*Omega = 0` and shifts energy to large scales (`Eb_low/Eb: 0.315 -> 0.495`).
   - **Velocity-band induction decomposition:** At `t = 15` (`A_h1_f0_n64`), `u_force` supplies `72%` and `u_low` `28%` of induction work into `B_low`; by saturation (`t = 45`), `u_low` and `u_high` turn negative (turbulent diffusion) while `u_force` sustains `B_low`.
   - **Grid convergence once resolved:** `n = 48` (`k_max/k_B = 1.250`) vs `n = 64` (`1.719`) agree within `3.4%` in `gB` and `2.3%` in `Eb_low(45)` (vs `8%–54%` in the original archive).

## Scope limitations (what remains open)

This is strictly a **partial result** and does **not** solve the spiral-galaxy assembly problem `PC-11250`: the triply periodic, incompressible box excludes gas compression (`div u = 0`), bulk shear / differential rotation (`S = 0`), disk stratification, outflows/supernova feedback, and cosmological assembly, and operates at low-to-moderate `Re_L` (`5.8–20.0`), `Rm_L` (`12.1–23.6`), and `Pm` (`1–4`). See [`proof.md`](proof.md) for the complete analysis and verified references.

## Verification

```bash
./verify.sh
```

Pure Python 3 standard library only (`PYTHONDONTWRITEBYTECODE=1`). Checks `data/manifest.json` SHA-256 digests, `fam00` `solve.cpp` hash, analytical `round(|k|)` and `|k|^2 = 20` mode counts, all 512 original archive runs, differential/ideal/Coriolis RK3 convergence, all 40 DNS-resolved `solve_fixed` runs (including shellwise magnetic-helicity realizability), `summary.json` cross-checks, and **9 fail-closed tamper tests**. Output is recorded in [`check_output.txt`](check_output.txt).
