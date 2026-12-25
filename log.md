# Audit & Verification Log — PC-11250

1. **Duplicate check & archive intake:** Confirmed zero existing open/accepted `PC-11250` submissions on `OpenRSI-Foundation/physics-commons`. Read problem specification, `solve.cpp`, and all four `results_0..3.json` shards (512 runs total). Verified `solve.cpp` SHA-256 (`098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`, 14,881 bytes) matches the shared `fam00` lineage (`PC-10640` #7319, `PC-7947` #7332, `PC-12231` #7333, `PC-11217` #7342).
2. **Literature verification:** Verified all 11 cited references directly against the arXiv API and Crossref API (`arXiv:2211.03476`, `2401.04015`, `2610.17216`, `2611.25937`, `2610.02308`, `astro-ph/0006186`, `astro-ph/0312046`, `1903.07829`, `1907.03685`, `doi:10.1093/mnras/stae112`, `doi:10.1016/0021-9991(80)90033-9`).
3. **Forensic audit of original 512-run archive:**
   - All 512/512 runs finished (`failed = 0`, `reached_target = true`, `div_max <= 1.364e-15`).
   - Found 512/512 runs have strictly positive final `budget_error` (`max|budget_error| = 1.205e-2`) from post-kick `stage == 0` forward-Euler sampling.
   - Found 0/16 `(case, n)` groups DNS-resolved (`k_max/k_eta in [0.618, 0.951]`, `k_max/k_B in [0.228, 0.951]`), with `tail(k^2 Eb) = 1.000` in 13/16 groups and `8.4%–56.5%` of binned Ohmic dissipation in `k > k_max` corners.
   - Found `1.06%–1.85%` `Eu_k` dissipation undercount from `round(|k|)` and 24 forcing-band `|k|^2 = 20` modes leaking into `Eb_k[4]` / `Tb_k[4]` (`+2.2%` to `+6.1%`).
   - Found `helical` and `2*Omega` are coupled in `solve.cpp`, and `n = 72` inflates `gB[1.25-3.75]` by `+8%` to `+54%` vs `n = 96`.
4. **Solver repair (`solve_fixed.cpp.gz`) & validation:**
   - Upgraded all cumulative energy, mode-split magnetic energy, and magnetic-helicity integrals to matching 3rd-order Williamson RK3; added exact Parseval snapshot diagnostics, velocity-band induction decomposition, decoupled `(helical, 2*Omega)`, and kinematic (`linear = 1`) mode.
   - Compiled with `g++ 14.3.0 -O3 -std=c++17 -fopenmp` and `cray-fftw/3.3.10.11`.
   - `selftest`: `PASS=true` (`herm_max = 0`, `div_u = 3.10e-17`, `div_b = 2.64e-18`, `Hk/(2<k>E) = 1`, `band_split_*_err = 0`, `ideal` RK3 ratios `7.922x` / `7.982x`, resistive RK3 ratios `8.036x–8.096x`, `51.1x` reduction vs FE).
   - Differential check vs unmodified `solve.cpp` (`n = 24`, Cases 0 and 4): `|Ek_orig - Ek_fe| <= 4.0e-10`, `|Hm_low_orig - Hm_low_fe| <= 1.0e-15`; RK3 fixes cut total / `Eb_low` / `Hm_low` errors by `29.3x / 949.5x / 514.3x` (Case 0) and `4.53x / 255.0x / 54.9x` (Case 4).
   - Deterministic Coriolis check (`n = 24, eps = 0, T = 2.0`): isolated `O((2*Omega)^4 dt^3)` inertial-wave RK3 damping (`8.010x`, `8.011x`), `1,065.7x` larger at `2*Omega = 5` than `2*Omega = 0`.
5. **DNS-resolved fixed ensemble (40 runs across 10 configs):** Executed 2x2 `(helical, 2*Omega)` factorial (`Pm = 1, n = 64`), paired kinematic vs nonlinear twins (`Pm = 1, 2`), moderate-`Pm` controls (`Pm = 4`), and `n = 48` vs `n = 64` grid-convergence check; all 10 configs achieve `k_max/k_eta >= 1.2` and `k_max/k_B >= 1.2` (minimum `1.2498` at `C_h1_f0_n48`).
6. **Packaging & deterministic verification:** Generated `summary.json`, `data/manifest.json`, `verify.py`, `verify.sh`; ran `./verify.sh` twice consecutively confirming byte-identical `check_output.txt`, `9/9` tamper tests caught, `PYC_COUNT=0`, and `LEAK_HITS=0` across all plain and decompressed `.gz` files.
