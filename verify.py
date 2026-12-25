#!/usr/bin/env python3
"""Pure Python 3 stdlib verification suite for PC-11250 audit & DNS package."""

import gzip
import hashlib
import json
import math
import os
import shutil
import statistics
import sys
import tempfile

EXPECTED_ORIG_SOLVE_SHA256 = "098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698"
EXPECTED_ORIG_SOLVE_BYTES = 14881

FIXED_CONFIGS = [
    "A_h0_f0_n64",
    "A_h0_f5_n64",
    "A_h1_f0_n64",
    "A_h1_f5_n64",
    "A_h1_f0_kin_n64",
    "B_pm2_nl_n64",
    "B_pm2_kin_n64",
    "B_pm4_h1_f5_n64",
    "B_pm4_h0_f0_n64",
    "C_h1_f0_n48",
]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_gz(data_dir, name):
    with gzip.open(os.path.join(data_dir, name), "rt") as f:
        return json.load(f)


def lin_slope(xs, ys):
    mx = statistics.mean(xs)
    my = statistics.mean(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def window_rate_stats(runs, lo, hi):
    gbs, gbls = [], []
    for r in runs:
        w = [s for s in r["samples"] if lo <= s["t"] <= hi]
        gbs.append(lin_slope([s["t"] for s in w], [0.5 * math.log(s["Eb"]) for s in w]))
        gbls.append(lin_slope([s["t"] for s in w], [0.5 * math.log(s["Eb_low"]) for s in w]))
    return {
        "gamma_B": statistics.mean(gbs),
        "gamma_B_se": statistics.stdev(gbs) / math.sqrt(len(gbs)),
        "gamma_BL": statistics.mean(gbls),
        "gamma_BL_se": statistics.stdev(gbls) / math.sqrt(len(gbls)),
    }


def bin_diss(spec, coef):
    return 2.0 * coef * sum((k * k) * e for k, e in enumerate(spec))


def shell_stats(kf):
    lo_cut2 = (kf - 0.6) ** 2
    n_low = n_s20 = n_band = 0
    s_b = rs_b = 0
    for x in range(-12, 13):
        for y in range(-12, 13):
            for z in range(-12, 13):
                s = x * x + y * y + z * z
                if s == 0:
                    continue
                km = math.sqrt(s)
                if s <= lo_cut2:
                    n_low += 1
                if s == 20:
                    n_s20 += 1
                if abs(km - kf) <= 0.55:
                    n_band += 1
                    rk = round(km)
                    s_b += s
                    rs_b += rk * rk
    return n_low, n_s20, n_band, rs_b / s_b


def assert_close(label, got, want, tol=1e-9):
    if not (math.isfinite(got) and math.isfinite(want) and abs(got - want) <= tol):
        raise AssertionError(f"{label}: got={got!r} want={want!r} tol={tol}")


def verify_root(root, verbose=True):
    data_dir = os.path.join(root, "data")
    summary_path = os.path.join(root, "summary.json")
    manifest_path = os.path.join(data_dir, "manifest.json")

    with open(summary_path, "r") as f:
        summary = json.load(f)
    with open(manifest_path, "r") as f:
        dman = json.load(f)

    # 1. Data manifest SHA-256 & byte-size check
    actual_files = sorted(fn for fn in os.listdir(data_dir) if fn != "manifest.json")
    if actual_files != sorted(dman.keys()):
        raise AssertionError("data/ file list mismatch with data/manifest.json")
    for fn, meta in dman.items():
        p = os.path.join(data_dir, fn)
        sz = os.path.getsize(p)
        if sz != meta["bytes"]:
            raise AssertionError(f"size mismatch for {fn}: {sz} != {meta['bytes']}")
        dig = sha256_file(p)
        if dig != meta["sha256"]:
            raise AssertionError(f"sha256 mismatch for {fn}: {dig} != {meta['sha256']}")

    # 2. Shared fam00 lineage hash check
    with gzip.open(os.path.join(data_dir, "solve.cpp.gz"), "rb") as f:
        solve_bytes = f.read()
    solve_sha = hashlib.sha256(solve_bytes).hexdigest()
    if solve_sha != EXPECTED_ORIG_SOLVE_SHA256 or len(solve_bytes) != EXPECTED_ORIG_SOLVE_BYTES:
        raise AssertionError(f"solve.cpp lineage mismatch: sha={solve_sha} len={len(solve_bytes)}")
    if summary["fam00_lineage"]["solve_cpp_sha256"] != solve_sha:
        raise AssertionError("summary.json solve_cpp_sha256 mismatch")

    with gzip.open(os.path.join(data_dir, "solve_fixed.cpp.gz"), "rb") as f:
        sf_sha = hashlib.sha256(f.read()).hexdigest()
    if summary["fam00_lineage"]["solve_fixed_cpp_sha256"] != sf_sha:
        raise AssertionError("summary.json solve_fixed_cpp_sha256 mismatch")

    # 3. Analytical shell-rounding & s==20 bin-boundary check
    for kf_val, key in [(5.0, "kf5"), (4.0, "kf4")]:
        nl, ns20, nb, rat = shell_stats(kf_val)
        sh = summary["shell_rounding_analysis"][key]
        if (sh["n_low_modes"], sh["n_s20_modes"], sh["n_band_modes"]) != (nl, ns20, nb):
            raise AssertionError(f"shell mode count mismatch for {key}")
        assert_close(f"shell_{key}_round_ratio", rat, sh["band_round_k2_over_k2"], 1e-12)
    if summary["shell_rounding_analysis"]["kf5"]["n_s20_modes"] != 24:
        raise AssertionError("expected 24 |k|^2=20 modes")

    # 4. Full 512-run original PC-11250 archive audit
    groups = {}
    total = failed = not_reached = pos_end_be = 0
    max_div = max_be = max_be_rel = 0.0
    for fi in range(4):
        d = load_gz(data_dir, f"orig_results_{fi}.json.gz")
        if d["problem"] != "PC-11250" or d["task"] != fi:
            raise AssertionError(f"bad header in orig_results_{fi}.json.gz")
        failed += d["failed"]
        for j, c in enumerate(d["cases"]):
            total += 1
            if c["case"] != fi * 2 + (j % 2):
                raise AssertionError(f"case parity mismatch in task {fi} idx {j}")
            if not c["reached_target"]:
                not_reached += 1
            if c["samples"][-1]["budget_error"] > 0:
                pos_end_be += 1
            groups.setdefault((c["case"], c["n"]), []).append(c)
            for s in c["samples"]:
                if s["div_max"] > 2e-15:
                    raise AssertionError(f"div_max exceeded 2e-15: {s['div_max']}")
                max_div = max(max_div, s["div_max"])
                max_be = max(max_be, abs(s["budget_error"]))
                max_be_rel = max(max_be_rel, abs(s["budget_error"]) / (c["initial"] + s["input"]))

    orig = summary["original_archive"]
    if total != 512 or failed != 0 or not_reached != 0:
        raise AssertionError(f"unexpected archive counts: total={total} failed={failed} not_reached={not_reached}")
    if pos_end_be != 512:
        raise AssertionError(f"expected 512/512 positive final budget_error, got {pos_end_be}")
    if orig["total_runs"] != total or orig["positive_end_budget_error_count"] != pos_end_be:
        raise AssertionError("summary.json original_archive count mismatch")
    assert_close("orig_max_div", max_div, orig["max_div"], 1e-18)
    assert_close("orig_max_abs_budget_error", max_be, orig["max_abs_budget_error"], 1e-12)
    assert_close("orig_max_rel_budget_error", max_be_rel, orig["max_rel_budget_error"], 1e-12)

    g_map = {(g["case"], g["n"]): g for g in orig["groups"]}
    if sorted(g_map.keys()) != sorted(groups.keys()) or len(groups) != 16:
        raise AssertionError("original archive group key mismatch")
    resolved_cnt = 0
    resolved_fit_cnt = 0
    for key in sorted(groups.keys()):
        ci, n = key
        runs = groups[key]
        if len(runs) != 32:
            raise AssertionError(f"expected 32 runs in {key}, got {len(runs)}")
        nu = runs[0]["nu"]
        eta = runs[0]["eta"]
        Pm = nu / eta
        km = (n - 1) // 3
        eps_u_l, eps_u_fit_l, eps_b_l, ubin_l, bbin_l = [], [], [], [], []
        tlu_l, tlb_l, s20_l, gb_e, gbl_l = [], [], [], [], []
        for r in runs:
            ss = r["samples"]
            w1 = [s for s in ss if 1.0 <= s["t"] <= 3.8]
            eps_u_fit_l.append((w1[-1]["viscous"] - w1[0]["viscous"]) / (w1[-1]["t"] - w1[0]["t"]))
            late = [s for s in ss if s["t"] >= 19.9]
            dt_tot = late[-1]["t"] - late[0]["t"]
            eu_avg = (late[-1]["viscous"] - late[0]["viscous"]) / dt_tot
            eb_avg = (late[-1]["ohmic"] - late[0]["ohmic"]) / dt_tot
            eps_u_l.append(eu_avg)
            eps_b_l.append(eb_avg)
            ubin_l.append(statistics.mean(bin_diss(s["Eu_k"], nu) for s in late) / eu_avg)
            bbin_l.append(statistics.mean(bin_diss(s["Eb_k"], eta) for s in late) / eb_avg)
            for s in late:
                k2u = [k * k * e for k, e in enumerate(s["Eu_k"][: km + 1])]
                k2b = [k * k * e for k, e in enumerate(s["Eb_k"][: km + 1])]
                tlu_l.append(k2u[km] / max(k2u))
                tlb_l.append(k2b[km] / max(k2b))
            s35 = ss[-1]
            s20_l.append(sum(s35["Eb_k"][:5]) / s35["Eb_low"])
            gb_e.append(lin_slope([s["t"] for s in w1], [0.5 * math.log(s["Eb"]) for s in w1]))
            w3 = [s for s in ss if s["t"] >= 20.0]
            gbl_l.append(lin_slope([s["t"] for s in w3], [0.5 * math.log(s["Eb_low"]) for s in w3]))
        eu_fit_m = statistics.mean(eps_u_fit_l)
        keta_fit = (eu_fit_m / nu ** 3) ** 0.25
        kB_fit = keta_fit * math.sqrt(Pm)
        if km / keta_fit >= 1.2 and km / kB_fit >= 1.2:
            resolved_fit_cnt += 1
        eu_m = statistics.mean(eps_u_l)
        keta = (eu_m / nu ** 3) ** 0.25
        kB = keta * math.sqrt(Pm)
        if km / keta >= 1.2 and km / kB >= 1.2:
            resolved_cnt += 1
        g = g_map[key]
        assert_close(f"orig_{key}_km_keta_fit", km / keta_fit, g["kmax_over_keta_fit_1p25_3p75"], 1e-9)
        assert_close(f"orig_{key}_km_kB_fit", km / kB_fit, g["kmax_over_kB_fit_1p25_3p75"], 1e-9)
        assert_close(f"orig_{key}_km_keta", km / keta, g["kmax_over_keta"], 1e-9)
        assert_close(f"orig_{key}_km_kB", km / kB, g["kmax_over_kB"], 1e-9)
        assert_close(f"orig_{key}_ubin", statistics.mean(ubin_l), g["ubin_over_exact"], 1e-9)
        assert_close(f"orig_{key}_bbin", statistics.mean(bbin_l), g["bbin_over_exact"], 1e-9)
        assert_close(f"orig_{key}_tail_b", statistics.mean(tlb_l), g["tail_k2Eb"], 1e-9)
        assert_close(f"orig_{key}_s20", statistics.mean(s20_l), g["Eb_bin0to4_over_Eb_low_t35"], 1e-9)
        assert_close(f"orig_{key}_g1", statistics.mean(gb_e), g["gamma_B_1p25_3p75"], 1e-9)
        assert_close(f"orig_{key}_gLL", statistics.mean(gbl_l), g["gamma_BL_20_35"], 1e-9)
    if (
        resolved_cnt != 0
        or resolved_fit_cnt != 0
        or orig["resolved_groups_kmax_ge_1p2_both"] != 0
        or orig["resolved_groups_fit_window_kmax_ge_1p2_both"] != 0
        or orig["resolved_groups_late_window_kmax_ge_1p2_both"] != 0
    ):
        raise AssertionError(f"expected 0/16 resolved original groups (fit={resolved_fit_cnt}, late={resolved_cnt})")

    # 5. Differential n=24 checks (unmodified solve.cpp vs solve_fixed.cpp)
    for task, ci, tag in [(0, 0, "c0"), (2, 4, "c4")]:
        o = load_gz(data_dir, f"orig_q_t{task}.json.gz")["cases"][0]["samples"][-1]
        fe = load_gz(data_dir, f"diff_fe_{tag}_n24.json.gz")["samples"][-1]
        rk = load_gz(data_dir, f"diff_rk3_{tag}_n24.json.gz")["samples"][-1]
        if abs(o["Ek"] - fe["Ek"]) > 1e-9:
            raise AssertionError(f"diff_fe Ek mismatch for {tag}: {abs(o['Ek'] - fe['Ek'])}")
        if abs(o["Hm_low"] - fe["Hm_low"]) > 1e-14:
            raise AssertionError(f"diff_fe Hm_low mismatch for {tag}")
        if abs(o["budget_error"] - fe["budget_error"]) > 1e-12:
            raise AssertionError(f"diff_fe budget_error mismatch for {tag}")
        if abs(fe["Ek"] - rk["Ek"]) != 0.0 or abs(fe["Eb"] - rk["Eb"]) != 0.0:
            raise AssertionError(f"rk3_diss altered state for {tag}")
        ds = summary["differential_checks_n24"][tag]
        assert_close(f"diff_{tag}_red", abs(fe["budget_error"]) / abs(rk["budget_error"]), ds["tot_error_reduction"], 1e-6)
        if ds["tot_error_reduction"] < 4.0 or ds["eblow_error_reduction"] < 200.0:
            raise AssertionError(f"unexpected RK3 reduction for {tag}")

    # 6. Ideal MHD RK3 O(dt^3) energy AND magnetic helicity check
    id1 = load_gz(data_dir, "ideal_dt02.json.gz")
    id2 = load_gz(data_dir, "ideal_dt01.json.gz")
    er = abs(id1["dE"]) / abs(id2["dE"])
    hr = abs(id1["dHm"]) / abs(id2["dHm"])
    if not (7.5 < er < 8.5 and 7.5 < hr < 8.5):
        raise AssertionError(f"ideal RK3 ratios out of range: E={er} Hm={hr}")
    assert_close("ideal_dE_ratio", er, summary["ideal_mhd_rk3_check"]["dE_ratio"], 1e-9)
    assert_close("ideal_dHm_ratio", hr, summary["ideal_mhd_rk3_check"]["dHm_ratio"], 1e-9)

    # 7. Deterministic Coriolis O(dt^3) inertial-wave damping check
    c1 = load_gz(data_dir, "cor_dt1.json.gz")["runs"][0]["samples"][-1]["budget_error"]
    c2 = load_gz(data_dir, "cor_dt2.json.gz")["runs"][0]["samples"][-1]["budget_error"]
    c4 = load_gz(data_dir, "cor_dt4.json.gz")["runs"][0]["samples"][-1]["budget_error"]
    nc1 = load_gz(data_dir, "nocor_dt1.json.gz")["runs"][0]["samples"][-1]["budget_error"]
    if not (c1 < 0 and c2 < 0 and c4 < 0):
        raise AssertionError("Coriolis RK3 drift must be strictly dissipative (< 0)")
    r12 = abs(c1) / abs(c2)
    r24 = abs(c2) / abs(c4)
    if not (7.5 < r12 < 8.5 and 7.5 < r24 < 8.5):
        raise AssertionError(f"Coriolis O(dt^3) ratios out of range: {r12}, {r24}")
    if abs(c1) / abs(nc1) < 500.0:
        raise AssertionError("Coriolis f=5 drift unexpectedly small vs f=0")
    assert_close("coriolis_r12", r12, summary["coriolis_rk3_damping_check"]["f5_ratio_1_2"], 1e-9)
    assert_close("coriolis_r24", r24, summary["coriolis_rk3_damping_check"]["f5_ratio_2_4"], 1e-9)

    # 8. selftest_output.txt check
    st = open(os.path.join(data_dir, "selftest_output.txt")).read()
    for token in ["herm_max=0", "helical_init_Hk_over_2kmE=1", "band_split_low_err=0", "band_split_high_err=0", "PASS=true"]:
        if token not in st:
            raise AssertionError(f"missing selftest token: {token}")

    # 9. Full 40-run solve_fixed ensemble audit (unified resolution + sub-windows + realizability)
    f_map = {x["name"]: x for x in summary["fixed_dns_runs"]["configs"]}
    if list(f_map.keys()) != FIXED_CONFIGS:
        raise AssertionError("fixed_dns_runs config list mismatch")
    windows = [("6_15", 6.0, 15.0), ("15_27", 15.0, 27.0), ("6_27", 6.0, 27.0), ("27_45", 27.0, 45.0), ("36_45", 36.0, 45.0)]
    total_fixed = 0
    resolved_fixed_fit = 0
    resolved_fixed_late = 0
    resolved_fixed_runs = 0
    res_fit_kB_vals = []
    res_late_kB_vals = []
    cfg_data = {}
    for nm in FIXED_CONFIGS:
        d = load_gz(data_dir, f"{nm}.json.gz")
        cfg_data[nm] = d
        if d["failed"] != 0:
            raise AssertionError(f"{nm} had failed={d['failed']}")
        runs = d["runs"]
        nu, eta, n = d["nu"], d["eta"], d["n"]
        Pm = nu / eta
        km = (n - 1) // 3
        total_fixed += len(runs)
        if len(runs) != 4:
            raise AssertionError(f"expected 4 reps in {nm}, got {len(runs)}")
        gb, gbl, eu_fit_l, eu_late_l = [], [], [], []
        for r in runs:
            if r["max_herm_err"] > 1e-14 or r["max_div_u"] > 1e-14 or r["max_div_b"] > 1e-14:
                raise AssertionError(f"invariant failure in {nm} rep {r['rep']}")
            for s in r["samples"]:
                if abs(s["eblow_budget_error"]) > 1e-5 or abs(s["ebhigh_budget_error"]) > 1e-5:
                    raise AssertionError(f"magnetic energy sub-budget error too large in {nm}")
                if abs(s["Hm_budget_error"]) > 1e-5 or abs(s["Hm_low_budget_error"]) > 1e-5:
                    raise AssertionError(f"magnetic helicity budget error too large in {nm}")
                if not d["linear"] and d["2Omega"] == 0.0 and abs(s["budget_error"]) > 5e-5:
                    raise AssertionError(f"non-rotating nonlinear budget error too large in {nm}: {s['budget_error']}")
                if not d["linear"] and d["2Omega"] > 0.0 and abs(s["budget_error"]) > 1e-3:
                    raise AssertionError(f"rotating nonlinear budget error too large in {nm}: {s['budget_error']}")
                # Realizability check: |Hm_k| <= 2 * Eb_k / max(k - 0.5, 0.5)
                for k in range(1, len(s["Eb_k"])):
                    if s["Eb_k"][k] > 1e-14:
                        lim = 2.0 * s["Eb_k"][k] / max(k - 0.5, 0.5)
                        if abs(s["Hm_k"][k]) > lim * (1.0 + 1e-6):
                            raise AssertionError(f"Hm realizability violated in {nm} k={k}")
            w = [s for s in r["samples"] if 6.0 <= s["t"] <= 27.0]
            wl = [s for s in r["samples"] if s["t"] >= 19.9]
            eu_fit_l.append((w[-1]["viscous"] - w[0]["viscous"]) / (w[-1]["t"] - w[0]["t"]))
            eu_late_l.append((wl[-1]["viscous"] - wl[0]["viscous"]) / (wl[-1]["t"] - wl[0]["t"]))
            gb.append(lin_slope([s["t"] for s in w], [0.5 * math.log(s["Eb"]) for s in w]))
            gbl.append(lin_slope([s["t"] for s in w], [0.5 * math.log(s["Eb_low"]) for s in w]))

        ke_fit = (statistics.mean(eu_fit_l) / nu ** 3) ** 0.25
        kB_fit = ke_fit * math.sqrt(Pm)
        ke_late = (statistics.mean(eu_late_l) / nu ** 3) ** 0.25
        kB_late = ke_late * math.sqrt(Pm)
        all_kB = [s["kmax_over_kB"] for r in runs for s in r["samples"]]
        fit_kB = [s["kmax_over_kB"] for r in runs for s in r["samples"] if 6.0 <= s["t"] <= 27.0]
        lt_tot = sum(1 for v in all_kB if v < 1.2)
        lt_fit = sum(1 for v in fit_kB if v < 1.2)

        x = f_map[nm]
        assert_close(f"{nm}_km_ke_fit", km / ke_fit, x["kmax_over_keta_fit_6_27"], 1e-9)
        assert_close(f"{nm}_km_kB_fit", km / kB_fit, x["kmax_over_kB_fit_6_27"], 1e-9)
        assert_close(f"{nm}_km_ke_late", km / ke_late, x["kmax_over_keta_late_21_45"], 1e-9)
        assert_close(f"{nm}_km_kB_late", km / kB_late, x["kmax_over_kB_late_21_45"], 1e-9)
        if x["samples_kB_lt_1p2_total"] != lt_tot or x["samples_kB_lt_1p2_fit_6_27"] != lt_fit:
            raise AssertionError(f"{nm} sample <1.2 count mismatch")

        is_fit_res = (km / ke_fit >= 1.2 and km / kB_fit >= 1.2)
        is_late_res = (km / ke_late >= 1.2 and km / kB_late >= 1.2)
        if x["resolved_unified_fit_6_27"] != is_fit_res or x["resolved_unified_late_21_45"] != is_late_res:
            raise AssertionError(f"{nm} unified resolution flag mismatch")

        if nm == "C_h1_f0_n48":
            if is_fit_res or is_late_res or lt_tot != 48 or lt_fit != 32:
                raise AssertionError(f"C_h1_f0_n48 expected marginally under-resolved: fit={km/kB_fit}, late={km/kB_late}, lt={lt_tot}/{lt_fit}")
        else:
            if not (is_fit_res and is_late_res and lt_fit == 0):
                raise AssertionError(f"{nm} expected DNS-resolved over fitting/late windows: fit={km/kB_fit}, late={km/kB_late}, lt_fit={lt_fit}")
            resolved_fixed_fit += 1
            resolved_fixed_late += 1
            resolved_fixed_runs += len(runs)
            res_fit_kB_vals.append(km / kB_fit)
            res_late_kB_vals.append(km / kB_late)

        s_end = [r["samples"][-1] for r in runs]
        km_kB = statistics.mean(s["kmax_over_kB"] for s in s_end)
        assert_close(f"{nm}_gB", statistics.mean(gb), x["gamma_B_6_27"], 1e-9)
        assert_close(f"{nm}_gBL", statistics.mean(gbl), x["gamma_BL_6_27"], 1e-9)
        assert_close(f"{nm}_Eb45", statistics.mean(s["Eb"] for s in s_end), x["Eb_t45"], 1e-9)
        assert_close(f"{nm}_km_kB", km_kB, x["kmax_over_kB_t45"], 1e-9)
        assert_close(f"{nm}_ubin", statistics.mean(s["eps_nu_bin"] / s["eps_nu_exact"] for s in s_end), x["ubin_over_exact_t45"], 1e-9)
        for tag, lo, hi in windows:
            ws = window_rate_stats(runs, lo, hi)
            sw = x["subwindow_rates"][tag]
            assert_close(f"{nm}_{tag}_gB", ws["gamma_B"], sw["gamma_B"], 1e-9)
            assert_close(f"{nm}_{tag}_gBL", ws["gamma_BL"], sw["gamma_BL"], 1e-9)

    if (
        total_fixed != 40
        or summary["fixed_dns_runs"]["total_runs"] != 40
        or summary["fixed_dns_runs"]["all_40_dns_resolved"] is not False
        or resolved_fixed_fit != 9
        or resolved_fixed_late != 9
        or resolved_fixed_runs != 36
        or summary["fixed_dns_runs"]["resolved_configs_fit_window"] != 9
        or summary["fixed_dns_runs"]["resolved_configs_late_window"] != 9
        or summary["fixed_dns_runs"]["resolved_runs_unified"] != 36
    ):
        raise AssertionError("fixed ensemble unified counts mismatch")

    # 10. Revision-1 cross-checks (finite-window rotation & time-specific quenching)
    r1 = summary["revision_1_audit"]
    f0_sw = f_map["A_h1_f0_n64"]["subwindow_rates"]
    f5_sw = f_map["A_h1_f5_n64"]["subwindow_rates"]
    assert_close(
        "r1_red_6_27",
        (f0_sw["6_27"]["gamma_B"] - f5_sw["6_27"]["gamma_B"]) / f0_sw["6_27"]["gamma_B"],
        r1["f5_vs_f0_finite_window_gB_reduction_6_27"],
        1e-9,
    )
    assert_close(
        "r1_red_15_27",
        (f0_sw["15_27"]["gamma_B"] - f5_sw["15_27"]["gamma_B"]) / f0_sw["15_27"]["gamma_B"],
        r1["f5_vs_f0_finite_window_gB_reduction_15_27"],
        1e-9,
    )
    def mean_at(nm, tt, field):
        return statistics.mean(s[field] for r in cfg_data[nm]["runs"] for s in r["samples"] if abs(s["t"] - tt) < 1e-6)
    for tt, key in [(27.0, "kin_over_nl_Eb_t27_ratio"), (36.0, "kin_over_nl_Eb_t36_ratio"), (45.0, "kin_over_nl_Eb_t45_ratio")]:
        assert_close(f"r1_{key}", mean_at("A_h1_f0_kin_n64", tt, "Eb") / mean_at("A_h1_f0_n64", tt, "Eb"), r1[key], 1e-9)
    assert_close("r1_f0_f5_45", mean_at("A_h1_f0_n64", 45.0, "Eb") / mean_at("A_h1_f5_n64", 45.0, "Eb"), r1["f0_over_f5_Eb_t45_ratio"], 1e-9)
    eps_ex_20 = [s["eps_nu_exact"] for r in cfg_data["C_h1_f0_n48"]["runs"] for s in r["samples"] if s["t"] >= 19.9]
    n48_exact_t20 = 15.0 / (statistics.mean(eps_ex_20) / (cfg_data["C_h1_f0_n48"]["nu"] ** 3)) ** 0.25
    assert_close("r1_n48_exact_t20", n48_exact_t20, r1["n48_kmax_over_kB_exact_eps_nu_t20"], 1e-9)
    b4_lt = sum(1 for r in cfg_data["B_pm4_h1_f5_n64"]["runs"] for s in r["samples"] if s["kmax_over_kB"] < 1.2)
    if b4_lt != 1 or len(r1["B_pm4_h1_f5_n64_samples_kB_lt_1p2"]) != 1:
        raise AssertionError(f"expected exactly 1 early sample <1.2 in B_pm4_h1_f5_n64, got {b4_lt}")

    # 11. Revision-2 cross-checks (paired original Cases 0-3 vs 4-7 CFL dt vs Coriolis RK3 drift)
    r2 = summary["revision_2_audit"]
    c_iso = -(5.0 ** 4) / 60.0
    c_kz = -(5.0 ** 4) / 12.0
    assert_close("r2_c_iso", c_iso, r2["coriolis_isotropic_coeff"], 1e-12)
    r2_map = {(p["u"], p["n"]): p for p in r2["paired_cases"]}
    if len(r2["paired_cases"]) != 8 or len(r2_map) != 8:
        raise AssertionError("expected 8 paired cases in revision_2_audit")
    gaps, dt_reds, rel_diffs, cor_abs, cor_fracs, rel_after_l = [], [], [], [], [], []
    for n in [72, 96]:
        for u in [0, 1, 2, 3]:
            r0, r4 = groups[(u, n)], groups[(u + 4, n)]
            dt0 = statistics.mean(35.0 / r["steps"] for r in r0)
            dt4 = statistics.mean(35.0 / r["steps"] for r in r4)
            b0 = statistics.mean(r["samples"][-1]["budget_error"] for r in r0)
            b4 = statistics.mean(r["samples"][-1]["budget_error"] for r in r4)
            gap = b0 - b4
            dt_red = (dt0 - dt4) / dt0
            rel_diff = ((b4 / dt4) - (b0 / dt0)) / (b0 / dt0)
            ek_trap_l = []
            for r in r4:
                ss = [{"t": 0.0, "Ek": 0.35}] + r["samples"]
                area = sum(0.5 * (ss[i]["Ek"] + ss[i + 1]["Ek"]) * (ss[i + 1]["t"] - ss[i]["t"]) for i in range(len(ss) - 1))
                ek_trap_l.append(area / 35.0)
            ek_trap = statistics.mean(ek_trap_l)
            ek_samp = statistics.mean(statistics.mean(s["Ek"] for s in r["samples"]) for r in r4)
            cor_trap = c_iso * 35.0 * (dt4 ** 3) * ek_trap
            cor_samp = c_iso * 35.0 * (dt4 ** 3) * ek_samp
            cor_max = c_kz * 35.0 * (dt4 ** 3) * ek_trap
            cor_frac = abs(cor_trap) / gap
            rel_after = (((b4 - cor_trap) / dt4) - (b0 / dt0)) / (b0 / dt0)
            p = r2_map[(u, n)]
            assert_close(f"r2_{u}_{n}_dt0", dt0, p["mean_dt_nonrot"], 1e-12)
            assert_close(f"r2_{u}_{n}_dt4", dt4, p["mean_dt_rot"], 1e-12)
            assert_close(f"r2_{u}_{n}_dt_red", dt_red, p["dt_reduction_frac"], 1e-12)
            assert_close(f"r2_{u}_{n}_gap", gap, p["berr_gap"], 1e-12)
            assert_close(f"r2_{u}_{n}_rel", rel_diff, p["berr_over_mean_dt_rel_diff"], 1e-12)
            assert_close(f"r2_{u}_{n}_cor_trap", cor_trap, p["coriolis_rk3_est_iso_trap"], 1e-12)
            assert_close(f"r2_{u}_{n}_cor_samp", cor_samp, p["coriolis_rk3_est_iso_samples"], 1e-12)
            assert_close(f"r2_{u}_{n}_cor_max", cor_max, p["coriolis_rk3_est_kz_bound"], 1e-12)
            assert_close(f"r2_{u}_{n}_cor_frac", cor_frac, p["coriolis_rk3_est_frac_of_gap"], 1e-12)
            assert_close(f"r2_{u}_{n}_rel_after", rel_after, p["berr_over_mean_dt_after_cor_rel_diff"], 1e-12)
            if not (0.27 < dt_red < 0.36):
                raise AssertionError(f"r2_{u}_{n}_dt_red out of expected range: {dt_red}")
            if not (abs(rel_diff) < 0.07):
                raise AssertionError(f"r2_{u}_{n}_rel exceeded 7%: {rel_diff}")
            if not (1.5e-5 < abs(cor_trap) < 1.2e-4 and cor_frac < 0.05):
                raise AssertionError(f"r2_{u}_{n}_cor out of minor-correction range: {cor_trap}, frac={cor_frac}")
            gaps.append(gap)
            dt_reds.append(dt_red)
            rel_diffs.append(abs(rel_diff))
            cor_abs.append(abs(cor_trap))
            cor_fracs.append(cor_frac)
            rel_after_l.append(abs(rel_after))
    assert_close("r2_gap_min", min(gaps), r2["berr_gap_min"], 1e-12)
    assert_close("r2_gap_max", max(gaps), r2["berr_gap_max"], 1e-12)
    assert_close("r2_dt_red_min", min(dt_reds), r2["dt_reduction_frac_min"], 1e-12)
    assert_close("r2_dt_red_max", max(dt_reds), r2["dt_reduction_frac_max"], 1e-12)
    assert_close("r2_rel_max", max(rel_diffs), r2["max_abs_berr_over_mean_dt_rel_diff"], 1e-12)
    assert_close("r2_cor_min", min(cor_abs), r2["coriolis_rk3_est_iso_min_abs"], 1e-12)
    assert_close("r2_cor_max", max(cor_abs), r2["coriolis_rk3_est_iso_max_abs"], 1e-12)
    assert_close("r2_cor_frac_max", max(cor_fracs), r2["coriolis_rk3_est_frac_of_gap_max"], 1e-12)
    assert_close("r2_rel_after_max", max(rel_after_l), r2["max_abs_berr_over_mean_dt_after_cor_rel_diff"], 1e-12)

    if verbose:
        n48_x = f_map["C_h1_f0_n48"]
        print("PC-11250 VERIFICATION SUMMARY")
        print(f"  data_files_verified: {len(dman)} (manifest SHA-256 + byte size exact)")
        print(f"  fam00_solve_cpp_sha256: {solve_sha} ({len(solve_bytes)} bytes, MATCH)")
        print(f"  original_archive: {total} runs, failed={failed}, not_reached={not_reached}, pos_end_berr={pos_end_be}/512")
        print(f"  original_archive: max_div={max_div:.3e}, max|budget_error|={max_be:.4e}, max_rel={max_be_rel:.4e}")
        print(f"  original_archive: resolved_groups(km/ke>=1.2 & km/kB>=1.2)={resolved_cnt}/16 (fit[1.25-3.75]={resolved_fit_cnt}/16, late[20-35]={resolved_cnt}/16)")
        print(f"  shell_s20_leak: kf=5 has {summary['shell_rounding_analysis']['kf5']['n_s20_modes']} |k|^2=20 modes rounded to k=4; band_round_k2/k2={summary['shell_rounding_analysis']['kf5']['band_round_k2_over_k2']:.6f}")
        print(f"  diff_n24_c0: |Ek_orig-Ek_fe|={summary['differential_checks_n24']['c0']['abs_Ek_orig_minus_fe']:.3e}, tot_red={summary['differential_checks_n24']['c0']['tot_error_reduction']:.2f}x, eblow_red={summary['differential_checks_n24']['c0']['eblow_error_reduction']:.1f}x")
        print(f"  diff_n24_c4: |Ek_orig-Ek_fe|={summary['differential_checks_n24']['c4']['abs_Ek_orig_minus_fe']:.3e}, tot_red={summary['differential_checks_n24']['c4']['tot_error_reduction']:.2f}x, eblow_red={summary['differential_checks_n24']['c4']['eblow_error_reduction']:.1f}x")
        print(f"  ideal_mhd_rk3: dE_ratio={er:.4f}, dHm_ratio={hr:.4f}")
        print(f"  coriolis_rk3_damping: f5_ratio_1_2={r12:.4f}, f5_ratio_2_4={r24:.4f}, f5/f0={abs(c1)/abs(nc1):.1f}x")
        print(
            f"  fixed_ensemble_runs: {total_fixed} runs across {len(FIXED_CONFIGS)} configs; "
            f"unified_resolved={resolved_fixed_fit}/10 ({resolved_fixed_runs}/40 runs, n=64; "
            f"fit[6-27] min kmax/kB={min(res_fit_kB_vals):.4f}, late[21-45] min={min(res_late_kB_vals):.4f}); "
            f"marginal=C_h1_f0_n48 (fit={n48_x['kmax_over_kB_fit_6_27']:.4f}, late={n48_x['kmax_over_kB_late_21_45']:.4f}, "
            f"t45={n48_x['kmax_over_kB_t45']:.4f}, <1.2 in {n48_x['samples_kB_lt_1p2_total']}/60 samples); realizability PASS"
        )
        print(
            f"  revision_1_windows: f5_vs_f0 gB red 6-27={100*r1['f5_vs_f0_finite_window_gB_reduction_6_27']:.1f}% (transient mix), "
            f"15-27={100*r1['f5_vs_f0_finite_window_gB_reduction_15_27']:.1f}%; "
            f"A_h1_f5 gB[27-45]={f5_sw['27_45']['gamma_B']:+.4f}; "
            f"A_h1_f0 gB[27-45]={f0_sw['27_45']['gamma_B']:+.4f} gBL[27-45]={f0_sw['27_45']['gamma_BL']:+.4f} (unsaturated at t=45); "
            f"kin/nl Eb(45)={r1['kin_over_nl_Eb_t45_ratio']:.2f}x (t=45 only)"
        )
        print(
            f"  revision_2_orig_pairs: gap={r2['berr_gap_min']:.2e}..{r2['berr_gap_max']:.2e}, "
            f"dt_red={100*r2['dt_reduction_frac_min']:.1f}%..{100*r2['dt_reduction_frac_max']:.1f}%, "
            f"berr/dt agree within {100*r2['max_abs_berr_over_mean_dt_rel_diff']:.1f}% "
            f"({100*r2['max_abs_berr_over_mean_dt_after_cor_rel_diff']:.1f}% after cor), "
            f"cor_iso={r2['coriolis_rk3_est_iso_min_abs']:.2e}..{r2['coriolis_rk3_est_iso_max_abs']:.2e} "
            f"({100*r2['coriolis_rk3_est_frac_of_gap_min']:.1f}%..{100*r2['coriolis_rk3_est_frac_of_gap_max']:.1f}% of gap)"
        )


def update_manifest_entry(tmp_root, fname):
    mp = os.path.join(tmp_root, "data", "manifest.json")
    dman = json.load(open(mp))
    p = os.path.join(tmp_root, "data", fname)
    dman[fname] = {"bytes": os.path.getsize(p), "sha256": sha256_file(p)}
    with open(mp, "w") as f:
        json.dump(dman, f, indent=2)


def run_tamper_tests(root):
    def make_copy(td):
        dst = os.path.join(td, "repo")
        shutil.copytree(root, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))
        return dst

    def t1_manifest_byte(dst):
        p = os.path.join(dst, "data", "ideal_dt01.json.gz")
        b = bytearray(open(p, "rb").read())
        b[-1] ^= 0xFF
        open(p, "wb").write(b)

    def t2_solve_lineage(dst):
        p = os.path.join(dst, "data", "solve.cpp.gz")
        raw = gzip.decompress(open(p, "rb").read()) + b" "
        open(p, "wb").write(gzip.compress(raw))
        update_manifest_entry(dst, "solve.cpp.gz")

    def t3_reached_false(dst):
        fn = "orig_results_0.json.gz"
        d = load_gz(os.path.join(dst, "data"), fn)
        d["cases"][0]["reached_target"] = False
        with gzip.open(os.path.join(dst, "data", fn), "wt") as f:
            json.dump(d, f)
        update_manifest_entry(dst, fn)

    def t4_budget_sign(dst):
        fn = "orig_results_0.json.gz"
        d = load_gz(os.path.join(dst, "data"), fn)
        d["cases"][0]["samples"][-1]["budget_error"] = -0.01
        with gzip.open(os.path.join(dst, "data", fn), "wt") as f:
            json.dump(d, f)
        update_manifest_entry(dst, fn)

    def t5_div_max(dst):
        fn = "orig_results_1.json.gz"
        d = load_gz(os.path.join(dst, "data"), fn)
        d["cases"][0]["samples"][0]["div_max"] = 1e-5
        with gzip.open(os.path.join(dst, "data", fn), "wt") as f:
            json.dump(d, f)
        update_manifest_entry(dst, fn)

    def t6_diff_parity(dst):
        fn = "diff_fe_c0_n24.json.gz"
        d = load_gz(os.path.join(dst, "data"), fn)
        d["samples"][-1]["Ek"] += 1e-4
        with gzip.open(os.path.join(dst, "data", fn), "wt") as f:
            json.dump(d, f)
        update_manifest_entry(dst, fn)

    def t7_ideal_hm_ratio(dst):
        fn = "ideal_dt01.json.gz"
        d = load_gz(os.path.join(dst, "data"), fn)
        d["dHm"] *= 2.0
        with gzip.open(os.path.join(dst, "data", fn), "wt") as f:
            json.dump(d, f)
        update_manifest_entry(dst, fn)

    def t8_coriolis_ratio(dst):
        fn = "cor_dt2.json.gz"
        d = load_gz(os.path.join(dst, "data"), fn)
        d["runs"][0]["samples"][-1]["budget_error"] *= 2.0
        with gzip.open(os.path.join(dst, "data", fn), "wt") as f:
            json.dump(d, f)
        update_manifest_entry(dst, fn)

    def t9_summary_gamma(dst):
        sp = os.path.join(dst, "summary.json")
        s = json.load(open(sp))
        s["fixed_dns_runs"]["configs"][2]["gamma_B_6_27"] += 0.01
        with open(sp, "w") as f:
            json.dump(s, f, indent=2)

    def t10_unified_resolution(dst):
        sp = os.path.join(dst, "summary.json")
        s = json.load(open(sp))
        s["fixed_dns_runs"]["configs"][9]["kmax_over_kB_fit_6_27"] += 0.15
        with open(sp, "w") as f:
            json.dump(s, f, indent=2)

    def t11_subwindow_rate(dst):
        sp = os.path.join(dst, "summary.json")
        s = json.load(open(sp))
        s["fixed_dns_runs"]["configs"][3]["subwindow_rates"]["15_27"]["gamma_B"] += 0.01
        with open(sp, "w") as f:
            json.dump(s, f, indent=2)

    def t12_revision_2_dt_ratio(dst):
        sp = os.path.join(dst, "summary.json")
        s = json.load(open(sp))
        s["revision_2_audit"]["paired_cases"][0]["berr_over_mean_dt_rel_diff"] += 0.05
        with open(sp, "w") as f:
            json.dump(s, f, indent=2)

    tests = [
        ("manifest_sha256_corrupt", t1_manifest_byte),
        ("fam00_solve_lineage_mutated", t2_solve_lineage),
        ("orig_reached_target_false", t3_reached_false),
        ("orig_budget_error_sign_flip", t4_budget_sign),
        ("orig_div_max_spike", t5_div_max),
        ("diff_fe_ek_parity_broken", t6_diff_parity),
        ("ideal_hm_rk3_ratio_broken", t7_ideal_hm_ratio),
        ("coriolis_rk3_ratio_broken", t8_coriolis_ratio),
        ("summary_gamma_mismatch", t9_summary_gamma),
        ("unified_resolution_mismatch", t10_unified_resolution),
        ("subwindow_rate_mismatch", t11_subwindow_rate),
        ("revision_2_dt_ratio_mismatch", t12_revision_2_dt_ratio),
    ]
    passed = 0
    for name, fn in tests:
        with tempfile.TemporaryDirectory() as td:
            dst = make_copy(td)
            fn(dst)
            try:
                verify_root(dst, verbose=False)
            except Exception:
                passed += 1
                print(f"  tamper_test [{name}]: CAUGHT (PASS)")
            else:
                raise AssertionError(f"tamper test {name} was NOT caught!")
    return passed, len(tests)


def main():
    root = os.path.dirname(os.path.abspath(__file__))
    verify_root(root, verbose=True)
    tp, tt = run_tamper_tests(root)
    verdict = {
        "problem": "PC-11250",
        "claim": "partial result",
        "original_runs": 512,
        "original_resolved_groups": 0,
        "original_resolved_groups_fit": 0,
        "original_resolved_groups_late": 0,
        "fixed_runs": 40,
        "fixed_configs": len(FIXED_CONFIGS),
        "fixed_resolved_configs": 9,
        "fixed_resolved_runs": 36,
        "tamper_tests_passed": tp,
        "tamper_tests_total": tt,
        "verdict": "PASS",
    }
    print(f"  tamper_tests: {tp}/{tt} passed")
    print("VERDICT_JSON:", json.dumps(verdict, sort_keys=True))


if __name__ == "__main__":
    main()
