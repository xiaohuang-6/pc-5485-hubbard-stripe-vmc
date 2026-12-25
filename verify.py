#!/usr/bin/env python3
"""Pure Python 3 stdlib fail-closed verifier for archived PC-5485 (fixed) VMC results."""
import gzip
import hashlib
import json
import math
import os
import re


def sha256_hex(b):
    return hashlib.sha256(b).hexdigest()


def check_finite(x, path=""):
    if isinstance(x, float):
        if math.isnan(x) or math.isinf(x):
            raise AssertionError(f"Non-finite float at {path}: {x}")
    elif isinstance(x, dict):
        for k, v in x.items():
            check_finite(v, f"{path}.{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            check_finite(v, f"{path}[{i}]")


def approx_eq(got, exp, rtol=1e-8, atol=1e-10):
    return abs(got - exp) <= max(atol, rtol * max(1.0, abs(exp)))


def mean_sem(vals):
    n = len(vals)
    assert n >= 1, "empty vector"
    m = sum(vals) / n
    if n < 2:
        return m, 0.0
    ss = sum((x - m) ** 2 for x in vals)
    return m, math.sqrt(ss / (n * (n - 1.0)))


def exact_free_fermion_energy(lx, ly, bx, by, nup, tp):
    evals = []
    for nx in range(lx):
        kx = (2 * nx + bx) * math.pi / lx
        for ny in range(ly):
            ky = (2 * ny + by) * math.pi / ly
            evals.append(-2.0 * (math.cos(kx) + math.cos(ky)) - 4.0 * tp * math.cos(kx) * math.cos(ky))
    evals.sort()
    gap = evals[nup] - evals[nup - 1]
    assert gap > 1e-6, f"open shell {lx}x{ly} bc=({bx},{by}) nup={nup} gap={gap}"
    return 2.0 * sum(evals[:nup]) / (lx * ly), gap


def welch_diff_ci95(m1, e1, n1, m2, e2, n2):
    diff = m1 - m2
    se = math.sqrt(e1 * e1 + e2 * e2)
    if se == 0.0:
        return diff, 0.0, diff, diff, 0.0
    num = (e1 * e1 + e2 * e2) ** 2
    den = (e1 ** 4) / max(1, n1 - 1) + (e2 ** 4) / max(1, n2 - 1)
    dof = num / den if den > 0 else max(1.0, float(n1 + n2 - 2))
    tcrit = 1.96 if dof >= 100 else (2.00 if dof >= 60 else (2.042 if dof >= 30 else 2.228))
    half = tcrit * se
    return diff, se, diff - half, diff + half, abs(diff) / se


def verify_once(data_dir, manifest, summary, tamper=None):
    # 1. Manifest SHA-256 and byte-length verification (raw + gzip)
    for idx, (fn, meta) in enumerate(sorted(manifest["files"].items())):
        p = os.path.join(data_dir, fn)
        with open(p, "rb") as fh:
            gz = fh.read()
        gz_sha = "0" * 64 if (tamper == "bad_manifest_sha" and idx == 0) else sha256_hex(gz)
        assert gz_sha == meta["gz_sha256"] and len(gz) == meta["gz_bytes"], f"gz mismatch {fn}"
        raw = gzip.decompress(gz)
        assert sha256_hex(raw) == meta["raw_sha256"] and len(raw) == meta["raw_bytes"], f"raw mismatch {fn}"

    # 2. Load and validate all production JSON shards
    runs = {}
    for fn in summary["result_files"]:
        with open(os.path.join(data_dir, fn), "rb") as fh:
            obj = json.loads(gzip.decompress(fh.read()).decode("utf-8"))
        check_finite(obj, fn)
        if tamper == "perturbed_incomplete_status" and fn == summary["result_files"][0]:
            obj["status"] = "measuring"
        assert obj["problem"] == "PC-5485", f"bad problem in {fn}"
        assert obj["code_version"] == "solve_fixed_v1", f"bad code_version in {fn}"
        assert obj["status"] == "complete", f"incomplete run in {fn}: {obj['status']}"
        assert obj["bc_forced"] is True, f"bc_forced must be True in {fn}"
        assert obj["U"] == 8 and obj["tp"] == -0.2, f"unexpected model params in {fn}"
        assert obj["sr_rejected_steps"] == 0, f"unexpected sr_rejected_steps in {fn}"
        Lx, Ly = int(obj["Lx"]), int(obj["Ly"])
        L = Lx * Ly
        assert approx_eq(obj["Ne"] / L, 0.875, rtol=1e-12, atol=1e-12), f"filling != 7/8 in {fn}"
        assert obj["n_chains"] >= 16 and obj["n_time_blocks"] >= 32, f"insufficient chains/blocks in {fn}"
        assert obj["n_blocks"] == obj["n_chains"] * obj["n_time_blocks"], f"n_blocks mismatch in {fn}"
        assert 0.0 < obj["acceptance"] < 1.0, f"bad acceptance in {fn}"
        runs[fn] = obj

    assert len(runs) == summary["run_count"], f"run count mismatch {len(runs)} != {summary['run_count']}"

    # 3. Verify consistent BC across all runs in every primary matched-BC lattice group
    expected_bcs = {tuple(map(int, k.split("x"))): v for k, v in summary["lattice_bcs"].items()}
    for rec in summary["runs"]:
        fn = rec["file"]
        obj = runs[fn]
        if rec["group"] == "primary":
            sz = (int(obj["Lx"]), int(obj["Ly"]))
            bc = list(obj["bc"])
            if tamper == "perturbed_bc_mismatch" and fn == summary["result_files"][0]:
                bc = [1 - bc[0], bc[1]]
            assert sz in expected_bcs and bc == expected_bcs[sz], f"primary BC mismatch {fn}: {sz} got {bc} exp {expected_bcs.get(sz)}"

    # 4. Verify per-run physics invariants and chain-SEM recomputation
    for idx, rec in enumerate(summary["runs"]):
        fn = rec["file"]
        obj = runs[fn]
        Lx, Ly = int(obj["Lx"]), int(obj["Ly"])
        L = Lx * Ly
        lam = int(obj["lambda_c"])
        rmaxY, rmaxX = Ly // 2, Lx // 2

        e_site = float(obj["E_site"])
        if tamper == "perturbed_E_site" and idx == 0:
            e_site += 1e-3
        assert approx_eq(e_site, rec["E_site"], rtol=1e-9, atol=1e-11), f"E_site mismatch summary {fn}"
        assert approx_eq(obj["E_site_err"], rec["E_site_err"], rtol=1e-9, atol=1e-12), f"E_site_err mismatch {fn}"
        assert -1.0 < e_site < -0.5, f"E_site out of physical range in {fn}: {e_site}"

        cmE = obj["E_site_chain_means"]
        cmD = obj["double_occ_chain_means"]
        cmP = obj["Pd_long_y_chain_means"]
        assert len(cmE) == obj["n_chains"] == len(cmD) == len(cmP), f"chain vector length mismatch {fn}"
        mE, sE = mean_sem(cmE)
        mD, sD = mean_sem(cmD)
        mP, sP = mean_sem(cmP)
        assert approx_eq(mE, e_site, rtol=1e-9, atol=1e-10), f"chain mean E mismatch {fn}"
        assert approx_eq(sE, obj["E_site_err"], rtol=1e-8, atol=1e-11), f"chain SEM E mismatch {fn}"
        assert approx_eq(mD, obj["double_occ"], rtol=1e-9, atol=1e-10), f"chain mean D mismatch {fn}"
        assert approx_eq(sD, obj["double_occ_err"], rtol=1e-8, atol=1e-11), f"chain SEM D mismatch {fn}"
        assert approx_eq(mP, obj["Pd_long_y_avg"], rtol=1e-9, atol=1e-10), f"chain mean Pd mismatch {fn}"
        assert approx_eq(sP, obj["Pd_long_y_err"], rtol=1e-8, atol=1e-11), f"chain SEM Pd mismatch {fn}"

        ekin = float(obj["E_kin_site"])
        epot = float(obj["E_pot_site"])
        if tamper == "perturbed_E_kin_pot_balance" and idx == 0:
            ekin += 5e-4
        assert approx_eq(ekin + epot, e_site, rtol=1e-9, atol=1e-10), f"E_kin+E_pot != E_site in {fn}"
        assert approx_eq(epot, obj["U"] * obj["double_occ"], rtol=1e-9, atol=1e-10), f"E_pot != U*D in {fn}"
        assert 0.0 < obj["double_occ"] < 0.25, f"unphysical double_occ in {fn}: {obj['double_occ']}"

        nx = obj["charge_profile_n_x"]
        nxe = obj["charge_profile_n_x_err"]
        ms = obj["stag_spin_profile_x"]
        mse = obj["stag_spin_profile_x_err"]
        assert len(nx) == Lx and len(nxe) == Lx and len(ms) == Lx and len(mse) == Lx
        n_avg = sum(nx) / Lx
        if tamper == "perturbed_charge_sum" and idx == 0:
            n_avg += 1e-3
        assert abs(n_avg - obj["Ne"] / L) < 1e-8, f"charge conservation violated in {fn}: {n_avg}"

        Py = obj["Pd_parallel_y_r_avg"]
        Pye = obj["Pd_parallel_y_r_err"]
        Px = obj["Pd_perp_x_r"]
        Pxe = obj["Pd_perp_x_r_err"]
        Py_flat = obj["Pd_parallel_y_by_x_flat"]
        assert len(Py) == rmaxY + 1 and len(Pye) == rmaxY + 1
        assert len(Px) == rmaxX + 1 and len(Pxe) == rmaxX + 1
        assert len(Py_flat) == Lx * (rmaxY + 1)
        assert all(v >= 0.0 for v in Pye[3:]) and all(v >= 0.0 for v in Pxe[3:])
        r0 = max(3, Ly // 4)
        exp_pl = sum(Py[r0:rmaxY + 1]) / (rmaxY - r0 + 1)
        if tamper == "perturbed_pd_long_avg" and idx == 0:
            exp_pl += 1e-4
        assert approx_eq(exp_pl, obj["Pd_long_y_avg"], rtol=1e-8, atol=1e-10), f"Pd_long_y_avg mismatch in {fn}"
        for r in range(3, rmaxY + 1):
            col_avg = sum(Py_flat[x * (rmaxY + 1) + r] for x in range(Lx)) / Lx
            assert approx_eq(col_avg, Py[r], rtol=1e-8, atol=1e-10), f"Pd_parallel_y_by_x avg mismatch r={r} in {fn}"

        if lam == -1:
            assert abs(obj["params"][2]) == 0.0 and abs(obj["params"][3]) == 0.0
            assert max(abs(v) for v in ms) < 5e-2, f"unexpected spin order in paramag {fn}"
        elif lam == 0:
            assert abs(obj["params"][3]) == 0.0
        elif lam > 0:
            assert Lx % (2 * lam) == 0, f"incommensurate Lx={Lx} lam={lam}"

        assert len(obj["E_site_rebin_bs"]) >= 1 and len(obj["E_site_rebin_bs"]) == len(obj["E_site_rebin_err"])
        assert obj["tau_int_blocks"] >= 0.5 and all(v >= 0.0 for v in obj["E_site_rebin_err"])
        assert obj["sr_steps"] >= 600 and len(obj["trace_E_site"]) == obj["sr_steps"]

    # 5. Parse test_output.txt.gz and independently recompute every U=0 exact energy
    with open(os.path.join(data_dir, "test_output.txt.gz"), "rb") as fh:
        ttest = gzip.decompress(fh.read()).decode("utf-8")
    assert "ALL TESTS PASSED" in ttest, "solver --test did not pass"
    m_t1 = re.search(r"\[test1 summary\] max_term_rel=(\S+) .* max_Eloc_abs=(\S+) max_singlet_pairDD_abs=(\S+) .* max_triplet_bug_diff=(\S+) logder_rel=(\S+)", ttest)
    assert m_t1, "missing [test1 summary]"
    assert float(m_t1.group(1)) < 1e-9 and float(m_t1.group(2)) < 1e-10
    assert float(m_t1.group(3)) < 1e-11 and float(m_t1.group(4)) > 0.1 and float(m_t1.group(5)) < 1e-4

    m_t2 = re.findall(r"\[test2 U=0\]\s*(\d+)x(\d+)\s+bc=\((\d+),(\d+)\)\s+Nup=\s*(\d+)\s+tp=\s*(\S+)\s+gap=(\S+)\s+E_ex/site=(\S+)\s+slater_err=(\S+)\s+bdg\(1e-5\)_err=(\S+)", ttest)
    assert len(m_t2) == 10, f"expected 10 U=0 test rows, got {len(m_t2)}"
    max_u0_py = 0.0
    for lx_s, ly_s, bx_s, by_s, nup_s, tp_s, gap_s, ex_s, sl_s, bdg_s in m_t2:
        e_py, _ = exact_free_fermion_energy(int(lx_s), int(ly_s), int(bx_s), int(by_s), int(nup_s), float(tp_s))
        if tamper == "perturbed_u0_exact" and int(lx_s) == 4 and int(ly_s) == 4:
            e_py += 1e-8
        diff = abs(e_py - float(ex_s))
        max_u0_py = max(max_u0_py, diff)
        assert diff < 1e-12, f"U=0 exact energy mismatch {lx_s}x{ly_s}: {diff}"
        assert float(sl_s) < 1e-13, f"slater_err >= 1e-13 on {lx_s}x{ly_s}"
        if bdg_s != "skip(node)":
            assert float(bdg_s) < 1e-7, f"bdg(1e-5)_err too large on {lx_s}x{ly_s}: {bdg_s}"

    m_3a = re.search(r"\[test3a .*?\] exact <H>=(\S+) VMC=(\S+) \+- (\S+) \((\S+) sigma\)", ttest)
    m_3b = re.search(r"\[test3b .*?\] exact <Pd\(3,0\)>=(\S+) VMC=(\S+) \+- (\S+) \((\S+) sigma\)", ttest)
    assert m_3a and float(m_3a.group(4)) < 4.0, "test3a failed"
    assert m_3b and float(m_3b.group(4)) < 4.0, "test3b failed"

    # 6. Verify fixed-lattice energy rankings (matched (Lx, Ly, bc)) and Welch 95% CIs
    for comp in summary["comparisons"]:
        ra = runs[comp["file_a"]]
        rb = runs[comp["file_b"]]
        assert (ra["Lx"], ra["Ly"], ra["bc"]) == (rb["Lx"], rb["Ly"], rb["bc"]), "primary comparison must share (Lx,Ly,bc)"
        diff, se, lo, hi, z = welch_diff_ci95(
            ra["E_site"], ra["E_site_err"], ra["n_chains"],
            rb["E_site"], rb["E_site_err"], rb["n_chains"],
        )
        assert approx_eq(diff, comp["delta_E"], rtol=1e-8, atol=1e-10)
        assert approx_eq(se, comp["se"], rtol=1e-8, atol=1e-11)
        assert approx_eq(lo, comp["ci95_lo"], rtol=1e-7, atol=1e-10)
        assert approx_eq(hi, comp["ci95_hi"], rtol=1e-7, atol=1e-10)
        assert approx_eq(z, comp["z_score"], rtol=1e-6, atol=1e-8)

    # 7. Verify bc_y shell-filling ablation Welch 95% CIs (same (Lx, Ly, lam), distinct bc)
    for comp in summary["bc_ablation_comparisons"]:
        ra = runs[comp["file_a"]]
        rb = runs[comp["file_b"]]
        assert (ra["Lx"], ra["Ly"], ra["lambda_c"]) == (rb["Lx"], rb["Ly"], rb["lambda_c"]), "bc ablation must share (Lx,Ly,lam)"
        assert ra["bc"] != rb["bc"], "bc ablation must compare distinct BCs"
        diff, se, lo, hi, z = welch_diff_ci95(
            ra["E_site"], ra["E_site_err"], ra["n_chains"],
            rb["E_site"], rb["E_site_err"], rb["n_chains"],
        )
        assert approx_eq(diff, comp["delta_E"], rtol=1e-8, atol=1e-10)
        assert approx_eq(se, comp["se"], rtol=1e-8, atol=1e-11)
        assert approx_eq(lo, comp["ci95_lo"], rtol=1e-7, atol=1e-10)
        assert approx_eq(hi, comp["ci95_hi"], rtol=1e-7, atol=1e-10)
        assert approx_eq(z, comp["z_score"], rtol=1e-6, atol=1e-8)

    return max_u0_py


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(here, "data")
    with open(os.path.join(data_dir, "manifest.json"), "r", encoding="utf-8") as fh:
        manifest = json.load(fh)
    with open(os.path.join(here, "summary.json"), "r", encoding="utf-8") as fh:
        summary = json.load(fh)

    max_u0_py = verify_once(data_dir, manifest, summary, tamper=None)

    tampers = [
        "bad_manifest_sha",
        "perturbed_incomplete_status",
        "perturbed_bc_mismatch",
        "perturbed_E_site",
        "perturbed_E_kin_pot_balance",
        "perturbed_charge_sum",
        "perturbed_pd_long_avg",
        "perturbed_u0_exact",
    ]
    rejected = 0
    for t in tampers:
        try:
            verify_once(data_dir, manifest, summary, tamper=t)
            raise RuntimeError(f"Tamper test {t} was NOT rejected!")
        except AssertionError:
            rejected += 1
    assert rejected == len(tampers), f"Expected {len(tampers)} rejections, got {rejected}"

    n_prim = sum(1 for r in summary["runs"] if r["group"] == "primary")
    n_abl = sum(1 for r in summary["runs"] if r["group"] == "bc_ablation")
    print(
        f"PASS PC-5485 (fixed): {summary['run_count']} complete runs verified ({n_prim} primary matched-BC + {n_abl} bc_y ablation), "
        f"chain SEMs + E_kin/E_pot + charge + singlet P_d(r) verified, "
        f"10/10 U=0 exact checks (max_py_diff={max_u0_py:.3e}), "
        f"{len(summary['comparisons'])} primary + {len(summary['bc_ablation_comparisons'])} ablation Welch CI comparisons verified, "
        f"tamper_tests: {rejected}/{len(tampers)} rejected"
    )


if __name__ == "__main__":
    main()
