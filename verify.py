#!/usr/bin/env python3
"""Pure-stdlib verifier for PC-1877 hard-sphere dimensional dynamics partial result.

Checks:
  1. data/manifest.json file list (10 files), compressed/uncompressed sizes, and SHA-256 digests.
  2. Archived solve.cpp.gz and solve_fixed.cpp.gz forensic signatures (including make_lags(20000)).
  3. All 4 original shards (512 replicas): schema, NaN/Inf, bounds, Cauchy-Schwarz m4>=msd^2,
     minimum-image L/2 > 1.2, exact prep counts, and crunch-aging acceptance-jump diagnostics.
  4. verification_checks.json.gz: exact nbr-vs-brute parity, virial B2+B3 EOS (d=3..6),
     swap MC detailed balance, and Lees-Edwards corner check.
  5. orig_replay_audit.json.gz: exact-seed crunch over-pressure ratios and zero overlaps.
  6. fixed_equilibrated_prod.json.gz: 148/148 prepared, 0 overlaps, Cauchy-Schwarz, bounds,
     exact stored window end lag t=13,366 (26,732 total W1+W2), two-window stationarity (37/37),
     status classification (25 relaxed / 8 slow / 4 metastable withdrawn), d=3 Carnahan-Starling
     Z check, monotonic D_eff/D0 vs hat_phi, non-crystallizing iso-hat and matched-Z checks.
  7. continuation_audit.json.gz: exact bit-for-bit W1/W2 parity against fixed_equilibrated_prod,
     0 overlaps, confirmed crystallization at d=3 hat=1.500 and d=4 hat=1.580 (rep 1),
     and directly measured tau_q(0.5) / eq_sweeps ratios vs summary.json.
  8. Exact agreement with summary.json across key tables, ratios, withdrawn d=3/d=4 MCT fits,
     and the arXiv:1107.4666 Table 1 d=3 conversion (phi_d=0.571 -> hat_phi_d=1.5227).
  9. Eleven fail-closed in-memory tamper tests perturbing real observables and metadata.
"""

import copy
import gzip
import hashlib
import json
import math
import os
import statistics as st
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def exact_B3_over_B2sq(d: int) -> float:
    n = 4000
    def simps(b: float) -> float:
        h = b / n
        s = math.sin(0.0) ** d + math.sin(b) ** d
        for i in range(1, n):
            s += (4.0 if i % 2 else 2.0) * (math.sin(i * h) ** d)
        return s * h / 3.0
    return 2.0 * simps(math.pi / 3.0) / simps(math.pi / 2.0)


def V_ball(d: int, r: float = 0.5) -> float:
    return (r ** d) * (math.pi ** (0.5 * d)) / math.gamma(0.5 * d + 1.0)


def box_L(N: int, d: int, phi: float) -> float:
    return (N * V_ball(d, 0.5) / phi) ** (1.0 / d)


def Z_cs3(phi: float) -> float:
    return (1.0 + phi + phi ** 2 - phi ** 3) / ((1.0 - phi) ** 3)


def check_finite(val, ctx: str) -> None:
    if not isinstance(val, (int, float)) or not math.isfinite(val):
        raise ValueError(f"Non-finite value {val!r} at {ctx}")


def load_all():
    with open(os.path.join(DATA, "manifest.json"), "r", encoding="utf-8") as f:
        dman = json.load(f)
    with open(os.path.join(ROOT, "summary.json"), "r", encoding="utf-8") as f:
        summary = json.load(f)
    orig = []
    for s in range(4):
        with gzip.open(os.path.join(DATA, f"original_results_shard{s}.json.gz"), "rt", encoding="utf-8") as f:
            orig.append(json.load(f))
    with gzip.open(os.path.join(DATA, "verification_checks.json.gz"), "rt", encoding="utf-8") as f:
        vchk = json.load(f)
    with gzip.open(os.path.join(DATA, "orig_replay_audit.json.gz"), "rt", encoding="utf-8") as f:
        replay = json.load(f)
    with gzip.open(os.path.join(DATA, "fixed_equilibrated_prod.json.gz"), "rt", encoding="utf-8") as f:
        prod = json.load(f)
    with gzip.open(os.path.join(DATA, "continuation_audit.json.gz"), "rt", encoding="utf-8") as f:
        cont = json.load(f)
    with gzip.open(os.path.join(DATA, "solve.cpp.gz"), "rt", encoding="utf-8") as f:
        solve_cpp = f.read()
    with gzip.open(os.path.join(DATA, "solve_fixed.cpp.gz"), "rt", encoding="utf-8") as f:
        solve_fixed_cpp = f.read()
    return dman, summary, orig, vchk, replay, prod, cont, solve_cpp, solve_fixed_cpp


def validate_manifest(dman: dict) -> None:
    expected = {entry["file"] for entry in dman["files"]}
    actual = {f for f in os.listdir(DATA) if f != "manifest.json"}
    if actual != expected:
        raise ValueError(f"data/ file mismatch: extra={actual - expected}, missing={expected - actual}")
    for entry in dman["files"]:
        p = os.path.join(DATA, entry["file"])
        with open(p, "rb") as f:
            comp = f.read()
        if len(comp) != entry["bytes"]:
            raise ValueError(f"Compressed size mismatch for {entry['file']}")
        if sha256_bytes(comp) != entry["sha256"]:
            raise ValueError(f"Compressed SHA-256 mismatch for {entry['file']}")
        raw = gzip.decompress(comp)
        if len(raw) != entry["uncompressed_bytes"]:
            raise ValueError(f"Uncompressed size mismatch for {entry['file']}")
        if sha256_bytes(raw) != entry["uncompressed_sha256"]:
            raise ValueError(f"Uncompressed SHA-256 mismatch for {entry['file']}")


def validate_sources(solve_cpp: str, solve_fixed_cpp: str) -> None:
    sigs = [
        "b.set(phi+.002);b.descend(small?8000:24000);b.set(phi);b.eval();",
        "for(double h:{.0002,.001,.005,.02,.04})b.mc(small?4:1000,false,h);",
        "double hat=1.12+.28*(d-3)+.045*((idx/2)%8),phi=d*hat/(1<<d);",
        "r[0]+=shear*r[1];r[0]-=L*nearbyint(r[0]/L);",
        "int acc=b.mc(t-last,false,.12/d);",
    ]
    for s in sigs:
        if s not in solve_cpp:
            raise ValueError(f"Missing expected signature in solve.cpp: {s}")
    if "mc_fast" not in solve_fixed_cpp or "contact_gZ" not in solve_fixed_cpp or "make_lags(20000)" not in solve_fixed_cpp:
        raise ValueError("Missing expected functions in solve_fixed.cpp")
    # Verify make_lags(20000) terminates at 13,366
    t = 1
    lags = []
    while t <= 20000:
        lags.append(t)
        t = 1 + int(1.55 * t)
    if lags[-1] != 13366 or t != 20718:
        raise ValueError(f"Unexpected make_lags(20000) endpoint: {lags[-1]}, next={t}")


def validate_orig_shards(orig: list, summary: dict) -> dict:
    expected_prep = [128, 124, 62, 6]
    total_reps = 0
    total_prep = 0
    min_half_L = 1e9
    jump_ratios = {}
    for s, shard in enumerate(orig):
        reps = shard["replicas"]
        if len(reps) != shard["target"] or len(reps) != 128:
            raise ValueError(f"Shard {s} count mismatch: {len(reps)} vs target {shard['target']}")
        seeds = set()
        n_prep = 0
        dim = 3 + s
        by = {}
        for r in reps:
            if r["seed"] in seeds:
                raise ValueError(f"Duplicate seed {r['seed']} in shard {s}")
            seeds.add(r["seed"])
            if r["d"] != dim:
                raise ValueError(f"Shard {s} unexpected d={r['d']}")
            L = box_L(r["N"], dim, r["phi"])
            if 0.5 * L <= 1.2:
                raise ValueError(f"Minimum-image violation L/2={0.5*L} <= 1.2 for d={dim}, N={r['N']}, phi={r['phi']}")
            min_half_L = min(min_half_L, 0.5 * L)
            if r["prepared"]:
                n_prep += 1
                prev_t = 0
                for row in r["dynamics"]:
                    t, acc, msd, m4, q, s4 = row
                    for v in (t, acc, msd, m4, q):
                        check_finite(v, f"shard{s}/seed={r['seed']}")
                    if t <= prev_t:
                        raise ValueError(f"Non-increasing t={t} <= {prev_t} in shard {s}")
                    prev_t = t
                    if not (0.0 <= acc <= 1.0):
                        raise ValueError(f"Acceptance out of [0,1]: {acc} in shard {s}")
                    if not (0.0 <= q <= 1.0):
                        raise ValueError(f"Overlap q out of [0,1]: {q} in shard {s}")
                    if msd < 0.0:
                        raise ValueError(f"Negative MSD: {msd} in shard {s}")
                    if m4 + 1e-12 < msd * msd:
                        raise ValueError(f"Cauchy-Schwarz violation m4={m4} < msd^2={msd*msd} in shard {s}")
                    if len(s4) != 4:
                        raise ValueError(f"Expected 4 s4 modes, got {len(s4)}")
                    for sv in s4:
                        check_finite(sv, f"shard{s}/s4")
                        if sv < 0.0:
                            raise ValueError(f"Negative s4 mode {sv} in shard {s}")
                by.setdefault((r["N"], round(r["phi"] * (2 ** dim) / dim, 3)), []).append(r)
        if n_prep != expected_prep[s]:
            raise ValueError(f"Shard {s} prepared count {n_prep} != expected {expected_prep[s]}")
        total_reps += len(reps)
        total_prep += n_prep
        if s == 1 and (192, 1.625) in by:
            rs = by[(192, 1.625)]
            jump_ratios["d4_192_1.625"] = st.mean(r["dynamics"][-1][1] for r in rs) / st.mean(r["dynamics"][0][1] for r in rs)
        if s == 2 and (192, 1.68) in by:
            rs = by[(192, 1.68)]
            jump_ratios["d5_192_1.680"] = st.mean(r["dynamics"][-1][1] for r in rs) / st.mean(r["dynamics"][0][1] for r in rs)

    if total_reps != summary["original_shards_audit"]["total_replicas"]:
        raise ValueError("total_replicas mismatch vs summary.json")
    if total_prep != summary["original_shards_audit"]["total_prepared"]:
        raise ValueError("total_prepared mismatch vs summary.json")
    if abs(min_half_L - summary["original_shards_audit"]["min_half_L_over_all"]) > 1e-5:
        raise ValueError("min_half_L_over_all mismatch vs summary.json")
    if jump_ratios["d4_192_1.625"] < 5.0 or jump_ratios["d5_192_1.680"] < 5.0:
        raise ValueError(f"Expected severe quench-aging acc jump (>5x), got {jump_ratios}")
    return {"total_reps": total_reps, "total_prep": total_prep, "min_half_L": min_half_L, "jump_ratios": jump_ratios}


def validate_vchk(vchk: dict) -> None:
    for row in vchk["nbr_vs_brute_parity"]:
        if row["acc_fast"] != row["acc_orig"] or row["max_dx"] != 0.0:
            raise ValueError(f"Neighbor-list vs brute-force parity failed: {row}")
        if row["ov_fast"] != 0 or row["ov_orig"] != 0 or row["min_r"] < 1.0:
            raise ValueError(f"Overlap violation in parity test: {row}")
    dims_seen = set()
    for row in vchk["low_density_virial"]:
        d = row["d"]
        dims_seen.add(d)
        b2 = 2 ** (d - 1)
        b3_r = exact_B3_over_B2sq(d)
        z_vir3 = 1.0 + b2 * row["phi"] + b3_r * (b2 ** 2) * (row["phi"] ** 2)
        if abs(z_vir3 - row["Z_vir3"]) > 1e-6:
            raise ValueError(f"Virial reference mismatch for d={d}: {z_vir3} vs {row['Z_vir3']}")
        z_diff = abs(row["Z_mc"] - z_vir3) / row["Z_se"]
        if z_diff > 2.5:
            raise ValueError(f"Virial EOS check failed for d={d}: |dZ|={z_diff:.2f} sigma > 2.5")
        if row["ov"] != 0 or row["min_r"] < 1.0:
            raise ValueError(f"Overlap violation in virial test: {row}")
    if dims_seen != {3, 4, 5, 6}:
        raise ValueError(f"Missing dimensions in virial check: {dims_seen}")
    for row in vchk["swap_detailed_balance"]:
        if abs(row["p_a0_large"] - 0.5) > 0.015 or row["ov0"] != 0 or row["ov1"] != 0:
            raise ValueError(f"Swap detailed balance check failed: {row}")
    le = vchk["lees_edwards_audit"]
    if le["periodic_y_dist"] != 0.0 or abs(le["inside_halfL_orig"] - le["inside_halfL_exact"]) > 1e-9:
        raise ValueError(f"Lees-Edwards interior check failed: {le}")
    if le["corner_orig"] <= le["corner_exact"] + 0.5:
        raise ValueError(f"Lees-Edwards corner audit discrepancy missing: {le}")


def validate_replay(replay: dict) -> dict:
    ratios = {}
    for r in replay["replicas"]:
        if not r["prepared"] or r["ov_post_descend"] != 0 or r["ov_end"] != 0 or r["min_r_end"] < 1.0:
            raise ValueError(f"Replay overlap/prep violation: {r['d']}, {r['hat_phi']}")
        z0 = r["Z_start"]
        z_end = r["snapshots"][-1]["Z"]
        key = f"d{r['d']}_hat{r['hat_phi']:.3f}"
        ratios[key] = z0 / z_end
        if r["d"] == 3 and r["q6_end"] > 0.05:
            raise ValueError(f"Unexpected 3D crystallization in replay: q6={r['q6_end']}")
    for k in ("d4_hat1.580", "d4_hat1.625", "d5_hat1.680", "d5_hat1.725"):
        if ratios[k] < 2.0:
            raise ValueError(f"Expected Z_start/Z_end > 2.0 at {k}, got {ratios[k]:.3f}")
    return ratios


def log_interp(x0: float, y0: float, x1: float, y1: float, x: float) -> float:
    return math.exp(math.log(y0) + (x - x0) / (x1 - x0) * (math.log(y1) - math.log(y0)))


def validate_prod(prod: dict, summary: dict) -> dict:
    reps = prod["replicas"]
    if len(reps) != 148:
        raise ValueError(f"Expected 148 prod replicas, got {len(reps)}")
    groups = {}
    for r in reps:
        if not r["prepared"]:
            raise ValueError(f"Unprepared replica in prod: seed={r['seed']}")
        if r["ov"] != 0 or r["min_r"] < 1.0:
            raise ValueError(f"Overlap in prod replica seed={r['seed']}: ov={r['ov']}, min_r={r['min_r']}")
        d = r["d"]
        for wk in ("W1", "W2"):
            prev_t = 0
            for row in r[wk]:
                t, acc, msd, m4, q = row
                for v in (t, acc, msd, m4, q):
                    check_finite(v, f"prod/seed={r['seed']}/{wk}")
                if t <= prev_t:
                    raise ValueError(f"Non-increasing lag in {wk}: {t} <= {prev_t}")
                prev_t = t
                if not (0.0 <= acc <= 1.0) or not (0.0 <= q <= 1.0) or msd < 0.0:
                    raise ValueError(f"Bounds violation in {wk} seed={r['seed']}")
                if m4 + 1e-12 < msd * msd:
                    raise ValueError(f"Cauchy-Schwarz violation in {wk} seed={r['seed']}")
            if r[wk][-1][0] != 13366:
                raise ValueError(f"Unexpected stored window end lag {r[wk][-1][0]} != 13366 in {wk} seed={r['seed']}")
        if d == 3 and r["q6"] > 0.12:
            raise ValueError(f"3D short-window crystallization violation: q6={r['q6']}")
        groups.setdefault((d, r["N"], round(r["hat_phi"], 6)), []).append(r)

    if len(groups) != 37:
        raise ValueError(f"Expected 37 state points, got {len(groups)}")

    sum_map = {(r["d"], r["N"], round(r["hat_phi"], 6)): r for r in summary["fixed_prod_audit"]["state_points"]}
    max_abs_dacc = 0.0
    max_abs_dZrel = 0.0
    max_abs_dMrel = 0.0
    n_relaxed = 0
    n_slow = 0
    n_meta = 0
    for key, gs in sorted(groups.items()):
        d, N, hat = key
        phi = gs[0]["phi"]
        two_d_D0 = 0.0012 / d
        a1 = st.mean(r["W1_acc"] for r in gs)
        a2 = st.mean(r["W2_acc"] for r in gs)
        da = a2 - a1
        Z1 = st.mean(r["W1_Z"] for r in gs)
        Z2 = st.mean(r["W2_Z"] for r in gs)
        Zm = 0.5 * (Z1 + Z2)
        dZrel = (Z2 - Z1) / max(1.0, Zm)
        m1 = st.mean(r["W1"][-1][2] for r in gs)
        m2 = st.mean(r["W2"][-1][2] for r in gs)
        mm = 0.5 * (m1 + m2)
        dMrel = (m2 - m1) / max(1e-12, mm)
        DoD0 = st.mean(
            (W[-1][2] - W[-3][2]) / (two_d_D0 * (W[-1][0] - W[-3][0]))
            for r in gs for W in (r["W1"], r["W2"])
        )
        max_abs_dacc = max(max_abs_dacc, abs(da))
        max_abs_dZrel = max(max_abs_dZrel, abs(dZrel))
        max_abs_dMrel = max(max_abs_dMrel, abs(dMrel))
        if abs(da) >= 0.015 or abs(dZrel) >= 0.08 or abs(dMrel) >= 0.16:
            raise ValueError(f"Stationarity gate failed at {key}: da={da:.4f}, dZrel={dZrel:.4f}, dMrel={dMrel:.4f}")
        if d == 3 and N == 384:
            zcs = Z_cs3(phi)
            if abs(Zm - zcs) / zcs > 0.06:
                raise ValueError(f"d=3 Carnahan-Starling check failed at hat={hat}: Z={Zm:.3f} vs CS={zcs:.3f}")
        srow = sum_map[key]
        if abs(mm - srow["msd_end"]) > 1e-6 or abs(Zm - srow["Z_mean"]) > 1e-6 or abs(DoD0 - srow["D_eff_over_D0"]) > 1e-6:
            raise ValueError(f"summary.json mismatch at {key}")
        if srow["stored_window_sweeps"] != 13366:
            raise ValueError(f"summary.json stored_window_sweeps mismatch at {key}")
        if srow["status"] == "metastable_crystallizing_withdrawn":
            n_meta += 1
        elif srow["status"] == "slow_supercooled_tau_gt_window":
            n_slow += 1
        elif srow["status"] == "relaxed_liquid_eq_ge_3.67_tau_half":
            n_relaxed += 1
        else:
            raise ValueError(f"Unknown status at {key}: {srow['status']}")

    if (n_relaxed, n_slow, n_meta) != (25, 8, 4):
        raise ValueError(f"Unexpected status counts: {(n_relaxed, n_slow, n_meta)}")

    # Monotonicity of D_eff/D0 vs hat_phi for large N in every dimension
    for d, N_use in [(3, 384), (4, 384), (5, 384), (6, 512)]:
        pts = sorted((hat, sum_map[(d, N_use, hat)]["D_eff_over_D0"]) for (dd, nn, hat) in sum_map if dd == d and nn == N_use)
        for i in range(1, len(pts)):
            if pts[i][1] >= pts[i - 1][1]:
                raise ValueError(f"Non-monotonic D_eff/D0 in d={d}: {pts}")

    # Cross-dimensional speedup excluding metastable d=3 hat=1.500 and d=4 hat=1.580
    d3 = sum_map[(3, 384, 1.435)]["D_eff_over_D0"]
    d4a = sum_map[(4, 384, 1.45)]["D_eff_over_D0"]
    d5 = sum_map[(5, 384, 1.48)]["D_eff_over_D0"]
    d6 = sum_map[(6, 512, 1.493)]["D_eff_over_D0"]
    if not (d3 < d4a < d5 < d6):
        raise ValueError(f"Expected D_eff(d=3)<D_eff(d=4)<D_eff(d=5)<D_eff(d=6) across relaxed points, got {d3}, {d4a}, {d5}, {d6}")
    raw_ratio = d6 / d3
    d6_interp = log_interp(1.36, sum_map[(6, 512, 1.36)]["D_eff_over_D0"], 1.493, d6, 1.435)
    interp_ratio = d6_interp / d3
    iso = summary["iso_hat_comparison"]
    if abs(raw_ratio - iso["raw_ratio_d6_1.493_over_d3_1.435"]) > 1e-5:
        raise ValueError("raw_ratio mismatch vs summary.json")
    if abs(interp_ratio - iso["log_linear_interp_at_hat_1.435"]["ratio_d6_over_d3_at_1.435"]) > 1e-5:
        raise ValueError("interp_ratio mismatch vs summary.json")
    if iso["withdrawn_ratio_d6_1.493_over_d3_1.500"] is not None:
        raise ValueError("Old 7.96x ratio must remain withdrawn")

    return {
        "max_abs_dacc": max_abs_dacc,
        "max_abs_dZrel": max_abs_dZrel,
        "max_abs_dMrel": max_abs_dMrel,
        "n_relaxed": n_relaxed,
        "n_slow": n_slow,
        "n_meta": n_meta,
        "raw_ratio_d6_d3": raw_ratio,
        "interp_ratio_d6_d3_1435": interp_ratio,
    }


def validate_cont(cont: dict, prod: dict, summary: dict) -> dict:
    pmap = {r["seed"]: r for r in prod["replicas"]}
    reps = cont["replicas"]
    if len(reps) != 10:
        raise ValueError(f"Expected 10 continuation replicas, got {len(reps)}")
    smap = {r["seed"]: r for r in summary["continuation_audit"]}
    max_parity_err = 0.0
    cryst_flags = {}
    for r in reps:
        pr = pmap[r["seed"]]
        for ck, pk in [
            ("W1_acc", "W1_acc"),
            ("W2_acc", "W2_acc"),
            ("W1_Z", "W1_Z"),
            ("W2_Z", "W2_Z"),
            ("sk_over_N_w2", "sk_over_N"),
            ("q6_w2", "q6"),
        ]:
            err = abs(r[ck] - pr[pk])
            max_parity_err = max(max_parity_err, err)
            if err > 0.0:
                raise ValueError(f"Continuation parity mismatch seed={r['seed']} field={ck}: {r[ck]} vs {pr[pk]}")
        if r["ov_w2"] != 0 or r["ov_end"] != 0 or r["min_r_end"] < 1.0:
            raise ValueError(f"Overlap in continuation seed={r['seed']}")
        q6_max = max(sn["q6"] for sn in r["snapshots"])
        sk_max = max(sn["sk_over_N"] for sn in r["snapshots"])
        sf = r["snapshots"][-1]
        is_cryst = (r["d"] == 3 and q6_max > 0.5) or (r["d"] >= 4 and sk_max > 0.5)
        sr = smap[r["seed"]]
        if sr["crystallized"] != is_cryst:
            raise ValueError(f"crystallized flag mismatch vs summary.json at seed={r['seed']}")
        if abs((r["tau_q_half_meas"] or -1.0) - (sr["tau_q_half_meas"] or -1.0)) > 0.2:
            raise ValueError(f"tau_q_half_meas mismatch vs summary.json at seed={r['seed']}")
        cryst_flags[(r["d"], r["N"], round(r["hat_phi"], 3), r["rep"])] = (is_cryst, q6_max, sk_max, r["W2_Z"], sf["Z"])

    # Require confirmed crystallization in archived continuations
    d3_c = cryst_flags[(3, 384, 1.5, 0)]
    d4_c = cryst_flags[(4, 192, 1.58, 1)]
    if not (d3_c[0] and d3_c[4] < d3_c[3] - 4.0):
        raise ValueError(f"Expected confirmed d=3 hat=1.500 crystallization, got {d3_c}")
    if not (d4_c[0] and d4_c[4] < d4_c[3] - 10.0):
        raise ValueError(f"Expected confirmed d=4 hat=1.580 rep=1 crystallization, got {d4_c}")

    return {
        "n_cont": len(reps),
        "max_parity_err": max_parity_err,
        "d3_150_q6_max": d3_c[1],
        "d4_158_r1_sk_max": d4_c[2],
    }


def validate_mct_withdrawals(summary: dict) -> dict:
    mct = summary["exploratory_mct_fits"]
    if "d=3_N384_4pt_no_1.500" in mct:
        raise ValueError("Legacy active d=3 fit key must be replaced by withdrawn record")
    d3 = mct.get("d=3_N384_withdrawn")
    if not isinstance(d3, dict) or d3.get("status") != "withdrawn" or d3.get("withdrawn_estimate") is not None:
        raise ValueError("Standalone d=3 MCT arrest fit must remain withdrawn (withdrawn_estimate=None)")
    d4 = mct.get("d=4_N384_withdrawn")
    if not isinstance(d4, dict) or d4.get("status") != "withdrawn":
        raise ValueError("Standalone d=4 MCT arrest fit must remain withdrawn")
    lit_d3 = summary["literature_benchmarks"].get("hat_phi_d_d3")
    if not isinstance(lit_d3, dict):
        raise ValueError("Missing literature_benchmarks.hat_phi_d_d3 (arXiv:1107.4666 Table 1)")
    phi_ref = lit_d3["phi_d"]
    hat_ref = lit_d3["hat_phi_d"]
    if abs(phi_ref - 0.571) > 1e-9 or abs(phi_ref * 8.0 / 3.0 - hat_ref) > 1e-5:
        raise ValueError(f"arXiv:1107.4666 Table 1 d=3 conversion mismatch: phi={phi_ref}, hat={hat_ref}")
    del3 = d3["delta_vs_arXiv_1107_4666_table1"]
    fix_hat = d3["fixed_gamma_2.2_diagnostic"]["hat_phi_d"]
    free_hat = d3["free_fit_diagnostic"]["hat_phi_d"]
    if abs((fix_hat - hat_ref) - del3["gamma_2.2_delta_hat_phi"]) > 1e-4:
        raise ValueError("d=3 gamma=2.2 delta_hat_phi mismatch vs arXiv:1107.4666 Table 1")
    if abs((free_hat - hat_ref) - del3["free_gamma_delta_hat_phi"]) > 1e-4:
        raise ValueError("d=3 free-gamma delta_hat_phi mismatch vs arXiv:1107.4666 Table 1")
    if abs((fix_hat * 3.0 / 8.0 - phi_ref) - del3["gamma_2.2_delta_phi"]) > 1e-4:
        raise ValueError("d=3 gamma=2.2 delta_phi mismatch vs arXiv:1107.4666 Table 1")
    if abs((free_hat * 3.0 / 8.0 - phi_ref) - del3["free_gamma_delta_phi"]) > 1e-4:
        raise ValueError("d=3 free-gamma delta_phi mismatch vs arXiv:1107.4666 Table 1")
    return {
        "d3_lit_phi": phi_ref,
        "d3_lit_hat": hat_ref,
        "d3_fix_delta_hat": del3["gamma_2.2_delta_hat_phi"],
        "d3_free_delta_hat": del3["free_gamma_delta_hat_phi"],
    }


def run_tamper_tests(orig, vchk, replay, prod, cont, summary) -> int:
    tests = []

    def expect_fail(name, fn):
        try:
            fn()
        except ValueError:
            tests.append(name)
            return
        raise RuntimeError(f"Tamper test '{name}' FAILED to reject perturbed data!")

    def t1():
        o = copy.deepcopy(orig)
        row = o[0]["replicas"][0]["dynamics"][-1]
        row[3] = 0.5 * (row[2] ** 2)
        validate_orig_shards(o, summary)

    def t2():
        o = copy.deepcopy(orig)
        o[1]["replicas"][0]["dynamics"][0][1] = 1.05
        validate_orig_shards(o, summary)

    def t3():
        v = copy.deepcopy(vchk)
        v["nbr_vs_brute_parity"][0]["max_dx"] = 1e-4
        validate_vchk(v)

    def t4():
        v = copy.deepcopy(vchk)
        v["low_density_virial"][1]["Z_mc"] += 0.5
        validate_vchk(v)

    def t5():
        rp = copy.deepcopy(replay)
        for r in rp["replicas"]:
            if r["d"] == 5 and abs(r["hat_phi"] - 1.68) < 1e-4:
                r["Z_start"] = r["snapshots"][-1]["Z"]
        validate_replay(rp)

    def t6():
        p = copy.deepcopy(prod)
        p["replicas"][0]["ov"] = 1
        validate_prod(p, summary)

    def t7():
        p = copy.deepcopy(prod)
        for r in p["replicas"]:
            if r["d"] == 4 and r["N"] == 384 and abs(r["hat_phi"] - 1.58) < 1e-4:
                r["W2_acc"] += 0.05
        validate_prod(p, summary)

    def t8():
        p = copy.deepcopy(prod)
        p["replicas"][0]["W1"][-1][2] *= 1.20
        validate_prod(p, summary)

    def t9():
        p = copy.deepcopy(prod)
        p["replicas"][0]["W1"][-1][0] = 20000
        validate_prod(p, summary)

    def t10():
        c = copy.deepcopy(cont)
        for r in c["replicas"]:
            if r["d"] == 4 and r["N"] == 192 and abs(r["hat_phi"] - 1.58) < 1e-4 and r["rep"] == 1:
                for sn in r["snapshots"]:
                    sn["sk_over_N"] = 0.07
        validate_cont(c, prod, summary)

    def t11():
        sm = copy.deepcopy(summary)
        sm["exploratory_mct_fits"]["d=3_N384_withdrawn"]["status"] = "active"
        sm["exploratory_mct_fits"]["d=3_N384_withdrawn"]["withdrawn_estimate"] = 1.615
        validate_mct_withdrawals(sm)

    for name, fn in [
        ("orig_cauchy_schwarz", t1),
        ("orig_acceptance_bound", t2),
        ("vchk_nbr_parity", t3),
        ("vchk_virial_eos", t4),
        ("replay_crunch_overpressure", t5),
        ("prod_hard_sphere_overlap", t6),
        ("prod_stationarity_drift", t7),
        ("prod_msd_summary_mismatch", t8),
        ("prod_window_length_mismatch", t9),
        ("cont_crystallization_hidden", t10),
        ("mct_d3_withdrawal_reverted", t11),
    ]:
        expect_fail(name, fn)
    return len(tests)


def main() -> int:
    dman, summary, orig, vchk, replay, prod, cont, solve_cpp, solve_fixed_cpp = load_all()
    validate_manifest(dman)
    validate_sources(solve_cpp, solve_fixed_cpp)
    os_res = validate_orig_shards(orig, summary)
    validate_vchk(vchk)
    rp_res = validate_replay(replay)
    pr_res = validate_prod(prod, summary)
    ct_res = validate_cont(cont, prod, summary)
    mw_res = validate_mct_withdrawals(summary)
    n_tamper = run_tamper_tests(orig, vchk, replay, prod, cont, summary)

    print("PC-1877 VERIFICATION PASSED")
    print(f"manifest_files={len(dman['files'])}")
    print(f"orig_replicas={os_res['total_reps']} orig_prepared={os_res['total_prep']} min_half_L={os_res['min_half_L']:.6f}")
    print(f"orig_acc_jump_d4_1.625={os_res['jump_ratios']['d4_192_1.625']:.4f}x orig_acc_jump_d5_1.680={os_res['jump_ratios']['d5_192_1.680']:.4f}x")
    print(f"replay_Z_ratio_d4_1.580={rp_res['d4_hat1.580']:.4f}x replay_Z_ratio_d4_1.625={rp_res['d4_hat1.625']:.4f}x replay_Z_ratio_d5_1.680={rp_res['d5_hat1.680']:.4f}x")
    print(f"prod_runs=148 prod_prepared=148 prod_overlaps=0 stored_window_sweeps=13366 state_points=37 stationary=37")
    print(f"prod_status relaxed={pr_res['n_relaxed']} slow_gt_window={pr_res['n_slow']} metastable_withdrawn={pr_res['n_meta']}")
    print(f"prod_max_abs_dacc={pr_res['max_abs_dacc']:.6f} prod_max_abs_dZrel={pr_res['max_abs_dZrel']:.6f} prod_max_abs_dMrel={pr_res['max_abs_dMrel']:.6f}")
    print(f"relaxed_raw_D_ratio_d6_1.493_over_d3_1.435={pr_res['raw_ratio_d6_d3']:.4f}x relaxed_interp_D_ratio_at_1.435={pr_res['interp_ratio_d6_d3_1435']:.4f}x")
    print(f"cont_replicas={ct_res['n_cont']} cont_max_parity_err={ct_res['max_parity_err']:.1e} d3_1.500_q6_max={ct_res['d3_150_q6_max']:.4f} d4_1.580_r1_sk_max={ct_res['d4_158_r1_sk_max']:.4f}")
    print(f"mct_withdrawn=d3,d4 d3_ref_phi={mw_res['d3_lit_phi']:.3f} d3_ref_hat={mw_res['d3_lit_hat']:.4f} d3_fix_delta_hat={mw_res['d3_fix_delta_hat']:+.4f} d3_free_delta_hat={mw_res['d3_free_delta_hat']:+.4f}")
    print(f"tamper_tests_passed={n_tamper}/11")
    return 0


if __name__ == "__main__":
    sys.exit(main())
