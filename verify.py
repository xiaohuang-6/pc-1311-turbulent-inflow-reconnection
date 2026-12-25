#!/usr/bin/env python3
"""Independent pure-stdlib verifier for PC-1311 partial computational result.

Recomputes every summary statistic, flux-balance diagnostic, laminar
averaging-window sensitivity, matched-M_A / matched-eps comparison, and
scaling-law regression (including leave-one-out cross-eta sensitivity)
directly from the 16 gzip-compressed shard files in data/, checks data integrity
against data/manifest.json and summary.json, and executes 7 fail-closed
in-memory tamper tests perturbing real physical observables.
"""

from collections import defaultdict
import copy
import gzip
import hashlib
import json
import math
import os
import statistics
import sys


REPO_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(REPO_DIR, "data")
SERIES_KEYS = (
    "t", "F", "psiX1", "psiX2", "etajX1", "etajX2",
    "Ek", "Em", "jmax", "urms_up", "dBrms_up", "nX1", "nX2",
)
EPS_LIST_EXPECTED = (0.0, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1)
KF_LIST_EXPECTED = (3, 6, 12, 24)


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def load_data():
    dm_path = os.path.join(DATA_DIR, "manifest.json")
    with open(dm_path, "r", encoding="utf-8") as f:
        dmanifest = json.load(f)

    solve_meta = dmanifest["solve_source"]
    with open(os.path.join(DATA_DIR, solve_meta["file"]), "rb") as f:
        solve_gz = f.read()
    solve_raw = gzip.decompress(solve_gz)

    shards = []
    for sm in dmanifest["shards"]:
        p = os.path.join(DATA_DIR, sm["file"])
        with open(p, "rb") as f:
            gz_bytes = f.read()
        raw_bytes = gzip.decompress(gz_bytes)
        payload = json.loads(raw_bytes.decode("utf-8"))
        shards.append((sm, gz_bytes, raw_bytes, payload))

    with open(os.path.join(REPO_DIR, "summary.json"), "r", encoding="utf-8") as f:
        summary = json.load(f)

    return dmanifest, solve_meta, solve_gz, solve_raw, shards, summary


def recompute_case_metrics(c: dict) -> dict:
    s = c["series"]
    t = s["t"]
    F = s["F"]
    ej1 = s["etajX1"]
    ej2 = s["etajX2"]
    urms = s["urms_up"]
    brms = s["dBrms_up"]
    n1 = s["nX1"]
    n2 = s["nX2"]
    n = len(t)
    if n < 3:
        raise ValueError(f"Case seed={c.get('seed')} has fewer than 3 time samples")

    F0 = F[0]
    i05 = 0
    i30 = 0
    for i in range(n):
        frac = (F0 - F[i]) / F0
        if not i05 and frac >= 0.05:
            i05 = i
        if not i30 and frac >= 0.30:
            i30 = i
    frac_end = (F0 - F[-1]) / F0

    best_r = -1e300
    best_t = -1.0
    for i in range(n):
        a = i
        b = i
        while a > 0 and t[i] - t[a] < 0.5:
            a -= 1
        while b + 1 < n and t[b] - t[i] < 0.5:
            b += 1
        if t[b] > t[a]:
            r = -0.5 * (F[b] - F[a]) / (t[b] - t[a])
            if r > best_r:
                best_r = r
                best_t = t[i]

    t05 = t[i05] if i05 else -1.0
    t30 = t[i30] if i30 else -1.0
    iend = i30 if i30 else n - 1
    if not (i05 and iend > i05):
        raise ValueError(f"Case seed={c.get('seed')} did not reach 5% reconnected flux")

    R_win = -0.5 * (F[iend] - F[i05]) / (t[iend] - t[i05])
    cnt = iend - i05 + 1
    ma_up = sum(urms[i05:iend + 1]) / cnt
    db_up = sum(brms[i05:iend + 1]) / cnt
    nx_mean = sum(0.5 * (n1[i] + n2[i]) for i in range(i05, iend + 1)) / cnt
    ej_avg = sum(-0.5 * (ej1[i] - ej2[i]) for i in range(i05, iend + 1)) / cnt
    ej_err = (ej_avg - R_win) / max(1e-12, abs(R_win))

    # Trapezoidal integral of resistive X-point EMF over [t05, t_end]
    integ = 0.0
    for i in range(i05, iend):
        r0 = -0.5 * (ej1[i] - ej2[i])
        r1 = -0.5 * (ej1[i + 1] - ej2[i + 1])
        integ += 0.5 * (r0 + r1) * (t[i + 1] - t[i])
    R_ej = integ / (t[iend] - t[i05])
    trap_err = (R_ej - R_win) / max(1e-12, abs(R_win))

    # OLS slope of -0.5 * F(t) over [t05, t_end]
    tm = sum(t[i05:iend + 1]) / cnt
    ym = sum(-0.5 * F[i] for i in range(i05, iend + 1)) / cnt
    num = sum((t[i] - tm) * (-0.5 * F[i] - ym) for i in range(i05, iend + 1))
    den = sum((t[i] - tm) ** 2 for i in range(i05, iend + 1))
    R_ols = num / den

    # Late-window rate over [t >= 50, t_end] (complete runs only)
    R_late = None
    if t[-1] >= 59.9:
        i50 = next(i for i, ti in enumerate(t) if ti >= 50.0)
        R_late = -0.5 * (F[-1] - F[i50]) / (t[-1] - t[i50])

    n_pos_dF = sum(1 for i in range(i05, iend) if F[i + 1] > F[i] + 1e-6)
    max_pos_dF = max((F[i + 1] - F[i] for i in range(i05, iend)), default=0.0)

    return {
        "F0": F0,
        "t05": t05,
        "t30": t30,
        "R_win": R_win,
        "R_peak": best_r,
        "t_peak": best_t,
        "R_ols": R_ols,
        "R_ej": R_ej,
        "R_late": R_late,
        "MA_up": ma_up,
        "dB_up": db_up,
        "nX_mean": nx_mean,
        "frac_end": frac_end,
        "ej_err": ej_err,
        "trap_err": trap_err,
        "n_pos_dF": n_pos_dF,
        "max_pos_dF": max_pos_dF,
    }


def rate_between_frac(c: dict, f1: float, f2: float) -> float:
    s = c["series"]
    t = s["t"]
    F = s["F"]
    F0 = F[0]
    i1 = next(i for i, fv in enumerate(F) if (F0 - fv) / F0 >= f1)
    i2 = next(i for i, fv in enumerate(F) if (F0 - fv) / F0 >= f2)
    return -0.5 * (F[i2] - F[i1]) / (t[i2] - t[i1])


def eval_scaling_models(recs, R_lam_map):
    models = (
        ("eps/eta", lambda r: r["eps"] / r["eta"]),
        ("eps/(kf*eta)", lambda r: r["eps"] / (r["kf"] * r["eta"])),
        ("eps/(kf^2*eta)", lambda r: r["eps"] / (r["kf"] ** 2 * r["eta"])),
        ("MA^2/eta", lambda r: r["MA_up_mean"] ** 2 / r["eta"]),
        ("MA^2/(kf^0.5*eta)", lambda r: r["MA_up_mean"] ** 2 / (r["kf"] ** 0.5 * r["eta"])),
        ("MA^2/(kf*eta)", lambda r: r["MA_up_mean"] ** 2 / (r["kf"] * r["eta"])),
        ("MA^2/(kf^1.5*eta)", lambda r: r["MA_up_mean"] ** 2 / (r["kf"] ** 1.5 * r["eta"])),
        ("MA^2/(kf^2*eta)", lambda r: r["MA_up_mean"] ** 2 / (r["kf"] ** 2 * r["eta"])),
    )
    out = {}
    for name, fn in models:
        xs = [fn(r) for r in recs]
        rs = [r["R_win_mean"] / R_lam_map[r["eta"]] for r in recs]
        ys = [rv * rv - 1.0 for rv in rs]
        c = sum(x * y for x, y in zip(xs, ys)) / sum(x * x for x in xs)
        preds = [math.sqrt(max(1.0 + c * x, 0.0)) for x in xs]
        rbar = sum(rs) / len(rs)
        r2 = 1.0 - sum((a - b) ** 2 for a, b in zip(rs, preds)) / sum((a - rbar) ** 2 for a in rs)
        rmse = math.sqrt(sum((a - b) ** 2 for a, b in zip(rs, preds)) / len(rs))

        tr = [(x, y) for x, y, r in zip(xs, ys, recs) if abs(r["eta"] - 3e-4) < 1e-9]
        c3 = sum(x * y for x, y in tr) / sum(x * x for x, _ in tr)
        te = [(x, rv) for x, rv, r in zip(xs, rs, recs) if abs(r["eta"] - 1e-4) < 1e-9]
        te_bar = sum(rv for _, rv in te) / len(te)
        te_r2 = 1.0 - sum((rv - math.sqrt(max(1.0 + c3 * x, 0.0))) ** 2 for x, rv in te) / sum((rv - te_bar) ** 2 for _, rv in te)

        # Leave-one-out sensitivity: drop the single high-leverage group (eta=1e-4, kf=3, eps=1e-2, n=2)
        keep_idx = [
            i for i, r in enumerate(recs)
            if not (abs(r["eta"] - 1e-4) < 1e-9 and r["kf"] == 3 and abs(r["eps"] - 1e-2) < 1e-12)
        ]
        xs_d = [xs[i] for i in keep_idx]
        rs_d = [rs[i] for i in keep_idx]
        ys_d = [ys[i] for i in keep_idx]
        c_d = sum(x * y for x, y in zip(xs_d, ys_d)) / sum(x * x for x in xs_d)
        preds_d = [math.sqrt(max(1.0 + c_d * x, 0.0)) for x in xs_d]
        rbar_d = sum(rs_d) / len(rs_d)
        r2_d = 1.0 - sum((a - b) ** 2 for a, b in zip(rs_d, preds_d)) / sum((a - rbar_d) ** 2 for a in rs_d)

        te_d = [
            (x, rv) for x, rv, r in zip(xs, rs, recs)
            if abs(r["eta"] - 1e-4) < 1e-9 and not (r["kf"] == 3 and abs(r["eps"] - 1e-2) < 1e-12)
        ]
        te_d_bar = sum(rv for _, rv in te_d) / len(te_d)
        te_d_r2 = 1.0 - sum((rv - math.sqrt(max(1.0 + c3 * x, 0.0))) ** 2 for x, rv in te_d) / sum((rv - te_d_bar) ** 2 for _, rv in te_d)

        out[name] = {
            "c": c,
            "r2_R_over_Rlam": r2,
            "rmse_R_over_Rlam": rmse,
            "cross_eta_c_fit_3e4": c3,
            "cross_eta_r2_pred_1e4": te_r2,
            "r2_drop_kf3_1e2": r2_d,
            "cross_eta_r2_drop_kf3_1e2": te_d_r2,
        }
    return out


def verify_all(dmanifest, solve_meta, solve_gz, solve_raw, shards, summary):
    # 1. Integrity of solve.cpp.gz and all 16 shards
    if len(shards) != 16 or dmanifest["n_shards"] != 16:
        raise ValueError("Expected exactly 16 shards")
    if len(solve_gz) != solve_meta["gz_bytes"] or sha256_bytes(solve_gz) != solve_meta["gz_sha256"]:
        raise ValueError("solve.cpp.gz compressed size/SHA-256 mismatch")
    if len(solve_raw) != solve_meta["raw_bytes"] or sha256_bytes(solve_raw) != solve_meta["raw_sha256"]:
        raise ValueError("solve.cpp raw size/SHA-256 mismatch")

    seen_seeds = set()
    complete_cases = []
    timeout_cases = []
    max_F_id_err = 0.0
    max_frac_err = 0.0
    max_Rwin_rel_err = 0.0
    max_Rpeak_rel_err = 0.0
    max_ej_summary_err = 0.0
    t0_peaks = 0
    max_trap_well_behaved = 0.0
    strong_kf3_traps = []
    strong_kf3_npos = []

    for sm, gz_bytes, raw_bytes, payload in shards:
        if len(gz_bytes) != sm["gz_bytes"] or sha256_bytes(gz_bytes) != sm["gz_sha256"]:
            raise ValueError(f"{sm['file']} compressed size/SHA-256 mismatch")
        if len(raw_bytes) != sm["raw_bytes"] or sha256_bytes(raw_bytes) != sm["raw_sha256"]:
            raise ValueError(f"{sm['file']} raw size/SHA-256 mismatch")
        if payload.get("problem") != "PC-1311":
            raise ValueError(f"{sm['file']} unexpected problem tag")

        cases = payload["cases"]
        if len(cases) != sm["n_cases_total"]:
            raise ValueError(f"{sm['file']} case count mismatch")

        n_c = 0
        n_t = 0
        for c in cases:
            seed = c["seed"]
            if seed in seen_seeds:
                raise ValueError(f"Duplicate seed detected: {seed}")
            seen_seeds.add(seed)

            s = c["series"]
            lens = {len(s[k]) for k in SERIES_KEYS}
            if len(lens) != 1:
                raise ValueError(f"Mismatched series array lengths in seed={seed}: {lens}")
            for k in SERIES_KEYS:
                for val in s[k]:
                    if not isinstance(val, (int, float)) or not math.isfinite(val):
                        raise ValueError(f"Non-finite entry in {k} for seed={seed}")

            # Exact flux identity F == psiX1 - psiX2
            for fval, p1, p2 in zip(s["F"], s["psiX1"], s["psiX2"]):
                err = abs(fval - (p1 - p2))
                if err > 2e-5:
                    raise ValueError(f"Flux identity violated in seed={seed}: |F-(p1-p2)|={err:.3e}")
                if err > max_F_id_err:
                    max_F_id_err = err

            # Exact analytic initial condition check (a=0.1, pert=1e-3, Ek0=0)
            if abs(s["F"][0] - 3.000959) > 2e-4:
                raise ValueError(f"Initial F0 mismatch in seed={seed}: {s['F'][0]}")
            if abs(s["Em"][0] - 0.468169) > 1e-4:
                raise ValueError(f"Initial Em0 mismatch in seed={seed}: {s['Em'][0]}")
            if abs(s["Ek"][0]) > 1e-12:
                raise ValueError(f"Initial Ek0 nonzero in seed={seed}: {s['Ek'][0]}")

            m = recompute_case_metrics(c)
            if m["t_peak"] < 1.0:
                t0_peaks += 1
                raise ValueError(f"R_peak occurred at t<1.0 in seed={seed} (t={m['t_peak']})")

            # Stored summary consistency (%.5g / %.6g / %.4g printf rounding)
            frac_err = abs(m["frac_end"] - c["frac_reconnected_end"])
            if frac_err > 1e-4:
                raise ValueError(f"frac_reconnected_end mismatch in seed={seed}: {frac_err:.3e}")
            max_frac_err = max(max_frac_err, frac_err)

            rw_err = abs(m["R_win"] - c["R_win"]) / max(1e-12, abs(c["R_win"]))
            if rw_err > 1e-4:
                raise ValueError(f"R_win mismatch in seed={seed}: relerr={rw_err:.3e}")
            max_Rwin_rel_err = max(max_Rwin_rel_err, rw_err)

            rp_err = abs(m["R_peak"] - c["R_peak"]) / max(1e-12, abs(c["R_peak"]))
            # t[] is serialized at %.7g precision, so an exact 0.5 window boundary
            # can shift by one 0.1-unit diagnostic step during steep bursts
            # (max observed diff 1.09%); primary rate observables (R_win, R_ols,
            # R_ej, frac_end) are checked at 1e-4 or tighter.
            if rp_err > 1.5e-2:
                raise ValueError(f"R_peak mismatch in seed={seed}: relerr={rp_err:.3e}")
            max_Rpeak_rel_err = max(max_Rpeak_rel_err, rp_err)

            ma_err = abs(m["MA_up"] - c["MA_up"]) / max(1e-6, abs(c["MA_up"]))
            db_err = abs(m["dB_up"] - c["dB_up"]) / max(1e-6, abs(c["dB_up"]))
            if ma_err > 2e-4 or db_err > 2e-4:
                raise ValueError(f"Upstream rms mismatch in seed={seed}: ma_err={ma_err:.3e}, db_err={db_err:.3e}")

            ej_err_diff = abs(m["ej_err"] - c["etaJ_vs_R_relerr"])
            if ej_err_diff > 2e-3:
                raise ValueError(f"etaJ_vs_R_relerr mismatch in seed={seed}: diff={ej_err_diff:.3e}")
            max_ej_summary_err = max(max_ej_summary_err, ej_err_diff)

            if c["status"] == "complete":
                if s["t"][-1] < 59.9:
                    raise ValueError(f"Complete case seed={seed} ended early at t={s['t'][-1]}")
                n_c += 1
                complete_cases.append((c, m))
                if c["kf"] == 3 and abs(c["eps"] - 0.1) < 1e-12:
                    strong_kf3_traps.append(m["trap_err"])
                    strong_kf3_npos.append(m["n_pos_dF"])
                else:
                    max_trap_well_behaved = max(max_trap_well_behaved, abs(m["trap_err"]))
            elif c["status"] == "timeout":
                n_t += 1
                timeout_cases.append((sm["file"], c, m))
            else:
                raise ValueError(f"Unexpected status {c['status']} in seed={seed}")

        if n_c != sm["n_complete"] or n_t != sm["n_timeout"]:
            raise ValueError(f"{sm['file']} status counts mismatch manifest")

    if len(complete_cases) != 394 or len(timeout_cases) != 2:
        raise ValueError(f"Expected 394 complete + 2 timeout, got {len(complete_cases)} + {len(timeout_cases)}")
    if dmanifest["n_complete"] != 394 or dmanifest["n_timeout_excluded"] != 2:
        raise ValueError("data/manifest.json total counts mismatch")

    # 2. Verify resistive flux-balance across well-behaved regime
    if max_trap_well_behaved > 0.04:
        raise ValueError(f"Unexpected flux-balance discrepancy outside kf=3,eps=0.1: {max_trap_well_behaved:.4f}")

    # 3. Group complete cases by (N, eta, kf, eps)
    groups = defaultdict(list)
    for c, m in complete_cases:
        groups[(c["N"], c["eta"], c["kf"], c["eps"])].append((c, m))
    if len(groups) != 40:
        raise ValueError(f"Expected 40 parameter groups, got {len(groups)}")

    # Laminar controls and averaging-window sensitivity (R_win matches sqrt(3) only in [t05, t_end])
    lam_3_c, lam_3 = groups[(1024, 3e-4, 3, 0.0)][0]
    lam_1_c, lam_1 = groups[(2048, 1e-4, 3, 0.0)][0]
    if abs(lam_3["trap_err"]) > 5e-4 or abs(lam_1["trap_err"]) > 5e-4:
        raise ValueError(f"Laminar resistive flux balance failed: {lam_3['trap_err']:.3e}, {lam_1['trap_err']:.3e}")
    sp_ratio = lam_3["R_win"] / lam_1["R_win"]
    sp_theory = math.sqrt(3.0)
    if abs(sp_ratio - sp_theory) / sp_theory > 0.02:
        raise ValueError(f"Laminar R_win ratio mismatch: {sp_ratio:.5f} vs sqrt(3)={sp_theory:.5f}")

    lam_windows = {}
    for wname in ("R_win", "R_ols", "R_ej", "R_late", "R_peak"):
        r3, r1 = lam_3[wname], lam_1[wname]
        lam_windows[wname] = {
            "R_eta_3e-4": r3,
            "R_eta_1e-4": r1,
            "ratio": r3 / r1,
            "alpha": math.log(r3 / r1) / math.log(3.0),
        }
    r3_585 = rate_between_frac(lam_3_c, 0.05, 0.085)
    r1_585 = rate_between_frac(lam_1_c, 0.05, 0.085)
    lam_windows["R_5to8p5"] = {
        "R_eta_3e-4": r3_585,
        "R_eta_1e-4": r1_585,
        "ratio": r3_585 / r1_585,
        "alpha": math.log(r3_585 / r1_585) / math.log(3.0),
    }

    R_lam_map = {3e-4: lam_3["R_win"], 1e-4: lam_1["R_win"]}

    # Build group table
    group_rows = []
    group_map = {}
    for key in sorted(groups.keys()):
        N, eta, kf, eps = key
        items = groups[key]
        rws = [m["R_win"] for _, m in items]
        rols = [m["R_ols"] for _, m in items]
        rejs = [m["R_ej"] for _, m in items]
        rlates = [m["R_late"] for _, m in items]
        rpks = [m["R_peak"] for _, m in items]
        mas = [m["MA_up"] for _, m in items]
        dbs = [m["dB_up"] for _, m in items]
        n = len(rws)
        mn = sum(rws) / n
        sd = statistics.stdev(rws) if n > 1 else 0.0
        sem = sd / math.sqrt(n)
        med = statistics.median(rws)
        row = {
            "N": N,
            "eta": eta,
            "kf": kf,
            "eps": eps,
            "n": n,
            "R_win_mean": mn,
            "R_win_sem": sem,
            "R_win_median": med,
            "R_win_min": min(rws),
            "R_win_max": max(rws),
            "R_ols_mean": sum(rols) / n,
            "R_ej_mean": sum(rejs) / n,
            "R_late_mean": sum(rlates) / n,
            "R_peak_mean": sum(rpks) / n,
            "MA_up_mean": sum(mas) / n,
            "dB_up_mean": sum(dbs) / n,
            "ratio_to_laminar": mn / R_lam_map[eta],
        }
        group_rows.append(row)
        group_map[key] = row

    # Matched-eps=1e-2 effective resistivity exponent alpha(kf) (with Welch-Satterthwaite df)
    alpha_map = {}
    for kf in KF_LIST_EXPECTED:
        g3 = group_map[(1024, 3e-4, kf, 1e-2)]
        g1 = group_map[(2048, 1e-4, kf, 1e-2)]
        rat = g3["R_win_mean"] / g1["R_win_mean"]
        alpha = math.log(rat) / math.log(3.0)
        v3 = (g3["R_win_sem"] / g3["R_win_mean"]) ** 2
        v1 = (g1["R_win_sem"] / g1["R_win_mean"]) ** 2
        se_alpha = math.sqrt(v3 + v1) / math.log(3.0)
        df_ws = (v3 + v1) ** 2 / (v3 ** 2 / (g3["n"] - 1) + v1 ** 2 / (g1["n"] - 1))
        alpha_map[str(kf)] = {
            "R3_over_R1": rat,
            "alpha": alpha,
            "alpha_se": se_alpha,
            "df_ws": df_ws,
        }

    # Window sensitivity for kf=24, eps=1e-2
    kf24_windows = {}
    for wname in ("R_win", "R_ols", "R_ej", "R_late", "R_peak"):
        vv3 = [m[wname] for _, m in groups[(1024, 3e-4, 24, 1e-2)]]
        vv1 = [m[wname] for _, m in groups[(2048, 1e-4, 24, 1e-2)]]
        m3, m1 = sum(vv3) / len(vv3), sum(vv1) / len(vv1)
        se3 = statistics.stdev(vv3) / math.sqrt(len(vv3))
        se1 = statistics.stdev(vv1) / math.sqrt(len(vv1))
        kf24_windows[wname] = {
            "alpha": math.log(m3 / m1) / math.log(3.0),
            "alpha_se": math.hypot(se3 / m3, se1 / m1) / math.log(3.0),
        }
    vv3 = [rate_between_frac(c, 0.05, 0.085) for c, _ in groups[(1024, 3e-4, 24, 1e-2)]]
    vv1 = [rate_between_frac(c, 0.05, 0.085) for c, _ in groups[(2048, 1e-4, 24, 1e-2)]]
    m3, m1 = sum(vv3) / len(vv3), sum(vv1) / len(vv1)
    se3 = statistics.stdev(vv3) / math.sqrt(len(vv3))
    se1 = statistics.stdev(vv1) / math.sqrt(len(vv1))
    kf24_windows["R_5to8p5"] = {
        "alpha": math.log(m3 / m1) / math.log(3.0),
        "alpha_se": math.hypot(se3 / m3, se1 / m1) / math.log(3.0),
    }

    # Welch t-tests at eta=3e-4
    def welch_t(key_a, key_b, metric="R_win"):
        va = [m[metric] for _, m in groups[key_a]]
        vb = [m[metric] for _, m in groups[key_b]]
        ma, mb = sum(va) / len(va), sum(vb) / len(vb)
        sa2, sb2 = statistics.variance(va), statistics.variance(vb)
        return (ma - mb) / math.sqrt(sa2 / len(va) + sb2 / len(vb))

    t_matched_MA = welch_t((1024, 3e-4, 3, 1e-2), (1024, 3e-4, 24, 1e-1))
    t_matched_MA_ols = welch_t((1024, 3e-4, 3, 1e-2), (1024, 3e-4, 24, 1e-1), "R_ols")
    t_matched_MA_ej = welch_t((1024, 3e-4, 3, 1e-2), (1024, 3e-4, 24, 1e-1), "R_ej")
    t_matched_MA_late = welch_t((1024, 3e-4, 3, 1e-2), (1024, 3e-4, 24, 1e-1), "R_late")
    t_matched_MA_peak = welch_t((1024, 3e-4, 3, 1e-2), (1024, 3e-4, 24, 1e-1), "R_peak")
    t_matched_eps = welch_t((1024, 3e-4, 3, 1e-2), (1024, 3e-4, 24, 1e-2))

    # Scaling-law comparison on 37 group means (excl. 2 laminar & kf=3,eps=0.1)
    recs_37 = [r for r in group_rows if r["eps"] > 0 and not (r["kf"] == 3 and abs(r["eps"] - 0.1) < 1e-12)]
    if len(recs_37) != 37:
        raise ValueError(f"Expected 37 scaling groups, got {len(recs_37)}")
    scaling_37 = eval_scaling_models(recs_37, R_lam_map)

    # Strong-forcing saturation check (eta=3e-4, kf=3, eps=0.03 vs 0.10)
    w03 = [m["R_win"] for _, m in groups[(1024, 3e-4, 3, 3e-2)]]
    w10 = [m["R_win"] for _, m in groups[(1024, 3e-4, 3, 1e-1)]]
    e03 = [m["R_ej"] for _, m in groups[(1024, 3e-4, 3, 3e-2)]]
    e10 = [m["R_ej"] for _, m in groups[(1024, 3e-4, 3, 1e-1)]]
    t_sat_win = (sum(w03) / len(w03) - sum(w10) / len(w10)) / math.sqrt(statistics.variance(w03) / len(w03) + statistics.variance(w10) / len(w10))
    t_sat_ej = (sum(e03) / len(e03) - sum(e10) / len(e10)) / math.sqrt(statistics.variance(e03) / len(e03) + statistics.variance(e10) / len(e10))

    # 4. Compare recomputed results against summary.json
    def assert_close(label, got, exp, tol):
        if abs(got - exp) > tol:
            raise ValueError(f"summary.json mismatch for {label}: recomputed={got:.8g}, stored={exp:.8g}, tol={tol}")

    assert_close("n_cases_total", len(complete_cases) + len(timeout_cases), summary["n_cases_total"], 0)
    assert_close("n_complete", len(complete_cases), summary["n_complete"], 0)
    assert_close("n_timeout_excluded", len(timeout_cases), summary["n_timeout_excluded"], 0)
    assert_close("laminar_3e4.R_win", lam_3["R_win"], summary["laminar_controls"]["eta_3e-4"]["R_win"], 1e-6)
    assert_close("laminar_1e4.R_win", lam_1["R_win"], summary["laminar_controls"]["eta_1e-4"]["R_win"], 1e-6)
    assert_close("sweet_parker_ratio", sp_ratio, summary["laminar_controls"]["ratio_3e-4_over_1e-4"], 1e-5)
    assert_close("welch_t_matched_MA", t_matched_MA, summary["matched_comparisons"]["welch_t_matched_MA_kf3_vs_kf24"], 1e-4)
    assert_close("welch_t_matched_MA_ols", t_matched_MA_ols, summary["matched_comparisons"]["welch_t_matched_MA_kf3_vs_kf24_Rols"], 1e-4)
    assert_close("welch_t_matched_MA_ej", t_matched_MA_ej, summary["matched_comparisons"]["welch_t_matched_MA_kf3_vs_kf24_Rej"], 1e-4)
    assert_close("welch_t_matched_MA_late", t_matched_MA_late, summary["matched_comparisons"]["welch_t_matched_MA_kf3_vs_kf24_Rlate"], 1e-4)
    assert_close("welch_t_matched_MA_peak", t_matched_MA_peak, summary["matched_comparisons"]["welch_t_matched_MA_kf3_vs_kf24_Rpeak"], 1e-4)
    assert_close("welch_t_matched_eps", t_matched_eps, summary["matched_comparisons"]["welch_t_matched_eps_1e-2_kf3_vs_kf24"], 1e-4)
    assert_close("strong_forcing_trap_med", statistics.median(strong_kf3_traps), summary["diagnostics"]["kf3_eps0p1_trap_err_median"], 1e-4)
    assert_close("strong_forcing_trap_max", max(abs(x) for x in strong_kf3_traps), summary["diagnostics"]["kf3_eps0p1_trap_err_abs_max"], 1e-4)
    assert_close("strong_forcing_sat_t_Rwin", t_sat_win, summary["diagnostics"]["welch_t_kf3_eps0p03_vs_0p10_Rwin"], 1e-4)
    assert_close("strong_forcing_sat_t_Rej", t_sat_ej, summary["diagnostics"]["welch_t_kf3_eps0p03_vs_0p10_Rej"], 1e-4)

    for wname, dw in lam_windows.items():
        st = summary["laminar_controls"]["window_sensitivity"][wname]
        assert_close(f"lam_win[{wname}].ratio", dw["ratio"], st["ratio"], 1e-4)
        assert_close(f"lam_win[{wname}].alpha", dw["alpha"], st["alpha"], 1e-4)

    for wname, dw in kf24_windows.items():
        st = summary["kf24_eps_1e-2_window_sensitivity"][wname]
        assert_close(f"kf24_win[{wname}].alpha", dw["alpha"], st["alpha"], 1e-4)
        assert_close(f"kf24_win[{wname}].alpha_se", dw["alpha_se"], st["alpha_se"], 1e-4)

    for kf_s, d_alpha in alpha_map.items():
        st = summary["matched_eps_1e-2_alpha"][kf_s]
        assert_close(f"alpha[{kf_s}].alpha", d_alpha["alpha"], st["alpha"], 1e-4)
        assert_close(f"alpha[{kf_s}].alpha_se", d_alpha["alpha_se"], st["alpha_se"], 1e-4)
        assert_close(f"alpha[{kf_s}].R3_over_R1", d_alpha["R3_over_R1"], st["R3_over_R1"], 1e-4)
        assert_close(f"alpha[{kf_s}].df_ws", d_alpha["df_ws"], st["df_ws"], 1e-3)

    for name, d_sc in scaling_37.items():
        st = summary["scaling_models_37_groups"][name]
        assert_close(f"scaling[{name}].r2", d_sc["r2_R_over_Rlam"], st["r2_R_over_Rlam"], 1e-4)
        assert_close(f"scaling[{name}].cross_eta_r2", d_sc["cross_eta_r2_pred_1e4"], st["cross_eta_r2_pred_1e4"], 1e-4)
        assert_close(f"scaling[{name}].r2_drop_kf3_1e2", d_sc["r2_drop_kf3_1e2"], st["r2_drop_kf3_1e2"], 1e-4)
        assert_close(f"scaling[{name}].cross_eta_r2_drop_kf3_1e2", d_sc["cross_eta_r2_drop_kf3_1e2"], st["cross_eta_r2_drop_kf3_1e2"], 1e-4)
        assert_close(f"scaling[{name}].c", d_sc["c"], st["c"], max(1e-7, 1e-4 * abs(d_sc["c"])))

    if len(summary["groups"]) != len(group_rows):
        raise ValueError("summary.json group count mismatch")
    for got, exp in zip(group_rows, summary["groups"]):
        for k in ("N", "eta", "kf", "eps", "n"):
            assert_close(f"group[{k}]", got[k], exp[k], 1e-12)
        for k in ("R_win_mean", "R_win_sem", "R_win_median", "R_ols_mean", "R_ej_mean", "R_late_mean", "MA_up_mean", "dB_up_mean", "ratio_to_laminar"):
            assert_close(f"group[{got['N']},{got['eta']},{got['kf']},{got['eps']}].{k}", got[k], exp[k], 1e-5)

    return {
        "n_complete": len(complete_cases),
        "n_timeout": len(timeout_cases),
        "max_F_id_err": max_F_id_err,
        "max_frac_err": max_frac_err,
        "max_Rwin_rel_err": max_Rwin_rel_err,
        "max_Rpeak_rel_err": max_Rpeak_rel_err,
        "max_ej_summary_err": max_ej_summary_err,
        "max_trap_well_behaved": max_trap_well_behaved,
        "lam_3": lam_3,
        "lam_1": lam_1,
        "lam_windows": lam_windows,
        "kf24_windows": kf24_windows,
        "sp_ratio": sp_ratio,
        "alpha_map": alpha_map,
        "t_matched_MA": t_matched_MA,
        "t_matched_MA_ols": t_matched_MA_ols,
        "t_matched_MA_ej": t_matched_MA_ej,
        "t_matched_MA_late": t_matched_MA_late,
        "t_matched_MA_peak": t_matched_MA_peak,
        "t_matched_eps": t_matched_eps,
        "scaling_37": scaling_37,
        "strong_kf3_trap_med": statistics.median(strong_kf3_traps),
        "strong_kf3_trap_max": max(abs(x) for x in strong_kf3_traps),
        "strong_kf3_npos_med": statistics.median(strong_kf3_npos),
        "t_sat_win": t_sat_win,
        "t_sat_ej": t_sat_ej,
    }


def run_tamper_tests(dmanifest, solve_meta, solve_gz, solve_raw, shards, summary):
    def expect_reject(label, fn):
        try:
            fn()
        except ValueError:
            return f"PASS {label}"
        raise RuntimeError(f"Tamper test FAILED to reject: {label}")

    results = []

    # 1. Perturb F[0] in laminar shard (breaks F == psiX1 - psiX2 / raw SHA-256)
    def t1():
        sm, gz, raw, pl = shards[0]
        pl2 = copy.deepcopy(pl)
        pl2["cases"][0]["series"]["F"][10] += 0.01
        raw2 = json.dumps(pl2).encode("utf-8")
        gz2 = gzip.compress(raw2)
        s2 = list(shards)
        s2[0] = (sm, gz2, raw2, pl2)
        verify_all(dmanifest, solve_meta, solve_gz, solve_raw, s2, summary)
    results.append(expect_reject("T1_flux_identity_and_hash", t1))

    # 2. Perturb R_win stored observable by +2% with updated manifest hashes (pure physics check!)
    def t2():
        sm, gz, raw, pl = shards[0]
        pl2 = copy.deepcopy(pl)
        pl2["cases"][1]["R_win"] *= 1.02
        raw2 = json.dumps(pl2).encode("utf-8")
        gz2 = gzip.compress(raw2)
        sm2 = dict(sm, raw_bytes=len(raw2), raw_sha256=sha256_bytes(raw2), gz_bytes=len(gz2), gz_sha256=sha256_bytes(gz2))
        s2 = list(shards)
        s2[0] = (sm2, gz2, raw2, pl2)
        verify_all(dmanifest, solve_meta, solve_gz, solve_raw, s2, summary)
    results.append(expect_reject("T2_Rwin_recompute_mismatch", t2))

    # 3. Perturb etajX1 by 1.15x in laminar control with updated manifest hashes (breaks resistive flux balance!)
    def t3():
        sm, gz, raw, pl = shards[0]
        pl2 = copy.deepcopy(pl)
        pl2["cases"][0]["series"]["etajX1"] = [x * 1.15 for x in pl2["cases"][0]["series"]["etajX1"]]
        raw2 = json.dumps(pl2).encode("utf-8")
        gz2 = gzip.compress(raw2)
        sm2 = dict(sm, raw_bytes=len(raw2), raw_sha256=sha256_bytes(raw2), gz_bytes=len(gz2), gz_sha256=sha256_bytes(gz2))
        s2 = list(shards)
        s2[0] = (sm2, gz2, raw2, pl2)
        verify_all(dmanifest, solve_meta, solve_gz, solve_raw, s2, summary)
    results.append(expect_reject("T3_laminar_flux_balance_etaJ", t3))

    # 4. Perturb Sweet-Parker laminar control by rescaling psiX1/psiX2/F in N=2048 laminar case
    def t4():
        sm, gz, raw, pl = shards[8]
        pl2 = copy.deepcopy(pl)
        c0 = pl2["cases"][0]
        s0 = c0["series"]
        F0 = s0["F"][0]
        for i in range(len(s0["F"])):
            d = s0["F"][i] - F0
            s0["F"][i] = F0 + 1.10 * d
            s0["psiX1"][i] = s0["psiX2"][i] + s0["F"][i]
        raw2 = json.dumps(pl2).encode("utf-8")
        gz2 = gzip.compress(raw2)
        sm2 = dict(sm, raw_bytes=len(raw2), raw_sha256=sha256_bytes(raw2), gz_bytes=len(gz2), gz_sha256=sha256_bytes(gz2))
        s2 = list(shards)
        s2[8] = (sm2, gz2, raw2, pl2)
        verify_all(dmanifest, solve_meta, solve_gz, solve_raw, s2, summary)
    results.append(expect_reject("T4_laminar_sweet_parker_ratio", t4))

    # 5. Drop a sample from urms_up with updated manifest hashes (breaks series alignment)
    def t5():
        sm, gz, raw, pl = shards[2]
        pl2 = copy.deepcopy(pl)
        pl2["cases"][0]["series"]["urms_up"].pop()
        raw2 = json.dumps(pl2).encode("utf-8")
        gz2 = gzip.compress(raw2)
        sm2 = dict(sm, raw_bytes=len(raw2), raw_sha256=sha256_bytes(raw2), gz_bytes=len(gz2), gz_sha256=sha256_bytes(gz2))
        s2 = list(shards)
        s2[2] = (sm2, gz2, raw2, pl2)
        verify_all(dmanifest, solve_meta, solve_gz, solve_raw, s2, summary)
    results.append(expect_reject("T5_series_length_mismatch", t5))

    # 6. Perturb headline alpha(kf=3) in summary.json by +0.05
    def t6():
        sum2 = copy.deepcopy(summary)
        sum2["matched_eps_1e-2_alpha"]["3"]["alpha"] += 0.05
        verify_all(dmanifest, solve_meta, solve_gz, solve_raw, shards, sum2)
    results.append(expect_reject("T6_summary_alpha_mismatch", t6))

    # 7. Corrupt solve.cpp.gz bytes (breaks source archive hash)
    def t7():
        sm2 = dict(solve_meta, raw_sha256="0" * 64)
        verify_all(dmanifest, sm2, solve_gz, solve_raw, shards, summary)
    results.append(expect_reject("T7_solve_source_sha256_mismatch", t7))

    return results


def main():
    dmanifest, solve_meta, solve_gz, solve_raw, shards, summary = load_data()
    res = verify_all(dmanifest, solve_meta, solve_gz, solve_raw, shards, summary)
    tampers = run_tamper_tests(dmanifest, solve_meta, solve_gz, solve_raw, shards, summary)

    print("PC-1311 VERIFICATION: PASS")
    print(f"shards=16 cases_total={res['n_complete'] + res['n_timeout']} complete={res['n_complete']} timeout_excluded={res['n_timeout']}")
    print(f"max_F_identity_err={res['max_F_id_err']:.3e} max_frac_err={res['max_frac_err']:.3e} max_Rwin_relerr={res['max_Rwin_rel_err']:.3e} max_Rpeak_relerr={res['max_Rpeak_rel_err']:.3e} max_etaJ_summary_diff={res['max_ej_summary_err']:.3e}")
    print(f"laminar_eta_3e-4: R_win={res['lam_3']['R_win']:.6f} R_peak={res['lam_3']['R_peak']:.6f} trap_err={res['lam_3']['trap_err']:+.3e}")
    print(f"laminar_eta_1e-4: R_win={res['lam_1']['R_win']:.6f} R_peak={res['lam_1']['R_peak']:.6f} trap_err={res['lam_1']['trap_err']:+.3e}")
    print(f"laminar_Rwin_ratio={res['sp_ratio']:.5f} (sqrt(3)={math.sqrt(3.0):.5f}; window-dependent transient)")
    for wname in ("R_win", "R_ols", "R_ej", "R_late", "R_peak", "R_5to8p5"):
        lw = res["lam_windows"][wname]
        kw = res["kf24_windows"][wname]
        print(f"window_alpha[{wname:>8s}]: laminar={lw['alpha']:.3f} (ratio={lw['ratio']:.4f}) kf24_eps1e-2={kw['alpha']:.3f}+/-{kw['alpha_se']:.3f}")
    print(f"max_abs_trap_err_outside_kf3_eps0p1={res['max_trap_well_behaved']:.4f}")
    print(f"kf3_eps0p1_diagnostics: trap_err_med={res['strong_kf3_trap_med']:+.4f} trap_err_abs_max={res['strong_kf3_trap_max']:.4f} nPos_dF_med={res['strong_kf3_npos_med']:.1f}")
    print(f"welch_t_kf3_eps0p03_vs_0p10: R_win={res['t_sat_win']:+.2f} R_ej={res['t_sat_ej']:+.2f}")
    print(f"welch_t_matched_MA_kf3_vs_kf24: R_win={res['t_matched_MA']:.2f} R_ols={res['t_matched_MA_ols']:.2f} R_ej={res['t_matched_MA_ej']:.2f} R_late={res['t_matched_MA_late']:.2f} R_peak={res['t_matched_MA_peak']:.2f}")
    print(f"welch_t_matched_eps_1e-2_kf3_vs_kf24={res['t_matched_eps']:.2f}")
    for kf_s in ("3", "6", "12", "24"):
        a = res["alpha_map"][kf_s]
        print(f"alpha_eps_1e-2[kf={kf_s:>2s}]: R3/R1={a['R3_over_R1']:.4f} alpha={a['alpha']:.3f}+/-{a['alpha_se']:.3f} df_ws={a['df_ws']:.2f}")
    for name in ("eps/eta", "eps/(kf*eta)", "eps/(kf^2*eta)", "MA^2/eta", "MA^2/(kf^0.5*eta)", "MA^2/(kf*eta)", "MA^2/(kf^1.5*eta)", "MA^2/(kf^2*eta)"):
        s = res["scaling_37"][name]
        print(f"scaling_37[{name}]: c={s['c']:.5g} R2={s['r2_R_over_Rlam']:+.4f} cross_eta_R2={s['cross_eta_r2_pred_1e4']:+.4f} loo_drop_kf3_1e2_xeta_R2={s['cross_eta_r2_drop_kf3_1e2']:+.4f}")
    print(f"tamper_tests={len(tampers)}/{len(tampers)} REJECTED")
    for line in tampers:
        print(f"  {line}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
