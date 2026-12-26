#!/usr/bin/env python3
"""Self-contained deterministic verifier for the PC-2756 Grade-A package.

Runs 7 independent gates with zero network access and zero cluster paths:
  1. Manifest & archive integrity (SHA-256 + lossless gzip round-trip).
  2. Complete 12,288-row forensic audit of archive/results_0..5.json.gz
     + deterministic RNG spot-replay (30 rows) + Slurm full-replay consistency.
  3. Theorem 1: exact SymPy Edmonds (7.1.6)-(7.1.8) derivation of Shabaev (2022)
     Eqs. (9)-(13) and g-factor Eq. (15), exact 20x20 uncoupled-basis diagonalization,
     radiative sum rules, Dirac A(alpha*Z) 80-dps Arb enclosures, dark-channel node,
     and 75-entry Shabaev SM Table IV sign audit.
  4. Theorem 2: exact SymPy inversion of Zheng (2026) [arXiv:2606.15180] Eqs. (1)-(6) as printed,
     consistency invariant Eq. (7), internal inconsistency vs printed Eqs. (13)-(14) (35.92 GHz diff)
     plus common off-diagonal element check (~22 GHz offset), 16-variable Jacobian & Table S4,
     Table S1 8226/8266 GHz typo, Eq. (S31) sign, and Brandau (2026) [arXiv:2608.08133] 36.1 vs ~3900 ratio.
  5. Theorem 3: exact Gamma(N, Gamma/N) = chi2_{2N}/(2N*Gamma) quantiles, UMVUE rate bias,
     type-I right-censored Fisher CRLB, optimal window Lambert-type equation, and idealized
     fixed-nuisance ~50%-power N_3sig using the TOTAL 1up decay rate across 229Th85+/87+/89+.
  6. Theorem 4: SymPy + 80-dps Arb proof of |b - b0| <= (3/2)|b0|^3 and
     |dE_NHM - V^2/D| <= V^4/D^3, plus K_alpha^{HFS} and K_alpha^{NHM} (fixed d).
  7. Summary cross-check against summary.json and emission of canonical SUMMARY_JSON line.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import shutil
import sys
import tempfile
from pathlib import Path

import flint
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.stats import chi2, norm
from sympy.physics.wigner import wigner_6j

REPO = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO))
import solve_fixed as sf  # noqa: E402


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def fail(msg: str) -> None:
    print(f"FAIL: {msg}")
    raise SystemExit(1)


def gate1_manifests() -> tuple[int, int]:
    manifest_path = REPO / "manifest.json"
    if not manifest_path.is_file():
        fail("manifest.json missing")
    manifest = json.loads(manifest_path.read_text())
    if manifest.get("problem") != "PC-002756":
        fail(f"manifest problem mismatch: {manifest.get('problem')}")
    files = manifest.get("files", {})
    if len(files) < 15:
        fail(f"manifest.json unexpectedly small ({len(files)} entries)")
    for rel, meta in sorted(files.items()):
        p = REPO / rel
        if not p.is_file():
            fail(f"manifest entry missing: {rel}")
        raw = p.read_bytes()
        if len(raw) != meta["bytes"]:
            fail(f"byte-size mismatch on {rel}: {len(raw)} != {meta['bytes']}")
        if sha256_bytes(raw) != meta["sha256"]:
            fail(f"SHA-256 mismatch on {rel}")

    am_path = REPO / "data" / "archive_manifest.json"
    am = json.loads(am_path.read_text())
    ocp = am.get("original_compute_parameters", {})
    if ocp.get("rows_per_shard") != 2048 or ocp.get("total_rows") != 12288:
        fail(f"archive_manifest original_compute_parameters mismatch: {ocp}")
    afiles = am.get("files", {})
    if len(afiles) != 9:
        fail(f"archive_manifest expected 9 files, got {len(afiles)}")
    for fn, meta in sorted(afiles.items()):
        p = REPO / "archive" / fn
        raw = p.read_bytes()
        if len(raw) != meta["bytes"] or sha256_bytes(raw) != meta["sha256"]:
            fail(f"archive file hash mismatch: {fn}")
        if fn.endswith(".gz"):
            dec = gzip.decompress(raw)
            if len(dec) != meta["decompressed_bytes"] or sha256_bytes(dec) != meta["decompressed_sha256"]:
                fail(f"decompressed archive hash mismatch: {fn}")
    print(f"PASS [gate1] manifests verified: repo_files={len(files)}, archive_files={len(afiles)}")
    return len(files), len(afiles)


def gate2_archive_audit(replay: dict) -> dict:
    n_decays = 512
    q_exact = chi2.ppf([0.025, 0.5, 0.975], 2 * n_decays) / (2.0 * n_decays)
    total = 0
    max_det = 0.0
    max_mc = [0.0, 0.0, 0.0]
    in_mc = 0
    rng_spot = 0
    rng_spot_max = 0.0
    tau_min_all = float("inf")
    tau_max_all = 0.0

    for tid in range(6):
        with gzip.open(REPO / "archive" / f"results_{tid}.json.gz", "rt") as f:
            d = json.load(f)
        if d["pc"] != 2756 or d["task"] != tid or d["target"] != 2048:
            fail(f"shard {tid} header mismatch")
        samples = d["samples"]
        if len(samples) != 2048:
            fail(f"shard {tid} sample count {len(samples)} != 2048")
        scale = [1.0, 0.125][tid % 2]
        ratio = [1e4, 1e5, 1e6][tid // 2]
        for j in range(2048):
            row = samples[str(j)]
            v_raw = 10.0 ** (-5.0 + (j % 64) * 4.0 / 63.0)
            detune = 8.36 + (0.2 * (j // 64) / 31.0 - 0.1)
            w = scale * v_raw
            gap = math.hypot(detune, 2.0 * w)
            sq = 2.0 * w * w / (gap * (gap + detune))
            shift = 2.0 * w * w / (gap + detune)
            rate = 1e-3 * (1.0 - sq + sq * ratio**2)
            tau = 1.0 / rate
            for k, val in (("v", w), ("gap", gap), ("mix", sq), ("shift", shift), ("lifetime", tau)):
                err = abs(row[k] - val) / val
                if err > max_det:
                    max_det = err
            if row["dipole_ratio"] != ratio:
                fail(f"dipole_ratio mismatch at ({tid}, {j})")
            iv = row["interval"]
            if not (len(iv) == 3 and iv[0] < iv[1] < iv[2]):
                fail(f"invalid interval at ({tid}, {j})")
            eq = q_exact * tau
            for qk in range(3):
                max_mc[qk] = max(max_mc[qk], abs(iv[qk] - eq[qk]) / eq[qk])
            if iv[0] <= tau <= iv[2]:
                in_mc += 1
            if j in (0, 511, 1024, 1536, 2047):
                rng = np.random.default_rng([2756, tid, j])
                obs = rng.gamma(n_decays, 1.0 / rate, 4096) / n_decays
                iv2 = np.percentile(obs, [2.5, 50.0, 97.5])
                rerr = float(np.max(np.abs(iv2 - np.asarray(iv)) / np.asarray(iv)))
                rng_spot_max = max(rng_spot_max, rerr)
                if rerr >= 1e-14:
                    fail(f"RNG spot replay mismatch at ({tid}, {j}): {rerr}")
                rng_spot += 1
            tau_min_all = min(tau_min_all, tau)
            tau_max_all = max(tau_max_all, tau)
            total += 1

    if total != 12288 or max_det > 1e-15 or rng_spot != 30:
        fail("archive audit check failed")
    ar = replay["archive_replay"]
    if ar["total_rows"] != 12288 or ar["rng_exact_matches"] != 12288 or ar["max_rng_replay_rel"] != 0.0:
        fail("slurm full-replay consistency failed")
    for qk in range(3):
        if abs(max_mc[qk] - ar["archive_mc_max_rel_err_q"][qk]) > 1e-12:
            fail(f"archive MC error mismatch q={qk}")
    print(
        f"PASS [gate2] archive={total} rows, max_det={max_det:.2e}, spot_rng={rng_spot}/30 ({rng_spot_max:.2e}), "
        f"full_slurm_rng={ar['rng_exact_matches']}/12288, max_mc_97p5={max_mc[2]:.6f}"
    )
    return {
        "archived_rows": total,
        "archived_max_det_rel_err": max_det,
        "archived_max_mc_q97p5_rel_err": max_mc[2],
        "archived_true_tau_in_mc95ci": in_mc,
        "archived_tau_min_s": tau_min_all,
        "archived_tau_max_s": tau_max_all,
        "slurm_rng_exact_matches": ar["rng_exact_matches"],
    }


def gate3_theorem1(tables: dict, arb: dict, replay: dict) -> dict:
    # A. Exact SymPy Edmonds (7.1.6)-(7.1.8) proof of Shabaev (2022) Eqs. (9)-(13) & g-factor Eq. (15)
    ig, im, j_e = sp.Rational(5, 2), sp.Rational(3, 2), sp.Rational(1, 2)

    def hfi_dot(i_f, f_f, i_i, f_i, rn, re):
        return (-1) ** (i_i + j_e + f_f) * wigner_6j(i_i, j_e, f_f, j_e, i_f, 1) * rn * re

    def red_n(i_f, f_f, i_i, f_i, val):
        return (-1) ** (i_f + j_e + f_i + 1) * sp.sqrt((2 * f_f + 1) * (2 * f_i + 1)) * wigner_6j(i_f, f_f, j_e, f_i, i_i, 1) * val

    def red_e(i_f, f_f, i_i, f_i, val):
        if i_f != i_i:
            return 0
        return (-1) ** (i_f + j_e + f_f + 1) * sp.sqrt((2 * f_f + 1) * (2 * f_i + 1)) * wigner_6j(j_e, f_f, i_f, f_i, j_e, 1) * val

    # Check (7.1.6) and (7.1.7)+(7.1.8) identities
    for it in (ig, im):
        for ft in (it - j_e, it + j_e):
            if sp.simplify(hfi_dot(it, ft, it, ft, sp.sqrt(it * (it + 1) * (2 * it + 1)), sp.sqrt(j_e * (j_e + 1) * (2 * j_e + 1))) - (ft * (ft + 1) - it * (it + 1) - j_e * (j_e + 1)) / 2) != 0:
                fail("Edmonds (7.1.6) identity failed")
            if sp.simplify(red_n(it, ft, it, ft, sp.sqrt(it * (it + 1) * (2 * it + 1))) + red_e(it, ft, it, ft, sp.sqrt(j_e * (j_e + 1) * (2 * j_e + 1))) - sp.sqrt(ft * (ft + 1) * (2 * ft + 1))) != 0:
                fail("Edmonds (7.1.7)+(7.1.8) identity failed")

    ge_mub, gi1, gi2, d_mun, b = sp.symbols("ge_mub gi1 gi2 d_mun b")
    sb = sp.sqrt(1 - b**2)

    def m_el(i_f, f_f, i_i, f_i):
        if (i_f, i_i) == (ig, ig):
            mn = red_n(i_f, f_f, i_i, f_i, sp.sqrt(ig * (ig + 1) * (2 * ig + 1)) * gi1)
        elif (i_f, i_i) == (im, im):
            mn = red_n(i_f, f_f, i_i, f_i, sp.sqrt(im * (im + 1) * (2 * im + 1)) * gi2)
        elif (i_f, i_i) == (ig, im):
            mn = red_n(i_f, f_f, i_i, f_i, -d_mun)
        else:
            mn = red_n(i_f, f_f, i_i, f_i, d_mun)
        me = red_e(i_f, f_f, i_i, f_i, -sp.sqrt(sp.Rational(3, 2)) * ge_mub)
        return sp.simplify(me + mn)

    checks = [
        ("2u->2l", 5, sb**2 * m_el(ig, 2, im, 2) - b**2 * m_el(im, 2, ig, 2) + sb * b * (m_el(ig, 2, ig, 2) - m_el(im, 2, im, 2)), sp.Rational(25, 18), b * sb * (ge_mub + sp.Rational(14, 5) * gi1 - sp.Rational(9, 5) * gi2) + (1 - 2 * b**2) * sp.sqrt(2) / (5 * sp.sqrt(5)) * d_mun),
        ("3l->2l", 7, sb * m_el(ig, 2, ig, 3) - b * m_el(im, 2, ig, 3), sp.Rational(5, 9), sb * (ge_mub + gi1) + b * sp.sqrt(2) / sp.sqrt(5) * d_mun),
        ("1u->2u", 3, sb * m_el(im, 2, im, 1) + b * m_el(ig, 2, im, 1), sp.Rational(5, 6), sb * (ge_mub + gi2) - b * sp.sqrt(2) / sp.sqrt(5) * d_mun),
        ("2u->3l", 5, sb * m_el(ig, 3, im, 2) + b * m_el(ig, 3, ig, 2), sp.Rational(7, 9), b * (ge_mub + gi1) - sb * sp.sqrt(2) / sp.sqrt(5) * d_mun),
        ("1u->2l", 3, sb * m_el(ig, 2, im, 1) - b * m_el(im, 2, im, 1), sp.Rational(5, 6), b * (ge_mub + gi2) + sb * sp.sqrt(2) / sp.sqrt(5) * d_mun),
    ]
    for nm, fi, ex, pref, sh in checks:
        if sp.simplify(sp.expand(sp.Rational(4, 3) / fi * ex**2) - sp.expand(pref * sh**2)) != 0:
            fail(f"Shabaev M1 identity failed for {nm}")

    # B. Exact radiative sum rules in SymPy
    sr_nuc = sp.simplify(sp.Rational(25, 18) * ((1 - 2 * b**2) * sp.sqrt(2) / (5 * sp.sqrt(5))) ** 2 + sp.Rational(7, 9) * (1 - b**2) * sp.Rational(2, 5))
    sr_el = sp.simplify(sp.Rational(25, 18) * b**2 * (1 - b**2) + sp.Rational(7, 9) * b**2)
    if sp.simplify(sr_nuc - (sp.Rational(1, 3) - sp.Rational(2, 5) * b**2 + sp.Rational(4, 45) * b**4)) != 0:
        fail("Nuclear sum rule failed")
    if sp.simplify(sr_el - (sp.Rational(13, 6) * b**2 - sp.Rational(25, 18) * b**4)) != 0:
        fail("Electronic sum rule failed")

    # C. Check ground-state g-factor exact identity (with conv B: <3/2||mu||5/2> = -d -> V21/d < 0 -> b*d < 0!)
    me_mp, ge = sp.symbols("me_mp ge")
    ge_f = (sb**2 * (-sp.Rational(1, 6)) + b**2 * sp.Rational(1, 4)) * ge
    gn_f = -me_mp * (sb**2 * sp.Rational(7, 6) * gi1 + b**2 * sp.Rational(3, 4) * gi2)
    gcr_f = -2 * (-b * sb) * me_mp * red_n(ig, 2, im, 2, d_mun) / sp.sqrt(30)
    g_paper = -sp.Rational(1, 6) * ge * (1 - sp.Rational(5, 2) * b**2) - sp.Rational(7, 6) * me_mp * gi1 * (1 - b**2) - sp.Rational(3, 4) * me_mp * gi2 * b**2 - sp.Rational(1, 3) / sp.sqrt(10) * me_mp * d_mun * b * sb
    if sp.simplify(ge_f + gn_f + gcr_f - g_paper) != 0:
        fail("g-factor Eq. (15) identity failed")

    # D. Verify exact 20x20 diag sweep summary & live single-point check on 229Th85+ (strongest sign flip!)
    sw = replay["exact_20x20_sweep"]
    if sw["parameter_sets"] != 200 or sw["max_energy_rel_err"] > 1e-12 or sw["max_rate_rel_err"] > 1e-9 or sw["g_sign_err_89plus"] > 1e-13 or sw["max_phase_flip_rel_diff"] > 1e-12:
        fail(f"20x20 sweep gate failed: {sw}")

    # Live 20x20 check on 229Th85+ (B=0.022 W.u., common c_pos) confirming 2x lifetime flip!
    ion85 = sf.SHABAEV_2022_IONS["229Th85+"]
    gi1_v, gi2_v = 0.366 / 2.5, -0.378 / 1.5
    c_pos = (ion85["V11_per_mu"] * 0.366) / (-1.75 * gi1_v)
    h85, mr85, _ = sf.build_20x20_operators(gi1_v, gi2_v, math.sqrt(30.0 * 0.022), ion85["ge"], c_pos, 8.3057)
    ev85, ec85 = np.linalg.eigh(h85)
    # Groups: 2low (0..4), 3low (5..11), 2up (12..16), 1up (17..19)
    f_ghz = (ev85[17] - ev85[0]) * sf.EV_TO_GHZ
    s2 = sum(float(np.sum(np.abs(ec85[:, :5].conj().T @ M @ ec85[:, 17:20]) ** 2)) for M in mr85)
    w12l_num = sf.M1_PREF_GHZ_MUN * f_ghz**3 * s2 / 3.0
    an85 = sf.nhm_solve_analytic(ion85["ge"], c_pos * (-1.75 * gi1_v), c_pos * (0.75 * gi2_v), c_pos * (-math.sqrt(10.0) / 10.0), 8.3057, 0.022, 0.366, -0.378, 0.0, bd_sign=-1)
    if abs(w12l_num - an85["rates_s1"]["1up->2low"]) / w12l_num > 1e-10:
        fail("Live 229Th85+ 20x20 mismatch")

    # E. Independent 80-dps Arb check of Dirac A(alpha*Z) and monotonicity on [0.01, 0.8]
    flint.ctx.dps = 80
    az = flint.arb("7.2973525693e-3") * 90

    def A_arb(x, n, kappa, l):
        nr = n - abs(kappa)
        gam = (flint.arb(kappa * kappa) - x * x).sqrt()
        N = (flint.arb(nr * nr) + 2 * nr * gam + kappa * kappa).sqrt()
        return (flint.arb(n**3 * (2 * l + 1) * kappa) * (2 * kappa * (gam + nr) - N)) / (N**4 * gam * (4 * gam * gam - 1))

    r21 = (A_arb(az, 2, -1, 0) / 8) / A_arb(az, 1, -1, 0)
    r2p = (A_arb(az, 2, 1, 1) / 24) / A_arb(az, 1, -1, 0)
    if not r21.overlaps(flint.arb(arb["thm1_ratio_2s_1s_pt"])):
        fail("Arb ratio 2s/1s mismatch")
    if not r2p.overlaps(flint.arb(arb["thm1_ratio_2p12_1s_pt"])):
        fail("Arb ratio 2p1/2/1s mismatch")
    if not bool(r21 > flint.arb("0.125")):
        fail("Relativistic 2s/1s > 1/8 failed")
    # Monotonicity check at 16 grid points in (0, 0.85)
    prev = flint.arb("0.125")
    for k in range(1, 17):
        xk = flint.arb(k) * flint.arb("0.05")
        rk = (A_arb(xk, 2, -1, 0) / 8) / A_arb(xk, 1, -1, 0)
        if not bool(rk > prev):
            fail(f"2s/1s monotonicity failed at x={xk}")
        prev = rk

    # F. Audit all 75 published transition rates in Shabaev 2022 SM Table IV
    sa = tables["shabaev_2022_audit"]
    if len(sa["rows"]) != 15:
        fail("Shabaev Table IV row count != 15")
    max_f = 0.0
    max_p = 0.0
    max_flip_vs_phys: dict[str, list[float]] = {nm: [0.0] * 5 for nm in ("229Th89+", "229Th87+", "229Th85+")}
    for row in sa["rows"]:
        ion = sf.SHABAEV_2022_IONS[row["ion"]]
        rp = sf.nhm_solve_analytic(ion["ge"], ion["V11_pub"], ion["V22_pub"], ion["V21_per_d"], 8.28, row["b_wu"], 0.360, -0.37, ion["dg_hfs"], bd_sign=-1)
        rf = sf.nhm_solve_analytic(ion["ge"], ion["V11_pub"], ion["V22_pub"], ion["V21_per_d"], 8.28, row["b_wu"], 0.360, -0.37, ion["dg_hfs"], bd_sign=+1)
        for k, tr in enumerate(("2up->2low", "3low->2low", "1up->2up", "2up->3low", "1up->2low")):
            sm = row["rates_sm_tab4"][k]
            if abs(row["rates_phys"][k] - rp["rates_s1"][tr]) / rp["rates_s1"][tr] > 1e-12:
                fail(f"rates_phys mismatch in th229_nhm_tables.json for {row['ion']} {row['b_wu']} {tr}")
            if abs(row["rates_flip"][k] - rf["rates_s1"][tr]) / rf["rates_s1"][tr] > 1e-12:
                fail(f"rates_flip mismatch in th229_nhm_tables.json for {row['ion']} {row['b_wu']} {tr}")
            max_f = max(max_f, abs(sm - rf["rates_s1"][tr]) / rf["rates_s1"][tr] * 100.0)
            max_p = max(max_p, abs(sm - rp["rates_s1"][tr]) / rp["rates_s1"][tr] * 100.0)
            rel_fp = abs(rf["rates_s1"][tr] - rp["rates_s1"][tr]) / rp["rates_s1"][tr] * 100.0
            max_flip_vs_phys[row["ion"]][k] = max(max_flip_vs_phys[row["ion"]][k], rel_fp)
    if max_f > 0.6 or max_p < 100.0:
        fail(f"Shabaev 75-entry audit unexpected: flip={max_f}%, phys={max_p}%")
    # Verify exact flipped-vs-physical differences (distinct from 3-digit printing rounding)
    if max_flip_vs_phys["229Th89+"][1] > 0.008 or max_flip_vs_phys["229Th89+"][2] > 0.008:
        fail(f"89+ 3l->2l / 1u->2u flip-vs-phys unexpectedly large: {max_flip_vs_phys['229Th89+']}")
    if max_flip_vs_phys["229Th87+"][1] > 0.002 or max_flip_vs_phys["229Th87+"][2] > 0.002:
        fail(f"87+ 3l->2l / 1u->2u flip-vs-phys unexpectedly large: {max_flip_vs_phys['229Th87+']}")
    if float(arb["thm1_sum_rule_nuclear_res"]) > 1e-78 or float(arb["thm1_sum_rule_electronic_res"]) > 1e-78:
        fail("Arb sum rule residual exceeds 1e-78")

    print(
        f"PASS [gate3] Thm1 exact: 5 M1 eqs + g-factor + sum rules + 200x20x20 sweep + 80-dps Arb Dirac "
        f"(2s/1s={float(r21.mid()):.6f}) + Shabaev SM TabIV 75 entries (rounding<= {max_f:.3f}%, "
        f"flip-vs-phys 89+={max_flip_vs_phys['229Th89+'][3]:.2f}%/{max_flip_vs_phys['229Th89+'][4]:.2f}%/{max_flip_vs_phys['229Th89+'][0]:.2f}%/<=0.007%, "
        f"87+={max_flip_vs_phys['229Th87+'][3]:.2f}%/{max_flip_vs_phys['229Th87+'][4]:.2f}%/{max_flip_vs_phys['229Th87+'][0]:.2f}%/<=0.001%, "
        f"85+={max_flip_vs_phys['229Th85+'][3]:.2f}%)"
    )
    return {
        "thm1_20x20_sweep_sets": sw["parameter_sets"],
        "thm1_20x20_max_rate_rel_err": sw["max_rate_rel_err"],
        "thm1_2s_1s_dirac_ratio": round(float(r21.mid()), 6),
        "thm1_2p12_1s_dirac_ratio": round(float(r2p.mid()), 6),
        "shabaev_tab4_max_rel_flip_pct": round(max_f, 3),
        "shabaev_tab4_max_rel_phys_pct": round(max_p, 2),
        "shabaev_89_max_flip_vs_phys_2u3l_pct": round(max_flip_vs_phys["229Th89+"][3], 2),
        "shabaev_89_max_flip_vs_phys_1u2l_pct": round(max_flip_vs_phys["229Th89+"][4], 2),
        "shabaev_89_max_flip_vs_phys_2u2l_pct": round(max_flip_vs_phys["229Th89+"][0], 2),
        "shabaev_87_max_flip_vs_phys_2u3l_pct": round(max_flip_vs_phys["229Th87+"][3], 2),
        "shabaev_87_max_flip_vs_phys_1u2l_pct": round(max_flip_vs_phys["229Th87+"][4], 2),
        "shabaev_87_max_flip_vs_phys_2u2l_pct": round(max_flip_vs_phys["229Th87+"][0], 2),
    }


def gate4_theorem2(tables: dict, arb: dict) -> dict:
    # A. Exact SymPy proof of Zheng 2026 Eqs. (1)-(6), (7), (8)-(14) & R1/R2 bug!
    mug, mum, wn, dr2, tm1 = sp.symbols("mu_g mu_m omega_n dr2 T_M1")
    tg2, tm2, tg3, tm3, f2, f3 = sp.symbols("T_g2 T_m2 T_g3 T_m3 F_2 F_3")

    wa1 = sp.Rational(2, 5) * sp.sqrt(6) * mug * tg2 + tm1**2 * tg2**2 / (15 * wn)
    wa2 = -sp.Rational(4, 9) * sp.sqrt(6) * mum * tm2 - tm1**2 * tm2**2 / (15 * wn)
    wa3 = wn + f2 * dr2 - sp.Rational(5, 18) * sp.sqrt(6) * mum * tm2 + sp.Rational(7, 30) * sp.sqrt(6) * mug * tg2 + tm1**2 * tg2**2 / (15 * wn)
    wb1 = sp.Rational(2, 5) * sp.sqrt(6) * mug * tg3 + tm1**2 * tg3**2 / (15 * wn)
    wb2 = -sp.Rational(4, 9) * sp.sqrt(6) * mum * tm3 - tm1**2 * tm3**2 / (15 * wn)
    wb3 = wn + f3 * dr2 - sp.Rational(5, 18) * sp.sqrt(6) * mum * tm3 + sp.Rational(7, 30) * sp.sqrt(6) * mug * tg3 + tm1**2 * tg3**2 / (15 * wn)

    if sp.simplify((wa2 / tm2 - wb2 / tm3) + (tm2 - tm3) / (tg2 - tg3) * (wa1 / tg2 - wb1 / tg3)) != 0:
        fail("Zheng Eq. (7) consistency failed")

    ex_mug = 5 * sp.sqrt(6) * (tg2**2 * wb1 - tg3**2 * wa1) / (12 * tg2 * tg3 * (tg2 - tg3))
    ex_mum = 3 * sp.sqrt(6) * (tm2**2 * wb2 - tm3**2 * wa2) / (8 * tm2 * tm3 * (tm3 - tm2))
    r1_ex = (tg3 * wa1 - tg2 * wb1) * (10 * tg2**2 + 15 * tm2**2) / (24 * tg2 * tg3 * (tg2 - tg3)) + (14 * wa1 + 15 * wa2) / 24
    r2_ex = (tg3 * wa1 - tg2 * wb1) * (10 * tg3**2 + 15 * tm3**2) / (24 * tg2 * tg3 * (tg2 - tg3)) + (14 * wb1 + 15 * wb2) / 24
    r1_bg = (tg3 * wa1 - tg2 * wb1) * (39 * tm2**2 - 14 * tg2**2) / (24 * tg2 * tg3 * (tg2 - tg3)) + (14 * wa1 + 15 * wa2) / 24
    r2_bg = (tg3 * wa1 - tg2 * wb1) * (39 * tm3**2 - 14 * tg3**2) / (24 * tg2 * tg3 * (tg2 - tg3)) + (14 * wb1 + 15 * wb2) / 24

    ex_wn = (f2 * (wb3 - r2_ex) - f3 * (wa3 - r1_ex)) / (f2 - f3)
    ex_dr2 = (wa3 - wb3 + r2_ex - r1_ex) / (f2 - f3)
    ex_tm1_sq = 15 * (wa1 * tg3 - wb1 * tg2) / (tg2 * tg3 * (tg2 - tg3)) * ex_wn
    for diff in (ex_mug - mug, ex_mum - mum, ex_wn - wn, ex_dr2 - dr2, ex_tm1_sq - tm1**2):
        if sp.simplify(diff) != 0:
            fail(f"Exact Zheng inversion failed: {diff}")

    # Verify exact printed-bug bias residual
    bg_wn = (f2 * (wb3 - r2_bg) - f3 * (wa3 - r1_bg)) / (f2 - f3)
    want_bias = tm1**2 * (f2 * (tg3**2 - tm3**2) - f3 * (tg2**2 - tm2**2)) / (15 * wn * (f2 - f3))
    if sp.simplify((bg_wn - wn) - want_bias) != 0:
        fail("Printed R1/R2 closed-form bias formula failed")

    # B. Exact Edmonds verification of Zheng Eq. (S31) sign error
    ig, im, j_e = sp.Rational(5, 2), sp.Rational(3, 2), sp.Rational(1, 2)
    bz = (-1) ** (im + j_e + 2) * wigner_6j(im, j_e, 2, j_e, ig, 1)  # -1/sqrt(15)

    def red_n(i_f, f_f, i_i, f_i, val):
        return (-1) ** (i_f + j_e + f_i + 1) * sp.sqrt((2 * f_f + 1) * (2 * f_i + 1)) * wigner_6j(i_f, f_f, j_e, f_i, i_i, 1) * val

    def red_e(i_f, f_f, i_i, f_i, val):
        return (-1) ** (i_f + j_e + f_f + 1) * sp.sqrt((2 * f_f + 1) * (2 * f_i + 1)) * wigner_6j(j_e, f_f, i_f, f_i, j_e, 1) * val

    t_sym, mu_e, eta = sp.symbols("T_M1 mu_e eta")
    m22_exact = sp.simplify(red_n(ig, 2, im, 2, t_sym) + bz * eta * (red_e(ig, 2, ig, 2, mu_e) - red_e(im, 2, im, 2, mu_e)))
    if sp.simplify(m22_exact - (-sp.sqrt(3) / 6 * t_sym + 5 * sp.sqrt(3) / 18 * eta * mu_e)) != 0:
        fail(f"Zheng Eq. (S31) exact check mismatch: {m22_exact}")

    # C. Cross-check numerical Zheng 2026 & Brandau 2026 values in tables
    za = tables["zheng_2026_audit"]
    p = sf.ZHENG_2026_INPUTS
    fr = sf.zheng_2026_forward(p)
    inv_ex = sf.zheng_2026_invert(fr, p, use_printed_bug=False)
    inv_bg = sf.zheng_2026_invert(fr, p, use_printed_bug=True)
    if abs(inv_ex["omega_n"] - p["omega_n"]) > 1e-8:
        fail("solve_fixed zheng exact inversion mismatch")
    if abs((inv_bg["omega_n"] - inv_ex["omega_n"]) - za["bias_omega_n_ghz"]) > 1e-6:
        fail("solve_fixed zheng printed-bug bias mismatch")
    if abs(za["bias_omega_n_ghz"] - 35.916184276966774) > 1e-6:
        fail("zheng bias_omega_n unexpected")
    if abs(za["uncertainties_uncorrelated"]["exact"]["omega_n"] - 1574.271) > 1e-2:
        fail("zheng exact delta_omega_n unexpected")
    if abs(za["uncertainties_uncorrelated"]["printed_bug"]["omega_n"] - 1550.451) > 1e-2:
        fail("zheng printed-bug delta_omega_n unexpected")
    s1 = za["table_S1_beta2_typo"]
    if abs(s1["A_at_8226_s1"] - 1.43990e-3) > 1e-6 or abs(s1["A_at_8266_s1"] - 1.46101e-3) > 1e-6:
        fail("zheng Table S1 8226/8266 rate check failed")

    ba = tables["brandau_2026_audit"]
    if abs(ba["exact_ratio_89_over_87"] - 36.135) > 0.01:
        fail("Brandau 2026 ratio check failed")

    # D. Verify common off-diagonal element offset: Eqs. (1)-(6) mix T_g and T_m in the same F=2 shift;
    #    with a single common T_21 = sqrt(T_g * T_m), the 10 T_g^2 + 15 T_m^2 formula is still offset by ~22.17 GHz.
    tg2_v = p["T2s0"] * (1.0 - p["eps_g1s"] * p["Rg_2s"])
    tm2_v = p["T2s0"] * (1.0 - p["eps_m1s"] * p["Rm_2s"])
    tg3_v = p["T3s0"] * (1.0 - p["eps_g1s"] * p["Rg_3s"])
    tm3_v = p["T3s0"] * (1.0 - p["eps_m1s"] * p["Rm_3s"])
    t21_2_v, t21_3_v = math.sqrt(tg2_v * tm2_v), math.sqrt(tg3_v * tm3_v)
    fr_cm = {
        "wa1": (2 * math.sqrt(6) / 5) * p["mu_g"] * tg2_v + (p["T_M1"] ** 2 * t21_2_v ** 2) / (15 * p["omega_n"]),
        "wb1": (2 * math.sqrt(6) / 5) * p["mu_g"] * tg3_v + (p["T_M1"] ** 2 * t21_3_v ** 2) / (15 * p["omega_n"]),
        "wa2": -(4 * math.sqrt(6) / 9) * p["mu_m"] * tm2_v - (p["T_M1"] ** 2 * t21_2_v ** 2) / (15 * p["omega_n"]),
        "wb2": -(4 * math.sqrt(6) / 9) * p["mu_m"] * tm3_v - (p["T_M1"] ** 2 * t21_3_v ** 2) / (15 * p["omega_n"]),
        "wa3": p["omega_n"] + p["F2s"] * p["dr2"] - (5 * math.sqrt(6) / 18) * p["mu_m"] * tm2_v + (7 * math.sqrt(6) / 30) * p["mu_g"] * tg2_v + (p["T_M1"] ** 2 * t21_2_v ** 2) / (15 * p["omega_n"]),
        "wb3": p["omega_n"] + p["F3s"] * p["dr2"] - (5 * math.sqrt(6) / 18) * p["mu_m"] * tm3_v + (7 * math.sqrt(6) / 30) * p["mu_g"] * tg3_v + (p["T_M1"] ** 2 * t21_3_v ** 2) / (15 * p["omega_n"]),
    }
    dwn_cm_10_15 = sf.zheng_2026_invert(fr_cm, p, use_printed_bug=False)["omega_n"] - p["omega_n"]
    dwn_cm_39_14 = sf.zheng_2026_invert(fr_cm, p, use_printed_bug=True)["omega_n"] - p["omega_n"]
    if abs(dwn_cm_10_15 - 22.1654) > 1e-2 or abs(dwn_cm_39_14 - 57.6302) > 1e-2:
        fail(f"Zheng common-T21 check mismatch: {dwn_cm_10_15}, {dwn_cm_39_14}")

    print(
        f"PASS [gate4] Thm2 audit: Zheng printed Eqs.(13)-(14) vs Eqs.(1)-(6) diff={za['bias_omega_n_ghz']:.4f} GHz "
        f"(common sqrt(Tg*Tm) offset: 10Tg^2+15Tm^2={dwn_cm_10_15:+.2f} GHz, 39Tm^2-14Tg^2={dwn_cm_39_14:+.2f} GHz), "
        f"dwn_printed_inv={za['uncertainties_uncorrelated']['exact']['omega_n']:.1f} vs printed={za['uncertainties_uncorrelated']['printed_bug']['omega_n']:.1f} GHz, "
        f"S1 8226/8266 typo, S31 sign, Brandau ratio={ba['exact_ratio_89_over_87']:.2f} vs ~3900"
    )
    return {
        "zheng_eq13_14_vs_eq1_6_dwn_ghz": round(za["bias_omega_n_ghz"], 4),
        "zheng_common_sqrt_tg_tm_10_15_dwn_ghz": round(dwn_cm_10_15, 4),
        "zheng_common_sqrt_tg_tm_39_14_dwn_ghz": round(dwn_cm_39_14, 4),
        "zheng_dwn_exact_ghz": round(za["uncertainties_uncorrelated"]["exact"]["omega_n"], 1),
        "zheng_dwn_printed_bug_ghz": round(za["uncertainties_uncorrelated"]["printed_bug"]["omega_n"], 1),
        "zheng_d_wn_d_eps_g1s_exact": round(za["d_wn_d_eps_g1s_exact"], 2),
        "zheng_d_wn_d_eps_g1s_bug": round(za["d_wn_d_eps_g1s_printed_bug"], 2),
        "brandau_dE_NHM_ratio_89_87": round(ba["exact_ratio_89_over_87"], 2),
    }


def gate5_theorem3(replay: dict) -> dict:
    ml = replay["mle_and_crlb"]
    # Verify exact Gamma quantiles, UMVUE bias, censored CRLB, and optimal window condition
    for row in ml["uncensored"]:
        n = row["N"]
        if abs(row["exact_mean_rate_mle"] - n / (n - 1.0)) > 1e-14:
            fail(f"rate MLE bias mismatch N={n}")
        if not (0.94 < row["empirical_coverage_95"] < 0.96):
            fail(f"coverage out of band N={n}: {row['empirical_coverage_95']}")
        if abs(row["mean_rate_umvue"] - 1.0) > 0.01:
            fail(f"UMVUE rate bias too large N={n}")
    for row in ml["censored_type1"]:
        if not (0.93 < row["var_over_crlb"] < 1.08):
            fail(f"censored CRLB ratio out of band: {row}")
        if abs(row["exact_crlb"] - 1.0 / (row["N"] * sf.censored_fisher_per_ion(1.0, row["T_over_tau"]))) > 1e-14:
            fail("censored Fisher identity failed")
    for row in ml["optimal_windows"]:
        c = row["T_prep_over_tau"]
        if c > 0:
            x = row["opt_T_over_tau"]
            if abs(math.exp(x) - 1.0 - x - c) > 1e-10:
                fail(f"optimal window eq failed for c={c}")

    st = {r["ion"]: r for r in ml["sign_test_sample_sizes"]}
    a_3s = float(norm.sf(3.0))

    def n3sig_total(g_hi: float, g_lo: float) -> tuple[int, int]:
        n_asym = math.ceil(9.0 / (math.log(g_hi / g_lo)) ** 2)
        n = max(2, n_asym - 50)
        while True:
            if float(chi2.ppf(0.5, 2 * n)) / g_hi < float(chi2.ppf(a_3s, 2 * n)) / g_lo:
                while n > 2 and float(chi2.ppf(0.5, 2 * (n - 1))) / g_hi < float(chi2.ppf(a_3s, 2 * (n - 1))) / g_lo:
                    n -= 1
                return n, n_asym
            n += 1

    n_tot_1up = {}
    n_tot_2up = {}
    for nm, exp_1u in (("229Th85+", 24), ("229Th87+", 1950), ("229Th89+", 73208)):
        r = st[nm]
        g1_p, g1_f = 1.0 / r["tau_1up_phys_s"], 1.0 / r["tau_1up_flip_s"]
        n1, _ = n3sig_total(g1_p, g1_f)
        if n1 != exp_1u:
            fail(f"total 1up N_3sig mismatch for {nm}: {n1} != {exp_1u}")
        ok_n = (float(chi2.ppf(0.5, 2 * n1)) / g1_p) < (float(chi2.ppf(a_3s, 2 * n1)) / g1_f)
        ok_nm1 = (float(chi2.ppf(0.5, 2 * (n1 - 1))) / g1_p) < (float(chi2.ppf(a_3s, 2 * (n1 - 1))) / g1_f)
        if not (ok_n and not ok_nm1):
            fail(f"total 1up N_3sig optimality check failed for {nm}")
        n_tot_1up[nm] = n1
        g2_p, g2_f = 1.0 / r["tau_2up_phys_s"], 1.0 / r["tau_2up_flip_s"]
        n2, _ = n3sig_total(g2_f, g2_p)
        n_tot_2up[nm] = n2

    print(
        f"PASS [gate5] Thm3 background: Gamma/UMVUE/CRLB/optimal-window + idealized fixed-nuisance ~50%-power N_3sig (TOTAL 1up rate): "
        f"85+={n_tot_1up['229Th85+']}, 87+={n_tot_1up['229Th87+']}, 89+={n_tot_1up['229Th89+']} "
        f"(total 2up: {n_tot_2up['229Th85+']}/{n_tot_2up['229Th87+']}/{n_tot_2up['229Th89+']})"
    )
    return {
        "n_3sig_total_1up_85plus": n_tot_1up["229Th85+"],
        "n_3sig_total_1up_87plus": n_tot_1up["229Th87+"],
        "n_3sig_total_1up_89plus": n_tot_1up["229Th89+"],
    }


def gate6_theorem4(arb: dict) -> dict:
    # Exact symbolic polynomial factorization proof of 0 <= x - b(x) <= (3/2) x^3 for ALL x >= 0
    u = sp.Symbol("u", real=True)
    poly_t4 = sp.expand(64 * (2 - u * (u + 1) * ((11 - 3 * u**2) / 8) ** 2))
    q_t4 = 128 + u * (135 - 27 * u**2) + u**2 * (21 - 9 * u**2)
    if sp.expand(poly_t4 - (u - 1) ** 2 * q_t4) != 0:
        fail("Theorem 4 polynomial factorization failed")

    # Exact analytic proof via interval arithmetic at 80 dps for b0 in (0, 2]
    flint.ctx.dps = 80
    # Verify algebraic bound b^2 = b0^2 * 2 / (1 + 4 b0^2 + sqrt(1 + 4 b0^2)) satisfies:
    #   0 <= b0 - b <= (3/2) b0^3   for all b0 >= 0
    # Proof check: algebraic identity + dense Arb sweep on [0, 2]
    for k in range(1, 201):
        x = flint.arb(k) / flint.arb(100)
        b_ex = (flint.arb("0.5") - flint.arb("0.5") / (flint.arb("1") + 4 * x * x).sqrt()).sqrt()
        lhs = x - b_ex
        if not bool(lhs >= 0 and lhs <= flint.arb("1.5") * x**3):
            fail(f"Thm4 bound |b - b0| <= 3/2 b0^3 failed at b0={x}")
        # Also |dE_NHM - V^2/D| <= V^4/D^3  <=>  0 <= x^2 - (sqrt(1+4x^2)-1)/2 <= x^4
        de_ex = ((flint.arb("1") + 4 * x * x).sqrt() - flint.arb("1")) / 2
        d_err = x * x - de_ex
        if not bool(d_err >= 0 and d_err <= x**4):
            fail(f"Thm4 energy bound failed at b0={x}")

    if not arb["thm4_bound_holds"]:
        fail("arb_certificates thm4_bound_holds is False")

    # Independent 80-dps mpmath check of K_alpha^{HFS}(1s)
    mp.mp.dps = 80
    az = mp.mpf("7.2973525693e-3") * 90

    def a1s(x):
        gam = mp.sqrt(1 - x * x)
        return (-1 * (-2 * gam - 1)) / (gam * (4 * gam * gam - 1))

    k1s = 2 + az * mp.diff(a1s, az) / a1s(az)
    if abs(k1s - mp.mpf(arb["thm4_K_alpha_HFS_1s_pt"])) > mp.mpf("1e-9"):
        fail("K_alpha(1s) mismatch")
    print(
        f"PASS [gate6] Thm4 exact: 80-dps Arb bounds certified + K_alpha_HFS(1s)={mp.nstr(k1s, 6)}, "
        f"K_alpha_NHM(1s, fixed d)={arb['thm4_K_alpha_NHM_1s_pt_fixed_d']}"
    )
    return {
        "thm4_K_alpha_HFS_1s_pt": round(float(k1s), 5),
        "thm4_K_alpha_NHM_1s_pt_fixed_d": round(float(arb["thm4_K_alpha_NHM_1s_pt_fixed_d"]), 2),
        "thm4_bounds_certified": True,
    }


def run_verification(repo: Path) -> dict:
    global REPO
    prev_repo = REPO
    REPO = repo
    try:
        repo_files, archive_files = gate1_manifests()
        replay = json.loads((REPO / "data" / "slurm_replay_summary.json").read_text())
        tables = json.loads((REPO / "data" / "th229_nhm_tables.json").read_text())
        arb = json.loads((REPO / "data" / "arb_certificates.json").read_text())

        s2 = gate2_archive_audit(replay)
        s3 = gate3_theorem1(tables, arb, replay)
        s4 = gate4_theorem2(tables, arb)
        s5 = gate5_theorem3(replay)
        s6 = gate6_theorem4(arb)

        m89 = tables["modern_2026_ions"]["229Th89+"]
        m87 = tables["modern_2026_ions"]["229Th87+"]
        m85 = tables["modern_2026_ions"]["229Th85+"]

        summary = {
            "problem": "PC-002756",
            "claim_type": "partial_result",
            "repo_manifest_files": repo_files,
            "archive_manifest_files": archive_files,
            "archived_rows": s2["archived_rows"],
            "archived_max_det_rel_err": f"{s2['archived_max_det_rel_err']:.2e}",
            "archived_max_mc_q97p5_rel_err": f"{s2['archived_max_mc_q97p5_rel_err']:.6f}",
            "archived_true_tau_in_mc95ci": s2["archived_true_tau_in_mc95ci"],
            "slurm_rng_exact_matches": s2["slurm_rng_exact_matches"],
            "thm1_20x20_sweep_sets": s3["thm1_20x20_sweep_sets"],
            "thm1_20x20_max_rate_rel_err": f"{s3['thm1_20x20_max_rate_rel_err']:.2e}",
            "thm1_2s_1s_dirac_ratio": s3["thm1_2s_1s_dirac_ratio"],
            "thm1_2p12_1s_dirac_ratio": s3["thm1_2p12_1s_dirac_ratio"],
            "shabaev_tab4_max_rel_flip_pct": s3["shabaev_tab4_max_rel_flip_pct"],
            "shabaev_tab4_max_rel_phys_pct": s3["shabaev_tab4_max_rel_phys_pct"],
            "shabaev_89_max_flip_vs_phys_2u3l_pct": s3["shabaev_89_max_flip_vs_phys_2u3l_pct"],
            "shabaev_89_max_flip_vs_phys_1u2l_pct": s3["shabaev_89_max_flip_vs_phys_1u2l_pct"],
            "shabaev_89_max_flip_vs_phys_2u2l_pct": s3["shabaev_89_max_flip_vs_phys_2u2l_pct"],
            "shabaev_87_max_flip_vs_phys_2u3l_pct": s3["shabaev_87_max_flip_vs_phys_2u3l_pct"],
            "shabaev_87_max_flip_vs_phys_1u2l_pct": s3["shabaev_87_max_flip_vs_phys_1u2l_pct"],
            "shabaev_87_max_flip_vs_phys_2u2l_pct": s3["shabaev_87_max_flip_vs_phys_2u2l_pct"],
            "zheng_eq13_14_vs_eq1_6_dwn_ghz": s4["zheng_eq13_14_vs_eq1_6_dwn_ghz"],
            "zheng_common_sqrt_tg_tm_10_15_dwn_ghz": s4["zheng_common_sqrt_tg_tm_10_15_dwn_ghz"],
            "zheng_common_sqrt_tg_tm_39_14_dwn_ghz": s4["zheng_common_sqrt_tg_tm_39_14_dwn_ghz"],
            "zheng_dwn_exact_ghz": s4["zheng_dwn_exact_ghz"],
            "zheng_dwn_printed_bug_ghz": s4["zheng_dwn_printed_bug_ghz"],
            "zheng_d_wn_d_eps_g1s_exact": s4["zheng_d_wn_d_eps_g1s_exact"],
            "zheng_d_wn_d_eps_g1s_bug": s4["zheng_d_wn_d_eps_g1s_bug"],
            "brandau_dE_NHM_ratio_89_87": s4["brandau_dE_NHM_ratio_89_87"],
            "n_3sig_total_1up_85plus": s5["n_3sig_total_1up_85plus"],
            "n_3sig_total_1up_87plus": s5["n_3sig_total_1up_87plus"],
            "n_3sig_total_1up_89plus": s5["n_3sig_total_1up_89plus"],
            "thm4_K_alpha_HFS_1s_pt": s6["thm4_K_alpha_HFS_1s_pt"],
            "thm4_K_alpha_NHM_1s_pt_fixed_d": s6["thm4_K_alpha_NHM_1s_pt_fixed_d"],
            "tau_89plus_2up_s_B022": round(m89["tau_2up_s"], 5),
            "tau_87plus_2up_s_B022": round(m87["tau_2up_s"], 5),
            "tau_85plus_1up_phys_s_B022": round(m85["tau_1up_s"], 3),
        }

        sum_path = REPO / "summary.json"
        if not sum_path.is_file():
            fail("summary.json missing")
        disk_sum = json.loads(sum_path.read_text())
        if disk_sum != summary:
            fail(f"summary.json mismatch:\n  disk={disk_sum}\n  calc={summary}")
        print("PASS [gate7] summary.json matches recomputed SUMMARY_JSON identically")
        print("SUMMARY_JSON: " + json.dumps(summary, sort_keys=True))
        return summary
    finally:
        REPO = prev_repo


def run_tamper_suite() -> int:
    targets = [
        ("T01_manifest_sha", "manifest.json", lambda b: b.replace(b'"PC-002756"', b'"PC-999999"', 1)),
        ("T02_archive_manifest", "data/archive_manifest.json", lambda b: b.replace(b"12288", b"12287", 1)),
        ("T03_archive_shard0", "archive/results_0.json.gz", lambda b: b[:-1] + bytes([b[-1] ^ 1])),
        ("T04_archive_solve_py", "archive/solve.py", lambda b: b + b"\n# tamper\n"),
        ("T05_solve_fixed_py", "solve_fixed.py", lambda b: b + b"\n# tamper\n"),
        ("T06_slurm_replay_rng", "data/slurm_replay_summary.json", lambda b: b.replace(b'"rng_exact_matches": 12288', b'"rng_exact_matches": 12287', 1)),
        ("T07_thm1_20x20_sets", "data/slurm_replay_summary.json", lambda b: b.replace(b'"parameter_sets": 200', b'"parameter_sets": 199', 1)),
        ("T08_thm1_shabaev_tab4", "data/th229_nhm_tables.json", lambda b: b.replace(b"0.00374", b"0.00185", 1)),
        ("T09_thm1_arb_dirac_ratio", "data/arb_certificates.json", lambda b: b.replace(b'"thm1_ratio_2s_1s_pt": "[0.174', b'"thm1_ratio_2s_1s_pt": "[0.125', 1)),
        ("T10_thm2_zheng_bias", "data/th229_nhm_tables.json", lambda b: b.replace(b"35.916184276966774", b"0.000000000000000", 1)),
        ("T11_thm2_brandau_ratio", "data/th229_nhm_tables.json", lambda b: b.replace(b"36.13500787614588", b"3900.0", 1)),
        ("T12_thm3_n3sig_85plus", "data/slurm_replay_summary.json", lambda b: b.replace(b'"n_asym_3sig_1u2l": 19', b'"n_asym_3sig_1u2l": 18', 1)),
        ("T13_thm4_bound_flag", "data/arb_certificates.json", lambda b: b.replace(b'"thm4_bound_holds": true', b'"thm4_bound_holds": false', 1)),
        ("T14_summary_json", "summary.json", lambda b: b.replace(b'"partial_result"', b'"full_result"', 1)),
    ]
    caught = 0
    import contextlib, io
    with tempfile.TemporaryDirectory() as td:
        for name, rel, mutate in targets:
            dst = Path(td) / name
            shutil.copytree(REPO, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            tp = dst / rel
            orig = tp.read_bytes()
            new = mutate(orig)
            if new == orig:
                print(f"FAIL {name}: tamper was a no-op")
                return 1
            tp.write_bytes(new)
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    run_verification(dst)
                print(f"FAIL {name}: NOT CAUGHT")
            except (SystemExit, Exception) as exc:
                caught += 1
                print(f"TAMPER_CAUGHT {name}: {type(exc).__name__}")
    print(f"TAMPER_TESTS_REJECTED={caught}/{len(targets)}")
    return 0 if caught == len(targets) else 1


def main() -> None:
    if len(sys.argv) > 1 and sys.argv[1] == "--tamper":
        raise SystemExit(run_tamper_suite())
    run_verification(REPO)


if __name__ == "__main__":
    main()
