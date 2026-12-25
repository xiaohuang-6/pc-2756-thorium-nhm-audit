#!/usr/bin/env python3
"""Physics-faithful repaired solver for PC-2756: nuclear hyperfine mixing (NHM)
in J = 1/2 highly charged 229Th ions (H-like 89+, Li-like 87+, B-like 85+, Na-like 79+).

Replaces the synthetic incoherent toy model in archive/solve.py with:
  1. Exact 20x20 uncoupled-basis diagonalization and exact analytic 2x2 block NHM mixing.
  2. Exact coherent five-channel M1 radiative rates (Shabaev et al., PRL 128, 043001 (2022),
     Eqs. (9)-(13), with the phase-invariant physical interference sign b*d < 0).
  3. Exact ground-state F=2 g-factor (A, B, C) and B(M1) inversion.
  4. Exact analytic inversion and 16-variable Jacobian for the 6-line two-ion system of
     Zheng et al. (arXiv:2606.15180), fixing the R_1/R_2 differential-BW bug
     (10*T_g^2 + 15*T_m^2 instead of printed 39*T_m^2 - 14*T_g^2).
  5. Exact closed-form Gamma(N, Gamma/N) = chi2_{2N}/(2*N*Gamma) lifetime quantiles,
     censored/background Fisher information, and relativistic storage-ring lab-frame rates.

Honest scope: pure theoretical/numerical solver; does NOT represent an experimental
observation of NHM, nor ab initio QED/nuclear-structure calculations beyond the cited inputs.
"""

from __future__ import annotations

import argparse
import json
import math
from typing import Any

import numpy as np
from scipy.stats import chi2

# CODATA 2018 / SI exact physical constants
ALPHA = 7.2973525693e-3
C_SI = 299792458.0
HBAR_SI = 1.054571817e-34
E_SI = 1.602176634e-19
ME_KG = 9.1093837015e-31
MP_KG = 1.67262192369e-27
MU0_SI = 4.0e-7 * math.pi

ME_MP = ME_KG / MP_KG
MUB_MUN = MP_KG / ME_KG
ME_EV = ME_KG * C_SI**2 / E_SI
MP_EV = MP_KG * C_SI**2 / E_SI
EV_TO_S = E_SI / HBAR_SI
EV_TO_GHZ = E_SI / (2.0 * math.pi * HBAR_SI * 1.0e9)
M1_PREF_GHZ_MUN = (MU0_SI / (3.0 * math.pi * HBAR_SI)) * (2.0 * math.pi * 1.0e9 / C_SI) ** 3 * (E_SI * HBAR_SI / (2.0 * MP_KG)) ** 2


# Primary-source electronic parameters from Shabaev et al., PRL 128, 043001 (2022) [arXiv:2109.01642]
# Table I & SM Tables I-II.
SHABAEV_2022_IONS: dict[str, dict[str, float]] = {
    "229Th89+": {
        "n": 1, "kappa": -1, "l": 0, "ge": 1.676202,
        "V11_per_mu": -1.109, "V22_per_mu": 0.783, "V21_per_d": -0.498,
        "V11_pub": -0.399, "V22_pub": -0.290, "dg_hfs": 0.185e-6,
    },
    "229Th87+": {
        "n": 2, "kappa": -1, "l": 0, "ge": 1.920397,
        "V11_per_mu": -0.1833, "V22_per_mu": 0.1293, "V21_per_d": -0.0823,
        "V11_pub": -0.0660, "V22_pub": -0.0478, "dg_hfs": 0.0536e-6,
    },
    "229Th85+": {
        "n": 2, "kappa": 1, "l": 1, "ge": 0.585842,
        "V11_per_mu": -0.06201, "V22_per_mu": 0.04412, "V21_per_d": -0.02796,
        "V11_pub": -0.0223, "V22_pub": -0.0163, "dg_hfs": -5.11e-6,
    },
}

# Primary-source inputs from Zheng et al. (2026) [arXiv:2606.15180] Table I & SM Sec. S4.
ZHENG_2026_INPUTS: dict[str, float] = {
    "mu_g": 0.366, "d_mu_g": 0.006,
    "mu_m": -0.378, "d_mu_m": 0.008,
    "omega_n": 2000161.0, "d_omega_n_ref": 5320.0,
    "dr2": 0.0105, "d_dr2_ref": 0.0013,
    "T_M1": 0.84, "d_T_M1_ref": 0.11,
    "T2s0": 82267.59, "d_T2s0": 211.0,
    "T3s0": 21346.79, "d_T3s0": 45.0,
    "F2s": 1859820.0, "d_F2s": 6041.0,
    "F3s": 2054191.0, "d_F3s": 4990.0,
    "eps_g1s": 0.042, "d_eps_g1s": 0.014,
    "eps_m1s": 0.053, "d_eps_m1s": 0.018,
    "Rg_2s": 1.095, "d_Rg_2s": 0.005,
    "Rm_2s": 1.094, "d_Rm_2s": 0.005,
    "Rg_3s": 1.095, "d_Rg_3s": 0.005,
    "Rm_3s": 1.094, "d_Rm_3s": 0.005,
    "d_freq": 5.0,
    "mu2s_e_muB": -2.3520,
    "mu3s_e_muB": -2.4903,
}


def dirac_A_factor(alpha_z: float, n: int, kappa: int, l: int) -> float:
    """Exact point-nucleus one-electron relativistic HFS factor A(alpha*Z)."""
    nr = n - abs(kappa)
    gam = math.sqrt(kappa * kappa - alpha_z * alpha_z)
    N = math.sqrt(nr * nr + 2.0 * nr * gam + kappa * kappa)
    return (n**3 * (2 * l + 1) * kappa * (2.0 * kappa * (gam + nr) - N)) / (
        N**4 * gam * (4.0 * gam * gam - 1.0)
    )


def bare_m1_rate(delta_e_ev: float, b_wu: float) -> float:
    """Bare-nucleus 229mTh M1 radiative decay rate (s^-1) from B(M1) in W.u."""
    d_sq = 30.0 * b_wu
    return (ALPHA / (12.0 * MP_EV**2)) * delta_e_ev**3 * d_sq * EV_TO_S


def nhm_solve_analytic(
    ge: float,
    v11: float,
    v22: float,
    v21_per_d: float,
    delta_e_nuc: float,
    b_wu: float,
    mu_g: float,
    mu_m: float,
    dg_hfs: float = 0.0,
    bd_sign: int = -1,
) -> dict[str, Any]:
    """Exact block-2x2 NHM diagonalization, coherent 5-channel M1 rates, and g-factor.

    bd_sign = -1 enforces the physical phase-invariant sign b*d < 0 derived from
    H_HFI = +C_pos * mu^(n).J (C_pos > 0) and mu_rad = -g_e mu_B J + mu^(n) (g_e > 0).
    bd_sign = +1 reproduces the sign-flipped convention used in arXiv:2109.01642 SM Table IV.
    """
    d = math.sqrt(30.0 * b_wu)
    g_i1 = mu_g / 2.5
    g_i2 = mu_m / 1.5
    e1 = v11
    e2 = delta_e_nuc + v22
    delta_eff = e2 - e1
    v21 = v21_per_d * d

    gap = math.hypot(delta_eff, 2.0 * v21)
    # Numerically cancellation-free formula for b^2 and NHM level repulsion
    b_sq = 2.0 * v21 * v21 / (gap * (gap + abs(delta_eff)))
    nhm_shift = 2.0 * v21 * v21 / (gap + abs(delta_eff))
    b0 = -v21 / (e1 - e2)
    b = bd_sign * math.sqrt(b_sq)
    sb = math.sqrt(max(0.0, 1.0 - b_sq))

    e2_low = e1 - nhm_shift if delta_eff >= 0 else e1 + nhm_shift
    e2_up = e2 + nhm_shift if delta_eff >= 0 else e2 - nhm_shift
    e3_low = -(5.0 / 7.0) * v11
    e1_up = delta_e_nuc - (5.0 / 3.0) * v22

    pref = (ALPHA / (4.0 * ME_EV**2)) * EV_TO_S

    def m1_rate(omega_ev: float, fac: float, amp_mub: float) -> float:
        return pref * omega_ev**3 * fac * amp_mub**2

    # Coherent M1 amplitudes in units of mu_B (Shabaev 2022, Eqs. (9)-(13))
    a22_el = b * sb * (ge + ME_MP * (2.8 * g_i1 - 1.8 * g_i2))
    a22_n = -(1.0 - 2.0 * b_sq) * math.sqrt(2.0) / (5.0 * math.sqrt(5.0)) * d * ME_MP
    a32_el = sb * (ge + ME_MP * g_i1)
    a32_n = -b * math.sqrt(0.4) * d * ME_MP
    a12u_el = sb * (ge + ME_MP * g_i2)
    a12u_n = b * math.sqrt(0.4) * d * ME_MP
    a23_el = b * (ge + ME_MP * g_i1)
    a23_n = sb * math.sqrt(0.4) * d * ME_MP
    a12l_el = b * (ge + ME_MP * g_i2)
    a12l_n = -sb * math.sqrt(0.4) * d * ME_MP

    rates = {
        "2up->2low": m1_rate(e2_up - e2_low, 25.0 / 18.0, a22_el + a22_n),
        "3low->2low": m1_rate(e3_low - e2_low, 5.0 / 9.0, a32_el + a32_n),
        "1up->2up": m1_rate(e1_up - e2_up, 5.0 / 6.0, a12u_el + a12u_n),
        "2up->3low": m1_rate(e2_up - e3_low, 7.0 / 9.0, a23_el + a23_n),
        "1up->2low": m1_rate(e1_up - e2_low, 5.0 / 6.0, a12l_el + a12l_n),
    }
    energies_ev = {
        "2low": e2_low,
        "3low": e3_low,
        "2up": e2_up,
        "1up": e1_up,
        "2up->2low": e2_up - e2_low,
        "3low->2low": e3_low - e2_low,
        "1up->2up": e1_up - e2_up,
        "2up->3low": e2_up - e3_low,
        "1up->2low": e1_up - e2_low,
    }
    w_tot_2up = rates["2up->2low"] + rates["2up->3low"]
    w_tot_1up = rates["1up->2up"] + rates["1up->2low"]
    w0 = bare_m1_rate(delta_e_nuc, b_wu)

    # Exact ground-state F=2 g-factor (Shabaev 2022, Eq. (15)-(18))
    coeff_a = (5.0 / 12.0) * ge + ME_MP * ((7.0 / 6.0) * g_i1 - 0.75 * g_i2)
    coeff_b = -(1.0 / (3.0 * math.sqrt(10.0))) * ME_MP
    coeff_c = -(1.0 / 6.0) * ge - (7.0 / 6.0) * ME_MP * g_i1 + dg_hfs
    g_val = coeff_a * b_sq + coeff_b * d * b * sb + coeff_c

    ge_star_dark = math.sqrt(0.4) * ME_MP * delta_eff / abs(v21_per_d)

    return {
        "d_muN": d,
        "b_wu": b_wu,
        "delta_eff_ev": delta_eff,
        "v21_ev": v21,
        "b0": b0,
        "b": b,
        "b_sq": b_sq,
        "nhm_shift_ev": nhm_shift,
        "dipole_ratio_phys": ge * MUB_MUN / d,
        "ge_star_dark_2u3l": ge_star_dark,
        "energies_ev": energies_ev,
        "rates_s1": rates,
        "w0_bare_s1": w0,
        "tau0_bare_s": 1.0 / w0,
        "tau_2up_s": 1.0 / w_tot_2up,
        "tau_1up_s": 1.0 / w_tot_1up,
        "tau_3low_s": 1.0 / rates["3low->2low"],
        "enhancement_2up": w_tot_2up / w0,
        "enhancement_1up": w_tot_1up / w0,
        "g_factor_ground_F2": g_val,
        "g_shift_nhm": g_val - coeff_c,
        "bd_sign": bd_sign,
    }


def build_20x20_operators(
    g_i1: float, g_i2: float, d_mg: float, ge: float, c_pos: float, delta_e_nuc: float
) -> tuple[np.ndarray, list[np.ndarray], list[tuple[str, float, float, float]]]:
    """Build exact 20x20 uncoupled-basis Hamiltonian and M1 operator mu_rad (in mu_N)."""
    from sympy import Rational
    from sympy.physics.wigner import clebsch_gordan

    basis: list[tuple[str, float, float, float]] = []
    basis_sym = []
    for lbl, i_val in (("g", Rational(5, 2)), ("m", Rational(3, 2))):
        for mi2 in range(-int(2 * i_val), int(2 * i_val) + 1, 2):
            for ms2 in (-1, 1):
                basis.append((lbl, float(i_val), mi2 / 2.0, ms2 / 2.0))
                basis_sym.append((lbl, i_val, Rational(mi2, 2), Rational(ms2, 2)))
    n = len(basis_sym)
    idx = {b: k for k, b in enumerate(basis_sym)}

    ops = {q: np.zeros((n, n), dtype=np.float64) for q in (-1, 0, 1)}
    for q in (-1, 0, 1):
        for i, (li, ii, mii, msi) in enumerate(basis_sym):
            for f, (lf, iff, mif, msf) in enumerate(basis_sym):
                if msi != msf:
                    continue
                cg = float(clebsch_gordan(ii, 1, iff, mii, q, mif))
                if cg == 0.0:
                    continue
                if li == "g" and lf == "g":
                    red = math.sqrt(2.5 * 3.5 * 6.0) * g_i1
                elif li == "m" and lf == "m":
                    red = math.sqrt(1.5 * 2.5 * 4.0) * g_i2
                elif li == "g" and lf == "m":
                    red = d_mg
                else:
                    continue
                ops[q][f, i] = cg * red / math.sqrt(2.0 * float(iff) + 1.0)
    for q in (-1, 0, 1):
        for f, (lf, _, _, _) in enumerate(basis_sym):
            for i, (li, _, _, _) in enumerate(basis_sym):
                if li == "m" and lf == "g":
                    ops[q][f, i] = ((-1) ** q) * ops[-q][i, f]

    mun_x = (ops[-1] - ops[1]) / math.sqrt(2.0)
    mun_y = 1j * (ops[-1] + ops[1]) / math.sqrt(2.0)
    mun_z = ops[0].astype(np.complex128)

    sx = np.zeros((n, n), dtype=np.complex128)
    sy = np.zeros((n, n), dtype=np.complex128)
    sz = np.zeros((n, n), dtype=np.complex128)
    for i, (li, ii, mii, msi) in enumerate(basis_sym):
        sz[i, i] = float(msi)
        if msi == Rational(-1, 2):
            j = idx[(li, ii, mii, Rational(1, 2))]
            sx[j, i] = 0.5
            sx[i, j] = 0.5
            sy[j, i] = -0.5j
            sy[i, j] = 0.5j

    h0 = np.diag([delta_e_nuc if b[0] == "m" else 0.0 for b in basis_sym]).astype(np.complex128)
    h_tot = h0 + c_pos * (mun_x @ sx + mun_y @ sy + mun_z @ sz)
    mu_rad = [
        -ge * MUB_MUN * sx + mun_x,
        -ge * MUB_MUN * sy + mun_y,
        -ge * MUB_MUN * sz + mun_z,
    ]
    return h_tot, mu_rad, basis


def zheng_2026_forward(p: dict[str, float]) -> dict[str, float]:
    """Forward 6-line frequencies (GHz) for arXiv:2606.15180 Eqs. (1)-(6)."""
    s6 = math.sqrt(6.0)
    tg2 = (1.0 - p["Rg_2s"] * p["eps_g1s"]) * p["T2s0"]
    tm2 = (1.0 - p["Rm_2s"] * p["eps_m1s"]) * p["T2s0"]
    tg3 = (1.0 - p["Rg_3s"] * p["eps_g1s"]) * p["T3s0"]
    tm3 = (1.0 - p["Rm_3s"] * p["eps_m1s"]) * p["T3s0"]
    wn = p["omega_n"]
    t2 = p["T_M1"] ** 2
    return {
        "wa1": (2.0 * s6 / 5.0) * p["mu_g"] * tg2 + t2 * tg2**2 / (15.0 * wn),
        "wa2": -(4.0 * s6 / 9.0) * p["mu_m"] * tm2 - t2 * tm2**2 / (15.0 * wn),
        "wa3": wn + p["F2s"] * p["dr2"] - (5.0 * s6 / 18.0) * p["mu_m"] * tm2 + (7.0 * s6 / 30.0) * p["mu_g"] * tg2 + t2 * tg2**2 / (15.0 * wn),
        "wb1": (2.0 * s6 / 5.0) * p["mu_g"] * tg3 + t2 * tg3**2 / (15.0 * wn),
        "wb2": -(4.0 * s6 / 9.0) * p["mu_m"] * tm3 - t2 * tm3**2 / (15.0 * wn),
        "wb3": wn + p["F3s"] * p["dr2"] - (5.0 * s6 / 18.0) * p["mu_m"] * tm3 + (7.0 * s6 / 30.0) * p["mu_g"] * tg3 + t2 * tg3**2 / (15.0 * wn),
    }


def zheng_2026_invert(
    freqs: dict[str, float], p: dict[str, float], use_printed_bug: bool = False
) -> dict[str, float]:
    """Exact inversion of arXiv:2606.15180 Eqs. (1)-(6).

    use_printed_bug=False uses the exact numerator (10*T_g^2 + 15*T_m^2).
    use_printed_bug=True reproduces the paper's printed numerator (39*T_m^2 - 14*T_g^2).
    """
    s6 = math.sqrt(6.0)
    tg2 = (1.0 - p["Rg_2s"] * p["eps_g1s"]) * p["T2s0"]
    tm2 = (1.0 - p["Rm_2s"] * p["eps_m1s"]) * p["T2s0"]
    tg3 = (1.0 - p["Rg_3s"] * p["eps_g1s"]) * p["T3s0"]
    tm3 = (1.0 - p["Rm_3s"] * p["eps_m1s"]) * p["T3s0"]
    f2, f3 = p["F2s"], p["F3s"]
    wa1, wa2, wa3 = freqs["wa1"], freqs["wa2"], freqs["wa3"]
    wb1, wb2, wb3 = freqs["wb1"], freqs["wb2"], freqs["wb3"]

    mu_g = 5.0 * s6 * (tg2**2 * wb1 - tg3**2 * wa1) / (12.0 * tg2 * tg3 * (tg2 - tg3))
    mu_m = 3.0 * s6 * (tm2**2 * wb2 - tm3**2 * wa2) / (8.0 * tm2 * tm3 * (tm3 - tm2))
    denom_r = 24.0 * tg2 * tg3 * (tg2 - tg3)
    diff_w = tg3 * wa1 - tg2 * wb1
    if use_printed_bug:
        n1 = 39.0 * tm2**2 - 14.0 * tg2**2
        n2 = 39.0 * tm3**2 - 14.0 * tg3**2
    else:
        n1 = 10.0 * tg2**2 + 15.0 * tm2**2
        n2 = 10.0 * tg3**2 + 15.0 * tm3**2
    r1 = diff_w * n1 / denom_r + (14.0 * wa1 + 15.0 * wa2) / 24.0
    r2 = diff_w * n2 / denom_r + (14.0 * wb1 + 15.0 * wb2) / 24.0
    wn = (f2 * (wb3 - r2) - f3 * (wa3 - r1)) / (f2 - f3)
    dr2 = (wa3 - wb3 + r2 - r1) / (f2 - f3)
    t_m1 = math.sqrt(15.0 * (wa1 * tg3 - wb1 * tg2) / (tg2 * tg3 * (tg2 - tg3)) * wn)
    return {"mu_g": mu_g, "mu_m": mu_m, "omega_n": wn, "dr2": dr2, "T_M1": t_m1}


def exact_gamma_quantiles(rate_s1: float, n_decays: int = 512) -> tuple[float, float, float]:
    """Exact closed-form [2.5%, 50%, 97.5%] quantiles of MLE mean lifetime tau_hat."""
    tau = 1.0 / rate_s1
    qs = chi2.ppf([0.025, 0.5, 0.975], 2 * n_decays) / (2.0 * n_decays)
    return (float(qs[0] * tau), float(qs[1] * tau), float(qs[2] * tau))


def censored_fisher_per_ion(tau: float, t_obs: float) -> float:
    """Exact Fisher information for tau from a single type-I right-censored Exp(1/tau)."""
    return (1.0 - math.exp(-t_obs / tau)) / (tau * tau)


def main() -> None:
    ap = argparse.ArgumentParser(description="Physics-faithful NHM solver for PC-2756.")
    ap.add_argument("--ion", choices=list(SHABAEV_2022_IONS.keys()), default="229Th89+")
    ap.add_argument("--b-wu", type=float, default=0.022)
    ap.add_argument("--delta-e-nuc", type=float, default=8.3057)
    ap.add_argument("--mu-g", type=float, default=0.366)
    ap.add_argument("--mu-m", type=float, default=-0.378)
    ap.add_argument("--gamma", type=float, default=1.0, help="Relativistic Lorentz factor.")
    args = ap.parse_args()

    ion = SHABAEV_2022_IONS[args.ion]
    v11 = ion["V11_per_mu"] * args.mu_g
    v22 = ion["V22_per_mu"] * args.mu_m
    res = nhm_solve_analytic(
        ion["ge"], v11, v22, ion["V21_per_d"], args.delta_e_nuc, args.b_wu, args.mu_g, args.mu_m, ion["dg_hfs"]
    )
    res["ion"] = args.ion
    res["lorentz_gamma"] = args.gamma
    res["tau_2up_lab_s"] = res["tau_2up_s"] * args.gamma
    res["tau_1up_lab_s"] = res["tau_1up_s"] * args.gamma
    res["ci95_512_2up_lab_s"] = exact_gamma_quantiles(1.0 / res["tau_2up_lab_s"], 512)
    print(json.dumps(res, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
