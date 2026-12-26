# PC-2756 — Nuclear Hyperfine Mixing Audit, Exact Theorems, and Repaired Solver

**Problem:** [PC-2756 · Experimental observation and lifetime reduction of nuclear hyperfine mixing in highly charged thorium-229 ions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-002756)

**Status:** **Partial result** (theoretical, algebraic, statistical, and archive-audit package). This repository does **not** report an experimental observation of nuclear hyperfine mixing (NHM) in H-like $^{229}\mathrm{Th}^{89+}$ or Li-like $^{229}\mathrm{Th}^{87+}$; the experimental problem remains open (`arXiv:2608.08133`, End Matter; `arXiv:2606.15180`, p. 3).

---

## Headline Results (Corrections to Published Values)

1. **Concrete, reproducible corrections to published primary-source values.**
   - **Shabaev et al. (2022) `arXiv:2109.01642` SM Table IV (all 75 rates):** matches the flipped relative sign $b\,d > 0$ to $\le 0.578\%$ (3-digit rounding), while Eqs. (9)–(13) and Eq. (15) are verified exact for $b\,d < 0$ (Theorem 1). Comparing our two exact calculations (**flipped vs. physical sign** $\lvert w_{\mathrm{flip}} - w_{\mathrm{phys}}\rvert / w_{\mathrm{phys}}$ in `data/th229_nhm_tables.json`, *not* physical vs. rounded printed values):
     - **$^{229}\mathrm{Th}^{89+}$ (target ion):** **`1.40%`** ($2_{\mathrm{up}}\to 3_{\mathrm{low}}$), **`1.38%`** ($1_{\mathrm{up}}\to 2_{\mathrm{low}}$), **`0.28%`** ($2_{\mathrm{up}}\to 2_{\mathrm{low}}$), and at most **`0.0070%`** ($1_{\mathrm{up}}\to 2_{\mathrm{up}}$, $3_{\mathrm{low}}\to 2_{\mathrm{low}}$); total lifetimes shift **`+1.27%`** ($\tau_{1\mathrm{up}}$) and **`-0.23%`** ($\tau_{2\mathrm{up}}$).
     - **$^{229}\mathrm{Th}^{87+}$ (target ion):** **`7.50%`** ($2_{\mathrm{up}}\to 3_{\mathrm{low}}$), **`6.98%`** ($1_{\mathrm{up}}\to 2_{\mathrm{low}}$), **`1.44%`** ($2_{\mathrm{up}}\to 2_{\mathrm{low}}$), and at most **`0.0010%`** ($1_{\mathrm{up}}\to 2_{\mathrm{up}}$, $3_{\mathrm{low}}\to 2_{\mathrm{low}}$); total lifetimes shift **`+7.32%`** ($\tau_{1\mathrm{up}}$) and **`-1.57%`** ($\tau_{2\mathrm{up}}$).
     - **$^{229}\mathrm{Th}^{85+}$ (non-target cross-check only; not asked about by PC-2756):** **`102.19%`** ($2_{\mathrm{up}}\to 3_{\mathrm{low}}$), **`50.56%`** ($1_{\mathrm{up}}\to 2_{\mathrm{low}}$), **`13.01%`** ($2_{\mathrm{up}}\to 2_{\mathrm{low}}$), and **`+100.98%`** on $\tau_{1\mathrm{up}}$ (`54.01 s` physical vs. `107.88 s` flipped at $B(M1) = 0.022\text{ W.u.}$).
   - **Zheng et al. (2026) `arXiv:2606.15180`:** (a) **Internal inconsistency between Eqs. (13)–(14) and Eqs. (1)–(6) as printed:** Eqs. (13)–(14) print $39 T_m^2 - 14 T_g^2$ (matching Eqs. (S48)–(S50) to 5 digits and Table I $\omega_{\alpha 3} = 2{,}056{,}180$), whereas algebraically inverting Eqs. (1)–(6) *as printed* gives $10 T_g^2 + 15 T_m^2$, a difference of **`35.92 GHz`** in $\omega_n$ (`-5229.0` vs. `-2011.2` in $\partial\omega_n/\partial\varepsilon_{g,1s}$; `1550.5` vs. `1574.3 GHz` uncorrelated / `226.0` vs. `200.9 GHz` correlated). Because printed Eqs. (1)–(6) themselves mix $T_g$ and $T_m$ in the same $F=2$ off-diagonal second-order shift, neither formula is claimed as exact: with a single common factor $T_{21,ns}$ in all six shifts, $10 T_g^2 + 15 T_m^2$ is still offset by **`~21.9–22.4 GHz`** (`+22.17 GHz` for $\sqrt{T_g T_m}$) and $39 T_m^2 - 14 T_g^2$ by **`~56.9–58.4 GHz`**; (b) Table S1 line typo `8,226(5)` vs. `8,266(5) GHz` actually used in the rate calculation (`1.440e-3` vs. `1.461e-3 s^-1`, $1.46\%$); (c) Table S1 intermanifold $\lvert M_{i\to f}\rvert$ omit the BW correction (`~10%–12%` rate overestimate); (d) Eq. (S31) flips the $2_m \to 2_g$ interference term sign (`71.545` destructive vs. `72.030 mu_N` constructive with $T_{2s}^{(0)}$, `68.296 mu_N` BW-corrected).
   - **Brandau et al. (2026) `arXiv:2608.08133`:** p. 3 quotes a $\Delta E_{\mathrm{NHM}}$ reduction factor of `~3900` from $^{229}\mathrm{Th}^{89+}$ to $^{229}\mathrm{Th}^{87+}$, whereas the exact ratio is **`36.14`** ($\approx (\eta_{21}^{(2s/1s)})^{-2} = 36.64$, a `107.9x` discrepancy).

2. **Independent equation checks (`proof.md` Theorems 1–2).**
   - **Theorem 1 (check of Shabaev et al. Eqs. (9)–(13) & (15)):** Symbolic Edmonds (7.1.6)–(7.1.8) derivation and $20\times 20$ uncoupled-basis diagonalization (200 strong-mixing sets, `|b|` up to `0.697`, `max_rate_rel_err = 6.54e-11`, `g_sign_err = 3.33e-16`, `max_phase_flip_rel_diff = 0.0`) verify Shabaev et al. Eqs. (9)–(13) and Eq. (15) identically (confirming $7/9$ vs. Karpeshin et al. 1998's $7/6$) and fix the phase-invariant sign $b\,d < 0$, along with radiative sum rules (`nuc_res = 1.58e-81`, `el_res = 0.0`), the $B(M1)$-independent $2_{\mathrm{up}}\to 3_{\mathrm{low}}$ node $g_e^*$, and Dirac–Coulomb contact ratios (`2s/1s = 0.174322`, `2p_{1/2}/1s = 0.052971`).
   - **Theorem 2 (audit of Zheng et al. Eqs. (1)–(14)):** Algebraic inversion of Eqs. (1)–(6) *as printed* ($10 T_g^2 + 15 T_m^2$ vs. printed $39 T_m^2 - 14 T_g^2$, consistency invariant Eq. (7), closed-form difference formula, field-shift condition number `10.5684`, and common-off-diagonal-element check).

3. **Supporting background (`proof.md` Theorems 3–4 and toy-archive replay).**
   - **12,288-row toy-archive replay (`archive/solve.py`, `archive/results_0..5.json.gz`):** Full Slurm CPU replay reproduces **12,288 / 12,288** rows bit-identically (`max_det_rel_err = 0.00e+00`, `max_rng_replay_rel = 0.00e+00`). Exact $\operatorname{Gamma}(512, 1/512) \stackrel{d}{=} \chi^2_{1024}/1024$ quantiles quantify the archived $n=4096$ Monte Carlo noise (up to **`0.804%`** on the 97.5% quantile; `12,288/12,288` coverage). Documents 8 deficiencies in the synthetic toy model (incoherent rate sum, missing $(1-2b^2)^2$, missing $\omega_{if}^3$, bare detuning, unphysical `dipole_ratio` $\in \{10^4, 10^5, 10^6\}$ vs. physical $3{,}788.5$, nonrelativistic $1/8 = 0.125$ contact factor, missing branching sum / $1_{\mathrm{up}}$ quenching / Lorentz dilation $\gamma$, and uncensored MC quantiles).
   - **Theorem 3 (lifetime-statistics background):** Exact $\chi^2_{2N}/(2N)$ quantiles, UMVUE rate estimator $\frac{N-1}{N\hat{\tau}_N}$, type-I right-censored Fisher CRLB $\mathcal{I} = (1-e^{-T/\tau})/\tau^2$, and optimal window root $e^x = 1 + x + c$. Recomputed with the **total** $1_{\mathrm{up}}$ exponential decay rate $\Gamma_{1\mathrm{up}} = 1/\tau_{1\mathrm{up}}$, the idealized fixed-nuisance, median-outcome ($\sim 50\%$ power) point-hypothesis counts are `73,208` for $^{229}\mathrm{Th}^{89+}$, `1,950` for $^{229}\mathrm{Th}^{87+}$, and `24` for $^{229}\mathrm{Th}^{85+}$ (for total $\Gamma_{2\mathrm{up}}$: `1,783,998` / `35,768` / `386`). These are **not** claimed to distinguish the interference sign experimentally, because $B(M1)$ and atomic uncertainties are not propagated (the sign-sensitive rates scale linearly with $B(M1)$, so a `1.43%` / `7.50%` shift in $B(M1)$ reproduces the entire $\tau_{1\mathrm{up}}$ sign flip in $89^+$ / $87^+$, and `0.22%` / `1.58%` in $\tau_{2\mathrm{up}}$).
   - **Theorem 4 (truncation bounds and point-nucleus sensitivity estimate):** Global non-asymptotic bounds $0 \le |b_0| - |b| \le \frac{3}{2}|b_0|^3$ and $0 \le b_0^2 - \Delta E_{\mathrm{NHM}}/|\Delta_{\mathrm{eff}}| \le b_0^4$ (certified at 80 dps in Arb), plus a preliminary point-nucleus estimate of the $\alpha$ and $m_e/m_p$ sensitivity of $\Delta E_{\mathrm{NHM}}$ ($K_\alpha^{\mathrm{HFS}}(1s) = 5.00956$, $K_\alpha^{\mathrm{NHM}}(1s, \text{fixed } d) = -5989.98$, $K_\mu^{\mathrm{NHM}} = 2$, neglecting finite-size/BW/QED shifts and $\alpha$-variation of $B(M1)$).

---

## Repaired Solver Predictions ($B(M1) = 0.022\text{ W.u.}$, $E_m = 8.3057\text{ eV}$, physical $b\,d < 0$)

| Ion | $\tau_{2\mathrm{up}}$ (rest) | $\tau_{1\mathrm{up}}$ (rest) | $\tau_{2\mathrm{up}}$ ESR ($\gamma = 1.5$) | $\tau_{2\mathrm{up}}$ HESR ($\gamma = 6$) | $\tau_{2\mathrm{up}}$ SPS ($\gamma = 35$) | $\tau_{2\mathrm{up}}$ LHC ($\gamma = 2950$) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Bare $^{229}\mathrm{Th}^{90+}$ | $2519.8\text{ s}$ | $2519.8\text{ s}$ | $3779.7\text{ s}$ | $15118.8\text{ s}$ | $88193.1\text{ s}$ | $7.433 \times 10^6\text{ s}$ |
| H-like $^{229}\mathrm{Th}^{89+}$ | $0.01220\text{ s}$ | $0.01773\text{ s}$ | $0.01831\text{ s}$ | $0.07322\text{ s}$ | $0.4271\text{ s}$ | $36.00\text{ s}$ |
| Li-like $^{229}\mathrm{Th}^{87+}$ | $0.32397\text{ s}$ | $0.71969\text{ s}$ | $0.48595\text{ s}$ | $1.9438\text{ s}$ | $11.34\text{ s}$ | $955.7\text{ s}$ |
| B-like $^{229}\mathrm{Th}^{85+}$ | $31.81\text{ s}$ | $54.01\text{ s}$ | $47.71\text{ s}$ | $190.8\text{ s}$ | $1113.2\text{ s}$ | $93827\text{ s}$ |

---

## Original Archive Compute Parameters

The original scheduler script and empty `.out`/`.err` logs are omitted from `archive/` to avoid publishing cluster account or path metadata. The archived 6-shard dataset was generated with: `array_tasks = 0-5`, `cores_per_task = 128`, `walltime_limit = 01:00:00`, `Python 3.13-26.11.0`, `2,048` rows/shard (`12,288` total), `512` decays/draw, `4,096` MC draws/row. Lossless `gzip -9 -n` shards and SHA-256 checksums are verified in `data/archive_manifest.json`.

---

## Reproducibility

Requires Python 3.13+ with `numpy`, `scipy`, `sympy`, `mpmath`, and `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py --tamper
```

Expected output matches `check_output.txt` byte-for-byte, ending with the canonical `SUMMARY_JSON:` line matching `summary.json` followed by all 14 `TAMPER_CAUGHT` lines and `TAMPER_TESTS_REJECTED=14/14`.

Run the repaired physics solver directly:

```bash
python3 -B solve_fixed.py --ion 229Th89+ --b-wu 0.022 --delta-e-nuc 8.3057 --gamma 1.5
```

---

## Repository Layout

- `README.md` — overview, headline findings, predictions, and reproduction commands.
- `proof.md` — rigorous proofs of Theorems 1–4, primary-source audit tables, and limitations.
- `log.md` — chronological research, compute, and verification log.
- `solve_fixed.py` — repaired coherent NHM solver, exact $20\times 20$ builder, 6-line inversion, and exact/censored statistics.
- `verify.py`, `verify.sh` — self-contained 7-gate verifier + 14-vector `--tamper` suite (manifest, archive replay, SymPy, 20×20 diag, 80-dps Arb/mpmath, adversarial mutation checks).
- `manifest.json` — SHA-256 inventory of repository files.
- `summary.json`, `check_output.txt` — canonical machine-readable summary and verbatim verification log.
- `data/` — `archive_manifest.json`, `slurm_replay_summary.json`, `th229_nhm_tables.json`, `arb_certificates.json`.
- `archive/` — verbatim `problem.json`, `README.md`, `solve.py`, and lossless `results_0..5.json.gz`.
- `trace/events.jsonl` — real redacted session milestones.

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
