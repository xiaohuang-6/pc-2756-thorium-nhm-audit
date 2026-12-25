# PC-2756 — Nuclear Hyperfine Mixing Audit, Exact Theorems, and Repaired Solver

**Problem:** [PC-2756 · Experimental observation and lifetime reduction of nuclear hyperfine mixing in highly charged thorium-229 ions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-002756)

**Status:** **Partial result** (theoretical, algebraic, statistical, and archive-audit package). This repository does **not** report an experimental observation of nuclear hyperfine mixing (NHM) in H-like $^{229}\mathrm{Th}^{89+}$ or Li-like $^{229}\mathrm{Th}^{87+}$; the experimental problem remains open (`arXiv:2608.08133`, End Matter; `arXiv:2606.15180`, p. 3).

---

## Headline Results

1. **Complete 12,288-row archive audit (`archive/solve.py`, `archive/results_0..5.json.gz`).**
   - Full Slurm CPU replay reproduces **12,288 / 12,288** rows bit-identically (`max_det_rel_err = 0.00e+00`, `max_rng_replay_rel = 0.00e+00`).
   - Exact closed-form $\operatorname{Gamma}(512, 1/512) \stackrel{d}{=} \chi^2_{1024}/1024$ quantiles quantify the archived $n=4096$ Monte Carlo noise (up to **`0.804%`** relative error on the 97.5% quantile; `12,288/12,288` coverage of true $\tau$ inside the simulated 95% interval).
   - Identifies **8 concrete physical/statistical deficiencies** in the archived toy model: (i) incoherent rate sum $1 - b^2 + b^2 r^2$ instead of coherent 5-channel $M1$ interference; (ii) missing $(1-2b^2)^2$ factor on $2_{\mathrm{up}} \to 2_{\mathrm{low}}$; (iii) missing $\omega_{if}^3$ phase-space weighting; (iv) bare detuning instead of HFS-shifted $\Delta_{\mathrm{eff}} = E_m + V_{22} - V_{11}$; (v) arbitrary `dipole_ratio` $\in \{10^4, 10^5, 10^6\}$ (vs. physical $g_e \mu_B / (d \mu_N) = 3{,}788.5$ for $^{229}\mathrm{Th}^{89+}$ at $B(M1) = 0.022\text{ W.u.}$), causing unphysical lifetimes down to $6.8\,\mu\mathrm{s}$; (vi) nonrelativistic $1/8 = 0.125$ contact factor instead of Dirac–Coulomb $0.174322$ (screened $\eta_{21}^{(2s/1s)} = 0.1652(3)$); (vii) missing $2_{\mathrm{up}}$ branching sum, indirect $1_{\mathrm{up}}$ quenching, and relativistic Lorentz dilation $\gamma$; (viii) missing finite-window censoring and Monte Carlo quantile noise.

2. **Four proved & 80-dps Arb/mpmath-certified theorems (`proof.md`).**
   - **Theorem 1:** Exact $20\times 20$ block diagonalization, coherent 5-channel $M1$ rates (verifying `arXiv:2109.01642` Eqs. (9)–(13) & Eq. (15) $g$ factor), phase-invariant interference sign ($b\,d < 0$), exact nuclear/electronic radiative sum rules (`nuc_res = 1.58e-81`, `el_res = 0.0`), $B(M1)$-independent $2_{\mathrm{up}}\to 3_{\mathrm{low}}$ dark-channel node $g_e^*$, and monotonic Dirac–Coulomb enhancement of $2s/1s$ (`0.174322`) and $2p_{1/2}/1s$ (`0.052971`).
   - **Theorem 2:** Exact algebraic inversion and differential-BW correction for the 6-line two-ion system of `arXiv:2606.15180` (consistency invariant Eq. (7), exact numerator $10 T_g^2 + 15 T_m^2$ vs. printed $39 T_m^2 - 14 T_g^2$, closed-form bias formula, field-shift condition number `10.5684`).
   - **Theorem 3:** Exact $\chi^2_{2N}/(2N)$ lifetime quantiles, UMVUE rate estimator $\frac{N-1}{N\hat{\tau}_N}$, type-I right-censored Fisher CRLB $\mathcal{I} = (1-e^{-T/\tau})/\tau^2$, unique optimal window root $e^x = 1 + x + c$, and exact $3\sigma$ sign-test sample sizes ($N_{3\sigma} = 23$ for $^{229}\mathrm{Th}^{85+}$, $1{,}751$ for $^{229}\mathrm{Th}^{87+}$, $46{,}641$ for $^{229}\mathrm{Th}^{89+}$).
   - **Theorem 4:** Global non-asymptotic bounds $0 \le |b_0| - |b| \le \frac{3}{2}|b_0|^3$ and $0 \le b_0^2 - \Delta E_{\mathrm{NHM}}/|\Delta_{\mathrm{eff}}| \le b_0^4$ (certified at 80 dps in Arb), plus the first analytic point-nucleus sensitivity estimate for $\Delta E_{\mathrm{NHM}}$ ($K_\alpha^{\mathrm{HFS}}(1s) = 5.00956$, $K_\alpha^{\mathrm{NHM}}(1s, \text{fixed } d) = -5989.98$, $K_\mu^{\mathrm{NHM}} = 2$), addressing `arXiv:2608.08133` p. 3.

3. **Concrete, reproducible primary-source discrepancies uncovered.**
   - **Shabaev et al. (2022) `arXiv:2109.01642` SM Table IV (all 75 rates):** matches the flipped relative sign $b\,d > 0$ to $\le 0.578\%$, differing from the physical sign $b\,d < 0$ by up to **`101.94%`** (factor of $2.02\times$ in $^{229}\mathrm{Th}^{85+}$; $\tau_{1\mathrm{up}} = 54.01\text{ s}$ physical vs. $107.88\text{ s}$ flipped at $B(M1) = 0.022\text{ W.u.}$).
   - **Zheng et al. (2026) `arXiv:2606.15180`:** (a) Eqs. (13)–(14) print $39 T_m^2 - 14 T_g^2$ instead of $10 T_g^2 + 15 T_m^2$ (matching Eqs. (S48)–(S50) to 5 digits and Table I $\omega_{\alpha 3} = 2{,}056{,}180$), causing a **`+35.92 GHz` bias in $\omega_n$**, a $2.60\times$ error in $\partial\omega_n/\partial\varepsilon_{g,1s}$ (`-5229.0` vs. `-2011.2`), and $\Delta\omega_n = 1550.5 \to 1574.3\text{ GHz}$ (`226.0 -> 200.9 GHz` fully correlated); (b) Table S1 line typo `8,226(5)` vs. `8,266(5) GHz` actually used in the rate calculation (`1.440e-3` vs. `1.461e-3 s^-1`, $1.46\%$); (c) Table S1 intermanifold $\lvert M_{i\to f}\rvert$ omit the BW correction (~`10%–12%` rate overestimate); (d) Eq. (S31) flips the $2_m \to 2_g$ interference term sign (`71.545` destructive vs. `72.030 mu_N` constructive with $T_{2s}^{(0)}$).
   - **Brandau et al. (2026) `arXiv:2608.08133`:** p. 3 quotes a $\Delta E_{\mathrm{NHM}}$ reduction factor of `~3900` from $^{229}\mathrm{Th}^{89+}$ to $^{229}\mathrm{Th}^{87+}$, whereas the exact ratio is **`36.14`** ($\approx (\eta_{21}^{(2s/1s)})^{-2} = 36.64$, a `107.9x` discrepancy).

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
```

Expected output matches `check_output.txt` byte-for-byte, ending with the canonical `SUMMARY_JSON:` line matching `summary.json`.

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
- `verify.py`, `verify.sh` — self-contained 7-gate verifier (manifest, archive replay, SymPy, 20×20 diag, 80-dps Arb/mpmath).
- `manifest.json` — SHA-256 inventory of repository files.
- `summary.json`, `check_output.txt` — canonical machine-readable summary and verbatim verification log.
- `data/` — `archive_manifest.json`, `slurm_replay_summary.json`, `th229_nhm_tables.json`, `arb_certificates.json`.
- `archive/` — verbatim `problem.json`, `README.md`, `solve.py`, and lossless `results_0..5.json.gz`.
- `trace/events.jsonl` — real redacted session milestones.

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
