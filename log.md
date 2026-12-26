# Research and Verification Log — PC-2756

Chronological record of real investigation, compute, audit, and verification milestones (cluster paths and account identifiers redacted).

1. **Duplicate & archive intake (2026-12-25).**
   - Checked `OpenRSI-Foundation/physics-commons` (`--state all`) and `commons_contributions.json`: confirmed zero prior `xiaohuang-6` or third-party submissions for `PC-2756`.
   - Inspected archived `problem.json`, `README.md`, `solve.py`, and all 6 JSON shards (`results_0..5.json`, `2,048` rows each = `12,288` total rows). Confirmed archive text files are clean of scheduler/path identifiers.
   - Copied `problem.json`, `README.md`, `solve.py` and created lossless `gzip -9 -n` copies of `results_0..5.json` with SHA-256 round-trip checks recorded in `data/archive_manifest.json` (submission script and empty logs omitted).

2. **Primary-source LaTeX inspection (2026-12-25).**
   - Downloaded and inspected full arXiv LaTeX sources for all three cited sources on the PC-2756 card:
     - `arXiv:2208.05042` (Jin et al., *Phys. Rev. Research* **5**, 023134 (2023));
     - `arXiv:2608.08133` (Brandau et al., 2026);
     - `arXiv:2606.15180` (Zheng et al., 2026, main + Supplemental Material).
   - Also downloaded and inspected `arXiv:2109.01642` (Shabaev et al., *Phys. Rev. Lett.* **128**, 043001 (2022), main + Supplemental Material), plus abstracts of `arXiv:2406.18719` (Zhang et al., 2024) and `arXiv:1606.07105` (Tkalya & Nikolaev, 2016).

3. **Symbolic, matrix, and primary-source forensic audits (2026-12-25).**
   - Proved Shabaev et al. (2022) Eqs. (9)–(13) and Eq. (15) $g$ factor from Edmonds Eqs. (7.1.6)–(7.1.8) and cross-checked with an independent $20 \times 20$ uncoupled-basis diagonalization (invariant under $d \to -d$). Uncovered that all 75 tabulated rates in `arXiv:2109.01642` SM Table IV match the flipped sign $b\,d > 0$ ($\le 0.578\%$) rather than physical $b\,d < 0$ (up to `101.94%` difference in $^{229}\mathrm{Th}^{85+}$).
   - Audited `arXiv:2606.15180` Eqs. (1)–(14), (S31)–(S35), (S46)–(S50), and Tables I, S1, S2, S4. Discovered four concrete discrepancies: (a) `39 T_m^2 - 14 T_g^2` vs exact `10 T_g^2 + 15 T_m^2` in $R_1, R_2$ (`+35.92 GHz` bias in $\omega_n$, `2.60x` error in $\partial\omega_n/\partial\varepsilon_{g,1s}$, `1550.5 -> 1574.3 GHz` in $\Delta\omega_n$); (b) Table S1 `8,226(5)` vs `8,266(5) GHz` typo actually used in computing `1.440e-3 s^-1`; (c) Table S1 intermanifold $\lvert M_{i\to f}\rvert$ computed with uncorrected $T_{2s(3s)}^{(0)}$; (d) Eq. (S31) sign flip on the $2_m \to 2_g$ interference term.
   - Audited `arXiv:2608.08133` p. 3: exact $\Delta E_{\mathrm{NHM}}$ ratio $89^+/87^+$ is `36.14` ($\approx \eta_{21}^{-2} = 36.64$), vs quoted `~3900` (`107.9x` discrepancy). Computed point-nucleus $K_\alpha^{\mathrm{HFS}}$ and $K_\alpha^{\mathrm{NHM}}$ (fixed $d$).

4. **Slurm CPU full replay, strong-mixing sweep, and 80-dps Arb certifications (2026-12-25).**
   - First Slurm CPU run (job `63909701`, 13.57 s, 4 CPU cores, single-threaded BLAS) caught two discrepancies in the draft certificate script: a manual typo in the nuclear sum-rule RHS (`-8/45` instead of `-2/5`, residual `1/1800 = 0.000555556`) and a state-dependent-BW mismatch (`6.80e-6`) in the single-$C_{\mathrm{pos}}$ `g`-factor sign check.
   - Corrected both and re-ran on a Slurm CPU node (job `63909723`, 13.85 s, 4 CPU cores, single-threaded BLAS):
     - Replayed **12,288 / 12,288** archived rows bit-identically (`max_det_rel_err = 0.0`, `max_rng_replay_rel = 0.0`).
     - Verified $20 \times 20$ diagonalization vs Theorem 1 across 200 strong-mixing parameter sets (`max_abs_b = 0.697`): `max_energy_rel_err = 1.11e-14`, `max_rate_rel_err = 6.54e-11`, `max_g_abs_err = 3.11e-15`, `g_sign_err = 3.33e-16`, `max_phase_flip_rel_diff = 0.0`.
     - Validated exact uncensored Gamma quantiles, UMVUE rate bias, type-I right-censored Fisher CRLB, optimal window roots, and exact $3\sigma$ sign-test sample sizes (`23`, `1,751`, `46,641`).
     - Built 80-dps `python-flint` Arb and `mpmath` certificates (`nuc_res = 1.58133e-81`, `el_res = 0.0`, `thm4_bound_holds = true`).

5. **Packaging and verification gates (2026-12-25).**
   - Assembled `solve_fixed.py`, `verify.py`, `verify.sh`, `summary.json`, `manifest.json`, `trace/events.jsonl`, `check_output.txt`.
   - Verified `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` x2 byte-identical, tamper suite (`12/12` caught — run externally during initial packaging and omitted from `verify.py`; reconciled in revision 1 below), `PYC_COUNT=0`, `LEAK_HITS=0` (plain + decompressed `.gz`), balanced dollar delimiters in all Markdown files, noreply commit, GitHub push, HTTP 200 check on raw `manifest.json`, and fresh clean-clone `verify.sh` replay.

6. **Revision 1 addressing reviewer feedback on `#8147` (2026-12-26).**
   - Recast `README.md`, `proof.md`, and the issue body around the reproducible corrections to published values (`arXiv:2109.01642` SM Table IV, explicitly stating target-ion effects: up to `1.69%` branch / `1.27%` $\tau_{1\mathrm{up}}$ for $^{229}\mathrm{Th}^{89+}$ and `7.62%` branch / `7.32%` $\tau_{1\mathrm{up}}$ for $^{229}\mathrm{Th}^{87+}$, with the `~2x` flip occurring in non-target $^{229}\mathrm{Th}^{85+}$; `arXiv:2606.15180`; and `arXiv:2608.08133`). Framed Theorem 1 as an independent check of Shabaev et al. Eqs. (9)–(13) and (15), and Theorems 3–4 and the toy-archive replay as supporting background (removing "first analytic" and "answering the open question" wording).
   - Withdrew the claim that Theorem 3's fixed-nuisance, median-outcome (~50% power) $N_{3\sigma}$ counts experimentally distinguish $b\,d < 0$ from $b\,d > 0$, quantifying the $B(M1)$ scaling ($\partial\ln w/\partial\ln B(M1) \approx 1.000$; equivalent $B(M1)$ shift `1.43%`/`7.50%` for $\tau_{1\mathrm{up}}$ and `0.22%`/`1.58%` for $\tau_{2\mathrm{up}}$ in $^{229}\mathrm{Th}^{89+,87+}$).
   - Resolved the earlier `14/14` vs. `12/12` tamper-claim mismatch by adding a self-contained 14-vector `--tamper` suite directly inside `verify.py`, executing it inside `verify.sh`, capturing all 14 `TAMPER_CAUGHT` lines and `TAMPER_TESTS_REJECTED=14/14` in `check_output.txt`, rebuilding `manifest.json`, and re-verifying on Slurm CPU (`verify.sh` x2 byte-identical).

7. **Revision 2 addressing reviewer feedback on `#8147` (2026-12-26).**
   - Recomputed Shabaev et al. SM Table IV sign impact strictly as **flipped vs. physical calculation** (`|rates_flip - rates_phys| / rates_phys`) in `data/th229_nhm_tables.json`, separating it from 3-digit printing rounding: `89+` gives `1.40%` ($2_{\mathrm{up}}\to 3_{\mathrm{low}}$), `1.38%` ($1_{\mathrm{up}}\to 2_{\mathrm{low}}$), `0.28%` ($2_{\mathrm{up}}\to 2_{\mathrm{low}}$), and `<= 0.0070%` ($1_{\mathrm{up}}\to 2_{\mathrm{up}}$, $3_{\mathrm{low}}\to 2_{\mathrm{low}}$); `87+` gives `7.50%`, `6.98%`, `1.44%`, and `<= 0.0010%`; non-target `85+` gives `102.19%`, `50.56%`, `13.01%`, and `<= 0.0011%`.
   - Recast the Zheng et al. (`arXiv:2606.15180`) Finding 2a strictly as an internal algebraic inconsistency between printed Eqs. (13)–(14) (`39 T_m^2 - 14 T_g^2`) and printed Eqs. (1)–(6) (`10 T_g^2 + 15 T_m^2`, difference `35.9162 GHz` in $\omega_n$), without calling `35.9 GHz` a bias in $\omega_n$ or `10 T_g^2 + 15 T_m^2` correct; verified explicitly that with one common off-diagonal element $T_{21,ns}$ in all six $F=2$ second-order shifts, `10 T_g^2 + 15 T_m^2` is still offset by `+21.89` to `+22.45 GHz` (`+22.17 GHz` for $\sqrt{T_g T_m}$, `+24.66 GHz` for $T^{(0)}$) and `39 T_m^2 - 14 T_g^2` by `+56.91` to `+58.36 GHz`.
   - Recomputed Theorem 3 idealized fixed-nuisance, ~50%-power reference counts strictly with the **total** `1up` exponential decay rate $\Gamma_{1\mathrm{up}} = 1/\tau_{1\mathrm{up}}$ (`73,208` for `89+`, `1,950` for `87+`, `24` for `85+`; asymptotic `72,937`, `1,906`, `19`; total `2up`: `1,783,998`, `35,768`, `386`), removing the earlier partial-rate (`1up->2low`) counts from `proof.md`, `README.md`, `verify.py`, `summary.json`, and the issue body. Rebuilt `manifest.json` and re-verified double `verify.sh` on Slurm CPU + fresh remote clone.
