# Proofs, Certified Bounds, and Primary-Source Audit for PC-2756

**Problem:** PC-002756 — *Experimental observation and lifetime reduction of nuclear hyperfine mixing in highly charged thorium-229 ions*.

> **Scope and honesty boundary.** This document is a **partial result**. It does **not** report an experimental observation of nuclear hyperfine mixing (NHM) in hydrogen-like $^{229}\mathrm{Th}^{89+}$ or lithium-like $^{229}\mathrm{Th}^{87+}$ in a storage ring, ion trap, or electron-beam ion trap; the full experimental problem remains open (`arXiv:2608.08133`, End Matter; `arXiv:2606.15180`, p. 3). The claimed result centers on reproducible corrections to published values in `arXiv:2109.01642`, `arXiv:2606.15180`, and `arXiv:2608.08133`, using Theorem 1 as an independent check of Shabaev et al. Eqs. (9)–(13) and (15) and Theorem 2 as an exact inversion audit of Zheng et al. Eqs. (1)–(14). Theorems 3 and 4 and the 12,288-row toy-archive replay are provided as supporting background only. All calculations use the cited primary-source atomic/nuclear inputs (`arXiv:2109.01642`, `arXiv:2208.05042`, `arXiv:2606.15180`, `arXiv:2608.08133`) rather than new *ab initio* many-body QED or microscopic nuclear-structure calculations.

---

## Preliminaries and Notation

We consider a single $^{229}\mathrm{Th}^{q+}$ ion with nuclear ground state $g$ ($I_g^{\pi} = 5/2^+$), low-lying isomeric state $m$ ($I_m^{\pi} = 3/2^+$ at bare energy $\Delta E_{\mathrm{nuc}} \approx 8.3\text{ eV}$), and a single unpaired valence electron of angular momentum $J = 1/2$ (realized in H-like $^{229}\mathrm{Th}^{89+}$ [$1s_{1/2}$], Li-like $^{229}\mathrm{Th}^{87+}$ [$2s_{1/2}$], B-like $^{229}\mathrm{Th}^{85+}$ [$2p_{1/2}$], and Na-like $^{229}\mathrm{Th}^{79+}$ [$3s_{1/2}$]).

Coupling $I$ and $J = 1/2$ into total angular momentum $F$ produces the 20-dimensional manifold
$$
\mathcal{H}_{20} = \mathcal{H}_{g, F=2}^{(5)} \oplus \mathcal{H}_{g, F=3}^{(7)} \oplus \mathcal{H}_{m, F=2}^{(5)} \oplus \mathcal{H}_{m, F=1}^{(3)}.
$$
In relativistic units ($\hbar = c = 1$, $\alpha = e^2/(4\pi)$, $e < 0$), $\mu_B = |e|/(2 m_e)$, $\mu_N = |e|/(2 m_p)$, and $m_e/m_p = \mu_N/\mu_B \approx 5.44617 \times 10^{-4}$. For a $^{229}\mathrm{Th}$ ion with $\mu_g = g_I^{(1)} \mu_N I_g > 0$ and $\mu_m = g_I^{(2)} \mu_N I_m < 0$, the magnetic hyperfine interaction and radiative $M1$ operator are
$$
H_{\mathrm{HFI}} = C_{\mathrm{pos}}\,\boldsymbol{\mu}^{(n)} \cdot \mathbf{J}, \qquad \boldsymbol{\mu}^{\mathrm{rad}} = -g_e \mu_B \mathbf{J} + \boldsymbol{\mu}^{(n)},
$$
where $g_e > 0$ is the bound-electron $g$ factor and $C_{\mathrm{pos}} > 0$ is fixed unambiguously by the ground-state hyperfine ordering $E(g, F=2) < E(g, F=3)$ (equivalently $V_{11}/\mu_g < 0$ and $\Delta E_{F=3} > 0$, verified for $1s_{1/2}$, $2s_{1/2}$, and $2p_{1/2}$ in `arXiv:2109.01642` SM Table I). In the long-wavelength regime ($\omega R_{\mathrm{nuc}}/c \sim 3 \times 10^{-7} \ll 1$), $\boldsymbol{\mu}^{(n)}$ enters both $H_{\mathrm{HFI}}$ and $\boldsymbol{\mu}^{\mathrm{rad}}$ with the same sign (up to the few-percent Bohr–Weisskopf finite-magnetization correction).

The nuclear $M1$ reduced transition moment $d \equiv \langle 3/2^+ \| \boldsymbol{\mu}^{(n)} \| 5/2^+ \rangle / \mu_N$ relates to the reduced transition probability in Weisskopf units via $B_{\mathrm{W.u.}} = d^2 / 30$, and the bare-nucleus radiative decay rate is
$$
w_0 = \frac{\alpha \Delta E_{\mathrm{nuc}}^3}{12 m_p^2}\,d^2.
$$

---

## Theorem 1 (Independent Verification of Shabaev et al. Eqs. (9)–(13) and (15): $J=1/2$ NHM Diagonalization, Interference Sign, Sum Rules, and Dirac Enhancement)

**Statement.** For the coupled Hamiltonian $H = H_n + H_{\mathrm{HFI}}$ and radiative operator $\boldsymbol{\mu}^{\mathrm{rad}}$ on $\mathcal{H}_{20}$ (allowing state-dependent Bohr–Weisskopf-renormalized matrix elements $V_{11}, V_{22}, V_{21}$ with $\operatorname{sgn}(V_{21}/d) = -1$ when $\langle 3/2^+ \| \boldsymbol{\mu}^{(n)} \| 5/2^+ \rangle = -d\,\mu_N$):

1. **Exact block diagonalization and mixing.** Rotational invariance decomposes $H$ into unperturbed sectors $F=3$ ($E_{3,\mathrm{low}} = -\frac{5}{7} V_{11}$), $F=1$ ($E_{1,\mathrm{up}} = \Delta E_{\mathrm{nuc}} - \frac{5}{3} V_{22}$), and five identical $2 \times 2$ blocks for $F=2$, $M_F \in \{-2,-1,0,1,2\}$, with unmixed energies $E_1 = V_{11}$, $E_2 = \Delta E_{\mathrm{nuc}} + V_{22}$, effective detuning $\Delta_{\mathrm{eff}} = E_2 - E_1$, and off-diagonal element $V_{21}$. Writing
   $$
   \overline{\lvert 5/2^+, 2\rangle} = \sqrt{1-b^2}\,\lvert 5/2^+, 2\rangle - b\,\lvert 3/2^+, 2\rangle, \qquad
   \overline{\lvert 3/2^+, 2\rangle} = \sqrt{1-b^2}\,\lvert 3/2^+, 2\rangle + b\,\lvert 5/2^+, 2\rangle,
   $$
   with $G = \sqrt{\Delta_{\mathrm{eff}}^2 + 4 V_{21}^2}$, the exact cancellation-free mixing weight, level repulsion, and eigenvalues are
   $$
   b^2 = \frac{2 V_{21}^2}{G\,(G + |\Delta_{\mathrm{eff}}|)}, \qquad
   \Delta E_{\mathrm{NHM}} = \frac{2 V_{21}^2}{G + |\Delta_{\mathrm{eff}}|}, \qquad
   \overline{E}_{1,2} = \frac{E_1 + E_2}{2} \mp \frac{G}{2},
   $$
   with $\operatorname{sgn}(b) = \operatorname{sgn}(V_{21}/\Delta_{\mathrm{eff}})$ (for $\Delta_{\mathrm{eff}} > 0$). Under the convention $\langle 3/2^+ \| \boldsymbol{\mu}^{(n)} \| 5/2^+ \rangle = -d\,\mu_N$ (which matches `arXiv:2109.01642` SM Table I $V_{21}/d < 0$ and Table II $b < 0$), we have $b\,d < 0$.

2. **Exact coherent five-channel $M1$ rates and phase-invariant interference signs.** All five downward $M1$ rates satisfy `arXiv:2109.01642` Eqs. (9)–(13) identically (confirming the $7/9$ coefficient in $2_{\mathrm{up}} \to 3_{\mathrm{low}}$ against Karpeshin et al. 1998's $7/6$):
   $$
   \begin{aligned}
   w_{2\mathrm{up}\to 2\mathrm{low}} &= \frac{\omega_{22}^3}{4\pi}\frac{25}{18}\!\left[b\sqrt{1-b^2}\!\left(g_e\mu_B + \tfrac{14}{5}g_I^{(1)}\mu_N - \tfrac{9}{5}g_I^{(2)}\mu_N\right) - (1-2b^2)\frac{\sqrt{2}}{5\sqrt{5}}d\mu_N\right]^2,\\
   w_{3\mathrm{low}\to 2\mathrm{low}} &= \frac{\omega_{32}^3}{4\pi}\frac{5}{9}\!\left[\sqrt{1-b^2}\,(g_e\mu_B + g_I^{(1)}\mu_N) - b\sqrt{\tfrac{2}{5}}\,d\mu_N\right]^2,\\
   w_{1\mathrm{up}\to 2\mathrm{up}} &= \frac{\omega_{12u}^3}{4\pi}\frac{5}{6}\!\left[\sqrt{1-b^2}\,(g_e\mu_B + g_I^{(2)}\mu_N) + b\sqrt{\tfrac{2}{5}}\,d\mu_N\right]^2,\\
   w_{2\mathrm{up}\to 3\mathrm{low}} &= \frac{\omega_{23}^3}{4\pi}\frac{7}{9}\!\left[b\,(g_e\mu_B + g_I^{(1)}\mu_N) + \sqrt{1-b^2}\sqrt{\tfrac{2}{5}}\,d\mu_N\right]^2,\\
   w_{1\mathrm{up}\to 2\mathrm{low}} &= \frac{\omega_{12l}^3}{4\pi}\frac{5}{6}\!\left[b\,(g_e\mu_B + g_I^{(2)}\mu_N) - \sqrt{1-b^2}\sqrt{\tfrac{2}{5}}\,d\mu_N\right]^2.
   \end{aligned}
   $$
   The relative interference signs between the electronic ($g_e \mu_B$) and nuclear ($d \mu_N$) amplitudes are **strictly invariant** under arbitrary phase flips $\lvert 3/2^+\rangle \to -\lvert 3/2^+\rangle$ and $\lvert 5/2^+\rangle \to -\lvert 5/2^+\rangle$. Because $C_{\mathrm{pos}} > 0$ and $g_e > 0$ imply $b\,d < 0$ (in the convention above), the physical interference is uniquely:
   - **constructive** ($+$) for $2_{\mathrm{up}} \to 2_{\mathrm{low}}$, $3_{\mathrm{low}} \to 2_{\mathrm{low}}$, and $1_{\mathrm{up}} \to 2_{\mathrm{low}}$;
   - **destructive** ($-$) for $2_{\mathrm{up}} \to 3_{\mathrm{low}}$ and $1_{\mathrm{up}} \to 2_{\mathrm{up}}$.

   The ground-state $F=2$ $g$ factor obeys `arXiv:2109.01642` Eq. (15) identically:
   $$
   g = \left[\tfrac{5}{12} g_e + \tfrac{m_e}{m_p}\!\left(\tfrac{7}{6} g_I^{(1)} - \tfrac{3}{4} g_I^{(2)}\right)\right] b^2 - \frac{1}{3\sqrt{10}}\frac{m_e}{m_p}\,d\,b\sqrt{1-b^2} - \tfrac{1}{6} g_e - \tfrac{7}{6}\frac{m_e}{m_p} g_I^{(1)} + \delta g_{\mathrm{HFS}}.
   $$

3. **Exact radiative sum rules and dark-channel cancellation.** Separating the pure nuclear ($g_e = 0$) and pure electronic ($d = 0$, neglecting $O(m_e/m_p)$) reduced strengths summed over the ground-state hyperfine doublet $f \in \{2_{\mathrm{low}}, 3_{\mathrm{low}}\}$ yields the exact identities (in units of $\omega^3 \mu^2 / (4\pi)$):
   $$
   S_{2\mathrm{up}}^{\mathrm{nuc}}(b) = \frac{1}{3} - \frac{2}{5} b^2 + \frac{4}{45} b^4, \qquad
   S_{2\mathrm{up}}^{\mathrm{el}}(b) = \frac{13}{6} b^2 - \frac{25}{18} b^4,
   $$
   $$
   S_{1\mathrm{up}}^{\mathrm{nuc}}(b) = \frac{1}{3}(1 - b^2), \qquad
   S_{1\mathrm{up}}^{\mathrm{el}}(b) = \frac{5}{6} b^2.
   $$
   Thus at $b=0$ both excited hyperfine states reproduce the bare-nucleus strength $1/3$ (giving $w_0 = \alpha\omega^3 d^2/(12 m_p^2)$), while in the NHM-dominated, small-$|b|$, degenerate-$\omega$ limit, $\Gamma_{2\mathrm{up}} / \Gamma_{1\mathrm{up}} \to (13/6)/(5/6) = 13/5 = 2.6$. Moreover, the $2_{\mathrm{up}} \to 3_{\mathrm{low}}$ branch exhibits an **exact destructive zero** (neglecting $O(m_e/m_p) g_I^{(1)}$) at the critical electronic $g$ factor
   $$
   g_e^* = \frac{\sqrt{1-b^2}}{|b|}\sqrt{\frac{2}{5}}\frac{m_e}{m_p}|d| \simeq \sqrt{\frac{2}{5}}\frac{m_e}{m_p}\frac{|\Delta_{\mathrm{eff}}|}{|V_{21}/d|},
   $$
   which is **independent of $B(M1)$** to leading order. For $^{229}\mathrm{Th}^{89+,87+,85+}$, $g_e^* = 0.00580, 0.03473, 0.10208$ (so $g_e/g_e^* = 288.9, 55.3, 5.74$, respectively).

4. **Relativistic Dirac–Coulomb enhancement of the $2s/1s$ and $2p_{1/2}/1s$ contact ratios.** With the exact point-nucleus one-electron relativistic factor (`arXiv:2109.01642` SM Eq. (2)),
   $$
   A_{n\kappa}(\alpha Z) = \frac{n^3 (2l+1)\kappa\,[2\kappa(\gamma+n_r) - N]}{N^4 \gamma (4\gamma^2 - 1)}, \qquad
   \gamma = \sqrt{\kappa^2 - (\alpha Z)^2}, \qquad N = \sqrt{n_r^2 + 2 n_r \gamma + \kappa^2},
   $$
   the point-nucleus $2s/1s$ ratio $r_{2s/1s}(\alpha Z) = \frac{1}{8} A_{2,-1}(\alpha Z)/A_{1,-1}(\alpha Z)$ starts at the nonrelativistic value $1/8 = 0.125$ as $\alpha Z \to 0$ and rises strictly monotonically across $\alpha Z \in (0, 0.85)$ to $0.174322$ at $Z = 90$ ($+39.5\%$ above $1/8$; after $1/Z$ electron screening in Li-like $^{229}\mathrm{Th}^{87+}$, $\eta_{21}^{(2s/1s)} = 0.1652(3)$, $+32.2\%$ above $1/8$). Similarly, $r_{2p_{1/2}/1s}(\alpha Z) = \frac{1}{24} A_{2,+1}(\alpha Z)/A_{1,-1}(\alpha Z)$ rises from $0$ to $0.052971$ at $Z=90$ (screened $\eta_{21}^{(2p/1s)} = 0.0562(8)$), explaining the large NHM observed in B-like $^{229}\mathrm{Th}^{85+}$.

**Proof sketch and machine verification.** Apply Edmonds Eqs. (7.1.6)–(7.1.8) to the coupled basis $\lvert I, J, F, M_F\rangle$:
- For the scalar product $\boldsymbol{\mu}^{(n)} \cdot \mathbf{J}$: $\langle I', J, F | \boldsymbol{\mu}^{(n)}\cdot\mathbf{J} | I, J, F\rangle = (-1)^{I+J+F}\begin{Bmatrix}I & J & F\\ J & I' & 1\end{Bmatrix}\langle I'\|\boldsymbol{\mu}^{(n)}\|I\rangle \langle J\|\mathbf{J}\|J\rangle$. Setting $I=I'$ reproduces $\frac{1}{2}[F(F+1)-I(I+1)-J(J+1)]$, confirming $C_{\mathrm{pos}} > 0$ from $V_{11}/\mu_g < 0$. Setting $I'=3/2, I=5/2, F=2$ gives $\langle 3/2, 2 | \boldsymbol{\mu}^{(n)}\cdot\mathbf{J} | 5/2, 2\rangle = \frac{\sqrt{10}}{10}\langle 3/2\|\boldsymbol{\mu}^{(n)}\|5/2\rangle$, so $V_{21}/d < 0$ uniquely corresponds to $\langle 3/2\|\boldsymbol{\mu}^{(n)}\|5/2\rangle = -d\,\mu_N$ and $b\,d < 0$.
- For the reduced matrix elements of $\boldsymbol{\mu}^{(n)}$ and $\mathbf{J}$, apply Edmonds (7.1.7) and (7.1.8) with phases $(-1)^{I'+J+F+1}$ and $(-1)^{I+J+F'+1}$, respectively. Under $\lvert 3/2^+\rangle \to -\lvert 3/2^+\rangle$, both $d \to -d$ and $V_{21} \to -V_{21}$ (hence $b \to -b$), leaving $b\,d$ and every transition rate strictly invariant.
- Algebraic verification of all five $M1$ equations, the $g$-factor identity, and both sum rules is performed symbolically in `verify.py` (exact residual `0`), and cross-checked against direct $20 \times 20$ uncoupled-basis diagonalization across 200 strong-mixing parameter sets (`|b|` up to `0.697`): `max_energy_rel_err = 1.11e-14`, `max_rate_rel_err = 6.54e-11`, `max_g_abs_err = 3.11e-15`, `g_sign_err = 3.33e-16`, `max_phase_flip_rel_diff = 0.0`.
- At 80 dps in `python-flint` Arb (`data/arb_certificates.json`):
  - $A_{1s}(\alpha Z) = 2.6093997288267\ldots$ ($\pm 3.15 \times 10^{-80}$),
  - $A_{2s}(\alpha Z) = 3.6389960646712\ldots$ ($\pm 4.27 \times 10^{-82}$),
  - $A_{3s}(\alpha Z) = 3.6452383975866\ldots$ ($\pm 7.10 \times 10^{-81}$),
  - $A_{2p_{1/2}}(\alpha Z) = 3.3173223981984\ldots$ ($\pm 1.91 \times 10^{-80}$),
  - $r_{2s/1s} = 0.1743215127444\ldots$ ($\pm 2.52 \times 10^{-81}$), $r_{2p_{1/2}/1s} = 0.0529707139403\ldots$ ($\pm 4.91 \times 10^{-82}$), $r_{3s/1s} = 0.0517394203919\ldots$ ($\pm 1.40 \times 10^{-82}$).
  - Sum-rule residuals at 80 dps: `1.58e-81` (nuclear) and `0.0` (electronic).

**Consequence — Sign discrepancy in `arXiv:2109.01642` SM Table IV.** While the analytical formulas Eqs. (9)–(13), Eq. (15), Table I, and Table II of Shabaev et al. (2022) are verified exact under $b\,d < 0$, all **75** tabulated transition rates in SM Table IV match the **flipped sign** $b\,d > 0$ to within `0.578%` (3-significant-figure printing rounding). Comparing our two exact calculations (**flipped $b\,d > 0$ vs. physical $b\,d < 0$** in `data/th229_nhm_tables.json`, $\lvert w_{\mathrm{flip}} - w_{\mathrm{phys}}\rvert / w_{\mathrm{phys}}$, *not* physical vs. rounded printed values):
- **$^{229}\mathrm{Th}^{89+}$ (target ion):** **`1.40%`** on $2_{\mathrm{up}} \to 3_{\mathrm{low}}$ (`1.395%–1.401%`), **`1.38%`** on $1_{\mathrm{up}} \to 2_{\mathrm{low}}$ (`1.376%–1.382%`), **`0.28%`** on $2_{\mathrm{up}} \to 2_{\mathrm{low}}$ (`0.277%`), and at most **`0.0070%`** on $1_{\mathrm{up}} \to 2_{\mathrm{up}}$ and $3_{\mathrm{low}} \to 2_{\mathrm{low}}$ (`0.0007%–0.0070%`); total lifetimes shift by **`+1.27%`** ($\tau_{1\mathrm{up}}$) and **`-0.23%`** ($\tau_{2\mathrm{up}}$).
- **$^{229}\mathrm{Th}^{87+}$ (target ion):** **`7.50%`** on $2_{\mathrm{up}} \to 3_{\mathrm{low}}$ (`7.503%–7.504%`), **`6.98%`** on $1_{\mathrm{up}} \to 2_{\mathrm{low}}$ (`6.980%–6.981%`), **`1.44%`** on $2_{\mathrm{up}} \to 2_{\mathrm{low}}$ (`1.436%`), and at most **`0.0010%`** on $1_{\mathrm{up}} \to 2_{\mathrm{up}}$ and $3_{\mathrm{low}} \to 2_{\mathrm{low}}$ (`0.0001%–0.0010%`); total lifetimes shift by **`+7.32%`** ($\tau_{1\mathrm{up}}$) and **`-1.57%`** ($\tau_{2\mathrm{up}}$).
- **$^{229}\mathrm{Th}^{85+}$ (cross-check only — not asked about by PC-2756):** **`102.19%`** on $2_{\mathrm{up}} \to 3_{\mathrm{low}}$ (`102.193%–102.195%`), **`50.56%`** on $1_{\mathrm{up}} \to 2_{\mathrm{low}}$ (`50.555%–50.556%`), **`13.01%`** on $2_{\mathrm{up}} \to 2_{\mathrm{low}}$ (`13.007%`), and at most **`0.0011%`** on $1_{\mathrm{up}} \to 2_{\mathrm{up}}$ and $3_{\mathrm{low}} \to 2_{\mathrm{low}}$; total lifetimes shift by **`+100.98%`** ($\tau_{1\mathrm{up}}$: `54.01 s` physical vs. `107.88 s` flipped at $B(M1) = 0.022\text{ W.u.}$) and **`-14.48%`** ($\tau_{2\mathrm{up}}$).

(Separately, comparing SM Table IV directly against the flipped-sign calculation shows rounding residuals up to `0.317%` in `89+`, `0.578%` in `87+`, and `0.537%` in `85+`; the earlier `0.27%/0.09%` and `0.58%/0.11%` figures on $1_{\mathrm{up}}\to 2_{\mathrm{up}}$ and $3_{\mathrm{low}}\to 2_{\mathrm{low}}$ were dominated by 3-digit rounding, not the sign flip.)

---

## Theorem 2 (Printed-System Inversion, Internal-Inconsistency Audit, and Errata Check of `arXiv:2606.15180` and `arXiv:2608.08133`)

**Statement.** Consider the six-line two-ion ($^{229}\mathrm{Th}^{87+}$ [$2s_{1/2}$] and $^{229}\mathrm{Th}^{79+}$ [$3s_{1/2}$]) hyperfine system in `arXiv:2606.15180` Eqs. (1)–(6) for the five unknowns $(\mu_g, \mu_m, \omega_n, \delta\langle r^2\rangle_{gm}, T_{M1})$ with $T_{g,ns} \neq T_{g,3s}$, $T_{m,2s} \neq T_{m,3s}$, $F_{2s}^{\mathrm{ved}} \neq F_{3s}^{\mathrm{ved}}$:
$$
\begin{aligned}
\omega_{\alpha 1} &= \tfrac{2\sqrt{6}}{5}\mu_g T_{g,2s} + \tfrac{T_{M1}^2 T_{g,2s}^2}{15\omega_n}, &
\omega_{\beta 1}  &= \tfrac{2\sqrt{6}}{5}\mu_g T_{g,3s} + \tfrac{T_{M1}^2 T_{g,3s}^2}{15\omega_n},\\
\omega_{\alpha 2} &= -\tfrac{4\sqrt{6}}{9}\mu_m T_{m,2s} - \tfrac{T_{M1}^2 T_{m,2s}^2}{15\omega_n}, &
\omega_{\beta 2}  &= -\tfrac{4\sqrt{6}}{9}\mu_m T_{m,3s} - \tfrac{T_{M1}^2 T_{m,3s}^2}{15\omega_n},\\
\omega_{\alpha 3} &= \omega_n + F_{2s}^{\mathrm{ved}}\delta\langle r^2\rangle_{gm} - \tfrac{5\sqrt{6}}{18}\mu_m T_{m,2s} + \tfrac{7\sqrt{6}}{30}\mu_g T_{g,2s} + \tfrac{T_{M1}^2 T_{g,2s}^2}{15\omega_n},
\end{aligned}
$$
and $\omega_{\beta 3}$ obtained from $\omega_{\alpha 3}$ by $2s \to 3s$. Then:

1. **Consistency invariant.** The parameter-free constraint `arXiv:2606.15180` Eq. (7),
   $$
   \frac{\omega_{\alpha 2}}{T_{m,2s}} - \frac{\omega_{\beta 2}}{T_{m,3s}} = -\frac{T_{m,2s} - T_{m,3s}}{T_{g,2s} - T_{g,3s}}\!\left(\frac{\omega_{\alpha 1}}{T_{g,2s}} - \frac{\omega_{\beta 1}}{T_{g,3s}}\right),
   $$
   holds identically.

2. **Algebraic inversion of Eqs. (1)–(6) *as printed* and internal inconsistency with Eqs. (13)–(14).** Eliminating $\mu_g$ and $\mu_m$ in $\omega_{\alpha 3}$ and $\omega_{\beta 3}$ using $\frac{14}{24}\omega_{\alpha 1} + \frac{15}{24}\omega_{\alpha 2}$ yields
   $$
   \frac{14}{24}\omega_{\alpha 1} + \frac{15}{24}\omega_{\alpha 2} = \frac{7\sqrt{6}}{30}\mu_g T_{g,2s} - \frac{5\sqrt{6}}{18}\mu_m T_{m,2s} + \frac{14 T_{g,2s}^2 - 15 T_{m,2s}^2}{24}\frac{T_{M1}^2}{15\omega_n}.
   $$
   Since Eqs. (1)–(6) *as printed* place $+\frac{24 T_{g,ns}^2}{24}\frac{T_{M1}^2}{15\omega_n}$ in $\omega_{\alpha 3},\omega_{\beta 3}$ (and $+T_{g,ns}^2$ in $\omega_{\alpha 1},\omega_{\beta 1}$, but $-T_{m,ns}^2$ in $\omega_{\alpha 2},\omega_{\beta 2}$), the algebraic inverse of the printed system has remainder numerators
   $$
   R_1^{\mathrm{printed\text{-}inv}}: \; \mathbf{10\,T_{g,2s}^2 + 15\,T_{m,2s}^2}, \qquad
   R_2^{\mathrm{printed\text{-}inv}}: \; \mathbf{10\,T_{g,3s}^2 + 15\,T_{m,3s}^2},
   $$
   whereas `arXiv:2606.15180` Eqs. (13)–(14) print $39\,T_{m,ns}^2 - 14\,T_{g,ns}^2$ (which corresponds to replacing $T_{g,ns}^2$ by $T_{m,ns}^2$ inside $\omega_{\alpha 3}, \omega_{\beta 3}$ — a difference of $24(T_{m,ns}^2 - T_{g,ns}^2)$ when $\varepsilon_m \neq \varepsilon_g$). Thus the printed Eqs. (13)–(14) and printed Eqs. (1)–(6) differ algebraically by
   $$
   \omega_n^{\text{Eqs.(13–14)}} - \omega_n^{\text{Eqs.(1–6)}} = \frac{T_{M1}^2\bigl[F_{2s}^{\mathrm{ved}}(T_{g,3s}^2 - T_{m,3s}^2) - F_{3s}^{\mathrm{ved}}(T_{g,2s}^2 - T_{m,2s}^2)\bigr]}{15\omega_n\,(F_{2s}^{\mathrm{ved}} - F_{3s}^{\mathrm{ved}})}.
   $$
   Moreover, the field-shift separation magnifies differential errors in $R_2 - R_1$ by the conditioning factor $F_{3s}^{\mathrm{ved}} / (F_{3s}^{\mathrm{ved}} - F_{2s}^{\mathrm{ved}}) = 10.5684$.

   **Physical caveat — common off-diagonal element.** Neither Eqs. (13)–(14) nor the $10\,T_g^2 + 15\,T_m^2$ inverse of printed Eqs. (1)–(6) should be interpreted as the true bias-free $\omega_n$ extractor: physically, all six $F=2$ second-order shifts originate from the **same** off-diagonal ground–isomer hyperfine element $V_{21} \propto T_{M1} T_{21,ns}$, whereas printed Eqs. (1)–(6) mix $T_{g,ns}$ (in $\omega_{\alpha 1},\omega_{\beta 1},\omega_{\alpha 3},\omega_{\beta 3}$) with $T_{m,ns}$ (in $\omega_{\alpha 2},\omega_{\beta 2}$). Testing a single common factor $T_{21,ns}$ in all six shifts (with the inputs of `arXiv:2606.15180`) leaves $10\,T_g^2 + 15\,T_m^2$ offset from $\omega_n$ by **`+22.45 GHz`** (common $T_g$), **`+21.89 GHz`** (common $T_m$), **`+22.17 GHz`** (common $\sqrt{T_g T_m}$ or $(T_g+T_m)/2$), and **`+24.66 GHz`** (common $T^{(0)}$), while printed $39\,T_m^2 - 14\,T_g^2$ is offset by **`+58.36`**, **`+56.91`**, **`+57.63`**, and **`+64.13 GHz`**, respectively.

**Proof.** Direct substitution verifies Eq. (7) and recovers all five unknowns with zero residual symbolically in `verify.py` (80-dps `mpmath` residuals: `2.43e-74 GHz`, `1.30e-80 fm^2`, `1.58e-79 mu_N`). $\square$

**Certified numerical audit of `arXiv:2606.15180` and `arXiv:2608.08133`:**
- **Finding 2a (Internal inconsistency between Eqs. (13)–(14) and Eqs. (1)–(6) as printed in `arXiv:2606.15180`).** Printed $39 T_m^2 - 14 T_g^2$ reproduces all 16 partial derivatives in Eqs. (S48)–(S50) to 5 digits (e.g., $\partial\omega_n/\partial\varepsilon_{g,1s} = -5229.0$, $\Delta\omega_n = 1550.5\text{ GHz}$), and replacing $T_g^2$ by $T_m^2$ in $\omega_{\alpha 3}$ shifts `2,056,183.88 GHz` by `-3.62 GHz` to `2,056,180.26 GHz` (Table I prints `2,056,180(5)`). Inverting printed Eqs. (1)–(6) directly via $10 T_g^2 + 15 T_m^2$ differs from printed Eqs. (13)–(14) by **`35.9162 GHz`** in $\omega_n$ (`7.2x` the assumed `5 GHz` experimental uncertainty), shifts $\partial\omega_n/\partial\varepsilon_{g,1s}$ from `-5228.98` to `-2011.15` (`2.60x`), and shifts $\Delta\omega_n$ from `1550.5` to `1574.3 GHz` (uncorrelated) and `226.0` to `200.9 GHz` (fully correlated, Table S4). Because printed Eqs. (1)–(6) themselves mix $T_g$ and $T_m$ in the same $F=2$ off-diagonal shift, we report this strictly as a printed internal inconsistency (not as a `35.9 GHz` bias relative to a self-consistent Hamiltonian, where $10 T_g^2 + 15 T_m^2$ still lies `~21.9–22.4 GHz` off $\omega_n$ as shown above).
- **Finding 2b (Table S1 `8,226` vs `8,266 GHz` typo used in rate evaluation).** For $^{229}\mathrm{Th}^{79+}$ $\lvert I_m, F=1\rangle \to \lvert I_m, F=2\rangle_+$, Table I lists $\omega_{\beta 2} = 8{,}266(5)\text{ GHz}$ (exact `8,265.66 GHz`), while Table S1 prints `8,226(5) GHz`. Evaluating the $M1$ rate at `8,226 GHz` gives `1.4399e-3 s^-1` ($\tau = 694.49\text{ s}$, matching printed `1.440e-3 s^-1`, `694.444 s`), whereas `8,266 GHz` gives `1.4610e-3 s^-1` ($\tau = 684.46\text{ s}$, a `1.46%` / `10.0 s` shift).
- **Finding 2c (Table S1 omitted BW correction).** All six intermanifold reduced matrix elements $\lvert M_{i\to f}\rvert$ in Table S1 match the **uncorrected** $T_{2s(3s)}^{(0)}$ values (e.g. `71.545`, `52.814`, `43.800` $\mu_N$ for $^{229}\mathrm{Th}^{87+}$) rather than BW-corrected $T_{g(m),2s(3s)}$, overestimating $\lvert M_{i\to f}\rvert$ by `4.8%–6.1%` and NHM decay rates by `~10%–12%`.
- **Finding 2d (Eq. (S31) interference sign).** Under exact Edmonds (7.1.6)–(7.1.8) with $\langle I_g\|\mathcal{M}_1\|I_m\rangle = +T_{M1}$, $T_v > 0$, and $\mu_v^{(e)} < 0$, Eq. (S31) must read $-\frac{\sqrt{3}}{6}T_{M1} + \frac{5\sqrt{3}}{18}\eta_v\mu_v^{(e)}$ (constructive, $\lvert M\rvert = 72.030\,\mu_N$ with $T_{2s}^{(0)}$, `68.296 mu_N` with $\sqrt{T_{g,2s} T_{m,2s}}$) rather than printed $-\frac{\sqrt{3}}{6}T_{M1} - \frac{5\sqrt{3}}{18}\eta_v\mu_v^{(e)}$ (destructive, `71.545 mu_N`). The other four equations (S32)–(S35) match exact Edmonds signs (up to an overall phase on S34–S35).
- **Finding 2e (`arXiv:2608.08133` $\Delta E_{\mathrm{NHM}}$ ratio).** Using the updated nuclear inputs of Brandau et al. (2026) ($\mu_g = 0.366\,\mu_N$, $\mu_m = -0.378\,\mu_N$, $B(M1) = 0.022\text{ W.u.}$, $E_m^{(89+)} = 8.3057\text{ eV}$), Theorem 1 gives $\Delta E_{\mathrm{NHM}}^{(89+)} = 0.01941\text{ eV}$ (matching their `0.019 eV`), $\Delta E_{\mathrm{NHM}}^{(87+)} = 5.370 \times 10^{-4}\text{ eV}$, and a ratio of **`36.14`** ($\approx (\eta_{21}^{(2s/1s)})^{-2} = 36.64$), rather than the stated `~3900` (a `107.9x` discrepancy).

---

## Theorem 3 (Background: Exact Finite-Sample Lifetime Quantiles, Type-I Censored Fisher Bound, Optimal Window, and Idealized Fixed-Nuisance Reference Counts)

> **Scope clarification (revision 1).** This section is **supporting background** for the archived toy-model audit and lifetime-statistics formulas. The fixed-parameter count $N_{3\sigma}$ in item 3 below is **withdrawn as a claim about experimentally distinguishing the two interference signs $b\,d < 0$ vs. $b\,d > 0$**. It assumes $B(M1)$ and all atomic/nuclear inputs ($\mu_g, \mu_m, V_{21}/d, E_m, g_e$) are known exactly, and uses the median outcome (only ~50% statistical power) to compare two simple point rates.

**Statement.** For $N$ independent exponential decay times $t_1,\dots,t_N \stackrel{\mathrm{i.i.d.}}{\sim} \operatorname{Exp}(\Gamma)$ with mean lifetime $\tau = 1/\Gamma$:

1. **Exact uncensored sampling distribution and UMVUE.** The MLE $\hat{\tau}_N = \frac{1}{N}\sum_{k=1}^N t_k$ satisfies $2N\hat{\tau}_N/\tau \sim \chi^2_{2N}$ exactly. Its exact $1-\alpha$ equal-tailed quantiles are $\tau \cdot \chi^2_{2N, q}/(2N)$ (eliminating all Monte Carlo percentile noise in `archive/solve.py`). Moreover, $\mathbb{E}[\hat{\tau}_N] = \tau$, $\operatorname{Var}(\hat{\tau}_N) = \tau^2/N$, the plug-in rate MLE $\hat{\Gamma}_N = 1/\hat{\tau}_N$ has exact finite-sample upward bias $\mathbb{E}[\hat{\Gamma}_N] = \frac{N}{N-1}\Gamma$ (for $N \ge 2$), and $\tilde{\Gamma}_N = \frac{N-1}{N\hat{\tau}_N}$ is the UMVUE of $\Gamma$.

2. **Type-I right-censored MLE and exact Fisher/CRLB.** If each ion is observed over a finite lab-frame window $T > 0$ (with relativistic time dilation $\tau_{\mathrm{lab}} = \gamma\tau_0$ in a storage ring), recording $m = \sum_{k=1}^N \mathbf{1}_{t_k \le T}$ decays and total exposure $S = \sum_{k=1}^N \min(t_k, T)$, the log-likelihood is $\ell(\tau) = -m\ln\tau - S/\tau$, giving the exact closed-form MLE $\hat{\tau}_{\mathrm{cens}} = S/m$ (for $m \ge 1$) and exact per-ion Fisher information
   $$
   \mathcal{I}_{\mathrm{cens}}(\tau; T) = -\mathbb{E}[\partial_\tau^2 \ell_1(\tau)] = \frac{1 - e^{-T/\tau}}{\tau^2}.
   $$
   With cycle preparation overhead $T_{\mathrm{prep}} = c\,\tau$ ($c > 0$), the observation ratio $x = T/\tau$ maximizing Fisher information per unit wall-clock time, $(1 - e^{-x})/(x + c)$, is the **unique** positive root of the transcendental equation $e^x = 1 + x + c$.

3. **Idealized fixed-nuisance reference count (not an experimental design claim).** For two known point rates $\Gamma_{\mathrm{phys}} > \Gamma_{\mathrm{flip}}$ with **zero uncertainty** on $B(M1)$ and all atomic inputs, the minimal observed-decay count $N_{3\sigma}$ for which the **median** outcome ($\sim 50\%$ power) under $\Gamma_{\mathrm{phys}}$ rejects $\Gamma_{\mathrm{flip}}$ at one-sided $3\sigma$ ($\alpha = \Phi(-3)$) satisfies
   $$
   \frac{\chi^2_{2N, 0.5}}{\Gamma_{\mathrm{phys}}} < \frac{\chi^2_{2N, \alpha}}{\Gamma_{\mathrm{flip}}} \quad (\Gamma_{\mathrm{phys}} > \Gamma_{\mathrm{flip}}),
   $$
   with large-$N$ asymptotic $N_{3\sigma} \simeq \lceil 9 / (\ln(\Gamma_{\mathrm{phys}}/\Gamma_{\mathrm{flip}}))^2 \rceil$.

**Proof.** Standard properties of $\operatorname{Gamma}(N, N/\tau) \stackrel{d}{=} (\tau/2N)\chi^2_{2N}$ and its inverse-gamma reciprocal give (1). Differentiating $\ell_1(\tau) = -\delta\ln\tau - \min(t, T)/\tau$ twice yields $\partial_\tau^2\ell_1 = \delta/\tau^2 - 2\min(t,T)/\tau^3$; taking expectations with $\mathbb{E}[\delta] = 1 - e^{-T/\tau}$ and $\mathbb{E}[\min(t,T)] = \tau(1 - e^{-T/\tau})$ gives $\mathcal{I}_{\mathrm{cens}} = (1 - e^{-T/\tau})/\tau^2$. Setting $\frac{d}{dx}[(1-e^{-x})/(x+c)] = 0$ simplifies to $e^{-x}(x+c) - (1-e^{-x}) = 0 \iff e^x = 1 + x + c$, which has a unique positive root because $g(x) = e^x - 1 - x - c$ satisfies $g(0) = -c < 0$, $g'(x) = e^x - 1 > 0$ for $x > 0$, and $g(\infty) = +\infty$. Condition (3) follows directly from monotonicity of $\chi^2_{2N,q}$ in $q$ and $N$. $\square$

For the **total** $\lvert I_m, F=1\rangle$ exponential decay rate $\Gamma_{1\mathrm{up}} = 1/\tau_{1\mathrm{up}} = w_{1\mathrm{up}\to 2\mathrm{low}} + w_{1\mathrm{up}\to 2\mathrm{up}}$ at fixed $B(M1) = 0.022\text{ W.u.}$ (`data/slurm_replay_summary.json`, *not* the partial $1_{\mathrm{up}}\to 2_{\mathrm{low}}$ rate used in rev 1), these idealized exact-nuisance, $\sim 50\%$-power counts are:
- $^{229}\mathrm{Th}^{89+}$ (target ion): `N_{3sigma} = 73,208` (asymptotic `72,937`), comparing $\tau_{1\mathrm{up}} = 0.017734\text{ s}$ vs. $0.017932\text{ s}$ (`+1.12%`, rate ratio `1.011170`; for total $\Gamma_{2\mathrm{up}}$, `N_{3sigma} = 1,783,998` as $\tau_{2\mathrm{up}}$ shifts `-0.22%`).
- $^{229}\mathrm{Th}^{87+}$ (target ion): `N_{3sigma} = 1,950` (asymptotic `1,906`), comparing $\tau_{1\mathrm{up}} = 0.719694\text{ s}$ vs. $0.770894\text{ s}$ (`+7.11%`, rate ratio `1.071141`; for total $\Gamma_{2\mathrm{up}}$, `N_{3sigma} = 35,768` as $\tau_{2\mathrm{up}}$ shifts `-1.58%`).
- $^{229}\mathrm{Th}^{85+}$ (cross-check ion): `N_{3sigma} = 24` (asymptotic `19`), separating `54.01 s` from `107.88 s` (`+99.75%`, rate ratio `1.997541`; for total $\Gamma_{2\mathrm{up}}$, `N_{3sigma} = 386`).

**Why these counts do *not* establish experimental distinguishability.** In $^{229}\mathrm{Th}^{89+}$ and $^{229}\mathrm{Th}^{87+}$, the sign-sensitive partial rates ($1_{\mathrm{up}}\to 2_{\mathrm{low}}$, $2_{\mathrm{up}}\to 3_{\mathrm{low}}$, $2_{\mathrm{up}}\to 2_{\mathrm{low}}$) scale linearly with $B(M1)$ ($\partial\ln w / \partial\ln B(M1) \approx 1.000$), giving total-lifetime sensitivities $\partial\ln\tau_{1\mathrm{up}}/\partial\ln B(M1) = -0.783$ ($^{229}\mathrm{Th}^{89+}$) and $-0.948$ ($^{229}\mathrm{Th}^{87+}$), and $\partial\ln\tau_{2\mathrm{up}}/\partial\ln B(M1) = -1.003$ and $-1.000$. Thus a relative uncertainty in $B(M1)$ (or in the Bohr–Weisskopf-renormalized $|V_{21}/d|^2$) of only **`1.43%`** ($^{229}\mathrm{Th}^{89+}$ $\tau_{1\mathrm{up}}$) or **`7.50%`** ($^{229}\mathrm{Th}^{87+}$ $\tau_{1\mathrm{up}}$) — and **`0.22%`** / **`1.58%`** for $\tau_{2\mathrm{up}}$ — completely mimics the entire sign flip. Published theoretical estimates of $B(M1)$ span `0.005–0.048 W.u.` (`arXiv:2109.01642`), and current experimental/atomic inputs carry uncertainties far exceeding the percent-level shifts in $^{229}\mathrm{Th}^{89+,87+}$ (`arXiv:2608.08133`, p. 3). Without propagating $B(M1)$ and atomic uncertainties (or canceling the leading $B(M1)$ factor via a branching ratio), $N_{3\sigma}$ is purely a fixed-parameter statistical reference, not an experimental requirement.

---

## Theorem 4 (Background: Perturbative Truncation Bounds and Point-Nucleus Fundamental-Constant Sensitivity Estimate for $\Delta E_{\mathrm{NHM}}$)

**Statement.** Let $b_0 = V_{21}/\Delta_{\mathrm{eff}}$ (with $x = |b_0| \ge 0$), and define the exact mixing magnitude $b(x) = \sqrt{\frac{1}{2} - \frac{1}{2}(1+4x^2)^{-1/2}}$ and dimensionless NHM shift $s(x) = \Delta E_{\mathrm{NHM}}/\lvert\Delta_{\mathrm{eff}}\rvert = \frac{1}{2}(\sqrt{1+4x^2} - 1)$.

1. **Global non-asymptotic truncation bounds.** For all $x \ge 0$,
   $$
   0 \le x - b(x) \le \frac{3}{2} x^3, \qquad 0 \le x^2 - s(x) \le x^4.
   $$
   (For $^{229}\mathrm{Th}^{89+}$ at $B(M1) = 0.022\text{ W.u.}$, $x = 0.048711$, $b = 0.048538$, $x - b = 1.723 \times 10^{-4} \le \frac{3}{2}x^3 = 1.734 \times 10^{-4}$, certified at 80 dps in `python-flint` Arb.)

2. **Preliminary point-nucleus sensitivity estimate of $\Delta E_{\mathrm{NHM}}$ to $\alpha$ and $m_e/m_p$ (motivated by `arXiv:2608.08133`, p. 3).** In the perturbative regime $x \ll 1$, $\Delta E_{\mathrm{NHM}} \simeq V_{21}^2/\Delta E_{\mathrm{nuc}}$ with $V_{21} \propto \alpha(\alpha Z)^3 A_{n\kappa}(\alpha Z)(m_e/m_p)\,d$. Referenced to an optical atomic clock (units of $\mathrm{Ry} \propto \alpha^2 m_e c^2$), the point-nucleus logarithmic derivative of a hyperfine splitting is $K_\alpha^{\mathrm{HFS}} = 2 + (\alpha Z)\,A'_{n\kappa}(\alpha Z)/A_{n\kappa}(\alpha Z)$, yielding
   $$
   K_\alpha^{\mathrm{NHM}} \equiv \frac{\partial \ln(\Delta E_{\mathrm{NHM}}/\mathrm{Ry})}{\partial \ln\alpha} = 2 K_\alpha^{\mathrm{HFS}} - K_\alpha^{\mathrm{nuc}} + K_\alpha^{B(M1)}, \qquad
   K_\mu^{\mathrm{NHM}} = 2 \quad (\text{fixed } d, g_I).
   $$
   (The non-perturbative exact correction multiplies $K_\alpha^{\mathrm{NHM}}$ and $K_\mu^{\mathrm{NHM}}$ only at order $O(b_0^2)$.)

**Proof.** For the energy bound, observe $x^2 - s(x) = x^2 - \frac{2x^2}{\sqrt{1+4x^2}+1} = x^2\frac{\sqrt{1+4x^2}-1}{\sqrt{1+4x^2}+1} = \frac{4x^4}{(\sqrt{1+4x^2}+1)^2} \le \frac{4x^4}{4} = x^4$ for all $x \ge 0$, with strict positivity for $x > 0$. For the mixing bound, set $u = \sqrt{1+4x^2} \ge 1$ so $b(x)^2 = \frac{u-1}{2u} = \frac{2x^2}{u(u+1)}$, giving
$$
x^2 - b^2 = x^2\frac{u^2 + u - 2}{u(u+1)} = x^2\frac{(u-1)(u+2)}{u(u+1)} = \frac{4x^4(u+2)}{u(u+1)^2}.
$$
Dividing by $x + b \ge x$ gives nonnegativity $x - b \ge 0$ since $u \ge 1 \implies u^2 + u - 2 = (u-1)(u+2) \ge 0$. For the sharp upper constant $3/2$ (matching the Taylor expansion $x - b(x) = \frac{3}{2}x^3 - \frac{31}{8}x^5 + O(x^7)$), rewrite $x - b = x\bigl(1 - \sqrt{2/(u(u+1))}\bigr)$ and $x^2 = (u^2 - 1)/4$. The inequality $x - b \le \frac{3}{2}x^3$ is equivalent to
$$
1 - \frac{3}{8}(u^2 - 1) \le \sqrt{\frac{2}{u(u+1)}} \qquad (u \ge 1).
$$
For $u \ge \sqrt{11/3}$, the left-hand side is nonpositive while the right-hand side is strictly positive, so the bound holds trivially. For $u \in [1, \sqrt{11/3}]$, squaring both sides yields the exact polynomial factorization
$$
64\!\left[2 - u(u+1)\!\left(\frac{11 - 3u^2}{8}\right)^2\right] = (u - 1)^2 Q(u),
$$
where $Q(u) = 128 + u(135 - 27 u^2) + u^2(21 - 9 u^2)$. On $u \in [1, \sqrt{11/3}]$ we have $135 - 27u^2 \ge 135 - 99 = 36 > 0$ and $u^2(21 - 9u^2) \ge \frac{11}{3}(21 - 33) = -44$, hence $Q(u) \ge 128 + 36 - 44 = 120 > 0$ everywhere on $[1, \sqrt{11/3}]$. Therefore $0 \le x - b(x) \le \frac{3}{2}x^3$ holds for all $x \ge 0$. $\square$

Evaluating the point-nucleus Dirac sensitivities at $Z = 90$ (`80 dps`, `data/arb_certificates.json`):
- $K_\alpha^{\mathrm{HFS}}(1s_{1/2}) = 5.00956$ (finite-size/QED corrections shift this toward $\approx 6$ quoted in `arXiv:2608.08133` citing Oreshkina et al. 2017);
- $K_\alpha^{\mathrm{HFS}}(2s_{1/2}) = 5.84850$, $K_\alpha^{\mathrm{HFS}}(3s_{1/2}) = 5.85085$, $K_\alpha^{\mathrm{HFS}}(2p_{1/2}) = 5.60499$;
- Using $K_\alpha^{\mathrm{nuc}} \approx +6000$ (`arXiv:2608.08133`, p. 3) at fixed nuclear $d$ (neglecting $\alpha$-variation of $B(M1)$ and $\delta, \varepsilon, x_{\mathrm{rad}}$):
  $$
  K_\alpha^{\mathrm{NHM}}(1s_{1/2}, \text{fixed } d) = 2(5.00956) - 6000 = -5989.98.
  $$
  (Note the opposite sign relative to $K_\alpha^{\mathrm{nuc}}$ because $\Delta E_{\mathrm{nuc}}$ sits in the denominator; any $\alpha$-variation of $B(M1)$ enters linearly as $+K_\alpha^{B(M1)}$.)

---

## Honest Limitations

1. **No experimental observation.** PC-2756 asks for an experimental measurement of NHM in H-like or Li-like $^{229}\mathrm{Th}$; that remains open.
2. **External atomic/nuclear inputs.** Electronic $g$ factors, Bohr–Weisskopf corrections $\varepsilon$, QED shifts $x_{\mathrm{rad}}$, and field-shift factors $F^{\mathrm{ved}}$ are taken verbatim from `arXiv:2109.01642` and `arXiv:2606.15180`.
3. **Subleading channels omitted.** Nuclear/electronic $E2$ transitions, higher nuclear excited states ($\sim 29\text{ keV}$), and electronic intermediate excitations ($\gtrsim 270\text{ eV}$ in Li-like, $\gtrsim 70\text{ keV}$ in H-like) are neglected.
4. **Isomer-shift uniformity in Table 4.** For $^{229}\mathrm{Th}^{89+}$ we use $E_m = 8.3057\text{ eV}$ (`arXiv:2608.08133`); for $^{229}\mathrm{Th}^{87+}$ and $^{229}\mathrm{Th}^{85+}$ the summary comparison uses the same $8.3057\text{ eV}$ reference to isolate charge-state scaling (using $8.344\text{ eV}$ in Li-like changes $b^2$ by $< 1\%$).
