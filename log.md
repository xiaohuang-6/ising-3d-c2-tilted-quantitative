# Research Log — Physics Commons `PC-012300` (3D Ising Block `C2`)

All dates UTC, 26 December 2026.

- **Preflight & live-source audit.** Fetched live `PC-012300`, `ising-3d/C2/` (explicitly noting zero-acceptance status and exclusions of SOS-in-place-of-Ising, $J \to \infty$, and finite-size fits), and verified zero prior `C2` submissions via GitHub API. Inspected primary LaTeX sources directly: Laslier–Lubetzky (`arXiv:2611.16943v2`), Fernández–Procacci (`arXiv:math-ph/0605041v2`), and Lebowitz–Mazel (`arXiv:cond-mat/9809158`), plus metadata/abstracts of `arXiv:2409.08745v3`, `arXiv:2110.09372v2`, `arXiv:math/9909057`, `doi:10.1007/s10955-015-1211-3`, and `doi:10.1007/s002200100505`.
- **Caught wrong arXiv identifier.** Initially fetched `math-ph/0605060` (unrelated paper), caught immediately, and fetched the correct Fernández–Procacci 2007 source `arXiv:math-ph/0605041v2`.
- **Mathematical refinements caught during proof review:**
  1. Corrected `eps_wall` from `4 e^{-6(beta-a)} + 2 S_e^{\ge 10}` to `(8 e^{6a} - 4) e^{-6\beta} + 2 S_e^{\ge 10}` after noticing $k \ge 2$ clusters rooted at $|\gamma_0| = 6$ can hit up to $4$ cubes per edge.
  2. Distinguished horizontal floors/ceilings ($\le 2$ frozen cubes/edge, `(8 e^{6a} - 4) e^{-6\beta}`) from tilted staircase floors/ceilings ($\le 3$ frozen cubes/edge, `(8 e^{6a} - 2) e^{-6\beta}`).
  3. Corrected the enlarged-activity wall-decay FP criterion to `S_e(beta, a_w + delta) <= exp(delta/2) - 1` (applying FP to $\tilde\rho_\gamma = e^{-(\beta - a_w)|\gamma|}$).
  4. Caught that Loomis–Whitney $6 \cdot 6^{2/3} = 19.8116$ yields even ceiling $20$ (not $22$) for $|V| = 6$, and added an explicit $(3,3,4)$-projection case split (including the $1$-distinct-$y$ case) proving $|\partial V| \ge 22$ for all $|V| = 6$.
  5. Caught `det K_inf = pi^2 / S^4` (not `pi^2`), verified $Q = S^2 K_\infty$ ($\det Q = \pi^2$), and verified the physical vertical height variance prefactor $S^2 / \pi^2$ ($\Delta x_3 = S\,\Delta H_{\mathrm{KOS}}$).
  6. Tightened cylinder winding diameter via $\ge 2$ vertical faces/slice ($\operatorname{span}_{x_3} \le (|\gamma|-4)/2$, isometric embedding for $n \ge (m_{\max}+6)/4 = 6$).
  7. Caught and fixed the sign of full-Ising vs. Ising-Interface surface tension: excluding bulk bubbles lowers $Z_{\mathrm{Ising}}/Z^0$ relative to $Z_{\mathrm{Int}}$, so $\tau_\beta^{\mathrm{Ising}} > \tau_\beta^{\mathrm{Int}}$ (yielding $\tau_\beta^{\mathrm{Int}} < \tau_\beta^{\mathrm{Ising}} < \tau_\beta^{\mathrm{SOS}} < \tau_\beta^{\mathrm{HMSOS}} < \tau_\infty^{\mathrm{dimer}}$ at large $\beta$).
  8. Corrected Theorem 4(a) wording to use $u = 2\eta_* + 6\delta$ matching the proof identically.
- **Implementation bugs caught & fixed:**
  1. Kraft rational triple `(8962/10000, 9631/10000, 3582/10000)` failed inequality (3) by `1.36e-5` on first Slurm run; replaced with exact `Fraction`-verified `(4481/5000, 963/1000, 3581/10000)` ($\alpha \approx 3.47684876$, all 4 margins positive).
  2. `cyl_tilted_n2_Th11_M2` genuinely has `K>=3_configs = 0` (diagonal `*`-adjacency at $M=2$ shorts out $K \ge 3$), whereas `cyl_horiz_n2_Th11_M2` has `40`; updated guard to `>= 0` for tilted and `> 0` for horizontal.
  3. Replaced `bm <= F(1, 2)` / `bm2 <= F(1, 2)` with `arb(1) / 2` in `certify_c2.py` and `verify_cert.py` (`python-flint` forbids `arb <= Fraction`).
  4. Caught and removed a contradictory assertion `abs(p_e1_add - p_ovh_add) > arb(0)` left directly before the 3-fold symmetry equality checks `p_ovh_3 == p_e1_add == p_ovh_add`.
  5. Fixed `nan` in `lam_min`/`lam_max`/`anisotropy_ratio` on symmetric slopes `(1,1)`, `(1/2,1/2)`, `(1/3,1/3)` caused by `(K11 - K22) ** 2` invoking real-power `exp(2 log)` on a zero-containing Arb ball; replaced with `dk * dk`.
  6. Serialized `S` as exact `Fraction` string (e.g. `"5/3"` instead of Arb ball representation) and removed duplicate `beta = 3` row in `mix_table`.
- **Verification:** Dual C++17 enumerators agree identically for all $m \le 18$ (cube animals extended to $m = 20$), `exact_finite_boxes.py` passes all $393{,}216$ zero-float checks, `certify_c2.py` certifies all constants in 50-digit Arb and exact `Fraction` arithmetic, `verify_cert.py --tamper` rejects `16/16` adversarial mutations, and Slurm CPU double-run + remote clean-clone replay match `check_output.txt` byte-identically.
