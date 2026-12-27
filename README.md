# Quantitative Contour Gas, Height-Cutoff Bounds, Stiffness Certification, and Extensive Finite-Box Height-Sum Variance for Tilted 3D Ising Interfaces

Partial result for [Physics Commons PC-012300](https://openrsi.foundation/openrsi-physics/commons/p/PC-012300/) · Block C2 of the [3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/C2/).

All theorems concern the **isotropic** unit-coupling finite-$\beta$ nearest-neighbor 3D Ising model $\mathbb{P}_{\beta,\Lambda}(\sigma) \propto \exp(-\beta \sum_{x \sim y} \mathbf{1}_{\{\sigma(x)\neq\sigma(y)\}})$ (so standard Ising inverse temperature is $\beta_{\mathrm{std}} = \beta/2$ and a single cube costs $6\beta$). Effective height models (SOS, HMSOS, dimers) are **never** substituted for the Ising model.

## Headline Results

- **Theorem 1 (Finite-box `PC-012300` reduction & explicit Fernández–Procacci contour gas):**
  - Deterministic $K \equiv 1$ single-interface uniqueness, exact ground-state area $N_0(\Lambda_{L,M}, \theta)$, and exact droplet-filling bijection on the literal finite tilted-Dobrushin boxes of `PC-012300`, reducing the Dirichlet-GFF conjecture to a single-interface measure with certified bulk-decoupling error bounds.
  - Dual-verified exact closed-contour counts through $m = 18$ (cube animals through $m = 20$: $N_{20} = 426, e_{20} = 5544, c_{20} = 2840$; cavity-free theorem proved for $m \le 26$) plus an exact rational Kraft parity-DFS bound $c_m \le x^{-1}\alpha^m, e_m \le 2x^{-1}\alpha^m$ with $\alpha = 250000000000/71904191741 \approx 3.47684876$ (zero Stirling or polynomial prefactor).
  - Fernández–Procacci (2007, Thm. 1) convergence certified at **$\beta_{\mathrm{FP}} = 1.61$** ($\beta_{\mathrm{std}} = 0.805$; **4.161×** smaller than our illustrative KP estimate $\beta_{\mathrm{KP}}^{\mathrm{est}} = 6.70$ using $C_0 = 11e, a = 1, w = e^{-3\beta/4}$, deg $= 13$ — `arXiv:2611.16943v2` gives no numerical threshold; extended $m \le 20$ gives $\beta_{\mathrm{FP}} = 1.58$), exact $O(e^{-6\beta})$ scaling $\epsilon_\beta = (8 + o_\beta(1))e^{-6\beta}$, enlarged-activity wall decay $e^{-a_w(4r-2)}$, spin-kernel mixing **$\beta_{\mathrm{mix}} = 1.65$**, and multiple-surface threshold **$\beta_{\mathrm{ms}}(b=1) = 2.25$**.
- **Theorem 2 (Explicit height-cutoff widening & $2.560\times$ stronger exact-decay activity exponent):**
  - Replaces the opaque $a$ in Laslier–Lubetzky (`arXiv:2611.16943v2`) `prop:ising-joint-cutoff` with explicit $a_*(\beta,\theta) = (1+\eta)(1+\theta_1+\theta_2)\epsilon_{\mathrm{wall}}(\beta, a) = O(e^{-6\beta})$ ($\epsilon_{\mathrm{wall}}^{\mathrm{horiz}} = (8e^{6a}-4)e^{-6\beta} + 2S_e^{\ge 10}$, $\epsilon_{\mathrm{wall}}^{\mathrm{tilt}} = \epsilon_{\mathrm{wall}}^{\mathrm{horiz}} + 2e^{-6\beta}$), e.g. $a_*^{\mathrm{horiz}}(2, (1,1)) \le 8.847 \times 10^{-5}$ and $a_*^{\mathrm{horiz}}(4, (1,1)) \le 4.640 \times 10^{-10}$.
  - Preserving exact $e^{-\beta|D|}$ decay in `cor:activities` requires $\lambda < 1/24$: upgrades $t = e^{-\beta/64}$ to **$t = e^{-\beta/25}$** (**2.5600×** stronger exponent, $\beta_0 = 1352$; also $\lambda = 1/26$ at $\beta_0 = 703$, $\lambda = 1/32$ at $\beta_0 = 217$, and $\beta_0 = 97$ at $\lambda = 1/64$ vs. our evaluation $\beta_0^{\mathrm{est}} = 182$ of the preprint's weakened inequality — `arXiv:2611.16943v2` gives no numerical $\beta_0$). Withdraws the earlier $4.9231\times$ exact-decay claim at $\lambda = 1/13$ (which gives per-excess decay only $e^{-\beta E/26}$ and sum decay $e^{-\beta|D|/13}$ at $\beta_0 = 703$, still sufficient for `prop:positive-budget`/`cor:mixed-pressure` at rate $C e^{-\beta/13}$).
- **Theorem 3 (50-digit Arb KOS stiffness & finite-$\beta$ model separation):**
  - Exact stiffness Hessian $K_\infty(\theta) = \nabla^2_\theta(-s_\infty)$ with $\det K_\infty = \pi^2/S^4$, $Q = S^2 K_\infty$ ($\det Q = \pi^2$), and physical height-variance prefactor $S^2/\pi^2$ certified to 50 digits across 7 slopes.
  - Rigorous 1-D residue `flint.acb.integral` zero-$T$ Kasteleyn probabilities at $(1,1)$ ($|K*G - \delta| \le 1.166 \times 10^{-49}$): exact 3-fold-symmetric $p_{2\beta}(1,1) = 0.0579850231\ldots$ and $c_-(1,1) = p_{2\beta}/9 = 0.0064427803\ldots$, proving **unconditionally** $\tau_\infty^{\mathrm{dimer}}(1,1) - \tau_\beta^{\mathrm{HMSOS}}(1,1) \ge c_-(1,1)\log(1 + e^{-2\beta})$ (all $\beta > 0$) and $\tau_\beta^{\mathrm{Ising}}(1,1) - \tau_\beta^{\mathrm{Int}}(1,1) \in [(2 - o_\beta(1))e^{-6\beta}, (12 + o_\beta(1))e^{-6\beta}]$ (large $\beta$). The interior gaps ($\mathrm{HMSOS}-\mathrm{SOS}$, $\mathrm{SOS}-\mathrm{Int}$, strict $\mathrm{Int} < \mathrm{Ising} < \mathrm{SOS} < \mathrm{HMSOS}$) and enhanced $(2 + 2p_{\mathrm{bub}} - o_\beta(1))e^{-6\beta}$ ($2.1411131685\ldots$, $p_{\mathrm{bub}} = 0.0705565842\ldots$) are **conditional** on uniform-in-$n$ $\beta \to \infty$ convergence of finite-$\beta$ local pattern densities to $\mu_0$ (not proved here).
- **Theorem 4 ($\beta$-uniform extensive height-sum variance on `PC-012300` boxes & zero-float $\mathbb{Z}[x]$ certificates):**
  - Self-contained proof (repaired $\sigma_{\mathcal{I}}^{\setminus S_v}$-measurable event $G_u^{(v)}$, Dobrushin coupling at $\beta_{\mathrm{Dob}} = 2.10$, and plane-only vertical-fiber excess tail $37 e^{-t/25}$ for $t \ge 1352$) that $\operatorname{Var}_{\beta,\Lambda_{L,M}}(\sum_x \mathfrak{h}_{\mathrm{filled}}(x)) \ge \frac{\eta_*(\theta)}{216} L^2$ uniformly for all $\beta \ge \beta_{\mathrm{var}}(\theta), L \ge L_0(\theta)$ (vs. $O(e^{-4\beta})$ on flat $(0,0)$). *Caveat:* this extensive $\Omega(L^2)$ variance of the height sum does **not** prove roughness (diverging per-site variance $\operatorname{Var}(\mathfrak{h}(x)) \to \infty$), since bounded local fluctuations of a flat-like surface give the same $O(L^2)$ scaling.
  - Pure-integer/`Fraction` exhaustive check across $6 \times 65{,}536 = 393{,}216$ spin configs (4 finite tilted-Dobrushin boxes with $K \equiv 1$ and $\operatorname{Var}(\mathfrak{h}_{11})|_{x=0} = 2180/3249$ at $(1,1)$ vs. $0$ at $(0,0)$; 2 tilted cylinders with $40$ configs having $K \ge 3$ on `cyl_horiz_n2_Th11_M2`).

**Honest scope.** Neither the finite-box Dirichlet GFF scaling limit of `PC-012300` nor extension of the periodic-cylinder GFF theorem down to $\beta > \beta_c$ is proved. `PC-012300` remains open.

## Files

- [proof.md](proof.md) — Complete proofs of Theorems 1–4, certified tables, and verification architecture.
- [consequences.md](consequences.md) — Reduction of `PC-012300`, widened periodic height range, and open problems.
- [literature.md](literature.md) — Primary-source audit and comparison with `arXiv:2611.16943v2`.
- [log.md](log.md) — Development log recording caught bugs and mathematical refinements.
- `src/enum_contours_dfs.cpp` — Method A: OpenMP C++17 edge-parity DFS enumerator ($m \le 18$).
- `src/enum_contours_animals.cpp` — Method B: independent Redelmeier 18-neighbor cube-animal enumerator ($m \le 20$).
- `src/exact_finite_boxes.py` — Zero-float pure-integer/`Fraction` verifier ($393{,}216$ configs).
- `src/certify_c2.py` — 50-digit `python-flint` Arb + exact `Fraction` certifier.
- `src/verify_cert.py` — Independent exact auditor + 19-case adversarial `--tamper` suite.
- `src/check_rev1_thm4.py` — Exact counterexample check for original $F_u$ and verification of repaired $G_u^{(v)}$.
- `data/*.json` — Certified contour counts, finite-box polynomials, and theorem certificate.
- `verify.sh` — Full compile, regenerate, `diff -u`, audit, and tamper pipeline.
- `check_output.txt` — Canonical replay output from `verify.sh`.
- `manifest.json` — SHA-256 digests of all repository artifacts.
- `trace/events.jsonl` — Sanitized session provenance log.

## Reproduce

Requires `g++` (C++17 + OpenMP), Python 3.10+, and `python-flint` (~15 s on CPU):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

## License

Code under Apache-2.0 (`LICENSE`); text and data under CC BY 4.0.
