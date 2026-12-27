# Consequences and Reduction for Open Parts of `PC-012300`

This document records the concrete consequences of Theorems 1–4 for the remaining open parts of `PC-012300` (*finite-box Dirichlet tilted Dobrushin boundary conditions*, *explicit temperature range $\beta > \beta_c$*, and *quantitative stiffness/height bounds*).

## 1. Rigorous Reduction of the Finite-Box Problem (`PC-012300`)

Let $\Lambda_{L,M} = \llb 1, L \rrb^2 \times \llb -M, M - 1 \rrb$ with exterior tilted Dobrushin boundary spins $\tau(x) = +1$ if $x_3 < -\theta_1 x_1 - \theta_2 x_2 + c_0$ and $-1$ otherwise, for any fixed $\theta_1, \theta_2 > 0$, off-lattice shift $c_0$, and $M > (\theta_1 + \theta_2) L + |c_0| + 2$.

By **Theorem 1**:
1. Unlike the tilted periodic cylinder, there is **no** multiple-surface event ($K \equiv 1$ deterministically for every spin configuration and every $\beta > 0$).
2. The droplet-filled column height $\mathfrak{h}_{\mathrm{filled}}$ of `PC-012300` equals identically the signed column excess of $\sigma_{\mathcal{I}}$, and the spin law decomposes **exactly** as a marginal single-interface law
   $$\mu_{\Lambda_{L,M}}^{U_{\beta,\Lambda}}(\mathcal{I}) \propto \exp\!\big(-\beta(\mathsf{A}(\mathcal{I}) - N_0) + U_{\beta,\Lambda}(\mathcal{I})\big)$$
   paired with the conditional closed-contour spin kernel $\mathcal{K}_{\Lambda_{L,M}}(\mathcal{I})$.
3. For every $\beta \ge \max(\beta_{\mathrm{FP}}, \beta_{\mathrm{mix}})$ (explicit thresholds certified in `data/cert_c2.json`) and every finite observation window $A \subset \Lambda_{L,M}$ at $\ell_\infty$ distance $r$ from $\partial \Lambda_{L,M}$, replacing $\mathcal{K}_{\Lambda_{L,M}}(\mathcal{I})|_A$ by the infinite-volume kernel $\mathcal{K}(\mathcal{I})|_A$ incurs total-variation error at most $C_{\mathrm{loc}}(\beta)|A| e^{-4 c_{\mathrm{loc}} r}$, and replacing $U_{\beta,\Lambda}(\mathcal{I})$ by the translation-covariant infinite-volume potential $U_{\beta,\infty}(\mathcal{I})$ incurs error at most $2 \mathsf{A}(\mathcal{I})(e^{\delta/2}-1) e^{-a_w(4r - 2)}$.

Therefore, proving the **Dirichlet GFF** conjecture in `PC-012300` for $\beta \ge \beta_0(\delta_0)$ reduces strictly to proving the Dirichlet-GFF scaling limit of the single-interface finite-box measure $\mu_{\Lambda_{L,M}}^{U_{\beta,\Lambda}}$ (without bulk bubbles or multiple interfaces), where the contact potential $U_{\beta,\Lambda}$ already satisfies explicit uniform size, Lipschitz, and exponential-locality bounds.

## 2. Explicit Height-Range Widening for the Proven Periodic GFF Theorem

Combining **Theorem 2(a)** with Laslier–Lubetzky (`arXiv:2611.16943v2`, `thm:ising-gff-complete`, `rem:tilted-floors-ceilings`, cited explicitly as the RG input), for every $\beta \ge \max(\beta_0(\delta_0), \beta_{\mathrm{FP}}, \beta_{\mathrm{mix}}, \beta_{\mathrm{ms}}(b))$ and $\theta_1, \theta_2 \in [\delta_0, \delta_0^{-1}]$, the full-plane anisotropic GFF scaling limit in $H^{-s}_{\mathrm{loc}}(\mathbb{R}^2)$ holds throughout the **explicitly widened** cylinder height range
$$\left\lceil \exp\!\big((1 + \eta)(1 + \theta_1 + \theta_2)\,\epsilon_{\mathrm{wall}}(\beta)\,n^2\big) \right\rceil \le M_n \le \left\lceil e^{b n^2} \right\rceil,$$
where $\epsilon_{\mathrm{wall}}^{\mathrm{horiz}}(\beta, a) = (8 e^{6a} - 4) e^{-6\beta} + 2 S_e^{\ge 10}(\beta, a) = (4 + o_\beta(1)) e^{-6\beta}$ (certified in `data/cert_c2.json`) for horizontal floors/ceilings, and $\epsilon_{\mathrm{wall}}^{\mathrm{tilt}}(\beta, a) = (8 e^{6a} - 2) e^{-6\beta} + 2 S_e^{\ge 10}(\beta, a) = (6 + o_\beta(1)) e^{-6\beta}$ for tilted floors/ceilings.

## 3. Quantitative Distinction Between All Five Models and Between Tilted and Flat Interfaces

By **Theorem 3**:
- **Unconditionally**, $\tau_\beta^{\mathrm{Int}}(\theta) \le \tau_\beta^{\mathrm{SOS}}(\theta) \le \tau_\beta^{\mathrm{HMSOS}}(\theta) \le \tau_\infty^{\mathrm{dimer}}(\theta)$ and $\tau_\beta^{\mathrm{Int}}(\theta) \le \tau_\beta^{\mathrm{Ising}}(\theta)$ for all $\beta > 0$, with strict endpoint gaps at $\theta = (1,1)$: $\tau_\infty^{\mathrm{dimer}}(1,1) - \tau_\beta^{\mathrm{HMSOS}}(1,1) \ge \frac{p_{2\beta}(1,1)}{9}\log(1 + e^{-2\beta}) > 0$ (all $\beta > 0$) and $\tau_\beta^{\mathrm{Ising}}(1,1) - \tau_\beta^{\mathrm{Int}}(1,1) \in [(2 - o_\beta(1))e^{-6\beta}, (12 + o_\beta(1))e^{-6\beta}]$ (large $\beta$). The interior $c_-(1,1) e^{-2\beta}$ gaps ($\mathrm{HMSOS} - \mathrm{SOS}$, $\mathrm{SOS} - \mathrm{Int}$, strict $\tau_\beta^{\mathrm{Int}} < \tau_\beta^{\mathrm{Ising}} < \tau_\beta^{\mathrm{SOS}} < \tau_\beta^{\mathrm{HMSOS}}$) and the enhanced $(2 + 2 p_{\mathrm{bub}} - o_\beta(1))e^{-6\beta}$ lower bound are **conditional** on uniform-in-$n$ $\beta \to \infty$ convergence of finite-$\beta$ monotone-surface local pattern densities to $\mu_0$ (not proved here).
- The exact zero-temperature covariance matrix in physical coordinates is governed by $K_\infty(\theta) = \nabla^2_\theta(-s_\infty(\theta))$ with $\det K_\infty(\theta) = \pi^2 / S^4$ ($S = 1 + \theta_1 + \theta_2$), giving the exact physical-column-height variance prefactor $S^2 / \pi^2$ (e.g., $9/\pi^2$ at slope $(1,1)$, reflecting $\Delta x_3 = S\,\Delta H_{\mathrm{KOS}}$ between vertical column height and diagonal lozenge height). By contrast, any flat-plane limit has $\beta \to \infty$ local height variance $O(e^{-4\beta}) \to 0$.

By **Theorem 4**:
- On the literal finite tilted-Dobrushin boxes of `PC-012300`, non-frozen local fluctuations persist **uniformly as $\beta \to \infty$**, giving an extensive variance lower bound $\frac{1}{L^2}\operatorname{Var}_{\beta,\Lambda_{L,M}}(\sum_x \mathfrak{h}_{\mathrm{filled}}(x)) \ge \frac{\eta_*(\theta)}{216} > 0$ once $\beta \ge \beta_{\mathrm{var}}(\theta)$ and $L \ge L_0(\theta)$ (proved self-containedly via the repaired $\sigma_{\mathcal{I}}^{\setminus S_v}$-measurable event $G_u^{(v)}$, Dobrushin coupling, and plane-only vertical-fiber tail). This distinguishes tilted from flat $(0,0)$ Dobrushin boundary conditions, but does **not** prove roughness (diverging per-site height variance $\operatorname{Var}(\mathfrak{h}(x)) \to \infty$), since bounded local fluctuations of a flat-like surface produce the same $O(L^2)$ variance order for the height sum.
- Notably, Theorem 3's overhang/bubble gaps and Theorem 1's contour constants remain valid in the **isotropic** model ($J = 1$) at explicit finite $\beta$ (e.g. $\beta_{\mathrm{FP}} < 2$, i.e. standard Ising $\beta_{\mathrm{std}} = \beta/2 < 1$), though closing the gap down to $\beta_c \approx 0.4433$ ($\beta_{\mathrm{std},c} \approx 0.22165$) and proving the Dirichlet-box GFF limit remain open.

## 4. What Remains Open

1. Extending the tilted-interface GFF limit from tilted periodic cylinders to the finite-box Dirichlet boundary conditions of `PC-012300` (with boundary-pinned harmonic covariance).
2. Extending the GFF limit from sufficiently large $\beta \ge \beta_0(\delta_0)$ down to every $\beta > \beta_c$ (the bulk critical inverse temperature).
3. Reducing the full-Ising cylinder height cutoff $M_n$ from $\lceil e^{a_*(\beta,\theta) n^2} \rceil$ down to polynomial $M_n = \mathrm{poly}(n)$ (requiring control of weak $\delta$-pinning vs. entropic repulsion near frozen walls for non-monotone interacting interfaces).
4. Effective bounds on the finite-$\beta$ stiffness shift $K_\beta(\theta) - K_\infty(\theta)$ and $\sigma(\beta,\theta) - S(\theta)/\pi$ (currently determined only implicitly by the RG fixed point in `arXiv:2611.16943v2`).
5. Degenerate slopes $(\theta_1, 0)$ with $\theta_1 > 0$.
