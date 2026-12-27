# Quantitative Contour Expansion, Height-Cutoff Bounds, Stiffness Certification, and Extensive Finite-Box Height-Sum Variance for Tilted 3D Ising Interfaces (`PC-012300`, Block `C2`)

**Scope statement (partial result).** This work addresses **PC-012300** (3D Ising collection, Block **C2**: *Tilted interfaces are Gaussian*) for the **isotropic** unit-coupling nearest-neighbor ferromagnetic 3D Ising model
$$\mathbb{P}_{\beta,\Lambda}(\sigma) \propto \exp\!\Big(-\beta \sum_{x \sim y} \mathbf{1}_{\{\sigma(x) \neq \sigma(y)\}}\Big)$$
(matching the convention of Laslier–Lubetzky `arXiv:2611.16943v2`, where standard Ising inverse temperature is $\beta_{\mathrm{std}} = \beta/2$ and a single flipped cube carries weight $e^{-6\beta}$). It does **not** prove the finite-box Dirichlet GFF scaling limit of `PC-012300` nor extend the periodic-cylinder GFF theorem down to $\beta > \beta_c$; both remain open. Effective height models (SOS, HMSOS, dimers) are **never** substituted for the Ising model—they appear only as comparison models separated from the isotropic 3D Ising model by certified $e^{-2\beta}$ gaps.

All numerical constants and tables below are generated and cross-verified deterministically by `verify.sh` (`data/contours_dfs_18.json`, `data/contours_animals_20.json`, `data/exact_finite_boxes.json`, `data/cert_c2.json`), audited by `src/verify_cert.py --tamper` (`19/19` adversarial mutations rejected), and supplemented by `src/check_rev1_thm4.py` (exact counterexample verification and repaired event audit for Theorem 4(a)).

---

## 1. Theorem 1 — Finite-Box Tilted-Dobrushin Decomposition and Explicit Fernández–Procacci Contour Gas

### 1.1. Finite-box geometry (`PC-012300`) and deterministic single-interface uniqueness

Fix slopes $\theta_1, \theta_2 > 0$, box dimensions $L, M \in \mathbb{N}$, and an off-lattice shift $c_0 \in \mathbb{R}$ such that no lattice site $x \in \mathbb{Z}^3$ satisfies $x_3 + \theta_1 x_1 + \theta_2 x_2 = c_0$. Let $\Lambda_{L,M} = \llb 1, L \rrb^2 \times \llb -M, M - 1 \rrb$ and prescribe exterior boundary spins
$$\tau(x) = \begin{cases} +1 & \text{if } x_3 + \theta_1 x_1 + \theta_2 x_2 < c_0, \\ -1 & \text{if } x_3 + \theta_1 x_1 + \theta_2 x_2 > c_0 \end{cases} \qquad (x \in \mathbb{Z}^3 \setminus \Lambda_{L,M}).$$
Set $h_\tau(x_1, x_2) = \lceil c_0 - \theta_1 x_1 - \theta_2 x_2 \rceil$ (so $\tau(x_1, x_2, z) = +1 \iff z < h_\tau(x_1, x_2)$), and assume $M$ is large enough that $-M \le h_\tau(x_1, x_2) \le M$ for every $(x_1, x_2) \in \llb 0, L+1 \rrb^2$. In particular, every bottom exterior face-neighbor ($x_3 = -M-1$) has $\tau = +1$, every top exterior face-neighbor ($x_3 = M$) has $\tau = -1$, and on every lateral column $(x_1, x_2) \in \partial_{\mathrm{lat}}\llb 1, L \rrb^2$ we have $\tau(x_1, x_2, -M-1) = +1$ and $\tau(x_1, x_2, M) = -1$.

Recall the $*$-adjacency (18-neighbor: face- or edge-sharing cubes) and plaquette edge-adjacency conventions of `arXiv:2611.16943v2` §1 and §6.6. Let $E_+ = \{x \notin \Lambda_{L,M} : \tau(x) = +1\}$ and $E_- = \{x \notin \Lambda_{L,M} : \tau(x) = -1\}$. For any spin configuration $\sigma : \mathbb{Z}^3 \to \{\pm 1\}$ agreeing with $\tau$ outside $\Lambda_{L,M}$, let $C_+(\sigma)$ (resp. $C_-(\sigma)$) be the $*$-connected component of $\{x : \sigma(x) = +1\}$ containing $E_+$ (resp. of $\{x : \sigma(x) = -1\}$ containing $E_-$).

**Proposition 1.1 (Deterministic $K \equiv 1$, ground-state area, and droplet-filling bijection).**
1. **Connected exterior phases.** $E_+$ and $E_-$ are each infinite and $6$-connected (hence $*$-connected).
2. **No multiple end-separating surfaces ($K \equiv 1$).** For **every** $\sigma$ agreeing with $\tau$ outside $\Lambda_{L,M}$ and every $\beta > 0$, $C_+(\sigma)$ and $C_-(\sigma)$ are disjoint and share at least one disagreeing plaquette meeting $\Lambda_{L,M}$. In the phase tree of `arXiv:2611.16943v2` (`lem:phase-tree`) on $\mathbb{Z}^3$, the vertices $C_+(\sigma)$ and $C_-(\sigma)$ are at graph distance $1$, joined by a **unique** infinite separating plaquette cochain $\widetilde{\mathcal{I}}(\sigma)$ agreeing with $\mathcal{E}(\tau)$ outside $\Lambda_{L,M}$; write $\mathcal{I}(\sigma) = \widetilde{\mathcal{I}}(\sigma) \cap \mathcal{E}(\Lambda_{L,M})$.
3. **Droplet-filling identity & exact factorization.** Let $\sigma_{\mathcal{I}}$ be the unique spin configuration with disagreement set $\widetilde{\mathcal{I}}(\sigma)$ agreeing with $\tau$ on $\mathbb{Z}^3 \setminus \Lambda_{L,M}$. Then $\sigma_{\mathcal{I}}$ is obtained from $\sigma$ by filling every finite droplet away from $\mathcal{I}(\sigma)$, its column height $\mathfrak{h}_{\mathrm{filled}}(x_1, x_2)$ (signed excess of $+1$ spins over $z = 0$) equals
   $$\mathfrak{h}_{\mathrm{filled}}(x_1, x_2) = \sum_{z \ge 0} \mathbf{1}_{\{\sigma_{\mathcal{I}}(x_1,x_2,z) = +1\}} - \sum_{z < 0} \mathbf{1}_{\{\sigma_{\mathcal{I}}(x_1,x_2,z) = -1\}},$$
   and $\sigma \mapsto (\mathcal{I}(\sigma), \{\gamma_i\})$ is a bijection onto pairs consisting of a valid interface $\mathcal{I}$ and a pairwise compatible collection $\{\gamma_i\}$ of closed finite even $\mathbb{Z}_2$-plaquette cochains (zero-end contours, supported in $\mathcal{E}(\Lambda_{L,M})$) compatible with $\mathcal{I}$ (i.e., sharing no edge with $\mathcal{I}$), satisfying the exact energy identity
   $$\mathcal{H}_{\Lambda_{L,M}}(\sigma) = \mathsf{A}(\mathcal{I}) + \sum_i |\gamma_i|.$$
4. **Exact ground-state area.** For every $\sigma$ agreeing with $\tau$ outside $\Lambda_{L,M}$,
   $$\mathcal{H}_{\Lambda_{L,M}}(\sigma) \ge N_0(\Lambda_{L,M}, \theta) := L^2 + \sum_{x_2=1}^L \big(h_\tau(0, x_2) - h_\tau(L+1, x_2)\big) + \sum_{x_1=1}^L \big(h_\tau(x_1, 0) - h_\tau(x_1, L+1)\big),$$
   with equality if and only if $\sigma$ is a bubble-free monotone surface (single vertical switch per column, $h$ nonincreasing in $x_1$ and $x_2$, agreeing with $h_\tau$ on $\partial_{\mathrm{lat}}\llb 1, L \rrb^2$).

*Proof.*
(1) Any two points $x, y \in E_+$ connect via $6$-neighbor paths descending along $-e_3$ to a horizontal plane $z = -M - 1 - \lceil \theta_1 \max(|x_1|, |y_1|) + \theta_2 \max(|x_2|, |y_2|) + |c_0| \rceil$ lying entirely in $E_+$, and similarly upward in $+e_3$ for $E_-$.

(2) Disjointness is immediate because $\sigma = +1$ on $C_+$ and $-1$ on $C_-$. Fix $y \in \llb 1, L \rrb$ and consider the exterior lateral column $(0, y, z)$, where $\tau(0, y, -M-1) = +1$ and $\tau(0, y, M) = -1$. Choose $z^* = h_\tau(0, y) - 1 \in \llb -M-1, M-1 \rrb$ so that $e_+ = (0, y, z^*) \in E_+$ and $e_- = (0, y, z^*+1) \in E_-$:
- If $z^*, z^*+1 \in \llb -M, M-1 \rrb$, set $x = (1, y, z^*)$ and $x' = (1, y, z^*+1)$ (both in $\Lambda_{L,M}$). If $\sigma(x) = -1$, then $x$ is $*$-adjacent to $e_- \in E_-$ so $x \in C_-$, and the face $(e_+, x)$ joins $C_+$ to $C_-$. If $\sigma(x) = +1$, then $x \in C_+$; either $\sigma(x') = -1$ (so face $(x, x')$ joins $C_+$ to $C_-$), or $\sigma(x') = +1$ (so $x' \in C_+$ and face $(x', e_-)$ joins $C_+$ to $C_-$).
- If $z^* = -M-1$ (so $h_\tau(0, y) = -M$ and $z^* + 1 = -M$), then $x' = (1, y, -M) \in \Lambda_{L,M}$ is face-adjacent to $e_- = (0, y, -M) \in E_-$ and $*$-adjacent to $e_+ = (0, y, -M-1) \in E_+$; either sign of $\sigma(x')$ places a face of $x'$ between $C_+$ and $C_-$.
- Symmetrically, if $z^* + 1 = M$ (so $h_\tau(0, y) = M$ and $z^* = M - 1$), then $x = (1, y, M-1) \in \Lambda_{L,M}$ is face-adjacent to $e_+ \in E_+$ and $*$-adjacent to $e_- \in E_-$, so a face of $x$ joins $C_+$ to $C_-$.

In every case $C_+(\sigma)$ and $C_-(\sigma)$ share a plaquette meeting $\Lambda_{L,M}$, so they are adjacent in the phase tree on $\mathbb{Z}^3$. Since the phase tree has no cycles, there is a unique separating edge $\widetilde{\mathcal{I}}(\sigma)$ between them, and no additional separating surface can exist ($K \equiv 1$).

(3) Every connected component $\gamma$ of $\mathcal{E}(\sigma) \setminus \widetilde{\mathcal{I}}(\sigma)$ is a finite closed even $\mathbb{Z}_2$-plaquette cochain lying in $\mathcal{E}(\Lambda_{L,M})$ and cutting off a finite subtree of the phase tree containing neither $E_+$ nor $E_-$ (so $\gamma$ shares no edge with $\widetilde{\mathcal{I}}(\sigma)$ and its unique finite mod-$2$ filling $V(\gamma) \subset \Lambda_{L,M}$ is disjoint from the exterior). Toggling the finite fillings $V(\gamma_i)$ modulo $2$ recovers $\sigma$ from $\sigma_{\mathcal{I}}$ bijectively, and because the $\gamma_i$ and $\mathcal{I}$ are pairwise edge-disjoint (hence plaquette-disjoint), disagreement counts add identically: $\mathcal{H}_{\Lambda_{L,M}}(\sigma) = \mathsf{A}(\mathcal{I}) + \sum_i |\gamma_i|$. The height identity matches `def:height-function-in-models` identically.

(4) Every column $(x_1, x_2) \in \llb 1, L \rrb^2$ runs from $+1$ at $z = -M-1$ to $-1$ at $z = M$, forcing at least $1$ horizontal disagreeing bond ($L^2$ total). For each $x_2 \in \llb 1, L \rrb$ and each $z$ with $h_\tau(L+1, x_2) \le z < h_\tau(0, x_2)$, we have $\tau(0, x_2, z) = +1$ and $\tau(L+1, x_2, z) = -1$ (and $z \in \llb -M, M-1 \rrb$), forcing at least $1$ disagreeing $x_1$-bond at height $z$; summing gives $\sum_{x_2=1}^L (h_\tau(0, x_2) - h_\tau(L+1, x_2))$. Symmetrically for $x_2$-bonds. Equality forces exactly $1$ vertical switch per column (defining $h(x_1, x_2)$) and exactly $1$ horizontal switch per row/height between $h_\tau(L+1, x_2)$ and $h_\tau(0, x_2)$, i.e., $h$ nonincreasing in $x_1$ and $x_2$ with boundary $h_\tau$. Conversely, every such monotone surface achieves equality. $\square$

*(Remark: Note the subtle boundary-height case $z^* = -M-1$ handled above; in the finite-box verification `src/exact_finite_boxes.py`, all $4 \times 65{,}536 = 262{,}144$ spin configurations satisfy $K \equiv 1$, exact energy factorization, and exact $N_0$, whereas the horizontal-floor tilted periodic cylinder `cyl_horiz_n2_Th11_M2` exhibits $40$ configurations with $K \ge 3$; on `cyl_tilted_n2_Th11_M2`, $M = 2$ is thin enough that diagonal $*$-adjacency shorts out $K \ge 3$.)*

---

### 1.2. Exact closed-contour counts, Kraft parity-DFS bound, and diameter inequality

Let $c_m$ (resp. $e_m$) denote the number of finite edge-connected closed even $\mathbb{Z}_2$-plaquette cochains $\gamma$ in $\mathbb{Z}^3$ of area $|\gamma| = m$ containing a fixed plaquette $p_0$ (resp. a fixed lattice edge $e_0$). Note that every edge $e \in E(\gamma)$ has $\deg_\gamma(e) \in \{2, 4\}$.

**Lemma 1.2 (Edge-incompatibility, edge-plaquette ratio, and exact diameter bounds).**
1. Two closed contours $\gamma, \gamma'$ are incompatible (share a plaquette or edge-adjacent plaquettes) **if and only if** $E(\gamma) \cap E(\gamma') \neq \emptyset$.
2. $|E(\gamma)| \le 2|\gamma|$ for every closed contour $\gamma$, and $e_m \le 2 c_m$ for every $m \ge 6$.
3. On $\mathbb{Z}^3$ and every finite box $\Lambda_{L,M}$, every closed connected contour $\gamma$ with finite mod-$2$ filling $V(\gamma)$ satisfies
   $$\operatorname{diam}_\infty(V(\gamma)) \le \left\lfloor \frac{|\gamma| - 6}{4} \right\rfloor.$$
   Consequently, any chain of pairwise incompatible contours $\gamma_1, \dots, \gamma_j$ connecting cube sets $A$ and $B$ at $\ell_\infty$-distance $r = \operatorname{dist}_\infty(A, B) \ge 1$ satisfies $\sum_{i=1}^j |\gamma_i| \ge 4r - 2$.
4. On any tilted periodic cylinder $\mathbb{T}_n \times \llb -M_n, M_n - 1 \rrb$ ($n \ge 2$):
   - every zero-end contour $\gamma$ (winding or non-winding) satisfies $\operatorname{span}_{x_3}(V(\gamma)) \le \lfloor (|\gamma| - 4)/2 \rfloor$, and any winding zero-end contour has $|\gamma| \ge 2n$;
   - for $n \ge (m_{\max} + 6)/4$, every contour of area $m \le m_{\max}$ embeds isometrically (preserving all edge-adjacencies) into $\mathbb{Z}^3$, so its exact counts coincide with $e_m, c_m$.

*Proof.*
(1) If $p \in \gamma$ equals $p' \in \gamma'$, all $4$ edges of $p$ lie in $E(\gamma) \cap E(\gamma')$. If $p, p'$ share an edge $e$, then $e \in E(\gamma) \cap E(\gamma')$. Conversely, any $e \in E(\gamma) \cap E(\gamma')$ belongs to some $p \in \gamma$ and $p' \in \gamma'$, which are equal or share $e$.

(2) Double-counting incidences $(e, p)$ with $e \subset p \in \gamma$: $4|\gamma| = \sum_{e \in E(\gamma)} \deg_\gamma(e) \ge 2|E(\gamma)|$, giving $|E(\gamma)| \le 2|\gamma|$. Averaging over translation classes of contours of size $m$ by cubic symmetry yields $e_m = \frac{1}{3}\sum_{[\gamma]:|\gamma|=m} |E(\gamma)| \le \frac{2}{3}\sum_{[\gamma]:|\gamma|=m} |\gamma| = 2 c_m$.

(3) Project $V = V(\gamma)$ onto any coordinate axis (say $x_1$). For every integer $t \in [x_{1,\min}(V), x_{1,\max}(V)]$, the slice $V_t = \{(x_2, x_3) : (t, x_2, x_3) \in V\}$ is nonempty (otherwise $\gamma$ would disconnect across $x_1 = t$!). Every nonempty finite subset of $\mathbb{Z}^2$ has boundary perimeter $\ge 4$, contributing at least $4$ plaquettes in slice $t$, and the extreme slices $x_{1,\min}, x_{1,\max}$ contribute at least $1$ left and $1$ right $x_1$-plaquette. Hence $|\gamma| \ge 4(x_{1,\max} - x_{1,\min} + 1) + 2 = 4(x_{1,\max} - x_{1,\min}) + 6$. For a chain $\gamma_1, \dots, \gamma_j$ connecting $A$ to $B$, consecutive fillings share an edge so their $\ell_\infty$ gap is $\le 1$, and $A, B$ are at $\ell_\infty$ gap $\le 1$ from $V_1, V_j$; thus
$$r \le \sum_{i=1}^j \left(\frac{m_i - 6}{4} + 1\right) + 1 = \frac{1}{4}\sum_{i=1}^j m_i - \frac{j}{2} + 1 \le \frac{1}{4}\sum_{i=1}^j m_i + \frac{1}{2} \implies \sum_{i=1}^j m_i \ge 4r - 2.$$
(Exact tightness: $r = 2$ with a single cube $m_1 = 6$, and $r = 3$ with a $1 \times 1 \times 2$ domino $m_1 = 10$.)

(4) For a zero-end contour on $\mathbb{T}_n \times \mathbb{Z}$, each $x_3$-slice $V_t$ inside the fundamental domain $\llb 1, n \rrb^2$ for $t \in [x_{3,\min}, x_{3,\max}]$ is nonempty and proper (a full slice would separate floor from ceiling), hence has at least $2$ interior vertical boundary plaquettes (edge-connectivity of the grid $\llb 1, n \rrb^2$ is $2$); adding the extreme top and bottom horizontal faces gives $|\gamma| \ge 2(x_{3,\max} - x_{3,\min} + 1) + 2 = 2\,\operatorname{span}_{x_3}(V) + 4$. A winding zero-end contour meets every slice perpendicular to its winding direction in a nonempty proper set, contributing $\ge 2$ plaquettes per slice, hence $|\gamma| \ge 2n$. By (3), if $m \le m_{\max}$ and $n \ge (m_{\max} + 6)/4$, then $\operatorname{diam}_\infty(V) \le (m_{\max} - 6)/4 \le n - 3$, so extreme vertices along any horizontal coordinate remain at torus distance $\ge 2$ and no self-collision occurs. $\square$

**Lemma 1.3 (Exact Kraft parity-DFS upper bound — zero Stirling, zero polynomial prefactor).**
For any $p, q \in (0, 1)$ and $x > 0$ satisfying the four inequalities
$$xp \le \frac{q}{3}, \qquad x^2 p^2 \le 1 - p, \qquad x^3 p^2 \le 1 - q, \qquad xp^2 \le 1,$$
every even $m \ge 6$ satisfies (uniformly on $\mathbb{Z}^3$, every finite box $\Lambda_{L,M}$, and every tilted cylinder $\mathbb{T}_n \times \llb -M_n, M_n - 1 \rrb$ with $n \ge 2$):
$$c_m \le x^{-1} \alpha^m, \qquad e_m \le 2 x^{-1} \alpha^m, \qquad \alpha := (xp^2)^{-1}.$$
In particular, the exact rational certificate $(p, q, x) = (4481/5000,\; 963/1000,\; 3581/10000)$ (verified in `src/certify_c2.py` and `src/verify_cert.py`) yields $\alpha < 3.4769$ and $2 x^{-1} < 5.5851$.

*Proof.* Start with $A = \{p_0\}$, $D = \emptyset$, and no resolved edges. Repeatedly pick the lexicographically smallest unresolved edge $e$ incident to $A$, let $U(e) = \{p \ni e : p \notin A \cup D\}$, and sample a subset $S \subseteq U(e)$ with $|S| \equiv \deg_A(e) \pmod 2$ as follows:
- $\deg_A(e) = 4$: take $S = \emptyset$ with probability $1$ (count $t_{4f}$);
- $\deg_A(e) = 3$: if $|U(e)| = 1$, take $S = U(e)$ with probability $1$ ($t_{1f}$); else abort;
- $\deg_A(e) = 2$: if $|U(e)| = 2$, take $\emptyset$ with prob. $p$ ($t_0$) and $U(e)$ with prob. $1-p$ ($t_2$); if $|U(e)| \le 1$, take $\emptyset$ with prob. $1 \ge p$ ($t_0$);
- $\deg_A(e) = 1$: if $|U(e)| = 3$, take each singleton with prob. $q/3$ ($t_1$) and $U(e)$ with prob. $1-q$ ($t_3$); if $|U(e)| = 2$, take each singleton with prob. $1/2 \ge q/3$ ($t_1$); if $|U(e)| = 1$, take $U(e)$ with prob. $1 \ge q/3$ ($t_1$); else abort.

Update $A \leftarrow A \cup S$, $D \leftarrow D \cup (U(e) \setminus S)$, and mark $e$ resolved; terminate when all edges incident to $A$ are resolved. Every edge-connected closed even cochain $\gamma \ni p_0$ corresponds to a unique non-aborting execution path ($S = \gamma \cap U(e)$); by connectivity and resolution of all edges of $A$, $A = \gamma$ at termination. Distinct contours yield disjoint events, so $\sum_{\gamma \ni p_0, |\gamma|=m} \mathbb{P}(\gamma) \le 1$. Counting plaquettes and edge-plaquette incidences gives
$$m - 1 = t_1 + 2t_2 + 3t_3 + t_{1f}, \qquad 2m = t_0 + t_1 + 2t_2 + 2t_3 + 2t_{1f} + 2t_{4f}.$$
The four inequalities (together with $p^2 \le 1$ for $t_{4f}$) give term-by-term
$$\mathbb{P}(\gamma) \ge p^{t_0}(1-p)^{t_2}(q/3)^{t_1}(1-q)^{t_3} \ge x^{t_1 + 2t_2 + 3t_3 + t_{1f}} p^{t_0 + t_1 + 2t_2 + 2t_3 + 2t_{1f} + 2t_{4f}} = x^{m-1} p^{2m}.$$
Summing over $\gamma$ yields $c_m \le x^{-1}(xp^2)^{-m}$, and Lemma 1.2(2) gives $e_m \le 2 x^{-1}(xp^2)^{-m}$. $\square$

**Lemma 1.4 (Cavity-free bijection for $m \le 26$, cross-verified counts).**
For every closed edge-connected contour $\gamma$ in $\mathbb{Z}^3$ of area $|\gamma| \le 26$, its finite mod-$2$ filling $V = V(\gamma)$ is a finite $18$-connected set of unit cubes whose complement $\mathbb{Z}^3 \setminus V$ has zero finite face-connected components (cavities). Indeed, a single cavity cube $c$ must share all $6$ faces with $V$ (so $|V| \ge 6$); by the Loomis–Whitney isoperimetric inequality, $|\partial(V \cup \{c\})| \ge \lceil 6 \cdot 7^{2/3} \rceil_{\mathrm{even}} = 22$, forcing $|\partial V| \ge 22 + 6 = 28 > 26$. Moreover, for $m \le 20$ we have $|V| \le 5$: any $V$ with $|V| = 6$ has projection areas $(A_{xy}, A_{yz}, A_{zx})$ satisfying $A_{xy}A_{yz}A_{zx} \ge 36$ (Loomis–Whitney) and $|\partial V| \ge 2(A_{xy}+A_{yz}+A_{zx})$. If $A_{xy}+A_{yz}+A_{zx} \le 10$, then $(A_{xy}, A_{yz}, A_{zx})$ must be a permutation of $(3,3,4)$; assuming $A_{xy} = A_{yz} = 3$ gives $\le 2$ distinct $y$-coordinates (since $3$ distinct $y$-values with row maxima summing to $3$ would force $|V| = A_{xy} = 3$). If all $3$ active $(x,y)$-columns share a single $y$-value, then $A_{zx} = |V| = 6 > 4$, impossible. Otherwise there are $2$ distinct $y$-values, with one row of max column-cardinality $1$ and one of max column-cardinality $2$. Distributing the $3$ active $(x,y)$-columns between those two rows yields $|V| \le \max(1 + 2 + 2,\; 1 + 1 + 2) = 5 < 6$, a contradiction. Thus $|\partial V| \ge 22$ for all $|V| = 6$ (attained by $2 \times 3 \times 1$), and $|\partial V| \ge \lceil 6 \cdot |V|^{2/3} \rceil_{\mathrm{even}} \ge 22$ for all $|V| \ge 7$.

This yields two completely independent zero-float C++17 enumerators:
- **Method A (`src/enum_contours_dfs.cpp`):** exact edge-parity DFS rooted at $e_0$ and at $p_0$ ($m \le 18$);
- **Method B (`src/enum_contours_animals.cpp`):** Redelmeier enumeration of canonical $18$-connected cube animals ($m \le 20$, $|V| \le 5$), computing $N_m$, $e_m = \frac{1}{3}\sum |E(\partial V)|$, and $c_m = \frac{m}{3} N_m$.

Both agree identically across all $m \in \{6, 8, 10, 12, 14, 16, 18\}$ (verified in `src/verify_cert.py`, `data/cert_c2.json`). Exact hand-checks: $m=6$: $N_6=1$ (single cube, $e_6=4, c_6=2$); $m=8$: $0$; $m=10$: $N_{10}=3$ (3 dominoes, $e_{10}=20, c_{10}=10$); $m=12$: $N_{12}=6$ (6 edge-sharing cube pairs, $e_{12}=46, c_{12}=24$).

---

### 1.3. Fernández–Procacci convergence, explicit constants, and bulk decoupling

By Fernández–Procacci (2007, `arXiv:math-ph/0605041v2`, Theorem 1, Eq. `(r.3)`), for polymer activities $\rho_\gamma = e^{-\beta|\gamma|}$, if $\mu_\gamma > 0$ satisfies $\rho_{\gamma_0}\,\Xi_{\mathcal{N}^*_{\gamma_0}}(\boldsymbol{\mu}) \le \mu_{\gamma_0}$ for every contour $\gamma_0$, then the pinned cluster series $\Pi_{\gamma_0}(\boldsymbol{\rho}) = 1 + \sum_{n \ge 1} \frac{1}{n!} \sum_{(\gamma_1,\dots,\gamma_n)} |\phi^T(\gamma_0,\gamma_1,\dots,\gamma_n)| \prod_{i=1}^n \rho_{\gamma_i}$ converges and satisfies $\rho_{\gamma_0}\Pi_{\gamma_0}(\boldsymbol{\rho}) \le \mu_{\gamma_0}$.

Because pairwise compatible contours $\{\gamma_1, \dots, \gamma_n\}$ incompatible with $\gamma_0$ must hit **pairwise distinct** edges of $E(\gamma_0)$ (Lemma 1.2(1)), setting $\mu_\gamma = e^{-(\beta - a)|\gamma|}$ and defining
$$S_e(\beta, a) := \sum_{m \ge 6\text{ even}} e_m\,e^{-(\beta - a)m}$$
yields the edge-disjoint product bound
$$\Xi_{\mathcal{N}^*_{\gamma_0}}(\boldsymbol{\mu}) \le \prod_{e \in E(\gamma_0)} \Big(1 + \sum_{\gamma \ni e} \mu_\gamma\Big) \le \big(1 + S_e(\beta, a)\big)^{|E(\gamma_0)|} \le \big(1 + S_e(\beta, a)\big)^{2|\gamma_0|}.$$
Thus **$\rho_{\gamma_0}\Xi_{\mathcal{N}^*_{\gamma_0}}(\boldsymbol{\mu}) \le \mu_{\gamma_0}$ holds whenever $S_e(\beta, a) \le e^{a/2} - 1$**.

**Theorem 1 (Explicit contour-gas bounds on all finite boxes and tilted cylinders).**
Let $S_e^{\mathrm{ub}}(\beta, a)$ be the certified Arb upper bound combining exact $e_m$ ($m \le 18$) with the Lemma 1.3 Kraft tail ($m \ge 20$). Define $U_{\beta,\Lambda}(\mathcal{I}) = \log \Xi_{\beta,\Lambda}^{(1)}(\mathcal{I}) - \log Z_\Lambda^0$ on any finite tilted-Dobrushin box $\Lambda_{L,M}$ or tilted periodic cylinder $\mathbb{T}_n \times \llb -M_n, M_n - 1 \rrb$ ($n \ge 6$).
1. **Convergence & exact $O(e^{-6\beta})$ potential bounds:** For every $\beta \ge \beta_{\mathrm{FP}}$ (exact certified value in `data/cert_c2.json`, tabulated alongside our own illustrative Kotecký–Preiss benchmark using $C_0 = 11e, a = 1, w = e^{-3\beta/4}$, degree bound $13$ — note `arXiv:2611.16943v2` itself states no numerical threshold), choosing any $a > 0$ with $S_e^{\mathrm{ub}}(\beta, a) \le e^{a/2} - 1$ yields absolute convergence of the cluster expansion uniformly in $\mathcal{I}$, $L, M$, $n$, and $(\theta_1, \theta_2)$, with
   $$|U_{\beta,\Lambda}(\mathcal{I})| \le \epsilon_\beta\,\mathsf{A}(\mathcal{I}), \qquad |U_{\beta,\Lambda}(\mathcal{I}) - U_{\beta,\Lambda}(\mathcal{I}')| \le \epsilon_\beta\,|\mathcal{I} \triangle \mathcal{I}'|, \qquad \epsilon_\beta := 2 S_e^{\mathrm{ub}}(\beta, a) = (8 + o_\beta(1)) e^{-6\beta}.$$
   *(Using $|U_{\beta,\Lambda}(\mathcal{I})| \le \sum_{k \ge 1} \frac{1}{k!}\sum_{\exists i\,\gamma_i \not\sim \mathcal{I}} |\phi^T(\boldsymbol{\gamma})| e^{-\beta\sum |\gamma_i|}$, choosing a root $\gamma_0$ hitting some $e \in E(\mathcal{I})$ gives factor $k/k! = 1/(k-1)!$, bounded by $|E(\mathcal{I})| \sum_{\gamma_0 \ni e} \rho_{\gamma_0}\Pi_{\gamma_0}(\boldsymbol{\rho}) \le 2\mathsf{A}(\mathcal{I}) S_e(\beta, a)$; for $U(\mathcal{I}) - U(\mathcal{I}')$, anchor at $e \in E(\mathcal{I} \triangle \mathcal{I}')$, giving $\le 2|\mathcal{I} \triangle \mathcal{I}'| S_e(\beta, a)$.)*
2. **Enlarged-activity wall-distance decay:** For any $a_w, \delta > 0$ satisfying $S_e^{\mathrm{ub}}(\beta, a_w + \delta) \le e^{\delta/2} - 1$, applying Fernández–Procacci Theorem 1 to enlarged activities $\tilde{\rho}_\gamma = e^{-(\beta - a_w)|\gamma|}$ with $\tilde{\mu}_\gamma = e^{-(\beta - a_w - \delta)|\gamma|}$ gives, for any domain $\Lambda$ and any interface $\mathcal{I}$ whose plaquettes lie at $\ell_\infty$-distance $\ge r \ge 1$ from the boundary $\partial \Lambda$ (lateral walls in $\Lambda_{L,M}$, or floor/ceiling in a cylinder with $r \le n/2$):
   $$|U_{\beta,\Lambda}(\mathcal{I}) - U_{\beta,\infty}(\mathcal{I})| \le 2\mathsf{A}(\mathcal{I})\,(e^{\delta/2} - 1)\,e^{-a_w(4r - 2)}.$$
   (For unrestricted $r$ on a tilted periodic cylinder, replace $4r - 2$ by $2r - 2$ via Lemma 1.2(4).)
3. **Explicit spin-kernel locality & mixing (quantifying `prop:ising-contour-kernel`):** Define
   $$B_{\mathrm{mix}}(\beta, c_{\mathrm{loc}}) := 2 \sum_{m \ge 6\text{ even}} m\,e_m\,e^{-(\beta - c_{\mathrm{loc}})m}.$$
   Whenever $B_{\mathrm{mix}}(\beta, c_{\mathrm{loc}}) \le 1/2$ (certified threshold $\beta_{\mathrm{mix}}$ in `data/cert_c2.json`), the two-copy alternating-path tail satisfies (for any finite set of cubes $A$ and distance $s \ge 1$)
   $$\mathbb{P}(\exists\text{ alternating path from } A \text{ of total size } \ge s) \le C_{\mathrm{start}}(\beta, c_{\mathrm{loc}})\,|A|\,e^{-c_{\mathrm{loc}} s},$$
   where $C_{\mathrm{start}}(\beta, c_{\mathrm{loc}}) = 4 \sum_{m \ge 6} (2\lfloor (m-6)/4 \rfloor + 1)^3 c_m e^{-(\beta - c_{\mathrm{loc}})m}$ (using $2$ initial copy colors and $\sum_{j \ge 1} B_{\mathrm{mix}}^{j-1} \le 2$). Combined with Lemma 1.2(3), for every finite box $\Lambda_{L,M}$ and any window $A \subset \Lambda_{L,M}$ at $\ell_\infty$-distance $r$ from $\partial\Lambda_{L,M}$,
   $$\|\mathcal{K}_{\Lambda_{L,M}}(\mathcal{I})|_A - \mathcal{K}(\mathcal{I})|_A\|_{\mathrm{TV}} \le C_{\mathrm{start}}(\beta, c_{\mathrm{loc}})\,|A|\,e^{-c_{\mathrm{loc}}(4r - 2)},$$
   and similarly for $\|\mathcal{K}(\mathcal{I})|_A - \mathcal{K}(\mathcal{I}')|_A\|_{\mathrm{TV}}$ and $|\operatorname{Cov}_{\mathcal{K}(\mathcal{I})}(f, g)|$ (with $|A| + |B|$ and $r = \operatorname{dist}_\infty(A, B)$).
4. **Explicit multiple-surface threshold (quantifying `prop:ising-multiple-surfaces`):** On a tilted periodic cylinder with $M_n \le \lceil e^{b n^2} \rceil$ and $\theta_1, \theta_2 > 0$ (so $N_0 = n^2(1+\theta_1+\theta_2) > n^2$), Lemma 1.3 gives $\sum_{m \ge N_0} c_m e^{-\beta m} \le x^{-1} (\alpha e^{-\beta})^{N_0} / (1 - \alpha^2 e^{-2\beta})$, so $\mathbb{P}(K \ge 3) \le C V_\Lambda^2 e^{-2(\beta - \ln\alpha) N_0} = O(e^{-c n^2})$ for every $\beta \ge \beta_{\mathrm{ms}}(b)$ where $\alpha e^{-\beta} < e^{-b}$.

*(Exact certified numerical table inserted in Section 5 below from `data/cert_c2.json`.)*

---

## 2. Theorem 2 — Quantitative Cylinder Height Cutoff and Sharpened One-Step Excess Exponent

### 2.1. Explicit height-cutoff bound improving `prop:ising-joint-cutoff`

In `arXiv:2611.16943v2`, `prop:ising-joint-cutoff` requires $\lceil e^{a n^2} \rceil \le M_n \le \lceil e^{b n^2} \rceil$ with an unquantified $a > 0$ obeying $C\epsilon_\beta N_0 \le a n^2 / 2$.

**Theorem 2(a) (Explicit $O(e^{-6\beta})$ height-cutoff exponent for horizontal and tilted floors/ceilings).**
For every $\beta \ge \max(\beta_{\mathrm{FP}}, \beta_{\mathrm{mix}}, \beta_{\mathrm{ms}}(b))$, any compact slope range $\theta_1, \theta_2 \in [\delta_0, \delta_0^{-1}]$, and any $\eta > 0$, define
$$\epsilon_{\mathrm{wall}}^{\mathrm{horiz}}(\beta, a) := (8 e^{6a} - 4) e^{-6\beta} + 2 S_e^{\ge 10,\mathrm{ub}}(\beta, a), \qquad \epsilon_{\mathrm{wall}}^{\mathrm{tilt}}(\beta, a) := \epsilon_{\mathrm{wall}}^{\mathrm{horiz}}(\beta, a) + 2 e^{-6\beta} = (8 e^{6a} - 2) e^{-6\beta} + 2 S_e^{\ge 10,\mathrm{ub}}(\beta, a),$$
where $a > 0$ satisfies $S_e^{\mathrm{ub}}(\beta, a) \le e^{a/2} - 1$. Writing $\epsilon_{\mathrm{wall}} = \epsilon_{\mathrm{wall}}^{\mathrm{horiz}}$ for horizontal floors/ceilings and $\epsilon_{\mathrm{wall}} = \epsilon_{\mathrm{wall}}^{\mathrm{tilt}}$ for tilted floors/ceilings, for any sequence of heights satisfying
$$\left\lceil \exp\!\big((1 + \eta)(1 + \theta_1 + \theta_2)\,\epsilon_{\mathrm{wall}}(\beta, a)\,n^2\big) \right\rceil \le M_n \le \left\lceil e^{b n^2} \right\rceil$$
(and $\beta$ large enough that $\mathbb{E}_0[\mathsf{A}(\mathcal{I})] \le (1 + \eta/4) N_0$), the rooted erased interface $\mathcal{I}$ and spins in any fixed window $A$ are within $o(1)$ in total variation of $(\mu_n^{U_{\beta,\Gamma}}, \mathcal{K}_\Gamma(\mathcal{I}))$. In particular, combining with `arXiv:2611.16943v2` `thm:ising-gff-complete` (and `rem:tilted-floors-ceilings`), the full-plane anisotropic GFF limit in $H^{-s}_{\mathrm{loc}}(\mathbb{R}^2)$ holds throughout this explicitly widened cylinder height range.

*Proof.*
To avoid any sign-cancellation assumption at $m \ge 10$, we bound the absolute cluster difference $|U_{\beta,\Lambda}(\mathcal{I}+k) - U_{\beta,\Gamma}(\mathcal{I})|$ by summing $|\phi^T(X)|/|X|!\,e^{-\beta m_X}$ over clusters touching $\mathcal{I}+k$ that contain at least one contour meeting the frozen floor/ceiling (using Theorem 1(1) with $a > 0$ satisfying $S_e^{\mathrm{ub}}(\beta, a) \le e^{a/2} - 1$):
- For singleton clusters ($k = 1$) with $|\gamma_0| = 6$: on a **horizontal** floor/ceiling (with $M_n \ge 2$), every lattice edge lies in either a constant-$z$ layer or between consecutive $z$-layers, so at most $2$ of its $4$ incident cubes are frozen, contributing at most $2 |E(\mathcal{I})| e^{-6\beta} \le 4 e^{-6\beta}\mathsf{A}(\mathcal{I})$. On a **tilted** staircase floor/ceiling, every plaquette of an allowed $\mathcal{I}+k$ borders at least one free cube, so every edge $e \in E(\mathcal{I}+k)$ meets at most $3$ frozen cubes, contributing at most $3 |E(\mathcal{I})| e^{-6\beta} \le 6 e^{-6\beta}\mathsf{A}(\mathcal{I})$.
- For non-singleton clusters ($k \ge 2$) rooted at a cube $|\gamma_0| = 6$: at most $4$ cubes meet each edge $e \in E(\mathcal{I}+k)$, and each contributes $\rho_{\gamma_0}(\Pi_{\gamma_0}(\boldsymbol{\rho}) - 1) \le \mu_{\gamma_0} - \rho_{\gamma_0} = (e^{6a} - 1) e^{-6\beta}$, giving at most $4 |E(\mathcal{I})|(e^{6a} - 1) e^{-6\beta} \le 8(e^{6a} - 1) e^{-6\beta}\mathsf{A}(\mathcal{I})$.
- For clusters rooted at $|\gamma_0| \ge 10$: Theorem 1(1) contributes at most $2\mathsf{A}(\mathcal{I}) S_e^{\ge 10,\mathrm{ub}}(\beta, a)$.

Adding the three contributions yields $|U_{\beta,\Lambda}(\mathcal{I}+k) - U_{\beta,\Gamma}(\mathcal{I})| \le \epsilon_{\mathrm{wall}}(\beta, a)\,\mathsf{A}(\mathcal{I})$, with $\epsilon_{\mathrm{wall}}^{\mathrm{horiz}} = (8 e^{6a} - 4) e^{-6\beta} + 2 S_e^{\ge 10,\mathrm{ub}}(\beta, a) = (4 + o_\beta(1)) e^{-6\beta}$ (certified in `data/cert_c2.json`) and $\epsilon_{\mathrm{wall}}^{\mathrm{tilt}} = \epsilon_{\mathrm{wall}}^{\mathrm{horiz}} + 2 e^{-6\beta} = (6 + o_\beta(1)) e^{-6\beta}$ (since $a \to 0$ as $\beta \to \infty$).
- **Inner band ($j_k \ge r_n = \lceil \frac{4\log n + 2 a_w + 2}{4 a_w} \rceil$):** Instead of the $1$-Lipschitz bound of `arXiv:2611.16943v2`, factor out $e^{U_{\beta,\Gamma}(\mathcal{I})}$:
  $$|e^{U_{\beta,\Lambda}(\mathcal{I}+k)} - e^{U_{\beta,\Gamma}(\mathcal{I})}| = e^{U_{\beta,\Gamma}(\mathcal{I})}\,\big|e^{U_{\beta,\Lambda}(\mathcal{I}+k) - U_{\beta,\Gamma}(\mathcal{I})} - 1\big|.$$
  By Theorem 1(2), $|U_{\beta,\Lambda}(\mathcal{I}+k) - U_{\beta,\Gamma}(\mathcal{I})| \le 2\mathsf{A}(\mathcal{I})(e^{\delta/2}-1) e^{-a_w(4 j_k - 2)} \le C / n^2$ on $\{\mathsf{A}(\mathcal{I}) \le C_0 N_0\}$ (whose complement has $\mu_n^U$-probability $O(e^{-c n^2})$), so the inner band contributes total-variation error $O(n^{-2})$ with **no** $e^{+\epsilon_\beta N_0}$ loss.
- **Outer band ($j_k < r_n$, plus missing shifts from $|J| \neq 2M_n$):** There are at most $2(2 H_n + r_n) = O(n)$ such shifts (for horizontal floors; $2 r_n = O(\log n)$ for tilted floors). On each outer shift, using $U_{\beta,\Lambda}(\mathcal{I}+k) - U_{\beta,\Gamma}(\mathcal{I}) \le \epsilon_{\mathrm{wall}}(\beta, a)\,\mathsf{A}(\mathcal{I})$,
  $$\frac{\sum_{\mathcal{I}} e^{-\beta E(\mathcal{I}) + U_{\beta,\Gamma}(\mathcal{I})} \sum_{k \in J_{\mathrm{outer}}} e^{U_{\beta,\Lambda}(\mathcal{I}+k) - U_{\beta,\Gamma}(\mathcal{I})}}{2 M_n Z} \le \frac{2 H_n + r_n}{M_n}\,\mathbb{E}_{\mu_n^U}\!\left[e^{\epsilon_{\mathrm{wall}}(\beta, a)\,\mathsf{A}(\mathcal{I})}\right].$$
  Splitting on $\{\mathsf{A}(\mathcal{I}) \le (1 + \eta/2) N_0\}$ (and bounding the tail via `prop:physical-interface-law`, which evaluates `prop:positive-budget` at $t = \beta/2 - \epsilon_\beta$ and therefore yields $\mathbb{E}_0[e^{\beta E/2} \mid \varphi] \le e^{(2\epsilon_\beta + \epsilon_{\beta/2-\epsilon_\beta}^{\mathrm{I}}) N_0} \le e^{C e^{-\beta/50} N_0}$ under the exact-decay Theorem 2(b) exponent $\lambda = 1/25$, or $e^{C e^{-\beta/26} N_0}$ under the weakened-decay $\lambda = 1/13$ remark), the tail satisfies $\mathbb{E}_{\mu_n^U}[e^{\epsilon_{\mathrm{wall}}\mathsf{A}}\mathbf{1}_{E > (\eta/2)N_0}] \le e^{\epsilon_{\mathrm{wall}} N_0 - (\beta/2 - \epsilon_{\mathrm{wall}})(\eta/2)N_0} e^{C e^{-\beta/50} N_0}$ (negligible for large $\beta$ since $\epsilon_{\mathrm{wall}} = O(e^{-6\beta})$ and $C e^{-\beta/50} \ll \beta\eta/4$), while the main term is $O\!\big(\frac{n}{M_n} e^{(1 + \eta/2)\epsilon_{\mathrm{wall}}(\beta, a) N_0}\big) = O(n e^{-\frac{\eta}{2}\epsilon_{\mathrm{wall}} N_0}) \to 0$. The fixed spin window $A$ follows identically from Theorem 1(3) on the inner band ($j_k \ge r_n + C_A$). $\square$

### 2.2. Sharpened one-step excess exponent (improving `cor:activities` & `cor:mixed-pressure`)

In `arXiv:2611.16943v2` `prop:correct-count` (lines 1781 and 1841–1842), the unweakened bound is
$$N_h(D, E) \le 2^{3E} \cdot 2^{36E} \binom{2\mathsf{A}_h(D^\dagger) + 14E}{12E} = 2^{39E} \binom{2\mathsf{A}_h(D^\dagger) + 14E}{12E},$$
which `arXiv:2611.16943v2` weakened to $2^{64E}\binom{2\mathsf{A}_h(D^\dagger)+16E}{16E}$ and then evaluated at $t = e^{-\beta/64}$.

**Theorem 2(b) (Sharper exact-decay exponent $\lambda < 1/24$ in `cor:activities` and weakened-decay remark at $\lambda = 1/13$).**
Applying the binomial inequality $\binom{2a + 14E}{12E} \le t^{-12E}(1 + t)^{2a + 14E} \le e^{2ta}\,t^{-12E}\,e^{14tE}$ directly to the unweakened bound yields, for any $\lambda \in (0, 1/12)$ with $t = e^{-\lambda \beta}$,
$$N_h(D, E)\,e^{-\beta E} \le e^{2ta}\,\exp\!\Big[\big(39\ln 2 + 14 e^{-\lambda\beta} - (1 - 12\lambda)\beta\big) E\Big].$$
1. **Exact `cor:activities` decay $e^{-\beta|D|}$ (requires $\lambda < 1/24$).** To retain the per-excess decay $e^{-\beta E / 2}$ (so that summing over even $E \ge 2|D|$ gives $\sum_{E \ge 2|D|\text{ even}} e^{-\beta E/2} = e^{-\beta|D|}/(1 - e^{-\beta}) \le 2 e^{-\beta|D|}$ for $\beta \ge \ln 2$), we require
   $$39\ln 2 + 14 e^{-\lambda\beta} \le \Big(\frac{1}{2} - 12\lambda\Big)\beta,$$
   which holds for sufficiently large $\beta$ **if and only if $\lambda < 1/24$**. Whenever it holds,
   $$z_{\beta, h}(D) \le 2 \exp\!\Big(2 e^{-\lambda \beta}\mathsf{A}_h(D^\dagger) - \beta |D|\Big)$$
   replaces `cor:activities` Eq. `(eq:activity-bound)` verbatim. In particular (all certified minimally in `data/cert_c2.json`):
   - at **$\lambda = 1/25$** (**$64/25 = 2.5600\times$** stronger exponent than $1/64$), for all $\beta \ge \beta_0^{(1/25)} = 1352$;
   - at **$\lambda = 1/26$** (**$64/26 = 2.4615\times$** stronger exponent), for all $\beta \ge \beta_0^{(1/26)} = 703$;
   - at **$\lambda = 1/32$** ($2.0000\times$), for all $\beta \ge \beta_0^{(1/32)} = 217$;
   - at **$\lambda = 1/64$** (matching the exponent choice in `arXiv:2611.16943v2`), $\beta_0 = 97$ (vs. our numerical evaluation $\beta_0^{\mathrm{est}} = 182$ of the preprint's weakened inequality $64\ln 2 + 16 e^{-\beta/64} \le \beta/4$; the preprint itself gives no numerical $\beta_0$).
   Repeating `prop:positive-budget` (at $t = \beta$) and `cor:mixed-pressure` (at $t = \beta, \beta - 1$) verbatim replaces $C e^{-\beta/64}$ by $C e^{-\beta/25}$ (for $\beta \ge 1353$; or $C e^{-\beta/26}$ for $\beta \ge 704$).
2. **Correction / remark on $\lambda = 1/13$ (weakened decay $e^{-\beta|D|/13}$).** The earlier claim of a $4.9231\times$ sharper exponent *preserving* $e^{-\beta|D|}$ in `cor:activities` is **withdrawn**. At $\lambda = 1/13$, $1 - 12/13 = 1/13 = 1/26 + 1/26$, so $39\ln 2 + 14 e^{-\beta/13} \le \beta/26$ (certified minimal integer $\beta_0 = 703$) gives per-excess decay of only $e^{-\beta E / 26}$. Summing over even $E \ge 2|D|$ (with $(1 - e^{-\beta/13})^{-1} \le 2$) yields only the weakened activity bound
   $$z_{\beta, h}(D) \le 2 \exp\!\Big(2 e^{-\beta/13}\mathsf{A}_h(D^\dagger) - \frac{\beta |D|}{13}\Big) \qquad (\beta \ge 703).$$
   Because $64 e^{-703/13} \ll 1$, this weakened bound still suffices inside `prop:positive-budget` (yielding $\exp(C e^{-\beta/13}|W|)$ for $\beta \ge 703$) and `cor:mixed-pressure` (yielding $C e^{-\beta/13}$ for $\beta \ge 704$), and evaluates to $e^{-(\beta/2 - \epsilon_\beta)/13} = O(e^{-\beta/26})$ — not $e^{-\beta/13}$ — at $t = \beta/2 - \epsilon_\beta$. Downstream lemmas in `arXiv:2611.16943v2` that explicitly rely on the full $-\beta|D|$ term require the exact-decay regime $\lambda < 1/24$ above. $\square$

---

## 3. Theorem 3 — Zero-Temperature Stiffness Matrix and Finite-$\beta$ Separation of Ising, Ising Interface, SOS, HMSOS, and Dimers

### 3.1. Exact zero-temperature KOS stiffness certification

For slopes $\theta_1, \theta_2 > 0$, set $S = 1 + \theta_1 + \theta_2$ and face densities $(p_1, p_2, p_3) = (\theta_1/S, \theta_2/S, 1/S)$. The zero-temperature monotone-surface entropy per horizontal unit square is
$$s_\infty(\theta_1, \theta_2) = \frac{S}{\pi}\Big[\Lambda(\pi p_1) + \Lambda(\pi p_2) + \Lambda(\pi p_3)\Big], \qquad \Lambda(\phi) = -\int_0^\phi \log|2\sin t|\,dt.$$
Differentiating $f(\theta) = -s_\infty(\theta)$ twice using $\Lambda'(\phi) = -\log(2\sin\phi)$ and $\partial_{\theta_j} p_i = (\delta_{ij} - p_i)/S$ yields the exact positive-definite stiffness Hessian
$$K_{\infty, jk}(\theta) = \frac{\partial^2(-s_\infty)}{\partial \theta_j \partial \theta_k} = \frac{\pi}{S} \sum_{i=1}^3 \cot(\pi p_i)\,(\delta_{ij} - p_i)(\delta_{ik} - p_i).$$
By the Cauchy–Binet formula and the triangle identity $\sum_{i<j}\cot(\pi p_i)\cot(\pi p_j) = 1$, every $\theta_1, \theta_2 > 0$ satisfies the exact identity
$$\det K_\infty(\theta) = \frac{\pi^2}{S^4}, \qquad Q(\theta) := S^2 K_\infty(\theta) = S A^{-1} H_\sigma(p) A^{-\top}, \qquad \det Q(\theta) = \pi^2,$$
where $A = I + \mathbf{1}\theta^\top$ ($\det A = S$) is the physical-to-diagonal Jacobian. Consequently, the zero-temperature variance prefactor of the vertical column height $\mathfrak{h}(x) = x_3(x)$ is $\big(\pi\sqrt{\det K_\infty(\theta)}\big)^{-1} = S^2/\pi^2$ (e.g., $9/\pi^2$ at $\theta = (1, 1)$, matching $\Delta x_3 = S\,\Delta H_{\mathrm{KOS}}$ relative to the lozenge height variance $\pi^{-2}\log|u-v|$). All identities are certified to $50$ decimal digits via `python-flint` Arb across $7$ slopes in `data/cert_c2.json`.

### 3.2. Strict $e^{-2\beta}$ excitation gaps and exact $e^{-6\beta}$ bulk-bubble gap

Define the surface tension per horizontal unit square $\tau_\beta^{\mathcal{M}}(\theta) = \beta S + \lim_{n\to\infty} \big(-\frac{1}{n^2}\log(Z_{\beta,n}^{\mathcal{M}}(\theta) / Z_{\beta,n}^{\mathrm{bulk}})\big)$ for $\mathcal{M} \in \{\mathrm{Ising}, \mathrm{Int}, \mathrm{SOS}, \mathrm{HMSOS}, \mathrm{dimer}\}$ (where $Z^{\mathrm{bulk}} = Z_\Lambda^0$ for full Ising and $1$ otherwise, and $\tau_\infty^{\mathrm{dimer}}(\theta) = \beta S - s_\infty(\theta)$). Because each effective-height model strictly embeds in the previous one with identical weights, while full 3D Ising additionally weights each interface by $e^{U_{\beta,\Gamma}(\mathcal{I})} = \Xi^{(1)}(\mathcal{I})/Z_\Gamma^0 < 1$ (excluding bulk bubbles that meet $\mathcal{I}$), the **unconditional** weak ordering
$$\tau_\beta^{\mathrm{Int}}(\theta) \le \tau_\beta^{\mathrm{SOS}}(\theta) \le \tau_\beta^{\mathrm{HMSOS}}(\theta) \le \tau_\infty^{\mathrm{dimer}}(\theta), \qquad \tau_\beta^{\mathrm{Int}}(\theta) \le \tau_\beta^{\mathrm{Ising}}(\theta)$$
holds for all $\beta > 0$ and all $\theta_1, \theta_2 > 0$. Theorem 3 below proves **unconditionally** the two strict endpoint gaps $\tau_\beta^{\mathrm{HMSOS}}(1,1) < \tau_\infty^{\mathrm{dimer}}(1,1)$ (all $\beta > 0$) and $\tau_\beta^{\mathrm{Int}}(1,1) < \tau_\beta^{\mathrm{Ising}}(1,1)$ (large $\beta$), and isolates clearly the finite-$\beta$ local-density hypothesis needed for the remaining strict inequalities $\tau_\beta^{\mathrm{Ising}}(1,1) < \tau_\beta^{\mathrm{SOS}}(1,1) < \tau_\beta^{\mathrm{HMSOS}}(1,1)$ and $\tau_\beta^{\mathrm{Int}}(1,1) < \tau_\beta^{\mathrm{SOS}}(1,1)$.

**Theorem 3 (Certified zero-$T$ local pattern probabilities, unconditional endpoint gaps, and conditional interior gaps at $\theta = (1,1)$).**
At slope $\theta = (1,1)$ ($p = (1/3,1/3,1/3)$), the exact infinite-volume inverse Kasteleyn matrix satisfies $G(\Delta x, \Delta y) = \frac{1}{(2\pi)^2}\iint_{\mathbb{T}^2} e^{i(\xi\Delta x + \eta\Delta y)}(1 + e^{-i\xi} + e^{-i\eta})^{-1}\,d\xi\,d\eta$, evaluated by rigorous $1$-D residue integration (`flint.acb.integral`, zero FFT error, residual $|K*G - \delta| < 10^{-35}$).
1. **Exact zero-$T$ $2\beta$ local excitation patterns (3-fold symmetric, under $\mu_0$):**
   - **$e_1$-up-step** (allowed in HMSOS, forbidden in dimers): 3-lozenge pattern $\{\text{face}_2(0,0,0), \text{face}_3(0,0,0), \text{face}_3(-1,0,0)\}$; adding cube $(0,0,0)$ costs exactly $+2\beta$.
   - **$e_2$-up-step** (allowed in SOS, forbidden in HMSOS): 3-lozenge pattern $\{\text{face}_1(0,0,0), \text{face}_3(0,0,0), \text{face}_3(0,-1,0)\}$; adding cube $(0,0,0)$ costs exactly $+2\beta$.
   - **$e_3$-overhang** (allowed in **3D Ising Interface**, forbidden in SOS): 3-lozenge pattern $\{\text{face}_1(0,0,0), \text{face}_2(0,0,0), \text{face}_1(0,0,-1)\}$ (which forces $\text{face}_2(0,0,-1)$ automatically by monotonicity); adding cube $(0,0,0)$ creates a true overhang ($+1$ at $z=0$ above $-1$ at $z=-1$), remains connected to $C_+$, and costs exactly $+2\beta$.
   All three have identical certified zero-temperature probability $p_{2\beta}(1,1)$ under the uniform dimer measure $\mu_0$ (computed to 30+ digits in `data/cert_c2.json`, cross-checked against the redundant $4$-lozenge overhang pattern).
2. **Independent sublattice lower bounds ($O(e^{-2\beta})$):** On the spacing-$3$ sublattice $(3\mathbb{Z})^2$ (density $1/9$ per horizontal unit), distinct triggered cubes have disjoint closed $1$-neighborhoods and flip independently with weight $1 + e^{-2\beta}$.
   - **Unconditional (all $\beta > 0$):** Conditioning on the monotone surface $\varphi$ sampled from the exact zero-temperature uniform dimer law $\mu_0$ gives
     $$\tau_\infty^{\mathrm{dimer}}(1,1) - \tau_\beta^{\mathrm{HMSOS}}(1,1) \ge \frac{p_{2\beta}(1,1)}{9}\,\log(1 + e^{-2\beta}) > 0,$$
     proving $\tau_\beta^{\mathrm{HMSOS}}(1,1) < \tau_\infty^{\mathrm{dimer}}(1,1)$ unconditionally for every $\beta > 0$.
   - **Conditional (interior gaps):** Because the finite-$\beta$ HMSOS and SOS measures reweight the underlying monotone surface $\varphi$ by its fiber partition function $Z_{\beta,\mathcal{M}}(\varphi)$, the analogous sublattice bounds
     $$\tau_\beta^{\mathrm{HMSOS}}(1,1) - \tau_\beta^{\mathrm{SOS}}(1,1) \ge \frac{p_{2\beta}(1,1)}{9}(1 - o_\beta(1))\,\log(1 + e^{-2\beta}), \qquad \tau_\beta^{\mathrm{SOS}}(1,1) - \tau_\beta^{\mathrm{Int}}(1,1) \ge \frac{p_{2\beta}(1,1)}{9}(1 - o_\beta(1))\,\log(1 + e^{-2\beta})$$
     (and hence the strict interior inequalities $\tau_\beta^{\mathrm{Int}}(1,1) < \tau_\beta^{\mathrm{SOS}}(1,1) < \tau_\beta^{\mathrm{HMSOS}}(1,1)$ and, combined with (3), $\tau_\beta^{\mathrm{Ising}}(1,1) < \tau_\beta^{\mathrm{SOS}}(1,1)$) are stated **conditionally** on the hypothesis that the finite-$\beta$ local pattern probabilities under $\mu_{\beta,n}^{\mathrm{HMSOS}}$ and $\mu_{\beta,n}^{\mathrm{SOS}}$ converge uniformly in $n$ as $\beta \to \infty$ to their certified zero-temperature dimer value $p_{2\beta}(1,1)$ (this uniform-in-$n$ local convergence is **not** proved here).
3. **Unconditional $e^{-6\beta}$ bulk-bubble separation (full 3D Ising vs. Ising Interface):** Directly from Theorem 1(1), since $Z_{\mathrm{Ising}} / Z^0 = \sum_{\mathcal{I}} e^{-\beta\mathsf{A}(\mathcal{I}) + U_{\beta,\Gamma}(\mathcal{I})}$ with $U_{\beta,\Gamma}(\mathcal{I}) = \log(\Xi^{(1)}(\mathcal{I})/Z^0) < 0$ (interface exclusion of bulk bubbles raises surface tension!),
   $$\tau_\beta^{\mathrm{Ising}}(\theta) - \tau_\beta^{\mathrm{Int}}(\theta) = -\lim_{n\to\infty} \frac{1}{n^2}\,\log\mathbb{E}_{\mathrm{Int}}\!\big[e^{U_{\beta,\Gamma}(\mathcal{I})}\big] = \lim_{n\to\infty} \frac{1}{n^2}\,\log\mathbb{E}_{\mu_n^U}\!\big[e^{-U_{\beta,\Gamma}(\mathcal{I})}\big].$$
   Isolating the singleton cube-bubble terms ($|X| = 1, |\gamma_0| = 6$) gives $-U_{\beta,\Gamma}(\mathcal{I}) = N_{\mathrm{cube}}^{\mathrm{incomp}}(\mathcal{I})\,e^{-6\beta} + R(\mathcal{I})$, where $N_{\mathrm{cube}}^{\mathrm{incomp}}(\mathcal{I})$ counts all cubes sharing a face or edge with $\mathcal{I}$ and, by the cluster bound of Theorem 2(a) (taking $a = O(e^{-6\beta})$), $|R(\mathcal{I})| \le \big(8(e^{6a}-1)e^{-6\beta} + 2 S_e^{\ge 10,\mathrm{ub}}(\beta, a)\big)\mathsf{A}(\mathcal{I}) = O(e^{-10\beta})\,\mathsf{A}(\mathcal{I})$. Now bound $N_{\mathrm{cube}}^{\mathrm{incomp}}(\mathcal{I})$ **deterministically for every** periodic single interface $\mathcal{I}$ (monotone or non-monotone, zero $\mu_\beta \to \mu_0$ assumption!):
   - *Lower bound:* For each cube $u$ and coordinate $i \in \{1,2,3\}$, let $s_i(u) = \mathbf{1}\{\text{both } \pm e_i \text{ faces of } u \text{ lie in } \mathcal{I}\}$. Each coordinate line orbit $\ell$ in direction $e_i$ crosses the lifted interface an odd number $c(\ell) \ge 1$ of times, so $\sum_{u \in \ell} s_i(u) \le c(\ell) - 1$; summing over all orbits and all $i$ gives $\sum_u (s_1(u)+s_2(u)+s_3(u)) \le E(\mathcal{I}) := \mathsf{A}(\mathcal{I}) - N_0$. Since $\deg_{\mathcal{I}}(u) \le 3 + s_1(u)+s_2(u)+s_3(u)$, summing over face-adjacent cubes gives $2(N_0 + E(\mathcal{I})) = \sum_u \deg_{\mathcal{I}}(u) \le 3 N_{\mathrm{cube}}^{\mathrm{face}}(\mathcal{I}) + E(\mathcal{I})$, hence $N_{\mathrm{cube}}^{\mathrm{incomp}}(\mathcal{I}) \ge N_{\mathrm{cube}}^{\mathrm{face}}(\mathcal{I}) \ge \frac{2}{3} N_0 + \frac{1}{3} E(\mathcal{I}) \ge \frac{2}{3} N_0$.
   - *Upper bound:* Every plaquette of $\mathcal{I}$ borders $2$ cubes ($\le 2\mathsf{A}(\mathcal{I})$ face-adjacent cubes). Every edge $e \in E(\mathcal{I})$ has $\deg_{\mathcal{I}}(e) \in \{2, 4\}$: if $\deg = 4$ or coplanar $\deg = 2$, all $4$ incident cubes share a face with $\mathcal{I}$; if orthogonal $\deg = 2$, exactly $1$ cube is edge-only-adjacent. Thus $N_{\mathrm{cube}}^{\mathrm{incomp}}(\mathcal{I}) \le 2\mathsf{A}(\mathcal{I}) + |E(\mathcal{I})| \le 4\mathsf{A}(\mathcal{I})$.
   Applying Jensen's inequality ($\mathbb{E}_{\mu_n^U}[-U] \le \log\mathbb{E}_{\mu_n^U}[e^{-U}] = -\log\mathbb{E}_{\mathrm{Int}}[e^U] \le \mathbb{E}_{\mathrm{Int}}[-U]$) and using `prop:physical-interface-law`'s uniform-in-$n$ bound $\mathbb{E}[E(\mathcal{I})] = O(e^{-\beta/50} N_0)$ (for the upper bound and $O(e^{-10\beta})\mathsf{A}(\mathcal{I})$ remainder) yields **unconditionally** for all sufficiently large $\beta$ (at $\theta = (1,1)$, $N_0 = 3 n^2$):
   $$\tau_\beta^{\mathrm{Ising}}(1,1) - \tau_\beta^{\mathrm{Int}}(1,1) \in \Big[\big(2 - o_\beta(1)\big)\,e^{-6\beta},\;\; \big(12 + o_\beta(1)\big)\,e^{-6\beta}\Big],$$
   proving $\tau_\beta^{\mathrm{Int}}(1,1) < \tau_\beta^{\mathrm{Ising}}(1,1)$ unconditionally. *(Conditional remark on the edge-only cube density: at $\theta = (1,1)$, the 3-lozenge pattern $\{\text{face}_3(1,0,1), \text{face}_1(1,0,1), \text{face}_3(0,1,1)\}$ identifies a unique $+$-phase cube $u = (0,0,0)$ sharing $0$ faces and $1$ edge with a monotone surface $\varphi$, with certified zero-$T$ density $p_{\mathrm{bub}}(1,1) = 0.0705565842\ldots$ under $\mu_0$; adding its disjoint $-$-phase counterpart gives the sharper lower bound $(2 + 2 p_{\mathrm{bub}}(1,1) - o_\beta(1))e^{-6\beta} = (2.1411131685\ldots - o_\beta(1))e^{-6\beta}$ **conditionally** on uniform-in-$n$ convergence of $\mathbb{E}_{\mu_n^U}[\mathbf{1}_{\mathrm{pat}_{\mathrm{bub}}}]$ to $p_{\mathrm{bub}}(1,1)$ as $\beta \to \infty$, not proved here.)*

---

## 4. Theorem 4 — $\beta$-Uniform Extensive Height-Sum Variance on Finite Tilted-Dobrushin Boxes (`PC-012300`) and Exact $\mathbb{Z}[x]$ Certificates

**Theorem 4(a) ($\beta$-uniform extensive variance of the height sum on `PC-012300` boxes).**
Consider the literal finite tilted-Dobrushin box $\Lambda_{L,M}$ of Section 1.1 with fixed slopes $\theta_1, \theta_2 > 0$. Define the binary entropy $H(u) = -u\ln u - (1-u)\ln(1-u)$ and $\theta_{\min} = \min(\theta_1, \theta_2)$. Choose $\eta_*(\theta) > 0$ and $\delta(\theta) \in (0, 1]$ such that, with $u := 2\eta_* + 4\delta \le \min(1/2, \theta_{\min}/2)$ and $\tilde{\theta} := \theta_{\min} + \delta/2$,
$$H(u) + \tilde{\theta}\,H(u / \tilde{\theta}) + H(\delta/2) + \tfrac{\delta}{2}\ln 2 \le \frac{1}{2} s_\infty(\theta_1, \theta_2).$$
Then there exist $\beta_{\mathrm{var}}(\theta) \ge \max(\beta_{\mathrm{FP}}, 2\beta_0^{(1/25)} + 2 = 2706)$ and $L_0(\theta)$ such that for **all** $\beta \in [\beta_{\mathrm{var}}(\theta), \infty)$ and **all** $L \ge L_0(\theta)$,
$$\operatorname{Var}_{\beta,\Lambda_{L,M}}\!\left(\sum_{x \in \llb 1, L \rrb^2} \mathfrak{h}_{\mathrm{filled}}(x)\right) \ge \frac{\eta_*(\theta)}{216}\,L^2 > 0.$$

**Terminology caveat (not a roughness theorem).** An $\Omega(L^2)$ lower bound on the variance of the *total height sum* only certifies non-frozen $\beta$-uniform local fluctuations (contrasting with the flat $(0,0)$ Dobrushin box, where single-cube interface flips cost $+4\beta$ and height variance vanishes as $O(e^{-4\beta})$). It does **not** prove *roughness* (diverging per-site variance $\operatorname{Var}(\mathfrak{h}(x)) \to \infty$, e.g., $\Omega(\log L)$), since bounded independent local fluctuations around a flat-like surface produce the same $O(L^2)$ scaling.

*Proof.*
*(Revision-1 note: The earlier event $F_u(\sigma)$ erroneously depended on $\sigma(u)$ via edge-adjacent bubbles, as exposed by the counterexample $u = (0,0,0)$ with $+1$ where $x_1+x_2+x_3 < 1$ except $-1$ at $(1,0,-1), (0,1,-1)$ and $+1$ at $(1,1,0)$, where flipping $\sigma(u)$ turns $(1,1,0)$ from a $C_+$-site into a closed bubble touching an edge of $u$ and changes $\sum \mathfrak{h}_{\mathrm{filled}}$ by $2$; this counterexample is reproduced and verified in `src/check_rev1_thm4.py`. Below we replace $F_u$ by a strictly $\sigma_{\mathcal{I}}^{\setminus S_v}$-measurable event $G_u^{(v)}$ on the exact marginal single-interface law, prove a self-contained Dobrushin variance bound, and prove the finite-box excess tail directly without invoking the periodic-cylinder `prop:physical-interface-law`.)*

**Step 1 (Strictly independent event $G_u^{(v)}$ on the single-interface law).**
By Theorem 1, $\mathfrak{h}_{\mathrm{filled}}(\sigma) = \mathfrak{h}_{\mathrm{filled}}(\mathcal{I}(\sigma))$, so we work directly under the exact marginal single-interface measure $\mu_{\Lambda_{L,M}}^{U_{\beta,\Lambda}}(\mathcal{I}) \propto \exp(-\beta(\mathsf{A}(\mathcal{I}) - N_0) + U_{\beta,\Lambda}(\mathcal{I}))$, whose droplet-filled spin configuration $\sigma_{\mathcal{I}}$ has every $+1$ site in $C_+(\sigma_{\mathcal{I}})$ and every $-1$ site in $C_-(\sigma_{\mathcal{I}})$ (zero closed bubbles).

For each coset $v \in \{0,1,2\}^3$, let $S_v := (v + (3\mathbb{Z})^3) \cap \Lambda_{L,M}$. Distinct sites $u, w \in S_v$ satisfy $\|u - w\|_\infty \ge 3$, so their closed $1$-neighborhoods $B_\infty(u, 1)$ and edge sets $E(\partial u)$ are pairwise disjoint; in particular, every $y \in B_\infty(u, 1) \setminus \{u\}$ lies in $\mathbb{Z}^3 \setminus S_v$. Let $C_\pm(\sigma_{\mathcal{I}}^{\setminus S_v})$ denote the $*$-connected component of $E_\pm \cup \{x \in \Lambda_{L,M} \setminus S_v : \sigma_{\mathcal{I}}(x) = \pm 1\}$ containing $E_\pm$. For each $u \in S_v$, define the **strictly $\sigma_{\mathcal{I}}^{\setminus S_v}$-measurable** event
$$G_u^{(v)}(\sigma_{\mathcal{I}}^{\setminus S_v}) := \Big\{\forall i \in \{1,2,3\}:\; u - e_i \in C_+(\sigma_{\mathcal{I}}^{\setminus S_v}),\; u + e_i \in C_-(\sigma_{\mathcal{I}}^{\setminus S_v});\;\;\forall i < j:\; \sigma_{\mathcal{I}}(u - e_i - e_j) = +1,\; \sigma_{\mathcal{I}}(u + e_i + e_j) = -1\Big\},$$
and set $T_v := \{u \in S_v : G_u^{(v)}(\sigma_{\mathcal{I}}^{\setminus S_v})\text{ holds}\}$. Clearly $T_v$ has zero dependence on $\sigma_{\mathcal{I}}|_{S_v}$ (and rejects the counterexample above for both $\sigma(u) = \pm 1$ since $\sigma(1,1,0) = +1$ fails $\sigma(u + e_1 + e_2) = -1$; verified in `src/check_rev1_thm4.py`).

Condition on $\mathcal{F}_v := (\sigma_{\mathcal{I}}^{\setminus S_v},\; \sigma_{\mathcal{I}}|_{S_v \setminus T_v})$. For any starting bubble-free configuration $\sigma_0$ compatible with $\mathcal{F}_v$ and any single flip at $u \in T_v$ (say $+1 \to -1$, yielding $\sigma_1$):
- Every $+1$ site $y \in N_*(u)$ already lies in $C_+(\sigma_{\mathcal{I}}^{\setminus S_v})$: the three $u - e_i$ lie there by definition; the three $u + e_i$ and three $u + e_i + e_j$ have $\sigma = -1$; the three $u - e_i - e_j$ are $+1$ and face-adjacent to $u - e_i \in C_+(\sigma_{\mathcal{I}}^{\setminus S_v})$; and each mixed $u + e_i - e_j$ ($i \neq j$), if $+1$, is face-adjacent to $u - e_j \in C_+(\sigma_{\mathcal{I}}^{\setminus S_v})$. Thus any $*$-path from $x \neq u$ ($\sigma_1(x) = +1$) to $E_+$ passing through $u$ has its predecessor $w \in N_*(u)$ already in $C_+(\sigma_{\mathcal{I}}^{\setminus S_v}) \subseteq C_+(\sigma_1)$, so $x \in C_+(\sigma_1)$.
- Site $u$ itself is face-adjacent to $u + e_1 \in C_-(\sigma_{\mathcal{I}}^{\setminus S_v}) \subseteq C_-(\sigma_1)$, so $u \in C_-(\sigma_1)$, and flipping $+1 \to -1$ only enlarges $C_-$.
- By exact $+ \leftrightarrow -$ symmetry, flipping $-1 \to +1$ also keeps every site in $C_+ \cup C_-$.

By induction over sites of $T_v$, **every** sign vector $\tau_{T_v} \in \{\pm 1\}^{T_v}$ produces a valid bubble-free single interface $\mathcal{I}(\tau_{T_v})$ on $\Lambda_{L,M}$ with identical area $\mathsf{A}(\mathcal{I}(\tau_{T_v})) = \mathsf{A}(\mathcal{I})$ (each $u \in T_v$ has exactly three $+1$ and three $-1$ face-neighbors outside $S_v$) and height sum $\sum_x \mathfrak{h}_{\mathrm{filled}}(\mathcal{I}(\tau_{T_v})) = c(\mathcal{F}_v) + \sum_{u \in T_v} \frac{\tau_u + 1}{2}$. Thus the conditional law $\nu$ of $\tau_{T_v}$ given $\mathcal{F}_v$ is
$$\nu(\tau_{T_v}) \propto \exp\!\big(U_{\beta,\Lambda}(\mathcal{I}(\tau_{T_v}))\big) \qquad \text{on } \{\pm 1\}^{T_v}.$$

**Step 2 (Self-contained Dobrushin variance bound on $\nu$).**
By Theorem 1(1), $U_{\beta,\Lambda}(\mathcal{I}) = -\sum_X \psi(X)\,\mathbf{1}_{\{H(X) \cap E(\mathcal{I}) \neq \emptyset\}}$, where $X = (\gamma_1, \dots, \gamma_k)$ runs over ordered contour tuples in $\mathcal{E}(\Lambda_{L,M})$, $\psi(X) = \frac{\phi^T(X)}{k!} e^{-\beta m_X}$, $m_X = \sum_{i=1}^k |\gamma_i|$, and $H(X) = \bigcup_{i=1}^k E(\gamma_i)$. For each $u \in T_v$ and $\tau_{-u}$, let $\Delta_u(\tau_{-u}) := U_{\beta,\Lambda}(\mathcal{I}_u^+) - U_{\beta,\Lambda}(\mathcal{I}_u^-)$, so $\nu(\tau_u = +1 \mid \tau_{-u}) = (1 + e^{-\Delta_u(\tau_{-u})})^{-1}$. Because flipping $\tau_w$ ($w \neq u$) changes only plaquettes in $\partial w$ (hence only edge-membership in $E(\partial w)$, disjoint from $E(\partial u)$), $|\Delta_u(\tau_{-u}) - \Delta_u(\tau'_{-u})| \le 2 \sum_{X : H(X)\cap E(\partial u)\neq\emptyset,\; H(X)\cap E(\partial w)\neq\emptyset} |\psi(X)|$ whenever $\tau_{-u}, \tau'_{-u}$ differ only at $w$. Since the logistic map is $\frac{1}{4}$-Lipschitz, setting the symmetric matrix $\rho_{uu} = 0$ and
$$\rho_{uw} := \frac{1}{2} \sum_{\substack{X :\, H(X)\cap E(\partial u)\neq\emptyset \\ H(X)\cap E(\partial w)\neq\emptyset}} |\psi(X)| \qquad (u \neq w)$$
gives $d_{\mathrm{TV}}(\nu(\tau_u \mid \tau_{-u}), \nu(\tau_u \mid \tau'_{-u})) \le \rho_{uw}$. Because the sets $E(\partial w)$ ($w \in T_v$) are pairwise disjoint, each tuple $X$ meets at most $|H(X)| \le \sum_i |E(\gamma_i)| \le 2 m_X$ cubes $w \in T_v \setminus \{u\}$. Using $m_X \le \frac{1}{e\kappa} e^{\kappa m_X}$ and rooting $X$ at one of the $12$ edges of $E(\partial u)$ (cancelling $k/k! = 1/(k-1)!$), Fernández–Procacci Theorem 1 applied to $\tilde{\rho}_\gamma = e^{-(\beta-\kappa)|\gamma|}$ and $\tilde{\mu}_\gamma = e^{-(\beta-\kappa-a)|\gamma|}$ gives
$$\alpha := \max_{u \in T_v} \sum_{w \neq u} \rho_{uw} \le \sum_{X : H(X)\cap E(\partial u)\neq\emptyset} m_X\,|\psi(X)| \le \frac{12}{e\kappa}\,S_e^{\mathrm{ub}}(\beta, \kappa + a)$$
whenever $S_e^{\mathrm{ub}}(\beta, \kappa + a) \le e^{a/2} - 1$, while Theorem 1(1) gives $|\Delta_u(\tau_{-u})| \le 6\epsilon_\beta \le 12 S_e^{\mathrm{ub}}(\beta, \kappa + a)$. Certified in `data/cert_c2.json`: for $\kappa = 1/4, a = 1/5$ and all $\beta \ge \beta_{\mathrm{Dob}} = 2.10$, we have $\alpha \le 1/4$ and $|\Delta_u| \le 1/2$, hence $\operatorname{Var}_\nu(\tau_u) \ge \mathbb{E}[\operatorname{Var}(\tau_u \mid \tau_{-u})] \ge \operatorname{sech}^2(1/4) > 3/4$.

For any $u \in T_v$ (when $|T_v| \ge 2$), let $\pi$ be a coupling of $\nu(\cdot \mid \tau_u = +1)$ and $\nu(\cdot \mid \tau_u = -1)$ on $\{\pm 1\}^{T_v \setminus \{u\}}$ minimizing $\sum_{w \neq u} \pi(\tau_w \neq \tau'_w)$, and write $q_w = \pi(\tau_w \neq \tau'_w)$ ($q_u = 1$). Applying a maximal single-site Gibbs update at any $w \neq u$ preserves both marginals, so minimality and telescoping yield $q_w \le \sum_{z \in T_v} \rho_{wz} q_z$. Summing over $w \neq u$ and using symmetry $\rho_{wz} = \rho_{zw}$ yields $\sum_{w \neq u} q_w \le \alpha + \alpha \sum_{z \neq u} q_z$, so $\sum_{w \neq u} q_w \le \frac{\alpha}{1-\alpha} \le \frac{1}{3}$. Since $|\operatorname{Cov}_\nu(\tau_u, \tau_w)| = \frac{1}{2}\operatorname{Var}_\nu(\tau_u)|\mathbb{E}[\tau_w \mid +1] - \mathbb{E}[\tau_w \mid -1]| \le \operatorname{Var}_\nu(\tau_u)\,q_w$,
$$\operatorname{Var}_\nu\!\Big(\sum_{u \in T_v} \frac{\tau_u + 1}{2}\Big) = \frac{1}{4}\sum_{u \in T_v} \Big(\operatorname{Var}_\nu(\tau_u) + \sum_{w \neq u} \operatorname{Cov}_\nu(\tau_u, \tau_w)\Big) \ge \frac{1}{4} \cdot \frac{3}{4} \cdot \Big(1 - \frac{1}{3}\Big)|T_v| = \frac{1}{8}|T_v|$$
(also trivially true for $|T_v| \in \{0, 1\}$). By the law of total variance, averaging over all $27$ cosets yields
$$\operatorname{Var}_{\beta,\Lambda_{L,M}}\!\Big(\sum_{x \in \llb 1, L \rrb^2} \mathfrak{h}_{\mathrm{filled}}(x)\Big) \ge \frac{1}{27 \cdot 8}\sum_{v \in \{0,1,2\}^3} \mathbb{E}[|T_v|] = \frac{1}{216}\,\mathbb{E}\!\Big[\sum_{u \in \Lambda_{L,M}} \mathbf{1}_{G_u^{(v(u))}}\Big].$$

**Step 3 (Sufficient local condition $N_{\mathrm{good}}(\mathcal{I})$).**
Let $\mathcal{S} = \mathcal{T}_3 \mathcal{I} \in \mathrm{SOS}(\Lambda_{L,M})$ be the vertical Tetris image of $\mathcal{I}$ (agreeing with $h_\tau$ outside $B := \llb 1, L \rrb^2$), with $E(\mathcal{I}) = E(\mathcal{S}) + E(\mathcal{I}; \mathcal{S})$ and $E(\mathcal{S}) = 2 \sum_{e=(x,y)\in E_+(B)} (h(y) - h(x))_+$. Let $N_{\mathrm{add}}^0(\mathcal{S})$ count columns $x \in \llb 1, L \rrb^2$ with $h(x - e_1), h(x - e_2) \ge h(x) + 1$ and $h(x + e_1), h(x + e_2) \le h(x)$ (note $h(x) \in \llb -M, M-1 \rrb$ automatically because every column in $\llb 0, L+1 \rrb^2$ obeys $-M \le h \le M$). Define $N_{\mathrm{good}}(\mathcal{I})$ as the number of interior columns $x \in \llb 2, L-1 \rrb^2$ satisfying $h(x - e_1), h(x - e_2) \ge h(x) + 1$, $h(x + e_1), h(x + e_2) \le h(x)$, all $7$ columns in $\{x, x \pm e_1, x \pm e_2, x - e_1 - e_2, x + e_1 + e_2\}$ monotone in $\sigma_{\mathcal{I}}$, and neither edge $(x - e_1 - e_2, x - e_1)$ nor $(x + e_1, x + e_1 + e_2)$ violating monotonicity in $\mathcal{S}$.

For every such column $x$, set $u = (x, h(x)) \in \Lambda_{L,M}$ and $v = v(u)$. Then $G_u^{(v)}(\sigma_{\mathcal{I}}^{\setminus S_v})$ holds: the columns $x \pm e_1, x \pm e_2$ are completely disjoint from $S_v = u + (3\mathbb{Z})^3$, so $u - e_1, u - e_2$ descend straight along their monotone columns to $E_+$ and $u - e_3 = (x, h(x)-1)$ steps to $(x - e_1, h(x)-1)$ (or lies directly in $E_+$ if $h(x) = -M$) and descends to $E_+$, placing $u - e_1, u - e_2, u - e_3 \in C_+(\sigma_{\mathcal{I}}^{\setminus S_v})$; symmetrically $u + e_1, u + e_2, u + e_3 \in C_-(\sigma_{\mathcal{I}}^{\setminus S_v})$; and monotonicity of the $7$ columns and $2$ diagonal edges forces $\sigma_{\mathcal{I}}(u - e_i - e_j) = +1$ and $\sigma_{\mathcal{I}}(u + e_i + e_j) = -1$ for all $i < j$. Hence $\sum_{u \in \Lambda_{L,M}} \mathbf{1}_{G_u^{(v(u))}} \ge N_{\mathrm{good}}(\mathcal{I})$ deterministically. Moreover, each overhang column in $\mathcal{I}$ ($\le E(\mathcal{I};\mathcal{S})/2$ total) belongs to at most $7$ such $7$-column stencils, each monotonicity-violating edge in $\mathcal{S}$ ($\le E(\mathcal{S})/2$ total) equals $(x-e_1-e_2, x-e_1)$ or $(x+e_1, x+e_1+e_2)$ for at most $2$ columns $x$, and $|\llb 1, L \rrb^2 \setminus \llb 2, L-1 \rrb^2| \le 4L$, giving
$$N_{\mathrm{add}}^0(\mathcal{S}) \le N_{\mathrm{good}}(\mathcal{I}) + \tfrac{7}{2} E(\mathcal{I};\mathcal{S}) + E(\mathcal{S}) + 4L.$$

**Step 4 (Self-contained finite-box exponential excess tail — zero periodic-cylinder input).**
Extend any $\mathcal{I}$ on $\Lambda_{L,M}$ identically by $\tau$ outside $\Lambda_{L,M}$ to an interface $\widetilde{\mathcal{I}}$ on $\mathbb{Z}^3$; its vertical Tetris image $\mathcal{S}$ agrees identically with $h_\tau$ outside $B = \llb 1, L \rrb^2$ (zero boundary spill, since exterior columns already have a single vertical switch), and every defect support $D_i$ of $\widetilde{\mathcal{I}}$ over $\mathcal{S}$ satisfies $D_i \subseteq B$. Thus every reference dot and arrow incident to $D_i^\dagger \subseteq B^\dagger = \llb 0, L+1 \rrb^2$ belongs to $W := \mathcal{S}|_{B^\ddagger}$ ($B^\ddagger = \llb -1, L+2 \rrb^2$). Counting horizontal faces on $B^\ddagger \setminus B$ ($8L + 16$) and vertical faces with both endpoints in $B^\ddagger \setminus B$ (where $\mathcal{S} = h_\tau$, height jumps $\le \max(\lceil\theta_1\rceil, \lceil\theta_2\rceil)$) gives $|W| \le N_0 + E(\mathcal{S}) + C_\theta L$ with $C_\theta := 24(1 + 2\max(\lceil\theta_1\rceil, \lceil\theta_2\rceil))$.

Applying **the plane** `lem:polymer-factorization`, `prop:correct-count`, Theorem 2(b) ($\lambda = 1/25$, $\beta_0^{(1/25)} = 1352$, exact $-\,t|D|$ preserved), and `prop:positive-budget` gives, for every $t \ge 1352$ (since $2 \sum_{m \ge 1} 64^m e^{-tm} \le e^{-t/25}$ for all $t \ge 1352$, certified in `data/cert_c2.json`),
$$\sum_{\mathcal{I} \in \mathcal{T}_3^{-1}(\mathcal{S})} e^{-t E(\mathcal{I}; \mathcal{S})} \le \exp\!\big(37 e^{-t/25}\,(N_0 + E(\mathcal{S}) + C_\theta L)\big).$$

Next, encode any $\mathcal{S} \in \mathrm{SOS}(\Lambda_{L,M})$ with $E(\mathcal{S}) = E$ lexicographically on $\llb 1, L \rrb^2$ via $d_x := \min(h(x - e_1), h(x - e_2)) - h(x)$, setting $S_- = \{x : d_x < 0\}$ and $S_+ = \{x : d_x > 0\}$ (so $h$ is uniquely recovered from $(S_-, d|_{S_-}, S_+, d|_{S_+})$). We have:
- $\sum_{x \in S_-} (-d_x) \le \sum_{x \in B} \big((h(x) - h(x-e_1))_+ + (h(x) - h(x-e_2))_+\big) = E/2$;
- for $i \in \{1,2\}$, $\sum_{x \in B}(h(x-e_i) - h(x))_+ = \sum_{x \in B}(h(x-e_i) - h(x)) + \sum_{x \in B}(h(x) - h(x-e_i))_+ \le \theta_i L^2 + L + E/2$, hence $\sum_{x \in S_+} d_x \le \min_{i=1,2} \sum_{x \in B}(h(x-e_i) - h(x))_+ \le \theta_{\min} L^2 + L + E/2$.

By stars-and-bars (nonnegative vectors of length $L^2$), $|\{\mathcal{S} : E(\mathcal{S}) = E\}| \le \binom{L^2 + E/2}{E/2}\binom{(1+\theta_{\min})L^2 + L + E/2}{L^2} \le 2^{(2+\theta_{\min})L^2 + L + E}$ and $|\{\mathcal{S} : E(\mathcal{S}) \le \delta L^2/2\}| \le 2^{(2+\theta_{\min}+\delta/2)L^2 + L}$. Using $|U_{\beta,\Lambda}(\mathcal{I})| \le \epsilon_\beta(N_0 + E(\mathcal{I}))$ and $Z_\Lambda \ge e^{-\epsilon_\beta N_0}$ (dropping $Z_{\mathrm{mono}} \ge 1$), split $\{E(\mathcal{I}) > \delta L^2\}$ into:
1. $\{E(\mathcal{S}) \le \frac{\delta}{2} L^2,\; E(\mathcal{I}; \mathcal{S}) > \frac{\delta}{2} L^2\}$: write $\beta - \epsilon_\beta = \frac{\beta}{2} + (\frac{\beta}{2} - \epsilon_\beta)$ and apply the plane fiber bound at $t = \frac{\beta}{2} - \epsilon_\beta \ge 1352$, giving at most
   $$\exp\!\Big(\big[(2 + \theta_{\min} + \tfrac{\delta}{2})\ln 2 + 2\epsilon_\beta(1+\theta_1+\theta_2) + 37 e^{-(\beta/2-\epsilon_\beta)/25}(1+\theta_1+\theta_2+\tfrac{\delta}{2}) - \tfrac{\beta\delta}{4} + o_L(1)\big] L^2\Big).$$
2. $\{E(\mathcal{S}) > \frac{\delta}{2} L^2\}$: apply the plane fiber bound at $t = \beta - \epsilon_\beta \ge 1352$; when $\beta - \epsilon_\beta - 37 e^{-(\beta-\epsilon_\beta)/25} \ge \beta/2$ (and $2 e^{-\beta/2} \le 1/2$), summing $\sum_{E > \delta L^2/2} (2 e^{-\beta/2})^E \le 2 \cdot 2^{\delta L^2/2} e^{-\beta\delta L^2/4}$ yields the same exponent bound (with $e^{-(\beta/2-\epsilon_\beta)/25}$ replaced by $e^{-(\beta-\epsilon_\beta)/25}$).

Hence for $\beta \ge \beta_{\mathrm{var}}(\theta)$ large enough that $\frac{\beta\delta}{4} > (2 + \theta_{\min} + \delta/2)\ln 2 + 2$ and $(2\epsilon_\beta + 37 e^{-(\beta/2-\epsilon_\beta)/25})(1+\theta_1+\theta_2+\delta) \le \frac{1}{4} s_\infty(\theta)$, we obtain $\mathbb{P}_{\mu_\Lambda^U}(E(\mathcal{I}) > \delta L^2) \le 2 e^{-L^2}$ for all sufficiently large $L$.

**Step 5 (Lexicographic counting of $\{E(\mathcal{I}) \le \delta L^2,\; N_{\mathrm{good}}(\mathcal{I}) \le 2\eta_* L^2\}$).**
On this event, $\mathcal{S} = \mathcal{T}_3 \mathcal{I}$ satisfies $E(\mathcal{S}) \le \delta L^2$, and every $x \in S_+ \cap \llb 2, L-1 \rrb^2$ whose two outgoing edges $(x, x+e_1), (x, x+e_2)$ do not violate monotonicity lies in $N_{\mathrm{add}}^0(\mathcal{S})$; since at most $E(\mathcal{S})/2$ edges violate monotonicity, Step 3 gives
$$|S_+| \le N_{\mathrm{add}}^0(\mathcal{S}) + \tfrac{1}{2} E(\mathcal{S}) + 4L \le N_{\mathrm{good}}(\mathcal{I}) + \tfrac{7}{2} E(\mathcal{I};\mathcal{S}) + \tfrac{3}{2} E(\mathcal{S}) + 8L \le u L^2 + 8L$$
with $u = 2\eta_* + 4\delta$. Setting $K_- = \lfloor \frac{1}{2}\delta L^2 \rfloor$, $K_+ = \lfloor \tilde{\theta} L^2 + L \rfloor$ ($\tilde{\theta} = \theta_{\min} + \delta/2$), and $U_+ = \lfloor u L^2 + 8L \rfloor$:
- choices for $(S_-, d|_{S_-})$: $\sum_{s=0}^{K_-} \binom{L^2}{s}\binom{K_-}{s} \le (K_- + 1)\binom{L^2}{K_-} 2^{K_-} \le \exp\!\big([H(\delta/2) + \frac{\delta}{2}\ln 2 + o_L(1)] L^2\big)$ (since $\delta \le 1$);
- choices for $(S_+, d|_{S_+})$: $\sum_{s=0}^{U_+} \binom{L^2}{s}\binom{K_+}{s} \le (U_+ + 1)\binom{L^2}{U_+}\binom{K_+}{U_+} \le \exp\!\big([H(u) + \tilde{\theta} H(u/\tilde{\theta}) + o_L(1)] L^2\big)$ (since $u \le \min(1/2, \theta_{\min}/2)$);
- columns $x \notin S_+ \cup S_-$ are uniquely determined by $h(x) = \min(h(x-e_1), h(x-e_2))$.

Multiplying by the Step 4 fiber bound $\exp(37 e^{-(\beta-\epsilon_\beta)/25}(N_0 + \delta L^2 + C_\theta L))$ and dividing by $Z_\Lambda \ge e^{-\epsilon_\beta N_0} Z_{\mathrm{mono}}(\Lambda_{L,M}, \theta) = \exp((s_\infty(\theta) - \epsilon_\beta(1+\theta_1+\theta_2) - o_L(1)) L^2)$ (Cohn–Kenyon–Propp 2001 variational principle for constant affine boundary slope) yields
$$\mathbb{P}_{\mu_\Lambda^U}\big(E(\mathcal{I}) \le \delta L^2,\; N_{\mathrm{good}}(\mathcal{I}) \le 2\eta_* L^2\big) \le \exp\!\big([-\tfrac{1}{4} s_\infty(\theta) + o_L(1)] L^2\big).$$
Combining with Step 4, $\mathbb{P}_{\mu_\Lambda^U}(N_{\mathrm{good}}(\mathcal{I}) \le 2\eta_* L^2) \le 1/2$ for all $L \ge L_0(\theta)$, hence $\mathbb{E}[N_{\mathrm{good}}(\mathcal{I})] \ge 2\eta_* L^2 \cdot \frac{1}{2} = \eta_* L^2$. Step 2 then gives $\operatorname{Var}_{\beta,\Lambda_{L,M}}(\sum_x \mathfrak{h}_{\mathrm{filled}}(x)) \ge \frac{\eta_*(\theta)}{216} L^2$. $\square$

**Theorem 4(b) (Exact zero-float $\mathbb{Z}[x]$ finite-box and tilted-cylinder certificates).**
`src/exact_finite_boxes.py` exhaustively enumerates all $2^{16} = 65{,}536$ configurations on four finite tilted-Dobrushin boxes $\Lambda_{2,2}$ (slopes $(0,0)$, $(1/2,1/2)$, $(1,1/2)$, $(1,1)$) and two tilted periodic cylinders $\mathbb{T}_2 \times \llb -2, 1 \rrb$ (horizontal and tilted floors/ceilings, windings $(1,1)$), confirming in pure integer/`Fraction` arithmetic:
- $K \equiv 1$ and exact energy factorization $\mathcal{H}(\sigma) = \mathsf{A}(\mathcal{I}) + \sum_i |\gamma_i|$ on all $262{,}144$ finite-box configurations (contrasted with $40$ configurations having $K \ge 3$ on the horizontal-floor tilted periodic cylinder $\mathbb{T}_2 \times \llb -2, 1 \rrb$);
- $Z_{\mathrm{Ising}}(x) - Z_{\mathrm{Int}}(x)$ vanishes identically at $x^0, x^1, x^2$ and begins strictly at $x^3 = e^{-6\beta}$ on every box;
- Exact rational $\operatorname{Var}(\mathfrak{h}_{\mathrm{filled}}(1,1))$ at $x = 0$ ($\beta = \infty$) is strictly positive on every tilted box and identically $0$ on the flat $(0,0)$ box (with $O(x^3)$ onset at finite $\beta$).

---

## 5. Certified Numerical Tables

All entries below are emitted directly from `data/cert_c2.json` and `data/exact_finite_boxes.json` (generated by `verify.sh` and audited by `src/verify_cert.py --tamper`, `19/19` rejected).

### 5.1. Dual-Verified Exact Closed-Contour Counts

| $m$ | $N_m$ (animals) | $e_m$ (DFS = animals) | $c_m$ (DFS = animals) | Kraft UB $2 x^{-1} \alpha^m$ | Status |
|---:|---:|---:|---:|---:|---|
| 6 | 1 | 4 | 2 | 9865.99 | DFS = animals |
| 8 | 0 | 0 | 0 | 119264.74 | DFS = animals |
| 10 | 3 | 20 | 10 | 1441729.13 | DFS = animals |
| 12 | 6 | 46 | 24 | 17428309.86 | DFS = animals |
| 14 | 15 | 140 | 70 | 210681728.28 | DFS = animals |
| 16 | 51 | 528 | 272 | 2546821291.94 | DFS = animals |
| 18 | 133 | 1560 | 798 | 30787191400.81 | DFS = animals |
| 20 | 426 | 5544 | 2840 | 372170264693.87 | animals (cavity-free thm $m \le 26$) |

Kraft rational certificate: $p = 4481/5000$, $q = 963/1000$, $x = 3581/10000$, $\alpha \approx 3.47684876$ (`250000000000/71904191741`), $x^{-1} \approx 2.79251606$, $2x^{-1} \approx 5.58503211$; exact inequality margins: (`7.07800000e-05`, `8.04435750e-04`, `1.17288442e-04`, `7.12383233e-01`).

### 5.2a. Fernández–Procacci Bounds (Primary: Cross-Verified $m \le 18$ + Kraft Tail)

$\beta_{\mathrm{FP}} = 1.61$ (`161/100`, $\beta_{\mathrm{std}} = 0.805$; **4.161×** smaller than our illustrative KP estimate $\beta_{\mathrm{KP}}^{\mathrm{est}} = 6.70$ using $C_0 = 11e, a = 1, w = e^{-3\beta/4}$, degree bound $13$ — `arXiv:2611.16943v2` itself gives no numerical threshold); $\beta_{\mathrm{mix}} = 1.65$ (`33/20`, $\beta_{\mathrm{std}} = 0.825$); $\beta_{\mathrm{ms}}(b=1) = 2.25$ (`9/4`, $\ln\alpha \le 1.246126$).

| $\beta$ | $\beta_{\mathrm{std}}$ | $a_{\min}$ | $S_e^{\mathrm{ub}}$ | $\epsilon_\beta^{\mathrm{ub}}$ | $\epsilon_\beta / e^{-6\beta}$ | $\epsilon_{\mathrm{wall}}^{\mathrm{horiz,ub}}$ | $\epsilon_{\mathrm{wall}}^{\mathrm{horiz}} / e^{-6\beta}$ | $a_w$ | $\delta_w$ | $4 a_w$ | $a_*^{\mathrm{horiz}}(\beta,(1,1))$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.70 | 0.850 | 0.0040 | `1.3178331066e-03` | `2.6356662133e-03` | 70.907819 | `2.4869849385e-03` | 66.907819 | `9/100` | `3/100` | 0.360000 | `7.4609548156e-03` |
| 1.75 | 0.875 | 0.0020 | `4.9756098631e-04` | `9.9512197262e-04` | 36.138355 | `8.8497617522e-04` | 32.138355 | `7/50` | `3/100` | 0.560000 | `2.6549285257e-03` |
| 1.80 | 0.900 | 0.0020 | `2.1734415180e-04` | `4.3468830360e-04` | 21.308769 | `3.5309028995e-04` | 17.308769 | `19/100` | `3/100` | 0.760000 | `1.0592708699e-03` |
| 2.00 | 1.000 | 0.0020 | `2.7033508893e-05` | `5.4067017786e-05` | 8.799666 | `2.9490168372e-05` | 4.799666 | `39/100` | `3/100` | 1.560000 | `8.8470505117e-05` |
| 2.50 | 1.250 | 0.0020 | `1.2387502847e-06` | `2.4775005693e-06` | 8.098992 | `1.2538912873e-06` | 4.098992 | `89/100` | `3/100` | 3.560000 | `3.7616738619e-06` |
| 3.00 | 1.500 | 0.0020 | `6.1657285680e-08` | `1.2331457136e-07` | 8.096831 | `6.2394652381e-08` | 4.096831 | `199/200` | `1/200` | 3.980000 | `1.8718395714e-07` |
| 4.00 | 2.000 | 0.0020 | `1.5282844911e-10` | `3.0565689822e-10` | 8.096583 | `1.5465151645e-10` | 4.096583 | `199/200` | `1/200` | 3.980000 | `4.6395454935e-10` |

*(For tilted staircase floors/ceilings, $\epsilon_{\mathrm{wall}}^{\mathrm{tilt}} = \epsilon_{\mathrm{wall}}^{\mathrm{horiz}} + 2 e^{-6\beta}$, so $\epsilon_{\mathrm{wall}}^{\mathrm{tilt}}/e^{-6\beta} \to 6$ as $a \to 0$. At $\beta = 3.00, 4.00$, $a_w = 199/200$ hits the discrete search-grid upper cap.)*

### 5.2b. Fernández–Procacci Bounds (Extended: Cube Animals $m \le 20$ + Kraft Tail)

$\beta_{\mathrm{FP}} = 1.58$ (`79/50`, $\beta_{\mathrm{std}} = 0.790$; **4.241×** smaller than our illustrative KP estimate $\beta_{\mathrm{KP}}^{\mathrm{est}} = 6.70$ — `arXiv:2611.16943v2` gives no numerical threshold); $\beta_{\mathrm{mix}} = 1.65$ (`33/20`, $\beta_{\mathrm{std}} = 0.825$); $\beta_{\mathrm{ms}}(b=1) = 2.25$ (`9/4`, $\ln\alpha \le 1.246126$).

| $\beta$ | $\beta_{\mathrm{std}}$ | $a_{\min}$ | $S_e^{\mathrm{ub}}$ | $\epsilon_\beta^{\mathrm{ub}}$ | $\epsilon_\beta / e^{-6\beta}$ | $\epsilon_{\mathrm{wall}}^{\mathrm{horiz,ub}}$ | $\epsilon_{\mathrm{wall}}^{\mathrm{horiz}} / e^{-6\beta}$ | $a_w$ | $\delta_w$ | $4 a_w$ | $a_*^{\mathrm{horiz}}(\beta,(1,1))$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.70 | 0.850 | 0.0020 | `6.0338208549e-04` | `1.2067641710e-03` | 32.465801 | `1.0580828962e-03` | 28.465801 | `3/25` | `1/25` | 0.480000 | `3.1742486887e-03` |
| 1.75 | 0.875 | 0.0020 | `2.5332673029e-04` | `5.0665346059e-04` | 18.399375 | `3.9650766319e-04` | 14.399375 | `17/100` | `1/25` | 0.680000 | `1.1895229896e-03` |
| 1.80 | 0.900 | 0.0020 | `1.2749539018e-04` | `2.5499078036e-04` | 12.499852 | `1.7339276671e-04` | 8.499852 | `11/50` | `1/25` | 0.880000 | `5.2017830014e-04` |
| 2.00 | 1.000 | 0.0020 | `2.5387871420e-05` | `5.0775742841e-05` | 8.263995 | `2.6198893427e-05` | 4.263995 | `21/50` | `1/25` | 1.680000 | `7.8596680282e-05` |
| 2.50 | 1.250 | 0.0020 | `1.2386755728e-06` | `2.4773511457e-06` | 8.098504 | `1.2537418637e-06` | 4.098504 | `23/25` | `1/25` | 3.680000 | `3.7612255910e-06` |
| 3.00 | 1.500 | 0.0020 | `6.1657282288e-08` | `1.2331456458e-07` | 8.096831 | `6.2394645597e-08` | 4.096831 | `199/200` | `1/200` | 3.980000 | `1.8718393679e-07` |
| 4.00 | 2.000 | 0.0020 | `1.5282844911e-10` | `3.0565689822e-10` | 8.096583 | `1.5465151645e-10` | 4.096583 | `199/200` | `1/200` | 3.980000 | `4.6395454935e-10` |

### 5.2c. Spin-Kernel Mixing ($B_{\mathrm{mix}} \le 1/2$) and `cor:activities` Comparison

| $\beta$ | $B_{\mathrm{mix}}(\beta, 0.05)$ | max $c_{\mathrm{loc}}$ (grid $\le 1.99$) | spatial rate $4 c_{\mathrm{loc}}$ |
|---:|---:|---:|---:|
| `2` | `6.34529705e-04` | `2/5` | 1.6000 |
| `5/2` | `1.98384114e-05` | `9/10` | 3.6000 |
| `3` | `9.86862022e-07` | `7/5` | 5.6000 |
| `4` | `2.44603414e-09` | `199/100` | 7.9600 |

`cor:activities` exact-decay comparison (preserving $e^{-\beta|D|}$, requires $\lambda < 1/24$): our numerical evaluation of the preprint's weakened inequality $64\ln 2 + 16 e^{-\beta/64} \le \beta/4$ (`arXiv:2611.16943v2` gives no numerical $\beta_0$): $\beta_0^{\mathrm{est}} = 182$; unweakened $2^{39E}\binom{2a+14E}{12E}$ at $\lambda = 1/64$: $\beta_0 = 97$; at $\lambda = 1/32$ ($2.0000\times$): $\beta_0 = 217$; at $\lambda = 1/26$ ($2.4615\times$): $\beta_0 = 703$; at $\lambda = 1/25$ (**2.5600×**): $\beta_0 = 1352$. Weakened-decay remark ($\lambda = 1/13$, per-excess $e^{-\beta E/26}$, yielding only $e^{-\beta|D|/13}$ — **not** $e^{-\beta|D|}$): $\beta_0 = 703$.

Theorem 4(a) certified constants (`data/cert_c2.json`): Dobrushin threshold $\beta_{\mathrm{Dob}} = 2.10$ ($\kappa = 1/4, a = 1/5$, $\alpha \le 0.058823 \le 1/4$, $|\Delta_u| \le 0.039974 \le 1/2$, $\operatorname{sech}^2(1/4) \ge 0.940015 > 3/4$); plane vertical-fiber budget constant $37 e^{-t/25}$ for all $t \ge 1352$ ($\beta_{\mathrm{var}} \ge 2706$).

### 5.3a. Zero-Temperature KOS Stiffness Matrix (50-digit `python-flint` Arb)

| $\theta$ | $S$ | $s_\infty$ (horiz) | $s_\infty / S$ | $K_{11}$ | $K_{12}$ | $K_{22}$ | $\det(K_\infty) S^4 / \pi^2$ | $\lambda_{\min}$ | $\lambda_{\max}$ | $\lambda_{\max}/\lambda_{\min}$ | $S^2/\pi^2$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $(1,1)$ | `3` | 0.9691978416 | 0.3230659472 | 0.40306652 | -0.20153326 | 0.40306652 | 1.0000000000 | 0.20153326 | 0.60459978 | 3.00000000 | 0.91189065 |
| $(1,2)$ | `4` | 1.1662436161 | 0.2915609040 | 0.49087385 | -0.09817477 | 0.09817477 | 1.0000000000 | 0.07499885 | 0.51404977 | 6.85410196 | 1.62113893 |
| $(1,3)$ | `5` | 1.2490731083 | 0.2498146216 | 0.51457315 | -0.05478001 | 0.03652001 | 1.0000000000 | 0.03032310 | 0.52077005 | 17.1740327 | 2.53302959 |
| $(2,3)$ | `6` | 1.6153297360 | 0.2692216226 | 0.15954716 | -0.04198609 | 0.05878053 | 1.0000000000 | 0.04357947 | 0.17474822 | 4.00987492 | 3.64756261 |
| $(1/2,1/2)$ | `2` | 0.5831218080 | 0.2915609040 | 0.98174770 | -0.58904862 | 0.98174770 | 1.0000000000 | 0.39269908 | 1.57079632 | 4.00000000 | 0.40528473 |
| $(1/2,1)$ | `5/2` | 0.7351010060 | 0.2940404024 | 1.23760998 | -0.30940249 | 0.28150369 | 1.0000000000 | 0.19011437 | 1.32899929 | 6.99052496 | 0.63325739 |
| $(1/3,1/3)$ | `5/3` | 0.4163577027 | 0.2498146216 | 1.54371947 | -1.05069932 | 1.54371947 | 1.0000000000 | 0.49302014 | 2.59441879 | 5.26229775 | 0.28144773 |

### 5.3b. Rigorous 1-D Residue Kasteleyn Probabilities at Slope $(1,1)$

- $G(0,0) = 0.333333333333333333\ldots$ ($= 1/3$), $G(1,1) = -0.27566444771089602\ldots$ ($= -\sqrt{3}/(2\pi)$), $G(-1,0) = -0.05766888562243730\ldots$, $|K*G - \delta| \le 1.166 \times 10^{-49}$.
- Flippable unit hexagon: $p_{\mathrm{hex,max}} = p_{\mathrm{hex,min}} = 0.1450142372134049\ldots$, $p_{\mathrm{hex}} = 0.2900284744268098\ldots$; zero-$T$ variance prefactor $p_{\mathrm{hex}}/36 = 0.0080563465118558\ldots$.
- Exact zero-$T$ $2\beta$ excitations (3-fold symmetric under $\mu_0$): $p_{e_1} = p_{e_2} = p_{\mathrm{ovh,3}} = p_{\mathrm{ovh,4}} = 0.0579850231346715\ldots$; independent $(3\mathbb{Z})^2$ sublattice prefactor $c_-(1,1) = p_{2\beta}/9 = 0.0064427803482968\ldots$ (unconditional for dimer $-$ HMSOS for all $\beta > 0$; conditional on uniform-in-$n$ $\beta \to \infty$ local convergence to $\mu_0$ for HMSOS $-$ SOS and SOS $-$ Int).
- Bulk-bubble separation (unconditional, large $\beta$): $\tau_\beta^{\mathrm{Ising}}(1,1) - \tau_\beta^{\mathrm{Int}}(1,1) \in [(2 - o_\beta(1))e^{-6\beta},\; (12 + o_\beta(1))e^{-6\beta}]$. Zero-$T$ edge-only-adjacent single-cube bubble density (1 orientation, $+$-phase, under $\mu_0$): $p_{\mathrm{bub}}(1,1) = 0.0705565842709497\ldots$, giving the conditional enhanced lower bound $(2.141113168541 - o_\beta(1))e^{-6\beta}$ (conditional on uniform-in-$n$ convergence of $\mathbb{E}_{\mu_n^U}[\mathbf{1}_{\mathrm{pat}_{\mathrm{bub}}}]$ to $p_{\mathrm{bub}}(1,1)$ as $\beta \to \infty$).

### 5.4. Exact Zero-Float Finite-Box and Tilted-Cylinder Certificates ($6 \times 65{,}536 = 393{,}216$ configs)

| System | $N_0$ | GS deg | $K \equiv 1$ | First bubble $[k, c_k]$ | First overhang $[k, c_k]$ | $\operatorname{Var}(\mathfrak{h}_{11})$ at $x=0$ | $\operatorname{Var}(\mathfrak{h}_{11})$ at $x=1/100$ | $K \ge 3$ configs |
|---|---:|---:|:---:|---|---|---|---|---:|
| `box_flat_0_0` | 4 | 1 | `True` | `[3, 8]` | `[5, 20]` | `0` (`0.000000000000`) | `0.000204078580` | 0 |
| `box_tilt_1_2__1_2` | 10 | 11 | `True` | `[3, 50]` | `[1, 1]` | `50/121` (`0.413223140496`) | `0.415109436914` | 0 |
| `box_tilt_1__1_2` | 14 | 31 | `True` | `[3, 51]` | `[1, 16]` | `424/961` (`0.441207075963`) | `0.446371593533` | 0 |
| `box_tilt_1__1` | 16 | 57 | `True` | `[3, 48]` | `[1, 54]` | `2180/3249` (`0.670975684826`) | `0.673347536739` | 0 |
| `cyl_horiz_n2_Th11_M2` | 8 | 24 | `False` | — | — | — | — | 40 |
| `cyl_tilted_n2_Th11_M2` | 8 | 18 | `True` | — | — | — | — | 0 |

---

## 6. Verification Architecture

1. **Dual independent exact C++17 contour enumerators:** Method A (`src/enum_contours_dfs.cpp`, OpenMP edge-parity DFS) vs. Method B (`src/enum_contours_animals.cpp`, 18-neighbor Redelmeier cube animals), compiled with `-Wall -Wextra -Wpedantic -Werror`, self-tested, and cross-checked through $m = 18$ (animals extended to $m = 20$).
2. **Zero-float pure-integer/`Fraction` finite-box verifier:** `src/exact_finite_boxes.py` across $6 \times 65{,}536 = 393{,}216$ spin configurations.
3. **50-digit `python-flint` Arb & exact `Fraction` theorem certifier:** `src/certify_c2.py` certifying Kraft $(p, q, x)$, Fernández–Procacci $\beta_{\mathrm{FP}}$, enlarged-activity wall decay $(a_w, \delta)$, $\epsilon_{\mathrm{wall}}(\beta)$, $\beta_{\mathrm{mix}}$, $\beta_{\mathrm{ms}}(1)$, exact-decay `cor:activities` $\lambda \in \{1/64, 1/32, 1/26, 1/25\}$ (plus weakened $\lambda = 1/13$ remark), Theorem 4(a) Dobrushin $\beta_{\mathrm{Dob}} = 2.10$ and plane fiber budget $37 e^{-t/25}$, 7-slope KOS stiffness ($\det Q = \pi^2$), and exact 1-D residue Kasteleyn probabilities (`acb.integral`).
4. **Independent auditor & 19-case adversarial tamper suite:** `src/verify_cert.py --tamper` rejecting `19/19` mutations.
5. **Theorem 4(a) counterexample & repaired-event check:** `src/check_rev1_thm4.py` reproducing the counterexample to the original $F_u$ and verifying the repaired strictly $\sigma_{\mathcal{I}}^{\setminus S_v}$-measurable $G_u^{(v)}$.
6. **Byte-identical replay:** Double-run of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` and fresh remote clean-clone replay on Slurm CPU matching `check_output.txt`.
