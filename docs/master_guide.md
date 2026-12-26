# Project Chimera — Master Guide

A structured overview of the four main findings, symbol glossary, 17 documented complexity conservation walls, and reproducible Java/Python verification suite in this repository.

For complete self-contained proofs, see:
- [Monograph Volume I: Algebraic Complexity Theorems and Complete Proofs](monograph_vol_i_theorems_and_proofs.md)
- [Monograph Volume II: TSP Structural Theorems, Exact Algorithms, Barriers, and Open Directions](monograph_vol_ii_tsp_barriers_and_agenda.md)

---

## 1. Executive Summary

Since 1962, Bellman and Held–Karp's $O^*(2^n)$ dynamic program has remained the benchmark for elementary exact algorithms for general arbitrary-weight Traveling Salesperson Problem (TSP). Project Chimera systematically investigates why the $2^n$ factor persists across algebra, geometry, linear programming, Clifford algebras, FFTs, tensor networks, and tropical combinatorics—cataloging **17 structural barriers** explaining why common relaxations and algebraic encodings shift rather than eliminate exponential cost.

Alongside these barriers, the project establishes and computationally verifies **four concrete results**:

1. **Exact Determinantal Complexity of $\mathrm{HC}_4$:** $\mathrm{dc}_{\mathbb{C}}(\mathrm{HC}_4) = \mathrm{dc}_{\mathbb{F}_2}(\mathrm{HC}_4) = 10$ (improving Held–Karp's $13 \times 13$ Grenet lift), $\mathrm{dc}_{\mathbb{Z}}(\mathrm{HC}_4) \le 11$, and no real $10 \times 10$ lift has a $6$-dimensional endpoint kernel.
2. **Characteristic-2 Nilpotent Crossing Contraction:** Over $\mathbb{F}_2$ and $\mathbb{F}_{2^k}$, $\mathrm{SWAP} = I \oplus M_1$ collapses into a rank-$1$ nilpotent operator ($M_1^2 = 0$), reducing the crossing contraction exponent from $c_{\mathbb{R}} = \frac{1}{2} + \frac{1}{4}\log_2(3) \approx 0.89624$ to $c_{\mathbb{F}_2} = 2 - \frac{3}{4}\log_2(3) = H(1/4) \approx 0.81128$ ($1.909\times$ fewer recursion levels).
3. **Tightened Elementary Directed Hamiltonicity Bound & LGV Floor:** Within the $d$-group parity-isolation framework (Koana–Kumabe, `arXiv:2609.39062`), unlocking $d = 2$ improves the bound from $O^*(1.91327^n)$ to $O^*(1.86065^n)$ (and arbitrary-weight Directed Bottleneck TSP). A matching $K_{2,2}$-chain LGV adversary establishes an exact $\frac{7\sqrt{10}}{12} \approx 1.844662^n$ floor for independent $d$-group isolation paired with positive affine covers, plus a $> 2^n$ barrier for Directed $(1, 2)$-TSP.
4. **Royle-18 Obstruction, Hook/Catalan Lower Bounds, Ring Identities, and Exact TSP Engines:** Shows that general-$K_n$ symmetric price-tightness holds for all $K_5$ and $K_6$ yet fails at $n = 18$ even under the strict triangle inequality (via Royle's double-Petersen uniquely Hamiltonian graph); proves unconditional $\Omega(3^n / n)$ Hook and $\Omega((q + 1)^n / \operatorname{poly}(n))$ Catalan lower bounds for set-multilinear depth-3 circuits and row-ordered ABPs; records six ring identities for `#HC_n` and $F_2(A)$; and benchmarks five exact weighted TSP engines.

### Comparison Against Prior Work

| Problem / Benchmark | Prior Frontier Cited | Project Chimera Result | Key Verification Program |
| :--- | :--- | :--- | :--- |
| **4-City TSP Determinantal Complexity $\mathrm{dc}(\mathrm{HC}_4)$** | Held–Karp ABP $= 13$; Mignon–Ressayre LB $= 6$; Sheshadri (Nov 2026) $\mathrm{dc}_{\mathbb{C}}(\operatorname{perm}_4) = 15$ | $\mathrm{dc}_{\mathbb{C}}(\mathrm{HC}_4) = \mathrm{dc}_{\mathbb{F}_2}(\mathrm{HC}_4) = 10$, $\mathrm{dc}_{\mathbb{Z}} \le 11$, no dim-6 real $10 \times 10$ lift | [`ChimeraPhase11ExactProofCertifier.java`](../src/finding1_dc_hc4/ChimeraPhase11ExactProofCertifier.java) |
| **Boolean Tensor-Network Crossing Exponent ($\mathbb{F}_{2^k}$)** | $c_{\mathbb{R}} = \frac{1}{2} + \frac{1}{4}\log_2(3) \approx 0.89624$ over $\mathbb{R}$ (Oct 2026) | $c_{\mathbb{F}_2} = 2 - \frac{3}{4}\log_2(3) = H(1/4) \approx 0.81128$, Wilson–Lucas formula, live $\mathbb{F}_{2^{16}}$ TSP | [`ChimeraPhase5AllThreeStrikes.java`](../src/finding2_char2_crossing/ChimeraPhase5AllThreeStrikes.java) |
| **Elementary $d$-Group Directed HC & Bottleneck-ATSP** | Koana–Kumabe (Sep 2026, `arXiv:2609.39062`): $O^*(1.91327^n)$ at $d = 3$ | $O^*(1.86065^n)$ at $d = 2$, exact $1.844662^n$ LGV minimax floor, $(1, 2)$-ATSP $> 2^n$ barrier | [`ChimeraMoveADirectedHC18644Audit.java`](../src/finding3_directed_hc/ChimeraMoveADirectedHC18644Audit.java) |
| **FGLY General-$K_n$ Extension, Depth-3 LBs & Exact TSP** | FGLY (Oct 2026, `arXiv:2610.41178`): $O^*(1.9567^n)$ for $\alpha > 3/7$; Held–Karp $2^n$ DP | Royle-18 strict-metric disproof; $\Omega(3^n/n)$ Hook & Catalan LBs; Tropical Swap-Dominance (`640 KB` at $n = 32$) | [`ChimeraMove1UntriedAnglesLab.java`](../src/finding4_royle18_and_lb/ChimeraMove1UntriedAnglesLab.java) |
| **General Dense Arbitrary-Weight Sum-TSP** | Non-elementary galactic $2^{o(n)}$ preprints (`arXiv:2612.27184`, `2612.29550`, $n > 10^{108}$); elementary still $O(2^n n^{1.855})$ | Cataloged 17 barriers; reduced elementary $< 2^n$ TSP to beating $\sigma(d) = \omega(\frac{\log d}{d})$ on sparse degree-$d$ graphs | Open (non-galactic) |

> **Framing Note:** The Directed Hamiltonicity result ($O^*(1.86065^n)$) is positioned strictly as the tightest elementary single-exponential bound inside the Koana–Kumabe $d$-group parity-isolation framework, separate from galactic $2^{o(n)}$ container/tensor-network bounds with astronomical crossover thresholds.

---

## 2. Symbol Glossary

| Symbol | Name | Meaning | Concrete Example |
| :--- | :--- | :--- | :--- |
| $n, N$ | Cities & edge variables | $n$ vertices; $N = n(n - 1)$ directed edges in $K_n$ | At $n = 4$: $N = 12$ edges ($x_{01}, \dots, x_{32}$) |
| $\mathrm{HC}_n(X)$ | Hamiltonian Cycle polynomial | Sum over all $(n - 1)!$ directed $n$-cycles of edge-variable products | $\mathrm{HC}_4$ has $6$ degree-$4$ monomials |
| $\mathrm{dc}_{\mathbb{F}}(f)$ | Determinantal complexity | Smallest $m$ such that $f(X) = \det(M_0 + \sum x_e M_e)$ over $\mathbb{F}$ | $\mathrm{dc}_{\mathbb{C}}(\mathrm{HC}_4) = \mathrm{dc}_{\mathbb{F}_2}(\mathrm{HC}_4) = 10$ |
| $\operatorname{Sing}(f)$ | Singular locus | Points $x$ where all first partial derivatives of $f$ vanish | $\dim_{\mathbb{C}} \operatorname{Sing}(\mathrm{HC}_4) = 6$, $\dim_{\overline{\mathbb{F}_2}} = 7$ |
| $K, \rho^{\mathrm{quad}}$ | Endpoint kernel & quadratic rank | Subspace $b(z) = c(z) = 0$; essential dimension of $Q_z(y)$ (valid in char $2$) | Orbit `#7` over $\mathbb{F}_2$: $\operatorname{rank}(H) = 4$, $\rho^{\mathrm{quad}} = 5$ |
| $\mathrm{SWAP}^{\otimes \lambda}$ | $\lambda$-bit wire crossing | $4^\lambda \times 4^\lambda$ matrix swapping two $\lambda$-bit bundles | At $\lambda = 6$: $4096 \times 4096$ |
| $O_j, W_{r,s}(m)$ | Layer-$j$ operator & inclusion matrix | $j$ copies of nilpotent $M_1$ among $\lambda$ wires; $W_{r,s}$ tests $A \subseteq B$ | At $\lambda = 6, j = 3$: exact $\mathbb{F}_2$-rank $= 364$ |
| $H(p)$ | Binary entropy | $-p \log_2 p - (1 - p) \log_2(1 - p)$ | $H(1/4) = 2 - \frac{3}{4}\log_2(3) \approx 0.8112781$ |
| $d, M$ | Incoming arc groups | Groups entering each vertex ($M = 2^d - 1$ non-empty subsets) | $d = 2 \implies M = 3$, parity cost $(7/4)^n = 1.75^n$ |
| $\delta, \rho$ | Deletion & subset probabilities | $\delta$: arc deletion probability; $\rho = (1 - \delta)/M$ per non-empty subset | Optimal $d = 2$: $\delta^{***} \approx 0.059465$, $\rho^{***} \approx 0.313512$ |
| $g_G(z)$ | Odd-isolation polynomial | Multilinear $\mathbb{F}_2[z]$ sum over Hamiltonian $s \to t$ paths | $\Pr[g_G \neq 0] \ge (t^{***})^{n-1}$, $t^{***} \approx 0.940535$ |
| $L_k$ | LGV $K_{2,2}$-chain | $(2k + 5)$-vertex ladder of $K_{2,2}$ layers with nilpotent $J^2 = 0$ | Floors independent $d$-group isolation at $\ge 1.844662^n$ |
| $\alpha, N_{m,k}$ | Independent-set ratio | Fraction of vertices with no internal edges; FGLY beats $2^n$ iff $\alpha > 3/7$ | Bipartite $\alpha = 1/2 \implies 1.95664^n$ |
| $F_q(A)$ | $q$-Fermionant | $(-1)^n \sum_{\sigma \in S_n} (-q)^{c(\sigma)} \prod A_{i,\sigma(i)}$ | At $q = 2$: $F_2(A) = \sum_S \det(A[S]) \det(A[S^c])$ |
| $\operatorname{SwapPen}$ | Cross-subset swap penalty | Worst-case suffix cost increase under interior swap $a \to b$ | $n = 32, W = 10^{12}$ TSP: `640 KB` vs `1.1 TB` Held–Karp |
| $G_{n,d}$ | High-girth $d$-regular expander | Adversary graph with tree-like local balls and $\alpha \ll 3/7$ | Defeats local shrinking and naive cost-bound pruning |

---

## 3. Summary of the Four Findings

### Finding 1 — Exact Determinantal Complexity $\mathrm{dc}_{\mathbb{C}}(\mathrm{HC}_4) = \mathrm{dc}_{\mathbb{F}_2}(\mathrm{HC}_4) = 10$
- **Upper bounds:** Explicit $10 \times 10$ lift $M_{10}(X)$ over $\mathbb{C}$ and $\mathbb{F}_2$ (via $Q_3 = A_3 B_3$ with $i^2 = -1$, or $i = 1$ mod $2$) and explicit $11 \times 11$ integer lift $M_{11}(X)$ over $\mathbb{Z}$.
- **Lower bounds:** Three-step proof—(1) exact torus-strata dimension $\dim_{\mathbb{C}} \operatorname{Sing} = 6 < 8$ and $\dim_{\overline{\mathbb{F}_2}} \operatorname{Sing} = 7 < 8$ forces origin corank $1$; (2) field-universal Quadratic-Form Descent yields $m \ge 13 - \dim(K) + \lceil \rho^{\mathrm{quad}}_K / 2 \rceil$; (3) torus degeneration + deterministic Bareiss certification over all $772$ coordinate kernels gives $\min = 10$ over both $\mathbb{C}$ and $\overline{\mathbb{F}_2}$.
- **Dim-6 real obstruction:** No real $10 \times 10$ lift has $\dim_{\mathbb{R}} K = 6$ (Orbit `#7` ruled out by Sylvester's Law of Inertia; Orbits `#4` and `#6` by the Spinor Factorization Theorem; no non-coordinate $6$-planes exist by Hilbert's Nullstellensatz).
- **Full proof:** [Volume I, Chapter 1](monograph_vol_i_theorems_and_proofs.md#chapter-1-exact-determinantal-complexity-of-the-4-vertex-hamiltonian-cycle-polynomial-mathrmhc_4).

### Finding 2 — Characteristic-2 Wilson–Lucas Nilpotent Crossing Contraction
- Over $\mathbb{F}_2$, $\mathrm{SWAP} = I \oplus M_1$ with $M_1^2 = 0$, giving exact horizontal–vertical duality $\operatorname{HorizRank}_{\mathbb{F}_2}(O_j) = \operatorname{VertRank}_{\mathbb{F}_2}(O_{\lambda - j})$.
- Exact rank formula via subset-inclusion matrices $W_{s-j, s}(\lambda - t)$ and Wilson–Lucas theory, verified bit-exact to $\lambda = 6$ ($4096 \times 4096$: `364` vs. `694`).
- Asymptotic limit $c_{\mathbb{F}_2} = 2 - \frac{3}{4}\log_2(3) = H(1/4) \approx 0.8112781$, plus complete $GL_2(\mathbb{F}_2)$ classification of all six rank-$(1, 1)$ single-wire splits.
- Demonstrated live on non-planar $\mathbb{F}_{2^{16}}$ Cut&Count TSP (`OPT = 18`, peak bond rank `46` vs. `67` characteristic-$0$ and `256` raw).
- **Full proof:** [Volume I, Chapter 2](monograph_vol_i_theorems_and_proofs.md#chapter-2-characteristic-2-wilsonlucas-nilpotent-crossing-contraction-theorem).

### Finding 3 — $O^*(1.86065^n)$ Directed Hamiltonicity & $1.844662^n$ LGV Floor
- Proves a 3-syzygy subspace bound (Lemma 3.1), a universal 4-syzygy bound $\Pr \le 8\rho^4$ for all $p \ge 4$ (Lemma 3.2), a 2-step arc-contraction bijection (Lemma 3.3), an exact Fourier vanishing bound $q_0(\delta) = \delta^2 + 3\rho^2$ on $\mathbb{F}_2^2$ (Lemma 3.4), and a unified $E_1$-conditional bound on $[0.047, 0.085]$ (Lemma 3.5).
- Unlocks $d = 2$ ($1.75^n$ parity step) with survival root $t^{***} \approx 0.940535$, yielding $O^*((7 / (4t^{***}))^n) = O^*(1.86065^n)$ for Directed Hamiltonian Cycle and arbitrary-weight Directed Bottleneck TSP.
- Matches with an LGV $K_{2,2}$-chain adversary proving no independent $d$-group distribution paired with positive affine covers beats $\frac{7\sqrt{10}}{12} \approx 1.844662^n$ (with mixture optimality at $p = 0^+$ in both quenched and annealed models), and that $2d$-group Directed $(1, 2)$-TSP remains $> 2^n$ for all $d \ge 1$.
- Also establishes two non-BKK17 $\mathbb{F}_2$ parity identities for `#HC_n mod 2` (Half-Fermionant diagonal invariance and Involution-Matching Laplacian identity).
- **Audit program:** [`ChimeraMoveADirectedHC18644Audit.java`](../src/finding3_directed_hc/ChimeraMoveADirectedHC18644Audit.java) (6/6 audits pass in ~3.3 s).

### Finding 4 — Royle-18 Obstruction, Hook/Catalan Lower Bounds, Ring Identities & Exact TSP Engines
- Derives FGLY's exact $\alpha = 3/7$ phase transition and proves general-$K_n$ symmetric price-tightness holds on all $K_5$ and $K_6$ yet fails at $n = 18$ under the strict triangle inequality (Royle-18 double-Petersen graph).
- Proves unconditional $\Omega(3^n/n)$ Hook lower bounds for $\mathrm{HC}_n$ and $\Omega((q + 1)^n / \operatorname{poly}(n))$ Catalan lower bounds for $F_q(A)$ against set-multilinear depth-3 circuits and row-ordered ABPs, even with subtraction.
- Records six exact ring identities for `#HC_n` and $F_2(A)$ (master determinant / division-free formula, det–perm principal-minor identity, $O(n^2)$-RAM Tutte–Ryser formula, Laplacian–Binet–Minc identity, $\alpha$-permanent star-graph identity, and Glynn / torus-commutator formulas for $F_2(A)$), plus the Lindström–Potts rank obstruction.
- Benchmarks five exact weighted TSP engines:

| # | Engine / Theorem | Core Mechanism | Reported Benchmark | Source |
| :-: | :--- | :--- | :--- | :--- |
| 1 | Tropical Swap-Dominance | Cross-subset pruning via worst-case 2-neighbor swap penalty | $n = 32, W = 10^{12}$ clustered: `209.5 ms`, `640 KB` vs. `1.1 TB` HK | [`ChimeraIdea2TropicalDominance.java`](../src/tsp_engines/ChimeraIdea2TropicalDominance.java) |
| 2 | Dual-Potential Slack-Clamping | Clamps negative 2-factor dual slacks to $-(G_{\text{cap}} + 1)$ in $\mathbb{F}_{2^{16}}$ DFT | $n = 24, W \approx 10^6$: `260 ms`, `< 1 MB` vs. `3.2 GB` HK | [`ChimeraStrike1Fusion.java`](../src/tsp_engines/ChimeraStrike1Fusion.java) |
| 3 | 2-Crossing Cut-Quotienting | Shifts cut $H$ with $c_{\min} > B/4$ by $s = \lfloor (4c_{\min} - B - 1)/2 \rfloor$ | $\Delta = 2 \times 10^6$ cut trap: `42.7 ms`; $n = 20, W = 10^{12}$ Euclidean | [`ChimeraIdea3BitScaling.java`](../src/tsp_engines/ChimeraIdea3BitScaling.java) |
| 4 | 50% Edge-Matching Contraction + 2-Opt Filter | Contracts cheaper tour matching ($\le \mathrm{OPT}/2$) into $n/2$ rigid bars | Dense $K_{24}$: `384 KB` RAM; $K_{16}$ random: `1.13 ms` | [`ChimeraPath1MatchingContractLab.java`](../src/tsp_engines/ChimeraPath1MatchingContractLab.java) |
| 5 | Factored $1.414^n$ City-Cut Stitcher & Dual-Kruskal 1-Tree | Independent 50% open-path DP + $O(m^5)$ contractions; 1-Tree B&B | Factored $K_{24}$: `24.7 ms`; Dual-Kruskal $K_{28}$: `0.21–9.47 ms` | [`ChimeraPath2CutDichotomyLab.java`](../src/tsp_engines/ChimeraPath2CutDichotomyLab.java), [`ChimeraPath3KruskalOrderLab.java`](../src/tsp_engines/ChimeraPath3KruskalOrderLab.java) |

---

## 4. Atlas of All 17 Complexity Conservation Walls

### Group A — Discrete Algebraic & Linear-Algebraic Walls (Walls 1–5)
1. **Commutative Nilpotent Dimension Wall** ([`ChimeraSingleShot.java`](../src/walls_and_labs/ChimeraSingleShot.java)): Any commutative algebra $R$ with $w_1 \cdots w_L \neq 0$ and $w_i^2 = 0$ forces all $2^L$ subset products to be linearly independent, so $\dim(R) \ge 2^L = 2^{n-2}$.
2. **Additive Pigeonhole FFT Length Wall** ([`ChimeraMatmulFFT.java`](../src/walls_and_labs/ChimeraMatmulFFT.java)): Vertex tags in $[0, B]$ isolating Hamiltonian walks by sum $T^*$ must satisfy $kB + 1 \ge \binom{n}{k}$ at $k = \lfloor n/2 \rfloor$, forcing $B = \Omega(2^n / n^{3/2})$.
3. **Non-Commutative Clifford / Pauli Trace-Rank Wall** ([`ChimeraNonCommutative.java`](../src/walls_and_labs/ChimeraNonCommutative.java)): Matrix size drops to $2^{n/2}$ (yielding $O(n \cdot 1.414^n)$ RAM), but isolating $Z^{\otimes n/2}$ from $\{I, X, W\}$ requires probe rank $2^{n/2}$, restoring $2^n$ time.
4. **Boltzmann / $z^w$ Precision & Carry-Window Wall** ([`ChimeraDoor3Weighted.java`](../src/walls_and_labs/ChimeraDoor3Weighted.java), [`ChimeraIdea3BitScaling.java`](../src/tsp_engines/ChimeraIdea3BitScaling.java), [`ChimeraExponentAttackLab.java`](../src/walls_and_labs/ChimeraExponentAttackLab.java)): Cancelling a decoy against $\mathrm{OPT}$ at weight scale $W$ forces $\Omega(nW)$ precision bits or DFT length $N > nW$.
5. **Anti-Diagonal Rank Wall:** For any multiplicative encoding of subpath weights $a, b \in \{0, \dots, T\}$ detecting $a + b \le T$, the $(T + 1) \times (T + 1)$ matrix $M_{a,b} = \varphi(u(a) \cdot v(b))$ is nonzero on the anti-diagonal and zero below it, forcing $\dim(\mathcal{A}) \ge T + 1 = \Omega(nW)$.

### Group B — Geometric, Polyhedral & Tropical Walls (Walls 6–10)
6. **Petersen $2/3$ Ghost & Rothvoß Polytope Wall** ([`ChimeraDoor2Geometry.java`](../src/walls_and_labs/ChimeraDoor2Geometry.java)): Setting $x_e = 2/3$ on the Petersen graph satisfies Held–Karp subtour and Blossom cuts at cost $10$ despite $\mathrm{OPT} = 11$; Rothvoß (2014) showed every exact LP lift of the TSP polytope requires $2^{\Omega(n)}$ inequalities.
7. **Tropical Non-Subtraction `SWAP` Wall** ([`ChimeraETHAndTargetsLab.java`](../src/walls_and_labs/ChimeraETHAndTargetsLab.java)): Over $(\min, +)$, $\mathrm{SWAP}^{\otimes \lambda}$ is a $4^\lambda \times 4^\lambda$ permutation matrix; any rank-$1$ tropical outer product covering two entries creates an illegal shortcut, locking $\operatorname{tropRank}(\mathrm{SWAP}^{\otimes \lambda}) = 4^\lambda$.
8. **Jerrum–Snir Oblivious Tropical Wall** ([`ChimeraPivot3LowerBounds.java`](../src/walls_and_labs/ChimeraPivot3LowerBounds.java)): Any oblivious $(\min, +)$ circuit for general $K_n$ TSP requires $\Omega(n^2 2^n)$ gates by Rectangle Purity.
9. **Kirchhoff Subtraction Loophole & Natural Proofs Barrier** ([`ChimeraPivot3LowerBounds.java`](../src/walls_and_labs/ChimeraPivot3LowerBounds.java)): Subtraction collapses $n^{n-2}$ spanning trees into one $O(n^3)$ Laplacian determinant, and Shifted Partial Derivatives score $\det_4 \in VP$ (`416`) close to $\operatorname{perm}_4 \in VNP$ (`512`).
10. **Field-Independent Hessian Lower Bound:** Over every field $\mathbb{F}$ (including $\mathbb{F}_2$), $\det(M(X)) = f(X)$ implies $\operatorname{rank}_{\mathbb{F}}(\operatorname{Hess}_f(p)) \le 2m$ at every zero $p$ of $f$, giving $\mathrm{dc}_{\mathbb{F}}(\mathrm{HC}_n) \ge n(n - 1)/2$.

### Group C — Split-and-List, Sparsification & Expander Walls (Walls 11–17)
11. **Unbalanced Rectangular Split & Pairwise-Decomposability Wall** ([`ChimeraPath4ThresholdAndUnbalancedLab.java`](../src/tsp_engines/ChimeraPath4ThresholdAndUnbalancedLab.java)): Any 3-way arc split $(a, a, c)$ avoiding the $n/2$ equator forces $a \in [1/4, 1/2]$, pushing dominance cost above $4.0^n$ even for $\omega = 2$.
12. **Elementary $K$-Tour Pool Wall:** Keeping $K$-tour pools below $2^n$ on $N = Dn$ edges forces $K = \Omega(D \log D) \gg 2$, causing elementary splitting checks to blow up to $c^{Kn} \gg 2^n$.
13. **Sparsification–Saving Criterion & High-Girth Expander $G_{n,d}$:** Weighted TSP sparsification (`arXiv:2612.29550`, Lemma 3.1) reduces dense $K_n$ to $2^{O(n \log d / d)}$ degree-$d$ graphs, so an elementary $< 2^n$ dense TSP algorithm requires saving $\sigma(d) = \omega(\frac{\log d}{d})$ on sparse degree-$d$ graphs. On high-girth expanders $G_{n,d}$, local balls are trees and $\alpha \le \frac{2 \ln d}{d} \ll 3/7$, defeating local shrinking and naive DP savings.
14. **The $77.29\%$ MST Overlap Wall:** Guessing $\alpha n$ MST edges inside $H^*$ costs $\approx 2^{(1 - \alpha + H(\alpha))n}$, which falls below $2^n$ only when $H(\alpha) < \alpha \iff \alpha > 77.29\%$.
15. **Degree-$d$ Coordinate Explosion Law:** For $d \ge 6$, non-subset combinatorial objects grow past $2^n$ as a power of $d$ (perfect matchings $\sim (d/e)^{n/2}$, 2-factors $\sim ((d - 1)/e)^n$, spanning trees $\sim (d/\sqrt{e})^n$, $n$-edge subsets $\sim (ed/2)^n$), whereas vertex subsets stay $2^n$.
16. **Block-Constant Price Disproof & Meredith Network:** Forcing blocks of vertices to share one price fails already on $K_{3,3}$. On Meredith's $d$-regular, $d$-connected non-Hamiltonian graphs with tiny internal weights, $\mathrm{SELP} \approx 0 \ll \mathrm{OPT} = \Omega(n/d)$, defeating subset cost-bound pruning on $(1 - 2^{-\Omega(d)}) 2^n$ subsets.
17. **Non-Associative Algebra Empirical Wall** ([`ChimeraSeam3Discovery.java`](../src/walls_and_labs/ChimeraSeam3Discovery.java), [`ChimeraSeam3Pivot1.java`](../src/walls_and_labs/ChimeraSeam3Pivot1.java), [`ChimeraPivot1AntiCommAudit.java`](../src/walls_and_labs/ChimeraPivot1AntiCommAudit.java)): Testing 27,005+ non-associative multiplication tables (octonions, split-octonions, 7D Malcev cross, 16D sedenions, $\mathfrak{sl}_3$, random/anti-commutative tensors), 12,000 AST programs, and 8,000 block gadgets yielded $0$ separators defeating `N4_C4C4_8` and Petersen.

---

## 5. Reproducible Verification Ledger

| Verification Track | Primary Program(s) | What Is Audited | Recorded Result |
| :--- | :--- | :--- | :--- |
| **Finding 1 ($\mathrm{dc}(\mathrm{HC}_4) = 10$)** | [`ChimeraPhase11ExactProofCertifier.java`](../src/finding1_dc_hc4/ChimeraPhase11ExactProofCertifier.java) | Exact `BigInteger` Bareiss on all $4,096$ strata, all $772$ kernels ($\mathbb{Q}$ & $\mathbb{F}_{2^{16}}$), $7$ orbits, exhaustive $4,096$ $\mathbb{F}_2$ check of $M_{10}$, exact $M_{11}$ | 4/4 certs pass (`0.08 s`, deterministic) |
| **Finding 1 (Dim-6 Real & $\mathrm{HC}_5$)** | [`ChimeraPhase14LMCGDecider.java`](../src/finding1_dc_hc4/ChimeraPhase14LMCGDecider.java), [`ChimeraPhase15HC5ExactDecider.java`](../src/finding1_dc_hc4/ChimeraPhase15HC5ExactDecider.java) | All $4,096$ strata ($20$ coord + $12$ cubic), matrix-free LM-CG on Orbits `#3`–`#6`, and $\mathrm{HC}_5$ exact scan | Consistent with Theorem 1.2(4) |
| **Finding 2 (Char-2 Wilson–Lucas)** | [`ChimeraPhase5AllThreeStrikes.java`](../src/finding2_char2_crossing/ChimeraPhase5AllThreeStrikes.java), [`ChimeraPhase6LiveTspAndLiftHunt.java`](../src/finding2_char2_crossing/ChimeraPhase6LiveTspAndLiftHunt.java) | Exact $\mathbb{F}_2$ rank & duality to $\lambda = 6$ ($4096 \times 4096$); live $\mathbb{F}_{2^{16}}$ Cut&Count Petersen & weighted TSP | `0/65,536` errors; `364 == 364`; `OPT = 18` exact |
| **Finding 3 (Directed HC & LGV)** | [`ChimeraDirectedIsolationFalsifierLab.java`](../src/finding3_directed_hc/ChimeraDirectedIsolationFalsifierLab.java), [`ChimeraMoveADirectedHC18644Audit.java`](../src/finding3_directed_hc/ChimeraMoveADirectedHC18644Audit.java) | Exhaustive $n = 5$ ($1,194$ digraphs), all $256$ 4-syzygies, `600/600` bijections, exact $4^{|A|}$ on $210$ orbits, LGV formula, live 40-bit Bottleneck-ATSP | 6/6 audits pass (`3.32 s`, `0` violations) |
| **Finding 4 (Royle-18 & Lower Bounds)** | [`ChimeraPhase2Lab4Definitive.java`](../src/finding4_royle18_and_lb/ChimeraPhase2Lab4Definitive.java), [`ChimeraMove1UntriedAnglesLab.java`](../src/finding4_royle18_and_lb/ChimeraMove1UntriedAnglesLab.java), [`Chimera2nLowerBoundProver.java`](../src/finding4_royle18_and_lb/Chimera2nLowerBoundProver.java) | Exhaustive $K_5$ ($32/32$) & $K_6$ ($729/729$) Reverse-LP; Royle-18 (1 cycle, $\lambda = +999.3 > 0$); hook ranks `1,2,6,20,70` & Depth-3 $\mathrm{HC}_n$ | Pass (exact over $\mathbb{F}_{10^9 + 7}$) |
| **Finding 4 (Exact TSP Engines)** | `src/tsp_engines/*.java` | Self-tests vs. Held–Karp and scaling benchmarks past `3.2 GB`, `57.3 GB`, and `1.1 TB` Held–Karp memory thresholds | Exact matches across test suites |
