# Project Chimera — Mathematical Monograph, Volume II
## TSP Structural Theorems, Exact Algorithms, Complexity Barriers, and Open Directions

Volume I presents the algebraic-complexity theorems and complete proofs. This volume documents the structural and algorithmic TSP theorems, summarizes the core complexity barriers identified across the codebase, and outlines open theoretical directions for future investigation.

---

# Chapter 4. Tropical Price-Tightness, FGLY's $\alpha = 3/7$ Threshold, and the Royle-18 Disproof

## 4.1 Exact Derivation of the $\alpha = 3/7$ Threshold in Fang–Guo–Lu–Yao (2026)

Let $G = (V, E)$ be an $n$-vertex graph with generic real edge weights $w$ and an independent set $R \subseteq V$ of size $k = \alpha n$, with complement $L = V \setminus R$ of size $m = (1 - \alpha) n$.

By **FGLY Theorem 2.8** (`arXiv:2610.41178`, proved via Brouwer's Fixed-Point Theorem and Thomason's Lollipop Parity Theorem), every optimal Hamiltonian cycle $H^*$ contains a **canonical balanced $1$-assignment** $A_d: R \to L$ ($d_l = |A_d^{-1}(l)| \in \{0, 1, 2\}$, $\sum_{l \in L} d_l = k$) that minimizes $\sum_{r \in R} w(r, A_d(r))$ among all assignments with load vector $d$. Consequently, every block prefix of $H^*$ lies inside the compatible subset family $\mathcal{C}_R(w) = \bigcup_d \{U \subseteq V : U \text{ respects } A_d\}$.

**Proposition 4.1 (Exact $\alpha = 3/7$ Phase Transition).** The FGLY upper bound on $|\mathcal{C}_R(w)|$ is:
$$N_{m, k} \;=\; 2^{k - m} \sum_{j = k}^{2m} [z^j](2 + z + z^2)^m \;=\; 2^n \cdot \Pr\!\left[\sum_{i=1}^{m} X_i \;\ge\; k\right], \tag{4.1}$$
where $X_1, \dots, X_m$ are i.i.d. random variables taking values $(0, 1, 2)$ with probabilities $(\frac{1}{2}, \frac{1}{4}, \frac{1}{4})$. Hence $N_{m, k} = O((2 - \varepsilon)^n)$ **if and only if** $\alpha > \frac{3}{7}$.

*Proof.* Write $(2 + z + z^2)^m = 4^m \left(\frac{1}{2} + \frac{1}{4} z + \frac{1}{4} z^2\right)^m = 2^{2m} \sum_{j=0}^{2m} \Pr[\sum_{i=1}^{m} X_i = j] z^j$. Multiplying by $2^{k - m}$ gives $2^{k + m} = 2^n$, establishing (4.1). Since $\mathbb{E}[X_i] = 0 \cdot \frac{1}{2} + 1 \cdot \frac{1}{4} + 2 \cdot \frac{1}{4} = \frac{3}{4}$, Cramér's Large Deviation Theorem guarantees that $\Pr[\sum_{i=1}^{m} X_i \ge k]$ decays exponentially in $n$ if and only if $k > \frac{3}{4} m = \frac{3}{4}(n - k)$, i.e.:
$$\frac{7}{4} k > \frac{3}{4} n \;\iff\; \alpha = \frac{k}{n} > \frac{3}{7} \;\approx\; 0.42857.$$
At $\alpha = 1/2$ (bipartite graphs, $m = k = n/2$), evaluating the Chernoff infimum $\inf_{z \ge 1} \frac{2 + z + z^2}{z} = 1 + 2\sqrt{2}$ (at $z^* = \sqrt{2}$) yields $N_{m, m} \le (1 + 2\sqrt{2})^{n/2} \approx 1.956636^n$. $\square$

**Theorem 4.2 (Bilateral Super-Block Intersection for Bipartite TSP).** For complete bipartite $K_{m, m} = (L \cup R, E)$ with generic real weights $w$, let $H^*$ be the optimal tour, $A_d: R \to L$ its canonical $R$-assignment, and $B_e: L \to R$ its canonical $L$-assignment. Then $F = A_d \cup B_e \subseteq H^*$ is either $H^*$ itself or a vertex-disjoint union of $s = |A_d \cap B_e|$ contiguous super-block paths $P_1, \dots, P_s$ along $H^*$, and every prefix union $U_t = \bigcup_{i=1}^{t} V(P_i)$ lies in the intersection:
$$U_t \;\in\; \mathcal{C}_{\text{bi}}(w) \;=\; \mathcal{C}_R(w) \cap \mathcal{C}_L(w).$$
*Proof.* Every edge of $A_d$ and every edge of $B_e$ lies strictly inside some connected component $P_i$ of $F$. Hence no edge of $A_d$ and no edge of $B_e$ crosses the cut $(U_t, V \setminus U_t)$, which by definition means $U_t \in \mathcal{C}_R(w)$ and $U_t \in \mathcal{C}_L(w)$. $\square$ *(Verified up to $n = 22$, yielding a $2.4\times$–$3.0\times$ constant-factor reduction while preserving the empirical $1.928^n$ marginal slope.)*

---

## 4.2 General $K_n$ Price-Tightness (Conjecture K1): Reverse-LP Equivalence & The Royle-18 Disproof

This section asks whether FGLY's price-tightness property extends to general symmetric complete graphs $K_n$ without an independent-set hypothesis.

**Conjecture K1 (General $K_n$ Symmetric Price-Tightness).** *For every symmetric weight matrix $w$ on $K_n$ with optimal Hamiltonian cycle $H^*$, does there exist a price vector $a \in \mathbb{R}^n$ such that:*
$$\forall v \in V,\; \exists u \in N_{H^*}(v) : \quad w_{uv} + a_u \;=\; \min_{j \neq v} (w_{jv} + a_j)? \tag{4.2}$$

*(Equivalently, shifting $w_{ij} \mapsto \tilde{w}_{ij} = w_{ij} + a_i + a_j$ shifts all tour costs by $2\sum a_i$ while ensuring every city's nearest neighbor in $K_n$ lies on $H^*$.)*

**Theorem 4.3 (Reverse-LP Equivalence for Conjecture K1).** Define the topical (order-preserving, additively homogeneous) operator $\Phi: \mathbb{R}^n \to \mathbb{R}^n$ by:
$$M_v(a) \;=\; \min_{u \in N_{H^*}(v)} (w_{uv} + a_u), \qquad \Phi_j(a) \;=\; \max_{v \neq j} \big(M_v(a) - w_{jv}\big).$$
Then (4.2) fails for $(K_n, w, H^*)$ **if and only if** there exists a violating functional digraph $v: V \to V$ with $v(j) \notin \{j\} \cup N_{H^*}(j)$ and a symmetric weight matrix $w' \ge 0$ (obtained by potential shift $w'_{ij} = w_{ij} + a_i^* + a_j^*$ from a topical eigenvector $\Phi(a^*) = a^* + \lambda \mathbf{1}$) such that $w'(H^*) \le w'(H)$ for all Hamiltonian cycles $H$, and:
$$\lambda + w'_{j, v(j)} \;\le\; w'_{u, v(j)} \qquad \forall j \in V,\; \forall u \in N_{H^*}(v(j)), \quad \text{with } \lambda > 0. \tag{4.3}$$

*Proof.* Equation (4.2) holds iff $\exists a \in \mathbb{R}^n$ with $\Phi(a) \le a$. By the Collatz–Wielandt / Topical Sub-Eigenvector Theorem for additively homogeneous monotone maps, $\Phi$ has a unique additive eigenvalue $\lambda(\Phi) = \inf_{a} \max_j (\Phi_j(a) - a_j)$ attained at a generalized eigenvector $\Phi(a^*) = a^* + \lambda \mathbf{1}$. Shifting $w$ by $a^*$ yields $w'_{ij} = w_{ij} + a^*_i + a^*_j$ (preserving optimality of $H^*$) with $\Phi'(0) = \lambda \mathbf{1}$. Letting $v(j) = \arg\max_{v \neq j} (M'_v(0) - w'_{jv})$ gives $M'_{v(j)}(0) - w'_{j, v(j)} = \lambda > 0$, which forces $v(j) \notin N_{H^*}(j)$ (otherwise $M'_{v(j)}(0) \le w'_{j, v(j)} \implies \lambda \le 0$) and yields (4.3). Conversely, any solution $(w', \lambda > 0)$ of (4.3) satisfies $\Phi'(0) \ge \lambda \mathbf{1} > 0$, so by monotonicity $\lambda(\Phi') \ge \lambda > 0$, proving no $a$ satisfies $\Phi'(a) \le a$. $\square$

*Exhaustive Verification for $K_5$ and $K_6$ ([`ChimeraPhase2Lab4Definitive.java`](../src/finding4_royle18_and_lb/ChimeraPhase2Lab4Definitive.java)):* Running Bland-rule cutting-plane Simplex across all $2^5 = 32$ legal digraphs on $K_5$ and all $3^6 = 729$ legal digraphs on $K_6$ yields $\lambda^* = 0$ in every case—establishing that Conjecture K1 holds for all symmetric $K_5$ and $K_6$ (with no counterexamples observed across $23,362$ randomized and structured instances for $n \le 10$).

**Theorem 4.4 (The Royle-18 Metric Disproof of Conjecture K1).** Conjecture K1 is **false** for $n = 18$, even for generic weights satisfying the strict triangle inequality.

*Proof.* Let $G = (V, E)$ be the $18$-vertex, $28$-edge uniquely Hamiltonian graph with minimum degree $\delta(G) = 3$ constructed by gluing two punctured Petersen graphs $P - v$ (certified in [`ChimeraMove1UntriedAnglesLab.java`](../src/finding4_royle18_and_lb/ChimeraMove1UntriedAnglesLab.java): Hamiltonian cycle $0\text{--}1\text{--}\dots\text{--}17\text{--}0$ plus $10$ chords $\{0,4\},\{0,7\},\{1,14\},\{2,6\},\{3,8\},\{5,10\},\{9,13\},\{9,16\},\{11,15\},\{12,17\}$, giving $16$ vertices of degree $3$, $2$ of degree $4$, and exact undirected Hamiltonian cycle count $= 1$). Choose generic noise $\epsilon_e \in (0, 10^{-6})$ and define symmetric weights on $K_{18}$:
$$w(e) \;=\; \begin{cases} 1.00 + \epsilon_e & e \in H^*, \\ 0.99 + \epsilon_e & e \in E(G) \setminus H^*, \\ 1.97 + \epsilon_e & e \notin E(G). \end{cases}$$
1. **Strict Triangle Inequality:** Every triple satisfies $0.99 + 0.99 = 1.98 > 1.97 + 10^{-6}$, so $(K_{18}, w)$ is a strict metric space.
2. **Strict Uniqueness of $H^*$:** $w(H^*) < 18.00002$. Because $G$ admits no other Hamiltonian cycle, every tour $H' \neq H^*$ uses at least one non-edge ($+0.97$ above $1.00$) and at most $17$ chords ($-0.17$), so $w(H') \ge 18.00 + 0.97 - 0.17 = 18.80 > w(H^*)$.
3. **Price-Tightness Contradiction:** Suppose $a \in \mathbb{R}^{18}$ satisfies (4.2). Let $j^* = \arg\min_{x \in V} a_x$. Since $\delta(G) = 3$, $j^*$ touches at least one chord $\{j^*, v^*\} \in E(G) \setminus H^*$ of weight $0.99 + \epsilon$. Tightness at $v^*$ forces:
   $$1.00 + \min_{u \in N_{H^*}(v^*)} a_u \;\le\; 0.99 + a_{j^*} + 10^{-6} \;\implies\; 1.00 + a_{j^*} \;\le\; 0.99 + a_{j^*} + 10^{-6} \;\implies\; 0.01 \le 10^{-6},$$
   a contradiction. *(By Royle 2017 / Goedgebeur–Meersman–Zamfirescu 2019, no uniquely Hamiltonian graph with $\delta \ge 3$ exists on $n \le 17$ vertices, explaining the absence of small-$n$ counterexamples.)* $\square$

**Proposition 4.5 (Why Undirected Half-Tour $b$-Matchings [Conjecture M1] Survive Royle-18 Yet Fail to Compress $2^n$).** Let $\mathcal{C}_{\text{bM}}(w)$ be the union of component-compatible vertex subsets across all acyclic canonical undirected $b$-matchings $F_d$ of size $n/2$ ($d \in \{0, 1, 2\}^n$, $\sum d_v = n$). For every subset $U \subseteq V$ of size $|U| \ge n / 2$, since $2|U| \ge n$, one may choose a degree vector $d$ supported entirely inside $U$ ($d_v = 0$ for all $v \notin U$, $\sum_{u \in U} d_u = n$). Because $F_d$ has zero edges crossing $(U, V \setminus U)$, whenever any such load inside $U$ yields an acyclic $F_d$, both $U$ and $V \setminus U$ belong to $\mathcal{C}_{\text{bM}}(w)$. Thus permitting $d_v = 0$ on half of $K_n$ avoids the Royle-18 obstruction (`23,412 / 48,620` half-tours) while inflating $|\mathcal{C}_{\text{bM}}(w)|$ to $(1 - o(1)) 2^n$ (`98.2%–99.6%` at $n = 10$). $\square$

---

# Chapter 5. Exact Algorithmic Theorems

## 5.1 Exact Cross-Subset Tropical Swap-Dominance Theorem (Idea 2)

Let $G = (L \cup R, E)$ be a weighted bipartite graph ($|L| = |R| = m$) with non-negative Hungarian-shifted costs $\bar{c}_{u, r} \ge 0$, and consider rolling-layer forward DP states $S = (L_S, R_S, p)$ at path length $k$ starting from $0 \in L$ and ending at $p$.

**Theorem 5.1 (Exact Cross-Subset Tropical Swap-Dominance).** Let $S_1 = (L_1, R_1, p)$ and $S_2 = (L_2, R_1, p)$ be two states at layer $k$ differing by a single interior vertex swap $L_2 = (L_1 \setminus \{a\}) \cup \{b\}$ ($a, b \in L \setminus \{0, p\}$). Let $R_{\text{avail}} = (R \setminus R_1) \cup (\{p\} \text{ if } p \in R)$ and define the worst-case suffix swap penalty:
$$\operatorname{SwapPen}_L(a \to b \mid R_{\text{avail}}) \;=\; \max_{\substack{r_1, r_2 \in R_{\text{avail}} \\ r_1 \neq r_2}} \Bigl[(\bar{c}_{b, r_1} - \bar{c}_{a, r_1}) + (\bar{c}_{b, r_2} - \bar{c}_{a, r_2})\Bigr]. \tag{5.1}$$
Deleting $S_2$ whenever there exists $S_1$ in layer $k$ satisfying either:
1. $\text{dp}[S_1] + \operatorname{SwapPen}_L(a \to b \mid R_{\text{avail}}) < \text{dp}[S_2]$, **or**
2. $\text{dp}[S_1] + \operatorname{SwapPen}_L(a \to b \mid R_{\text{avail}}) = \text{dp}[S_2]$ and $\operatorname{key}(S_1) < \operatorname{key}(S_2)$

(and analogously for interior $R$-swaps and endpoint swaps $p_1 \leftrightarrow p_2$ with penalty $d_{\max 1} + d_{\max 2} - d_{\min}$) preserves the exact global TSP optimum.

*Proof.* Induct on layer $k$. Among all optimal tours $T^*$ whose layer-$(k - 1)$ prefix survived, select $T^*$ minimizing $\operatorname{key}(S^*)$ at layer $k$, and let $Q$ be the remaining suffix of $T^*$ after $S^*$. Suppose for contradiction that some $S_1$ dominated $S^*$ via an interior swap $a \leftrightarrow b$. Since $a \notin L(S^*)$, vertex $a$ appears strictly inside $Q$ between two distinct neighbors $r_1, r_2 \in R_{\text{avail}}$. Replacing $a$ by $b$ inside $Q$ yields a valid suffix $Q'$ for $S_1$, forming a valid Hamiltonian tour $T'$ of cost:
$$\bar{c}(T') \;=\; \text{dp}[S_1] + \bar{c}(Q') \;\le\; \text{dp}[S_1] + \bar{c}(Q) + \operatorname{SwapPen}_L(a \to b \mid R_{\text{avail}}) \;\le\; \text{dp}[S^*] + \bar{c}(Q) \;=\; \bar{c}(T^*).$$
If the dominance was strict, $\bar{c}(T') < \bar{c}(T^*)$, contradicting optimality of $T^*$. If it was a tie, $T'$ is also optimal with $\operatorname{key}(S_1) < \operatorname{key}(S^*)$, contradicting minimality of $\operatorname{key}(S^*)$. *(This rule applies to forward rolling layers, not symmetric Meet-in-the-Middle equator tables, where twin vertices split across halves could mutually eliminate one another.)* $\square$

*(Implementation: [`ChimeraIdea2TropicalDominance.java`](../src/tsp_engines/ChimeraIdea2TropicalDominance.java). Verified $20/20$ against Held–Karp; solved $n = 32, W = 10^{12}$ clustered TSP in `209.5 ms` and `640 KB` RAM compared to `1.1 TB` for Held–Karp.)*

---

## 5.2 Exact Slack-Clamping and 2-Crossing Cut-Quotienting

### Theorem 5.2 (Dual-Potential Slack Clamping for $\mathbb{F}_{2^{16}}$ DFT)
Let $(\alpha_u, \beta_r)$ be exact integer potentials for the Simple $2$-Factor LP of a bipartite graph $G$ with optimal value $L_{\text{2F}}$, reduced costs $\tilde{c}_e = c_e - \alpha_u - \beta_r$, negative-edge set $E^- = \{e : \tilde{c}_e < 0\}$, and slacks $s_e = -\tilde{c}_e > 0$ for $e \in E^-$. For any gap cap $G_{\text{cap}} \ge 0$:
1. Delete all edges with $\tilde{c}_e > G_{\text{cap}}$.
2. Clamp every $e \in E^-$ to $w'_e = -\min(s_e, G_{\text{cap}} + 1)$ and set $K' = \sum_{e \in E^-} (-w'_e)$.

Then for every surviving Hamiltonian tour $T$, the shifted integer degree $d'(T) = K' + \sum_{e \in T} w'_e$ satisfies:
* $d'(T) = c(T) - L_{\text{2F}} \in [0, G_{\text{cap}}]$ whenever $c(T) - L_{\text{2F}} \le G_{\text{cap}}$, and
* $G_{\text{cap}} + 1 \le d'(T) \le 2n(G_{\text{cap}} + 1)$ whenever $c(T) - L_{\text{2F}} > G_{\text{cap}}$.

*Proof.* Write $d'(T) = \sum_{e \in T \setminus E^-} \tilde{c}_e + \sum_{e \in E^- \setminus T} \min(s_e, G_{\text{cap}} + 1) \ge 0$. If $c(T) - L_{\text{2F}} \le G_{\text{cap}}$, then every edge $e \in E^- \setminus T$ has $s_e \le c(T) - L_{\text{2F}} \le G_{\text{cap}}$, so $\min(s_e, G_{\text{cap}} + 1) = s_e$ and $d'(T) = c(T) - L_{\text{2F}}$ identically. If $c(T) - L_{\text{2F}} > G_{\text{cap}}$, then either some omitted edge in $E^- \setminus T$ had $s_e \ge G_{\text{cap}} + 1$ (forcing $d'(T) \ge G_{\text{cap}} + 1$) or no omitted edge was clamped (forcing $d'(T) = c(T) - L_{\text{2F}} \ge G_{\text{cap}} + 1$). Choosing odd DFT length $N > D_{\max} \le 2n(G_{\text{cap}} + 1)$ guarantees zero modular wrap-around, solving TSP in $O((\Delta + 1) n m^3 \cdot 1.414^n)$ independent of raw weight scale $W$. $\square$

### Theorem 5.3 (Exact 2-Crossing Cut-Quotienting)
Let $\bar{c}_e \ge 0$ be non-negative shifted costs with current gap budget $B = \text{UB} - L_{\text{const}} > 0$. Suppose a vertex cut $H = \delta(A)$ satisfies $c_{\min} = \min_{e \in H} \bar{c}_e > B / 4$, and define:
$$s \;=\; \left\lfloor \frac{4 c_{\min} - B - 1}{2} \right\rfloor \;\ge\; 0.$$
Subtracting $s$ from every edge in $H$ and adding $2s$ to $L_{\text{const}}$ preserves non-negativity ($\bar{c}'_e \ge 0$), preserves the exact cost of every $2$-crossing tour, and keeps every $\ge 4$-crossing tour strictly above the new budget $B' = B - 2s$.

*Proof.* Since any valid tour crosses $H$ at least twice, $B \ge 2 c_{\min}$, so $4 c_{\min} - B - 1 \le 2 c_{\min} - 1 \implies s < c_{\min}$ and $\bar{c}'_e = \bar{c}_e - s > 0$. Every tour crossing $H$ twice loses $2s$ in $\bar{c}'$ and gains $2s$ in $L_{\text{const}}$. Every tour crossing $H$ at least $2k \ge 4$ times satisfies:
$$\bar{c}'(T) \;\ge\; 2k(c_{\min} - s) \;\ge\; 4 c_{\min} - 4s \;=\; (4 c_{\min} - 2s) - 2s \;\ge\; (B + 1) - 2s \;=\; B' + 1 \;>\; B',$$
since $2s \le 4 c_{\min} - B - 1 \implies 4 c_{\min} - 2s \ge B + 1$. Thus no tour crossing $H$ four or more times can enter the optimal window. $\square$

---

## 5.3 Exact 50% Edge-Matching Contraction & Factored 50% City-Cut Theorems

**Theorem 5.4 (Half-Tour Stopping & Exact 2-Opt Matching Filter).**
1. Every Hamiltonian cycle $H^*$ on even $K_{2m}$ decomposes into two edge-disjoint perfect matchings $H^* = M_1 \cup M_2$ with $\min(w(M_1), w(M_2)) \le w(H^*) / 2$. Contracting a fixed matching $M$ into $m$ rigid bars computes the optimal tour containing $M$ in $O(n^2 \cdot 2^{n/2 - 1}) = O(n^2 \cdot 1.4142^n)$ time and $O(n \cdot 1.4142^n)$ RAM. Enumerating all perfect matchings $M$ with $w(M) \le \lfloor (\text{UB} - 1) / 2 \rfloor$ while tightening $\text{UB}$ certifies global optimality upon completion.
2. **Exact 2-Opt Matching Necessity Filter:** If two disjoint edges $\{a, b\}, \{c, d\}$ both lie in a half-tour matching $M \subseteq H^*$ of an optimal tour $H^*$, then:
   $$w_{ab} + w_{cd} \;\le\; \max\!\big(w_{ac} + w_{bd},\; w_{ad} + w_{bc}\big).$$
   *Proof.* Deleting $\{a, b\}$ and $\{c, d\}$ from $H^*$ splits $H^*$ into two disjoint paths $P_1, P_2$. Exactly one of the two alternative matchings $\{\{a, c\}, \{b, d\}\}$ or $\{\{a, d\}, \{b, c\}\}$ reconnects $P_1$ and $P_2$ into a single Hamiltonian cycle $H'$. Optimality $w(H^*) \le w(H')$ forces $w_{ab} + w_{cd}$ to be at most one of the two alternatives, hence at most their maximum. $\square$

**Theorem 5.5 (Factored $O^*(1.4142^n)$ Stitcher for $c \le 2$ Crossing Pairs).** For any balanced vertex cut $(A, B)$ ($|A| = |B| = m = n/2$), the minimum-cost Hamiltonian cycle crossing $(A, B)$ at most $4$ times ($c \le 2$ crossing pairs) can be computed in $O(m^4 \cdot 2^{n/2} + m^5) = O^*(1.4142^n)$ time and $O(m^2 2^{n/2} + m^4)$ RAM.

*Proof.* Solve open-path TSP independently on $A$ and $B$ ($O(m^3 2^m)$). For $c = 2$, $H^*$ restricts to two disjoint covering paths on $A$ and two on $B$, linked by four crossing edges $(v_1, p_1), (q_1, u_2), (v_2, p_2), (q_2, u_1)$. Precompute $F_A[u_1, v_1, u_2, v_2] = \min_{S_1 \sqcup S_2 = A,\, 0 \in S_1} (\text{path}_A[S_1, u_1, v_1] + \text{path}_A[S_2, u_2, v_2])$ and $F_B[p_1, q_1, p_2, q_2]$ independently in $O(m^4 2^m)$, then absorb the four bridge indices sequentially via four $O(m^5)$ min-plus contractions:
$$G_1[v_1, q_1, p_2, q_2] = \min_{p_1}(w_{v_1 p_1} + F_B), \quad G_2[v_1, u_2, p_2, q_2] = \min_{q_1}(G_1 + w_{u_2 q_1}), \quad G_3[v_1, u_2, v_2, q_2] = \min_{p_2}(G_2 + w_{v_2 p_2}),$$
and $\text{OPT}_{c=2} = \min_{u_1, v_1, u_2, v_2, q_2} (F_A[u_1, v_1, u_2, v_2] + G_3[v_1, u_2, v_2, q_2] + w_{u_1 q_2})$. $\square$

**Proposition 5.6 (Matoušek–Strassen Dominance and 3-Way Split Lower Bound).**
1. Sorting each column $k$ of $A \in \mathbb{R}^{N \times K}$ into $g$ buckets of size $\lceil N / g \rceil$, computing strictly-below-threshold bucket witnesses via $g$ ring matrix multiplications ($O(g \cdot N^{\omega(1, \lambda, 1)})$), and scanning the single boundary bucket ($O(N^2 K / g)$) balances at $g = (N^2 K / N^{\omega(1, \lambda, 1)})^{1/2}$, giving arbitrary-weight Dominance Product exponent $D(1, \lambda, 1) = \frac{1}{2}(2 + \lambda + \omega(1, \lambda, 1))$ ($O(N^{2.9037})$ with Strassen, $O(N^{2.6857})$ with $\omega \approx 2.3715$, $O(N^{2.5000})$ if $\omega = 2$).
2. On general $K_n$, splitting a tour into three disjoint arcs of fractions $(a, a, c)$ with $2a + c = 1$ requires $a, c \le 1/2$ (otherwise DP preparation of a piece of size $> n/2$ already exceeds $2^n$), forcing $a \in [1/4, 1/2]$. Across all $a \in [1/4, 1/2]$, even under hypothetical $\omega = 2.0$, the outer dimension $N_{\text{out}} = 2^{H(a)n}$ and inner dimension $N_{\text{in}} = 2^{H(c)n}$ yield dominance cost $2^{H(a) n \cdot D(1, H(c)/H(a), 1)} > 4.0^n \gg 2^n$. $\square$

---

# Chapter 6. Core Complexity Conservation Walls (Summary of Walls 1–10)

This table summarizes the ten core structural barriers encountered when attempting to improve upon elementary $O^*(2^n)$ algorithms for arbitrary-weight TSP. For the expanded catalog of all **17** barriers (including the five sparse-graph / coordinate-explosion walls and the non-associative algebra wall), see [`master_guide.md`](master_guide.md).

| # | Barrier Name | Mathematical Statement & Proof Sketch |
| :-: | :--- | :--- |
| **1** | **Commutative Nilpotent Dimension Wall** | In any commutative $\mathbb{F}_2$-algebra $R$ with $w_i^2 = 0$ and $w_1 \cdots w_L \neq 0$, all $2^L$ subset products are linearly independent (multiply a minimal linear dependence by $\prod_{j \notin S_0} w_j$) $\implies \dim(R) \ge 2^{n - 2}$. |
| **2** | **Additive Pigeonhole FFT Length Wall** | If vertex tags $t_0, \dots, t_{n-1} \in [0, B]$ uniquely identify $\{1, \dots, 1\}$ among $n$-multisets by sum $T^*$, Pigeonhole on $\binom{n}{\lfloor n/2 \rfloor}$ half-subsets forces $k B + 1 \ge \binom{n}{k} \implies B = \Omega(2^n / n^{3/2})$. |
| **3** | **Non-Commutative Clifford / Pauli Rank Wall** | Representing $n$ anti-commuting generators in $M_k(\mathbb{F})$ requires $k^2 \ge 2^n \implies k \ge 2^{n/2}$; isolating $Z^{\otimes n/2}$ from $\{I, X, W\}$ requires probe rank $2$ per slot $\implies 2^{n/2} \times 2^{n/2} = 2^n$ time (despite $O(n \cdot 1.414^n)$ RAM). |
| **4** | **Petersen $2/3$ Ghost & Rothvoß Polytope Wall** | Setting $x_e = 2/3$ on the $3$-connected Petersen graph satisfies all $1,022$ subtour cuts and all Blossom cuts at cost $10$ despite having no Hamiltonian cycle; Rothvoß (2014) proved every exact LP lift of the TSP polytope requires $2^{\Omega(n)}$ inequalities. |
| **5** | **Boltzmann / $z^w$ Precision & Carry-Window Wall** | Lifting tropical $(\min, +)$ into ring cancellation (`SWAP` or Björklund DFT) requires cancelling a cheap decoy across gap $\Delta = \Theta(n W)$, forcing $\Omega(n W)$ precision bits (or DFT length $N > n W$). |
| **6** | **Tropical Non-Subtraction `SWAP` Wall** | Across the horizontal cut, $\mathrm{SWAP}^{\otimes \lambda}$ is a $4^\lambda \times 4^\lambda$ permutation matrix with disjoint finite supports; any rank-$1$ tropical outer product $u_i + v_j$ covering $2$ entries introduces an illegal shortcut $\implies \operatorname{tropRank}(\mathrm{SWAP}^{\otimes \lambda}) = 4^\lambda$ (exponent $1.0000$). |
| **7** | **Jerrum–Snir Oblivious Tropical Wall** | Every oblivious $(\min, +)$ circuit computing general $K_n$ TSP requires $\Omega(n^2 2^n)$ gates (Rectangle Purity: mixing distinct subset-endpoint states yields invalid non-Hamiltonian walks). |
| **8** | **Kirchhoff Loophole & Natural Proofs Barrier** | Monotone lower bounds alone cannot separate $P$ from $NP$, because subtraction collapses $n^{n-2}$ spanning trees into one $O(n^3)$ Laplacian determinant; Shifted Partial Derivatives score $\det_4 \in VP$ (`416`) close to $\operatorname{perm}_4 \in VNP$ (`512`). |
| **9** | **Field-Independent Hessian Lower Bound** | For any $m \times m$ affine-linear lift $\det(M(X)) = f(X)$ over any field $\mathbb{F}$ and any zero $p$ of $f$, expanding $\det(M(p) + \Delta)$ to quadratic order gives $\operatorname{rank}_{\mathbb{F}}(\operatorname{Hess}_f(p)) \le 2m \implies \mathrm{dc}_{\mathbb{F}}(\mathrm{HC}_n) \ge n(n-1)/2$. |
| **10** | **Dense Non-Hamiltonian Expander Adversary** | A dense, $4$-connected, $\Delta$-regular ($\Delta \ge 5$) non-Hamiltonian expander with 40-bit weights simultaneously defeats sparse cuts, $\alpha > 3/7$ independent sets, cheap matching enumeration ($> 1.42^n$), fractional $x_e = 2/\Delta$ LP bounds, domino propagation, and threshold peeling. |

---

# Chapter 7. Open Theoretical Directions

Any candidate sub-$O^*(2^n)$ elementary algorithm for arbitrary-weight TSP should satisfy three baseline checks before implementation:
1. **Weight-Precision Independence:** Avoid encoding arbitrary weight magnitude $W$ into polynomial degrees or floating-point bit precision (Wall 5).
2. **Adaptivity or Pure-Ring Scope:** Either adapt to the weight matrix via comparisons, or remain inside a pure counting/ring problem such as `#HC_n` (Walls 6 & 7).
3. **Adversary Resistance:** Evaluate behavior on dense, $4$-connected, $\Delta$-regular ($\Delta \ge 5$) non-Hamiltonian expanders with large integer weights (Walls 4 & 10).

Four open pure-mathematics problems follow directly from Volumes I and II:

## Direction 1: Generalizing FGLY Beyond $1$-Vertex Prices
* **Context:** FGLY (`arXiv:2610.41178`) avoids Walls 5 and 7 by using comparisons to select a regular triangulation of $w$. However, $1$-vertex prices fail on general $K_n$ (Royle-18, Theorem 4.4), and permitting $d_v = 0$ (Conjecture M1, Proposition 4.5) inflates the compatible family to $(1 - o(1)) 2^n$.
* **Open Problem:** Identify a non-bipartite combinatorial object on $K_n$ (e.g., derived from odd-set Blossom duals or $2$-edge / $3$-path blocks) that both exists inside every optimal tour $H^*$ (surviving Royle-18) and excludes an exponential fraction of vertex subsets $U \subseteq V$.
* **Verification Criterion:** Test against Royle-18 and derive the compatible-subset generating function analytically.

## Direction 2: Exact Ring `#HC_n` Below $O^*(2^n)$
* **Context:** Curticapean's forced-prefix star-counting (`arXiv:2611.03636`) breaks $O^*(2^n)$ for exact ring $\operatorname{perm}_n$, while adding a $2^{c-1}$ cut-connectivity frontier restores base $2.0000^n$ (Proposition 3.6).
* **Open Problem:** Exploit the Determinant–Permanent Principal-Minor Identity (Theorem 3.3),
  $$\mathrm{HC}_n(A) \;=\; \sum_{T \subseteq \{1, \dots, n-1\}} (-1)^{|T|} \det(A[T, T]) \operatorname{perm}(A[T^c, T^c]),$$
  by interleaving forced-prefix star-counting with the signed cycle cancellation of $\det(A[T, T])$ without tracking full cut partitions.

## Direction 3: Completing the Real-vs-Complex Separation $\mathrm{dc}_{\mathbb{R}}(\mathrm{HC}_4) = 11 > 10 = \mathrm{dc}_{\mathbb{C}}(\mathrm{HC}_4)$
* **Context:** Chapter 1 proves $\mathrm{dc}_{\mathbb{C}}(\mathrm{HC}_4) = 10$, $\mathrm{dc}_{\mathbb{Z}}(\mathrm{HC}_4) \le 11$, and eliminates all $\dim K = 6$ real kernels (Orbits `#4`, `#6`, `#7` and all 12 cubic strata) as well as Orbit `#2` over $\mathbb{C}$.
* **Open Problem:** Rule out real $10 \times 10$ lifts with $\dim K \in \{3, 4, 5\}$ (in particular Orbits `#3` and `#5`, and any non-coordinate subspaces of dimension $\le 5$).

## Direction 4: Multi-Variable Threshold Representations Without Precision Blowup
* **Context:** Matoušek (1991) and Williams (2014) beat $O(N^3)$ for arbitrary-weight Min-Plus Matrix Multiplication using ring subtraction via threshold / rank-order encoding ($[A_{ik} \le T - B_{kj}]$) rather than exponential $e^{-\beta w}$ or $z^w$ encoding, avoiding Wall 5's $\Omega(n W)$ blowup.
* **Open Problem:** Determine whether an analogous multi-variable threshold or order-type encoding exists for $n$-edge tour weights $\sum_{i=1}^n w_{e_i} \le T$ inside a ring determinant or cancellation sum without incurring either $2^n$ subset indexing or $O(n W)$ degree growth.
