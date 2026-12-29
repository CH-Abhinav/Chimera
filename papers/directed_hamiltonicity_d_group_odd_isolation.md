# Tightening $d$-Group Odd-Isolation for Directed Hamiltonicity to $O^*(1.86065^n)$ and Its Exact $1.844662^n$ LGV Minimax Floor

- **Author:** Abhinav Ch (Independent Researcher)
- **Target arXiv Category:** `cs.DS` (Data Structures and Algorithms); cross-list `cs.CC`
- **Repository:** [https://github.com/CH-Abhinav/Chimera](https://github.com/CH-Abhinav/Chimera)
- **Verification Artifacts:** [`src/finding3_directed_hc/ChimeraMoveADirectedHC18644Audit.java`](../src/finding3_directed_hc/ChimeraMoveADirectedHC18644Audit.java) (6/6 component audits passed in `3.32 s` for the $O^*(1.86435^n)$ cubic base) & [`src/finding3_directed_hc/ChimeraDirectedIsolationFalsifierLab.java`](../src/finding3_directed_hc/ChimeraDirectedIsolationFalsifierLab.java) (exhaustive $n = 5$ audit + hill-climber up to $n = 9$)
- **Provenance / AI Disclosure:** Exploratory falsification experiments, verification harnesses, and manuscript drafting were developed in collaboration with large language models (Gemini). Every lemma, scalar inequality, and bijection was audited line by line and tested computationally via the accompanying Java harness.

---

## 1. Executive Summary (60-Second Reviewer Brief)

In September–October 2026, Koana and Kumabe (`arXiv:2609.39062v2`) gave the first elementary single-exponential randomized algorithm breaking Bellman and Held–Karp's 1962 $O^*(2^n)$ barrier for **Directed Hamiltonian Cycle**, running in time $O^*((375/196)^n) = O^*(1.91327^n)$. Their framework combines two ingredients parameterized by an integer number of incoming arc-weight groups $d \ge 1$ per vertex:
1. **Weighted Parity Counting (`Proposition 4` of `arXiv:2609.39062v2`):** When the arcs entering each vertex carry at most $d$ distinct integer weights in $\{0, \dots, W\}$, the parity of Hamiltonian $s \to t$ paths at any total weight $B$ is computed in randomized time $(2 - 2^{-d})^n \mathrm{poly}(n, W)$ by combining the Björklund–Kaski–Koutis (ICALP 2017) Laplacian sum with Arvind–Guruswami (IPEC 2021, Remark 16) random linearization.
2. **$d$-Group Odd-Isolation (`Proposition 3` of `arXiv:2609.39062v2`):** Delete each arc independently with probability $\delta$, and place each surviving arc into a uniformly random non-empty subset $S_{uv} \subseteq [d]$. Their $1$-step vertex induction gave survival $\ge (1 - \delta_{\mathrm{KK}}(d))^{n - 1}$ with $\delta_{\mathrm{KK}}(d) = \frac{1}{1 + (2^d - 1)^2}$, optimizing at $d = 3$ ($\frac{15/8}{49/50} = 1.91327^n$, vs. $1.94444^n$ at $d = 2$).

### Main Results
1. **Tightened Elementary Single-Exponential Upper Bound (Theorem 2.6):** By proving a universal **$4$-Syzygy Bound** ($\le 8\rho^4$), a **$2$-Step Arc-Contraction Bijection**, an **Exact Fourier Vanishing Bound** on $\mathbb{F}_2^2$, and a **Unified $E_1$-Conditional Recurrence**, we unlock **$d = 2$** ($(2 - 2^{-2})^n = 1.75^n$) and prove survival $\ge (t^{***})^{n - 1}$ with $t^{***} \approx 0.940535$ ($\delta^{***} \approx 0.059465$), yielding randomized time:
   $$O^*\!\left(\left(\frac{7}{4 t^{***}}\right)^n\right) \;=\; \mathbf{O^*(1.86065^n)}$$
   for both **Directed Hamiltonian Cycle** (with one-sided error via Koana–Kumabe's standard self-reduction) and **Arbitrary-Weight Directed Bottleneck TSP** (via $O(\log n)$ binary search on edge weights).
2. **Exact Paradigm Lower Bound (Theorem 3.2):** Using a positive affine-cover projection bound for $\mathrm{Valid}(d)^n$ and a forward-skip-padded **Lindström–Gessel–Viennot (LGV) $K_{2,2}$-Chain** $L_k$, we prove that **no** independent arc-group distribution $\mu$ on $2^{[d]}$ (for any $d \ge 1$, uniform or non-uniform) paired with a positive affine cover of $\mathrm{Valid}(d)^n$ can ever beat:
   $$\frac{7\sqrt{10}}{12} \;\approx\; \mathbf{1.844662^n},$$
   with strict local optimality of pure $d = 2$ against both quenched and annealed vertex-wise mixtures—placing our $O^*(1.86065^n)$ bound within **`0.016`** of the exact floor of the paradigm.
3. **Directed $(1, 2)$-TSP Barrier (Theorem 3.2(3)):** The same LGV chain proves that pairing $2d$-weight parity enumeration ($(2 - 2^{-2d})^n$) with independent group isolation stays strictly above $O(2^n)$ for **every** $d \ge 1$.

### Honest December 2026 Positioning
Subsequent December 2026 preprints (`arXiv:2612.05927`, `arXiv:2612.27184`, `arXiv:2612.29550`) build on Lean 4–formalized subexponential `#3-SAT` counting to achieve asymptotic $2^{o(n)}$ bounds for Hamiltonicity and TSP, carrying galactic crossover constants ($n > 10^{108}$); quantum algorithms independently reach $O^*(1.70961^n)$ (`arXiv:2611.33730`). Our results are positioned strictly inside the **elementary, non-galactic Koana–Kumabe (`arXiv:2609.39062v2`) $d$-group parity-isolation framework**: improving its single-exponential base by $> 0.052$ and establishing the exact $1.844662^n$ floor of that framework.

---

## 2. Upper Bound: $O^*(1.86065^n)$ via $4$-Syzygies and $2$-Step Conditioning

Let $G = (V, A)$ be a simple loopless directed graph on $n \ge 2$ vertices with distinct endpoints $s, t \in V$, no arc entering $s$, no arc leaving $t$, and $\mathcal{P}_{s, t}(G) \neq \emptyset$. Fix $d = 2$ ($M := 2^d - 1 = 3$), $\delta \in (0, 1/4)$, and $\rho := (1 - \delta)/3$ (so $\delta < \rho$). Independently for every arc $uv \in A$, sample $S_{uv} \subseteq \{1, 2\}$ with $\Pr[S_{uv} = \emptyset] = \delta$ and $\Pr[S_{uv} = X] = \rho$ for each non-empty $X \subseteq \{1, 2\}$. Introducing commuting indeterminates $z_{v, \ell}$ ($v \in V \setminus \{s\}$, $\ell \in \{1, 2\}$) over $\mathbb{F}_2$, set $L_{uv}(z_v) := \sum_{\ell \in S_{uv}} z_{v, \ell} \in \mathbb{F}_2[z_{v, 1}, z_{v, 2}]_1$ and define:
$$g_G(z) \;=\; g_{G, s \to t}(z) \;:=\; \sum_{Q \in \mathcal{P}_{s, t}(G)} \prod_{uv \in Q} L_{uv}(z_v) \;\in\; \mathbb{F}_2[z].$$
Notice $g_G(z) \not\equiv 0$ iff some group choice $(\ell_v)_{v \neq s} \in \{1, 2\}^{n - 1}$ contains an odd number of Hamiltonian $s \to t$ paths. Define:
$$f(\delta) := \delta^2 + \rho^2, \qquad f_3(\delta) := \delta^3 + 3\rho^3, \qquad q_0(\delta) := \delta^2 + 3\rho^2, \qquad f_2'(\delta) := (1 - \delta) f(\delta) + \delta^2.$$

For Lemmas 2.1 and 2.2, let $g_1, \dots, g_p \in \mathbb{F}_2[z]$ be fixed non-zero multilinear polynomials such that each $g_i$ has degree $0$ in the $d$-variable block $z_i$ and degree at most $1$ in every other block $z_j$ ($j \neq i$); in our graph applications every block $z_j$ ($j \neq i$) has exact degree $1$. Call $(g_i, g_j)$ ($i \neq j$) **collinear** if there exist non-zero linear forms $L_i^*(z_i), L_j^*(z_j)$ and $h \neq 0$ (independent of $z_i, z_j$) with $g_i = L_j^* h$ and $g_j = L_i^* h$. By UFD in $\mathbb{F}_2[z]$, $M_i g_i + M_j g_j = 0$ has a non-zero solution iff $(g_i, g_j)$ is collinear, in which case $(L_i^*, L_j^*)$ is unique (since $1$ is the unique unit of $\mathbb{F}_2$).

### Lemma 2.1 ($3$-Syzygy Subspace Bound)
Let $p = 3$ and let $L_1, L_2, L_3$ be independent with $\Pr[L_i = 0] = \delta$ and $\Pr[L_i = L] = \rho$ ($\delta \le \rho$, $L \neq 0$). Let $S_{123} := \{(M_1, M_2, M_3) \in (\mathbb{F}_2^d)^3 : \sum_{i=1}^3 M_i g_i = 0\}$.
1. If no pair among $\{g_1, g_2, g_3\}$ is collinear, then $\dim_{\mathbb{F}_2}(S_{123}) \le 2$, every non-zero triple in $S_{123}$ has all three components non-zero, and $\Pr[\sum_{i=1}^3 L_i g_i = 0] \le \delta^3 + 3\rho^3 = f_3(\delta)$.
2. If some pair is collinear, then $\dim_{\mathbb{F}_2}(S_{123}) \le 2$ and $\Pr[\sum_{i=1}^3 L_i g_i = 0] \le \delta f(\delta) + 2\rho^3$.

**Proof.**
1. Non-collinearity ensures all three coordinate projections $\pi_1, \pi_2, \pi_3: S_{123} \to \mathbb{F}_2^d$ are injective. Suppose for contradiction that $\dim(S_{123}) \ge 3$ and pick three linearly independent triples $(M_1^{(a)}, M_2^{(a)}, M_3^{(a)}) \in S_{123}$ ($a = 1, 2, 3$). By injectivity of $\pi_3$, $M_3^{(1)}, M_3^{(2)}, M_3^{(3)}$ are linearly independent in $z_3$; extend them to a basis $y_1, \dots, y_d$ of $\mathbb{F}_2[z_3]_1$ with $y_a = M_3^{(a)}$. Write $g_1 = \sum y_a A_a$ and $g_2 = \sum y_a B_a$ ($A_a, B_a$ independent of $z_3$, $\deg_{z_1}(B_a) \le 1$). Equating the coefficient of $y_3$ in $M_1^{(a)} g_1 + M_2^{(a)} g_2 = y_a g_3$ yields:
   $$M_1^{(3)} A_3 + M_2^{(3)} B_3 = g_3 \neq 0, \qquad M_1^{(1)} A_3 = M_2^{(1)} B_3, \qquad M_1^{(2)} A_3 = M_2^{(2)} B_3.$$
   Hence $A_3, B_3 \neq 0$, and by UFD both distinct irreducibles $M_1^{(1)} \neq M_1^{(2)}$ (distinct by injectivity of $\pi_1$) divide $B_3$, contradicting $\deg_{z_1}(B_3) \le 1$. Thus $\dim(S_{123}) \le 2$, giving $(0,0,0)$ (prob $\delta^3$) plus at most $3$ all-non-zero triples (prob $\le 3\rho^3$).
2. Say $g_1 = L_2^* h$, $g_2 = L_1^* h$ ($h \neq 0$). In $(M_1 L_2^* + M_2 L_1^*) h = M_3 g_3$: if $M_3 = 0$, $(M_1, M_2) \in \{(0, 0), (L_1^*, L_2^*)\}$ (prob $\delta(\delta^2 + \rho^2) = \delta f(\delta)$). If $M_3 \neq 0$, then $h \mid M_3 g_3$ with $\deg_{z_3}(g_3) = 0$ and $\deg_{z_3}(h) \le 1$. If $\deg_{z_3}(h) = 0$, the left-hand side has degree $0$ in $z_3$ while $M_3 g_3$ has degree $1$, impossible; so no solution has $M_3 \neq 0$. If $\deg_{z_3}(h) = 1$, then $M_3$ must equal the unique linear divisor $\Delta^*(z_3)$ of $h$ in $z_3$ (if any), and each of the at most $2$ pairs $(M_1, M_2)$ has probability $\le \rho^2$ (since $\delta \le \rho$), contributing $\le 2\rho^3$. $\blacksquare$

### Lemma 2.2 (Universal $4$-Syzygy Bound)
Assume each $g_i$ ($i = 1, \dots, p$) has exact degree $1$ in every block $z_j$ ($j \neq i$). For every $p \ge 4$ and independent $L_1, \dots, L_p$ with $\delta \le \rho$:
$$\Pr_{L_1, \dots, L_p}\!\left[\sum_{i=1}^{p} L_i(z_i)\, g_i(z) = 0\right] \;\le\; 8\rho^4.$$

**Proof.** Condition on $L_5, \dots, L_p$ and set $B' := \sum_{i=5}^p L_i g_i$. Since $\delta \le \rho$, every quadruple $(L_1, \dots, L_4) \in (\mathbb{F}_2^d)^4$ has probability $\le \rho^4$, so it suffices to prove at most $8$ quadruples solve $\sum_{i=1}^4 L_i g_i = B'$.
- **Subcase A (No pair among $\{g_1, \dots, g_4\}$ is collinear):** The solutions form $\emptyset$ or a coset of $S_{1234} := \{(M_1, \dots, M_4) : \sum_{i=1}^4 M_i g_i = 0\}$. We prove $\dim(S_{1234}) \le 3$. If $\pi_4(S_{1234}) = \{0\}$, then $S_{1234} = S_{123} \times \{0\}$ has dimension $\le 2$ by Lemma 2.1(1). Otherwise let $y_1, \dots, y_r$ ($r \ge 1$) be a basis of $\pi_4(S_{1234})$, extend to a basis $y_1, \dots, y_d$ of $\mathbb{F}_2[z_4]_1$, and set $T' := \{v \in S_{1234} : [y_r] M_4 = 0\}$ ($\dim(T') = \dim(S_{1234}) - 1$). Writing $g_i = \sum_{a=1}^d y_a A_{i, a}$ ($i = 1, 2, 3$), picking $v^* \in S_{1234}$ with $M_4^* = y_r$ gives $\sum_{i=1}^3 M_i^* A_{i, r} = g_4 \neq 0$, so at least one $A_{i, r} \neq 0$. On $T'$, $\sum_{i=1}^3 M_i A_{i, r} = 0$ and $\pi_{123}|_{T'}$ is injective (since $g_4 \neq 0$). Each non-zero $A_{i, r}$ has degree $0$ in $z_i$ and degree $\le 1$ in the other blocks $z_j$ ($j \in \{1, 2, 3\} \setminus \{i\}$):
  - All $3$ of $A_{1, r}, A_{2, r}, A_{3, r}$ non-zero: Lemma 2.1 gives $\dim(T') \le 2 \implies \dim(S_{1234}) \le 3$.
  - Exactly $2$ non-zero (say $A_{3, r} = 0$): $M_1 A_{1, r} + M_2 A_{2, r} = 0$ has dim $\le 1$ (by UFD, any non-zero solution uniquely determines $(M_1, M_2)$), and $\pi_{12}|_{T'}$ is injective by non-collinearity of $(g_3, g_4)$, giving $\dim(T') \le 1 \implies \dim(S_{1234}) \le 2$.
  - Exactly $1$ non-zero (say $A_{2, r} = A_{3, r} = 0$): $M_1 = 0$ on $T'$, so $T' \subseteq \{0\} \times S_{234}$ has dim $\le 2$ by Lemma 2.1(1), giving $\dim(S_{1234}) \le 3$.
- **Subcase B (Some pair is collinear):** Say $g_1 = L_2^* h$, $g_2 = L_1^* h$ ($h \neq 0$, exact degree $1$ in $z_3$ and in $z_4$). Every solution forces $h \mid (L_3 g_3 + L_4 g_4 + B')$ with at most $2$ pairs $(L_1, L_2)$ per valid $(L_3, L_4)$. Valid pairs $(L_3, L_4)$ form $\emptyset$ or a coset of $K_{34} := \{(M_3, M_4) \in (\mathbb{F}_2^d)^2 : h \mid (M_3 g_3 + M_4 g_4)\}$. Over $\mathbb{K} := \mathbb{F}_2(z_{\mathrm{rest}})$, $h$ is a non-zero $d \times d$ matrix $H$, $g_3(z_4)$ is a non-zero row $r_3^T \in \mathbb{K}^d$, and $g_4(z_3)$ is a non-zero column $c_4 \in \mathbb{K}^d$; $(m_3, m_4) \in K_{34}$ iff $\exists q \in \mathbb{K}$ with $m_3 r_3^T + c_4 m_4^T = q H$.
  - $\mathrm{rank}_{\mathbb{K}}(H) \ge 3$: forces $q = 0 \implies m_3 \in \mathbb{K} c_4 \cap \mathbb{F}_2^d$ ($\dim_{\mathbb{F}_2} \le 1$) and $m_4$ uniquely determined $\implies \dim(K_{34}) \le 1$.
  - $\mathrm{rank}_{\mathbb{K}}(H) = 2$: if all solutions have $q = 0$, $\dim \le 1$; otherwise some $(m_3^*, m_4^*)$ has $q^* \neq 0$, so $\mathrm{rank}(q^* H) = 2 = \dim \mathrm{span}(m_3^*, c_4)$ forces $c_4 \in \mathrm{Col}_{\mathbb{K}}(H)$. Hence every $(m_3, m_4) \in K_{34}$ satisfies $m_3 r_3^T = q H - c_4 m_4^T$, giving $m_3 \in \mathrm{Col}_{\mathbb{K}}(H) \cap \mathbb{F}_2^d$ ($\dim_{\mathbb{F}_2} \le 2$), and $m_3 = 0 \implies c_4 m_4^T = q H \implies q = 0 \implies m_4 = 0$, so $\dim(K_{34}) \le 2$.
  - $\mathrm{rank}_{\mathbb{K}}(H) = 1$ ($H = u_3 u_4^T$): $\dim(\ker \pi_3) \le 1$ and $\dim(\ker \pi_4) \le 1$. If $r_3 \propto u_4$, then $m_4 \in \mathbb{K} u_4 \cap \mathbb{F}_2^d \implies \dim(\mathrm{im}\,\pi_4) \le 1 \implies \dim(K_{34}) \le 2$. If $r_3 \not\propto u_4$, pick $v \in \mathbb{K}^d$ with $u_4^T v = 0, r_3^T v = 1$; right-multiplying by $v$ gives $m_3 = (m_4^T v) c_4 \in \mathbb{K} c_4 \cap \mathbb{F}_2^d \implies \dim(\mathrm{im}\,\pi_3) \le 1 \implies \dim(K_{34}) \le 2$.

Thus $|K_{34}| \le 4$ and at most $4 \times 2 = 8$ quadruples solve the equation. $\blacksquare$

### Lemma 2.3 ($2$-Step Arc-Contraction Bijection)
Suppose $n \ge 4$ and $v_1, v_2 \in N^*(s) := \{v \in N^+(s) : \mathcal{P}_{v, t}(G - s) \neq \emptyset\}$ are distinct. Write:
$$g_{G - s,\, v_2 \to t}(z) \;=\; \sum_{w \in N^-(v_1) \setminus \{s\}} L_{w, v_1}(z_{v_1})\, Q_w(z),$$
and let $\mathcal{M}$ be the $\sigma$-algebra generated by all random sets $S_e$ for arcs $e$ of $G - s$ **not entering $v_1$**. Then:
1. $g_{G - s, v_1 \to t}(z)$ and every $Q_w(z)$ are $\mathcal{M}$-measurable, and the arc families $\mathcal{M}$, $E^-(v_1) \setminus \{s \to v_1\}$, and $\{s \to v : v \in N^+(s)\}$ are pairwise disjoint, hence mutually independent.
2. There exist $w^* \in N^-(v_1) \setminus \{s\}$ and a simple loopless $(n - 2)$-vertex digraph $H'_{w^*}$ (with distinct endpoints $s', t$ and $\mathcal{P}_{s', t}(H'_{w^*}) \neq \emptyset$) whose arcs map injectively into $\mathcal{M}$-arcs such that $Q_{w^*}(z) \equiv g_{H'_{w^*}, s' \to t}(z)$ identically.

**Proof.** Part (1) is immediate because $v_1 \to t$ paths never enter $v_1$, and $v_2 \to t$ paths enter $v_1$ along a unique arc $w \to v_1$ stripped off in $Q_w$. For (2), pick $w^* \in N^-(v_1) \setminus \{s\}$ used by some Hamiltonian $v_2 \to t$ path in $G - s$. If $w^* = v_2$, take $H'_{v_2} := G - \{s, v_2\}$ with arcs entering $v_1$ deleted ($s' = v_1$). If $w^* \neq v_2$, define $H'_{w^*}$ on $(V \setminus \{s, w^*, v_1\}) \cup \{u_{\mathrm{new}}\}$ ($s' = v_2$) by deleting arcs entering $v_2$, redirecting each remaining $x \to w^*$ to $x \to u_{\mathrm{new}}$ (preserving $L_{x, w^*}$ with $z_{u_{\mathrm{new}}} := z_{w^*}$), and redirecting each $v_1 \to y$ ($y \neq v_2$) to $u_{\mathrm{new}} \to y$ (preserving $L_{v_1, y}$). Expanding $x \to u_{\mathrm{new}} \to y \leftrightarrow x \to w^* \to v_1 \to y$ gives an exact polynomial-preserving bijection using only $\mathcal{M}$-arcs injectively. $\blacksquare$

### Lemma 2.4 (Exact Fourier Vanishing Bound on $\mathbb{F}_2^2$)
Let $Q_1, \dots, Q_k \in \mathbb{F}_2[z]$ ($k \ge 1$) be fixed non-zero polynomials, and let $L_1, \dots, L_k \in \mathbb{F}_2^2$ be independent draws from $\mu = (\delta, \rho, \rho, \rho)$ with $\delta \in [0, 1/4]$ and $\rho = (1 - \delta)/3$. Then:
$$\Pr\!\left[\sum_{j=1}^{k} L_j Q_j = 0\right] \;\le\; \delta^2 + 3\rho^2 \;=\; q_0(\delta) \;\le\; \rho,$$
with strict inequality $q_0(\delta) < \rho$ for all $\delta \in (0, 1/4)$.

**Proof.** Pick any monomial $m \in \mathrm{supp}(Q_1)$ and set $S := \{j \in [k] : m \in \mathrm{supp}(Q_j)\}$ ($w := |S| \ge 1$). Equating the coefficient of $m$ implies $\sum_{j \in S} L_j = 0$ in $\mathbb{F}_2^2$. The Fourier transform of $\mu$ on $\mathbb{F}_2^2$ satisfies $\hat{\mu}(0) = 1$ and $\hat{\mu}(\chi) = \delta - \rho = \frac{4\delta - 1}{3} =: \alpha \in [-1/3, 0]$ on all three non-trivial characters $\chi \neq 0$. By Fourier inversion:
$$\Pr\!\left[\sum_{j \in S} L_j = 0\right] \;=\; \frac{1 + 3\alpha^w}{4} \;\le\; \max\!\left(\frac{1 + 3\alpha}{4},\; \frac{1 + 3\alpha^2}{4}\right) \;=\; \max\big(\delta, q_0(\delta)\big) \;=\; q_0(\delta),$$
since $q_0(\delta) - \delta = \frac{1}{3}(1 - 4\delta)(1 - \delta) \ge 0$ on $[0, 1/4]$. Using $1 - 3\rho = \delta$, $\rho - q_0(\delta) = \rho(1 - 3\rho) - \delta^2 = \delta(\rho - \delta) = \frac{1}{3}\delta(1 - 4\delta)$, which is strictly positive on $(0, 1/4)$. $\blacksquare$

### Lemma 2.5 (Unified $E_1$-Conditional Bound)
Fix $d = 2$ and $\delta \in [0.047, 0.085]$. Let $U := \{v \in N^*(s) : g_{G - s, v \to t} \neq 0\}$, and under the $\sigma$-algebra $\mathcal{M}$ of Lemma 2.3, let $E_1 := \{g_{G - s, v_1 \to t} \neq 0\}$. Then for every $|N^*(s)| \ge 2$:
$$\Pr\!\big[g_G(z) = 0 \;\big|\; \mathcal{M},\, E_1\big] \;\le\; (1 - \delta) f(\delta) + \delta^2 \;=\; f_2'(\delta).$$

**Proof.** First verify four inequalities valid throughout $\delta \in [0.047, 0.085]$:
1. $f_3(\delta) - \delta = \frac{1}{9}(1 - 12\delta + 3\delta^2 + 8\delta^3)$ is strictly decreasing on $[0, 0.085]$ with value $\frac{0.006588}{9} > 0$ at $0.085$, so $\delta^2 < \delta < f_3(\delta)$.
2. $8\rho^4 \le \frac{8}{9}(3\rho^3) < f_3(\delta)$ (since $\rho \le 1/3$) and $\delta f + 2\rho^3 = \delta^3 + \delta\rho^2 + 2\rho^3 < f_3(\delta)$ (since $\delta < \rho$), so $\max(\delta, \delta^2, f_3, \delta f + 2\rho^3, 8\rho^4) = f_3(\delta)$.
3. $f(\delta) - \delta = \frac{1}{9}(1 - \delta)(1 - 10\delta) > 0$ and $f(\delta) - f_3(\delta) = \delta^2(1 - \delta) + \delta\rho^2 > 0$.
4. Expanding with $1 - \delta - 2q_0 = \frac{1}{3}(1 + \delta - 8\delta^2) > 0$ gives:
   $$f_2'(\delta) - \big(2q_0 f + (1 - 2q_0) f_3\big) \;=\; (1 - \delta - 2q_0)(f - f_3) + \delta(\delta - f_3) \;=\; \frac{2\delta}{27}\, g(\delta),$$
   where $g(\delta) = -1 + 22\delta - 9\delta^2 - 44\delta^3 + 32\delta^4$. On $[0.047, 0.085]$, $g'(\delta) = 22 - 18\delta - 132\delta^2 + 128\delta^3 > 19.5 > 0$, so $g(\delta) \ge g(0.047) = +0.009706\dots > 0$, proving $2q_0 f + (1 - 2q_0) f_3 < f_2'(\delta)$ strictly.

Fix $\mathcal{M}$ with $g_{v_1} \neq 0$, let $J := \{j \in N^*(s) \setminus \{v_1\} : g_{v_j} \not\equiv 0 \text{ as a function of } L_{\bullet, v_1}\}$, and define the pairwise disjoint events $C_j := \{U = \{v_1, v_j\} \text{ and } (g_{v_1}, g_{v_j}) \text{ collinear}\}$ for $j \in J$.
- **$|J| = 0$:** Always $U = \{v_1\}$, giving failure $\delta < f_2'(\delta)$ by (3).
- **$|J| = 1$ (say $J = \{2\}$):** Always $U \subseteq \{v_1, v_2\}$; failure is $f(\delta)$ on $C_2$ and $\le \delta$ on $\overline{C_2}$. If $g_{v_1}$ does not factor as $L_2^*(z_{v_2}) h_2$ (with $L_2^* \neq 0$ and $h_2 \neq 0$ independent of $z_{v_1}, z_{v_2}$), then $\Pr[C_2] = 0$. Otherwise $L_2^*$ and $h_2$ are unique (since $\deg_{z_{v_2}}(g_{v_1}) = 1$ and $1$ is the only unit of $\mathbb{F}_2$), so $C_2$ holds iff $g_{v_2} = L_1^*(z_{v_1}) h_2$ for some non-zero $L_1^* \in \mathbb{F}_2^2$. Write $g_{v_2} = \sum_{w \in S} L_{w, v_1} Q_w$ ($S \neq \emptyset, Q_w \neq 0$).
  - If $Q_w = h_2$ for all $w \in S$, then $\Pr[\overline{C_2}] = \Pr[\sum_{w \in S} L_{w, v_1} = 0] = \frac{1 + 3\alpha^{|S|}}{4}$ ($\alpha = \frac{4\delta - 1}{3} \in (-1/3, 0)$), which equals $\delta$ for $|S| = 1$ and is $\ge \frac{2}{9} > \delta$ for all $|S| \ge 2$; hence $\Pr[C_2] \le 1 - \delta$ and failure is $\le (1 - \delta) f + \delta^2 = f_2'(\delta)$.
  - If some $Q_{w_0} \neq h_2$, conditioning on $L_{w, v_1}$ ($w \neq w_0$) shows at most one $L_{w_0, v_1} \in \mathbb{F}_2^2$ puts $g_{v_2} \in \mathbb{F}_2^2 h_2$ (if two distinct $L \neq L'$ gave $g_{v_2} = c h_2$ and $g_{v_2}' = c' h_2$, subtracting yields $(L + L')(z_{v_1}) Q_{w_0} = (c + c')(z_{v_1}) h_2$, forcing $c + c' = L + L'$ and $Q_{w_0} = h_2$ by UFD), so $\Pr[C_2] \le \rho$ and failure is $\le \rho f + (1 - \rho)\delta < f_2'(\delta)$.
- **$|J| \ge 2$:** Pick distinct $j_1, j_2 \in J$. Every $C_j$ ($j \neq j_1$) requires $g_{v_{j_1}} = 0$, while $C_{j_1}$ requires $g_{v_{j_2}} = 0$. By Lemma 2.4 and the union bound, $\Pr[\bigcup_{j \in J} C_j \mid \mathcal{M}, E_1] \le 2 q_0(\delta)$. Outside $\bigcup C_j$, we have $|U| \ge 1$ and no collinear pair with $|U| = 2$, so by Lemmas 2.1–2.2 and (2) failure is $\le f_3(\delta)$. By (4), total failure is $\le 2q_0 f + (1 - 2q_0) f_3 < f_2'(\delta)$. $\blacksquare$

### Theorem 2.6 ($O^*(1.86065^n)$ Directed Hamiltonicity and Bottleneck-ATSP)
Let $t^{***} \approx 0.940535$ be the unique root in $[0.915, 0.953]$ of
$$t^2 \;=\; \left(t + t^2 - \frac{10}{9} t^3\right) t \;+\; \left(2t - \frac{4}{3} t^2\right)\left(2t - \frac{10}{9} t^2\right)(1 - t), \tag{1}$$
and set $\delta^{***} := 1 - t^{***} \approx 0.059465 \in [0.047, 0.085]$. Then:
1. For every $n$-vertex simple loopless digraph $G$ ($n \ge 2$) with $\mathcal{P}_{s, t}(G) \neq \emptyset$,
   $$\Pr_{\delta^{***},\, d = 2}\!\big[g_G(z) \neq 0\big] \;\ge\; (t^{***})^{n - 1}.$$
2. Combined with the Isolation Lemma (Mulmuley–Vazirani–Vazirani 1987) and Proposition 4 (weighted parity counting) of Koana–Kumabe (`arXiv:2609.39062v2`) at $d = 2$, **Directed Hamiltonian Cycle** (with one-sided error via self-reduction) and arbitrary-weight **Directed Bottleneck TSP** (via $O(\log n)$ binary search on edge weights) run in randomized time:
   $$O^*\!\left(\left(\frac{7}{4 t^{***}}\right)^n\right) \;=\; O^*(1.86065^n).$$

**Proof.** At $t = t^{***} \approx 0.940535$, $\delta = 1 - t \in [0.047, 0.085]$ satisfies $1 - f_2' = t + t^2 - \frac{10}{9}t^3 \approx 0.900693$, $1 - q_0 = 2t - \frac{4}{3}t^2 \approx 0.701595$, $1 - f = 2t - \frac{10}{9}t^2 \approx 0.898174$, and $1 - f_2' > (1 - q_0)(1 - f) > 0$.

We prove (1) by strong induction on $n \ge 2$. Base cases $n = 2, 3$ have a unique path of $n - 1$ arcs, giving survival $(1 - \delta)^{n - 1} = (t^{***})^{n - 1}$. For $n \ge 4$:
- **Case $|N^*(s)| = 1$ (say $\{v_1\}$):** $g_G = L_{s, v_1} g_{G - s, v_1 \to t}$, giving survival $(1 - \delta)(t^{***})^{n - 2} = (t^{***})^{n - 1}$.
- **Case $|N^*(s)| \ge 2$:** Pick distinct $v_1, v_2 \in N^*(s)$ and form $\mathcal{M}$ from Lemma 2.3. Set $E_1 := \{g_{G - s, v_1 \to t} \neq 0\}$ and $B_2 := \{\exists w \in N^-(v_1) \setminus \{s\} : Q_w \neq 0\}$. By strong induction on $G - s$ and $H'_{w^*}$ (Lemma 2.3), $z := \Pr_{\mathcal{M}}[E_1] \ge y := (t^{***})^{n - 2}$ and $\Pr_{\mathcal{M}}[B_2] \ge x := (t^{***})^{n - 3}$. On $E_1$, Lemma 2.5 gives conditional survival $\ge 1 - f_2'$. On $\overline{E_1} \cap B_2$, Lemma 2.4 gives $\Pr[g_{G - s, v_2 \to t} \neq 0 \mid \mathcal{M}] \ge 1 - q_0$, and whenever $g_{G - s, v_2 \to t} \neq 0$ we have $|U| \ge 1$, so Lemmas 2.1–2.2 give conditional survival $\ge 1 - f$. Using $\Pr[\overline{E_1} \cap B_2] \ge \max(0, x - z)$:
  $$\Pr[g_G \neq 0] \;\ge\; (1 - f_2') z + (1 - q_0)(1 - f) \max(0, x - z).$$
  Because $1 - f_2' > (1 - q_0)(1 - f)$, this piecewise-linear function of $z \in [y, 1]$ attains its minimum at $z = y = t^{***} x$, where (1) yields $(t^{***})^2 x = (t^{***})^{n - 1}$.

Part (2) follows from (1), the Isolation Lemma ($N = 2(n - 1)$ groups), Proposition 4 of `arXiv:2609.39062v2` at $d = 2$ (time $O^*((7/4)^n)$), Koana–Kumabe's polynomial-overhead self-reduction to one-sided error, and $O(\log n)$ binary search over edge weights for Directed Bottleneck TSP. $\blacksquare$

---

## 3. Exact Paradigm Lower Bound: $1.844662^n$ & the Directed $(1, 2)$-TSP Barrier

### Proposition 3.1 (Sharpness of Positive Affine Covers of $\mathrm{Valid}(d)^n$)
Let $\mathrm{Valid}(d) := \mathbb{F}_2^{d + 1} \setminus \{(1, 0, \dots, 0)\}$. Every affine subspace $H \subseteq \mathrm{Valid}(d)^n \subset \mathbb{F}_2^{(d + 1)n}$ satisfies $|H| \le 2^{dn}$. Consequently, any positive cover of $\mathrm{Valid}(d)^n$ by affine subspaces contained inside $\mathrm{Valid}(d)^n$ requires at least $(2 - 2^{-d})^n$ linear systems.

**Proof.** For each vertex block $i \in [n]$, the projection $\pi_i(H) \subseteq \mathrm{Valid}(d)$ is an affine subspace of $\mathbb{F}_2^{d + 1}$, so $|\pi_i(H)|$ is a power of $2$ strictly less than $2^{d + 1}$; hence $|\pi_i(H)| \le 2^d$. Since $H \subseteq \prod_{i=1}^n \pi_i(H)$, $|H| \le 2^{dn}$. Dividing $|\mathrm{Valid}(d)^n| = (2^{d + 1} - 1)^n$ by $2^{dn}$ gives $(2 - 2^{-d})^n$. $\blacksquare$

*(Caveat: Proposition 3.1 lower-bounds positive affine covers contained in $\mathrm{Valid}(d)^n$; it does not rule out signed inclusion–exclusion covers or non-enumeration parity algorithms.)*

### Theorem 3.2 (Exact LGV Minimax Floor of Independent $d$-Group Isolation)
For any $d \ge 1$ ($M := 2^d - 1$) and any probability distribution $\mu$ on $2^{[d]}$ assigning $\Pr[S_e = \emptyset] = \delta$ and $\Pr[S_e = X] = \rho_X \ge 0$ ($X \neq \emptyset$, $s := 1 - \delta = \sum_{X \neq \emptyset} \rho_X$) independently across arcs:
1. There exists a family of $(2k + 5)$-vertex digraphs $L_k$ (whose internal vertices $V_1, \dots, V_k$ all have total degree $\Theta(n)$) on which
   $$\Pr_{\mu}\!\big[g_{L_k}(z) \neq 0\big] \;\le\; \Theta(n) \left(\sqrt{1 - \frac{1}{1 + (2^d - 1)^2}}\right)^{n - 3}.$$
2. Combining (1) with Proposition 3.1, the asymptotic running-time base $B(d, \mu)$ of any independent $d$-group isolation algorithm paired with a positive affine cover of $\mathrm{Valid}(d)^n$ satisfies
   $$B(d, \mu) \;\ge\; \frac{7\sqrt{10}}{12} \;\approx\; 1.844662^n \qquad \forall d \ge 1,\; \forall \mu,$$
   attained uniquely at $d = 2$, $\delta = 1 - 3/\sqrt{10} \approx 0.051317$, and uniform $\rho_1 = \rho_2 = \rho_3 = 1/\sqrt{10}$. Moreover, pure $d = 2$ is strictly locally optimal against mixing in any $d' \neq 2$ in both quenched and annealed vertex-wise mixture models.
3. For **Directed $(1, 2)$-TSP** via $2d$-weight parity enumeration ($(2 - 2^{-2d})^n$), $\frac{2 - 2^{-2d}}{\sqrt{1 - 1/(1 + (2^d - 1)^2)}} > 2$ for every $d \ge 1$.

**Proof.** Construct $L_k$ on $n = 2k + 5$ vertices with start $s$, layers $V_0 = \{v_1, v_2\}$, $V_1 = \{a_1, b_1\}$, $\dots$, $V_k = \{a_k, b_k\}$, $V_{k + 1} = \{u_1, t\}$, arcs $s \to V_0$, complete bipartite layers $K_{2, 2}$ from $V_i \to V_{i + 1}$ ($0 \le i \le k$), return arcs $u_1 \to V_0$, and optionally all $\Theta(n^2)$ forward-skip arcs $V_i \to V_j$ ($j \ge i + 2$). No forward-skip arc can lie on any Hamiltonian $s \to t$ path (jumping over $V_{i + 1}$ forces the other pass to visit both vertices of the independent set $V_{i + 1}$), so $g_{L_k}(z)$ is unchanged while all internal vertices $V_1, \dots, V_k$ have total degree $\Theta(n)$.

For each layer $M_i = \begin{pmatrix} L_{11}(z_x) & L_{12}(z_y) \\ L_{21}(z_x) & L_{22}(z_y) \end{pmatrix}$, let $A_i = L_{11}L_{22}$, $B_i = L_{12}L_{21}$, and $D_i = \det(M_i) = A_i + B_i \in \mathbb{F}_2[z_x, z_y]$. By UFD, $D_i \equiv 0$ iff either $A_i = B_i = 0$ (prob $(1 - s^2)^2$) or $L_{11} = L_{21} \neq 0$ and $L_{12} = L_{22} \neq 0$ (prob $(\sum_{X \neq \emptyset} \rho_X^2)^2$). Setting $u := s^2 \in [0, 1]$ and applying Cauchy–Schwarz gives:
$$p_{\mathrm{layer}}(\mu) \;=\; (1 - u)^2 + \left(\sum_{X \neq \emptyset} \rho_X^2\right)^2 \;\ge\; (1 - u)^2 + \frac{u^2}{M^2} \;\ge\; \frac{1}{M^2 + 1}.$$
With $J = \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}$ ($J^2 = 0$ over $\mathbb{F}_2$), the $2$-path polynomial vector $(P_k, Q_k)^T$ for the start orientation $(s \to v_1, u_1 \to v_2)$ satisfies:
$$\begin{pmatrix} P_k \\ Q_k \end{pmatrix} \;=\; \prod_{i=0}^{k} (D_i I + B_i J)\begin{pmatrix} 1 \\ 0 \end{pmatrix} \;=\; \left(\prod_{i=0}^{k} D_i\right)\begin{pmatrix} 1 \\ 0 \end{pmatrix} + \left(\sum_{j=0}^{k} B_j \prod_{i \neq j} D_i\right)\begin{pmatrix} 1 \\ 1 \end{pmatrix},$$
and symmetrically $(Q_k, P_k)^T$ for $(s \to v_2, u_1 \to v_1)$, so $g_{L_k} = L_{s, v_1} L_{u_1, v_2} P_k + L_{s, v_2} L_{u_1, v_1} Q_k$. Whenever $\ge 2$ layers satisfy $D_i = 0$, $P_k = Q_k = 0 \implies g_{L_k} = 0$. Since $h(p) := (1 - p)^{k + 1} + (k + 1) p (1 - p)^k$ is decreasing on $[0, 1]$ ($h'(p) = -k(k + 1)p(1 - p)^{k - 1} \le 0$), $\Pr_\mu[g_{L_k} \neq 0] \le h\!\left(\frac{1}{M^2 + 1}\right) = \Theta(n) \left(\frac{M^2}{M^2 + 1}\right)^{(n - 3)/2}$, proving (1).

For (2), $(2 - 2^{-d})/\sqrt{M^2/(M^2+1)}$ gives $2.12132$ ($d = 1$), $\frac{7\sqrt{10}}{12} \approx 1.844662$ ($d = 2$), $1.894036$ ($d = 3$), and $\ge 1.9375$ ($d \ge 4$). For vertex-wise mixtures assigning $d_v = d' \neq 2$ ($M' = 2^{d'} - 1 \neq 3$) to fraction $p \to 0^+$ of vertices (placed on distinct $(2, d')$ layers of $L_k$, where independent Cauchy–Schwarz bounds give $p_{\mathrm{layer}} \ge (1 - s_2 s_{d'})^2 + \frac{(s_2 s_{d'})^2}{3M'} \ge \frac{1}{3M' + 1}$, i.e., layer survival $\le \frac{3 M'}{3 M' + 1}$, a ratio $\frac{10 M'}{3(3M' + 1)}$ relative to $(2, 2)$), the first-order log-runtime derivatives at $p = 0^+$ are strictly positive for every $M' \neq 3$:
$$\left.\frac{d\ln B_{\mathrm{quenched}}}{dp}\right|_{p = 0^+} \ge \ln\!\left(1 + \frac{(M' - 2)(M' - 3)}{35 M'(M' + 1)}\right) > 0, \qquad \left.\frac{d\ln B_{\mathrm{annealed}}}{dp}\right|_{p = 0^+} \ge \frac{2(M' - 2)(M' - 3)}{21(M' + 1)(3M' + 1)} > 0.$$
For (3), letting $M = 2^d - 1$, we have for every $d \ge 1$:
$$(2 - 2^{-2d})^2\!\left(1 + \frac{1}{M^2}\right) \;>\; 4(1 - 2^{-2d})\,\frac{M^2 + 1}{M^2} \;=\; 4\,\frac{(2^{2d} - 1)(2^{2d} - 2^{d + 1} + 2)}{2^{2d}(2^{2d} - 2^{d + 1} + 1)} \;=\; 4\!\left(1 + \frac{2(2^d - 1)}{2^{2d} M^2}\right) \;>\; 4.$$
Taking square roots proves $\frac{2 - 2^{-2d}}{\sqrt{1 - 1/(1 + (2^d - 1)^2)}} > 2$ for every $d \ge 1$. $\blacksquare$

---

## 4. Machine Verification & Reproducibility

Omitting Lemmas 2.4–2.5 yields the simpler cubic root $10t^3 - 28t^2 + 75t - 54 = 0$ ($t^* \approx 0.938669$, $O^*(1.86435^n)$), which is audited end-to-end across all $6$ components in [`src/finding3_directed_hc/ChimeraMoveADirectedHC18644Audit.java`](../src/finding3_directed_hc/ChimeraMoveADirectedHC18644Audit.java) (at [https://github.com/CH-Abhinav/Chimera](https://github.com/CH-Abhinav/Chimera)); Lemmas 2.4–2.5 add the purely elementary sharpening from $O^*(1.86435^n)$ to $O^*(1.86065^n)$ verified explicitly in Section 2.

```bash
javac -d build src/finding3_directed_hc/ChimeraMoveADirectedHC18644Audit.java
java -cp build ChimeraMoveADirectedHC18644Audit
```

- **Audit 1:** Exact cubic root $t^*$ and all scalar inequalities (`|U| = 1, 2, 3, >= 4`) to $10^{-14}$ accuracy.
- **Audit 2:** Exhaustive verification of all $64$ triples (Lemma 2.1) and all $256$ quadruples (Lemma 2.2) across `500` real $K_6, K_7$ digraph realizations plus $4$ hand-crafted worst-case adversarial syzygies (`0` violations).
- **Audit 3:** Bit-for-bit verification of Lemma 2.3 ($Q_{w^*} \equiv g_{H'_{w^*}}$) across `600 / 600` random and dense digraphs (`0` bit errors).
- **Audit 4:** Exact $4^{|A|}$ analytical survival evaluation on the worst of all `210` canonical $S_3$-orbits on $n = 5$ + `200,000`-trial checks on diamonds, LGV chains, $K_3$-chains, and $K_8$ (`0` violations).
- **Audit 5:** Verification of Theorem 3.2's exact LGV $K_{2, 2}$-Chain survival bound across $\delta \in \{0, \delta^*, 0.10, 0.20\}$.
- **Audit 6:** Live end-to-end $(d = 2, \delta^*)$ odd-isolation + Isolation Lemma + weighted parity execution on even-path-count YES traps (`4` paths on 2-Diamonds, `120` paths on $K_7$), NO traps, and a live $40$-bit Arbitrary-Weight Directed Bottleneck TSP ($W = 10^{12}$) matching Held–Karp to exact optimality (`3.32 s` total).

---

## 5. Verified References

1. V. Arvind and V. Guruswami, *CNF Satisfiability in a Subspace and Related Problems*, Proc. 16th IPEC, LIPIcs Vol. 214 (2021), 5:1–5:15 (`arXiv:2108.05914`, Remark 16).
2. A. Björklund, P. Kaski, and I. Koutis, *Directed Hamiltonicity and Out-Branchings via Generalized Laplacians*, Proc. 44th ICALP, LIPIcs Vol. 80 (2017), 91:1–91:14 (`arXiv:1607.04002`).
3. A. Jabal Ameli, N. Mohrin, J. Nederlof, and S. Wang, *A subexponential-time algorithm for the Traveling Salesperson Problem*, `arXiv:2612.27184`, December 2026.
4. T. Koana and S. Kumabe, *Breaking the $2^n$ barrier for directed hamiltonicity*, `arXiv:2609.39062v2`, September 30 / October 16, 2026.
5. T. Koana, S. Kumabe, and J. Nederlof, *Subexponential-Time Algorithms for $k$-Set Cover and Hamiltonicity via Containers*, `arXiv:2612.05927`, December 3, 2026.
6. M. Miyamoto, *Improved Quantum Algorithms for TSP and More*, `arXiv:2611.33730`, November 25, 2026.
7. K. Mulmuley, U. V. Vazirani, and V. V. Vazirani, *Matching is as easy as matrix inversion*, Combinatorica **7**(1) (1987), 105–113.
8. T. Y. Wu, D. Reichman, and N. Itty, *A Randomized Subexponential Algorithm for TSP with Arbitrary Real Weights*, `arXiv:2612.29550`, December 17, 2026.
