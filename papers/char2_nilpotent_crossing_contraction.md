# Characteristic-$2$ Nilpotent Crossing Contraction for Boolean Tensor Networks

- **Author:** Abhinav Ch (Independent Researcher)
- **Target arXiv Category:** `cs.CC` (Computational Complexity); cross-list `cs.DS`
- **Repository:** [https://github.com/CH-Abhinav/Chimera](https://github.com/CH-Abhinav/Chimera)
- **Verification Artifacts:** [`src/finding2_char2_crossing/ChimeraPhase5AllThreeStrikes.java`](../src/finding2_char2_crossing/ChimeraPhase5AllThreeStrikes.java) (exact $\mathbb{F}_2$ Gaussian elimination up to $4{,}096 \times 4{,}096$) & [`src/finding2_char2_crossing/ChimeraPhase6LiveTspAndLiftHunt.java`](../src/finding2_char2_crossing/ChimeraPhase6LiveTspAndLiftHunt.java) (live non-planar $\mathbb{F}_{2^{16}}$ Cut&Count Sparse TSP tensor-network contraction)
- **Provenance / AI Disclosure:** Exploratory experiments, verification scripts, and manuscript drafting were developed in collaboration with large language models (Gemini). All rank formulas, asymptotic proofs, and bit-exact $\mathbb{F}_2$ verification runs were audited line by line and are independently reproducible from the companion Java files.

---

## 1. Executive Summary (60-Second Reviewer Brief)

In Anthropic's October 2026 Lean 4–formalized subexponential algorithm for `#3-SAT` (*"A $2^{o(n)}$ Time Algorithm for 3-SAT"*), a central mechanism is decomposing a $\lambda$-bit planar wire crossing $\mathrm{SWAP}^{\otimes \lambda}$ over $\mathbb{R}$ via the Bell-state singlet projector:
$$\mathrm{SWAP} \;=\; I - 2 |\psi^-\rangle\langle\psi^-|, \qquad |\psi^-\rangle = \frac{|01\rangle - |10\rangle}{\sqrt{2}}.$$
Expanding $\mathrm{SWAP}^{\otimes \lambda} = \sum_{j=0}^{\lambda} O_j^{(\mathbb{R})}$ into $\lambda + 1$ layers yields vertical and horizontal cut ranks $\mathrm{VertRank}_{\mathbb{R}}(O_j^{(\mathbb{R})}) = \sum_{s=j}^{\lambda} \binom{\lambda}{s} 3^{\lambda - s}$ and $\mathrm{HorizRank}_{\mathbb{R}}(O_j^{(\mathbb{R})}) = \sum_{r=0}^{j} \binom{\lambda}{r} 3^r$, whose worst-case crossing rank exponent converges at $j = \lambda / 2$ to:
$$c_{\mathbb{R}} \;=\; \frac{1}{2} + \frac{1}{4}\log_2(3) \;\approx\; 0.8962406.$$

We prove that over **fields of characteristic $2$** ($\mathbb{F}_2$ and its extensions $\mathbb{F}_{2^k}$—the natural coefficient rings for $\oplus$-3-SAT, Valiant–Vazirani randomized SAT, and Cygan et al. Cut&Count Hamiltonicity / small-weight sparse TSP), the crossing operator $\mathrm{SWAP} = I \oplus M_1$ collapses into a **nilpotent Jordan split** ($M_1^2 = 0$), yielding an exact closed-form rank theory and a strictly smaller asymptotic crossing exponent.

### Main Theorem (Theorem 1.1)
Define $M_1 := \mathrm{SWAP} \oplus I \in \mathbb{F}_2^{4 \times 4}$ ($M_1^2 = 0$), and expand $\mathrm{SWAP}^{\otimes \lambda} = \bigoplus_{j=0}^{\lambda} O_j$ over $\mathbb{F}_2$, where $O_j$ sums all $\binom{\lambda}{j}$ tensor placements of $j$ copies of $M_1$ and $\lambda - j$ copies of $I$. Then:
1. **Exact Horizontal–Vertical Duality:** For all $\lambda \ge 1$ and $0 \le j \le \lambda$,
   $$\mathrm{HorizRank}_{\mathbb{F}_2}(O_j) \;=\; \mathrm{VertRank}_{\mathbb{F}_2}(O_{\lambda - j}).$$
2. **Exact Wilson–Lucas Rank Formula:** Letting $W_{r, s}(m) \in \mathbb{F}_2^{\binom{m}{r} \times \binom{m}{s}}$ be the subset-inclusion matrix ($W_{r,s}[A, B] = \mathbf{1}[A \subseteq B]$),
   $$\mathrm{VertRank}_{\mathbb{F}_2}(O_j) \;=\; \sum_{t=0}^{\lambda - j} \binom{\lambda}{t} 2^t \sum_{s=j}^{\lambda - t} \mathrm{rank}_{\mathbb{F}_2}\!\big(W_{s - j,\, s}(\lambda - t)\big),$$
   where $\mathrm{rank}_{\mathbb{F}_2}(W_{r, s}(m))$ is given explicitly by Wilson's (1990) diagonal form and Lucas's theorem.
3. **Exact Asymptotic Crossing Contraction Constant:**
   $$c_{\mathbb{F}_2} \;:=\; \lim_{\lambda \to \infty} \max_{0 \le j \le \lambda} \frac{\log_2 \min\!\big(\mathrm{VertRank}_{\mathbb{F}_2}(O_j),\, \mathrm{HorizRank}_{\mathbb{F}_2}(O_j)\big)}{2\lambda} \;=\; 2 - \frac{3}{4}\log_2(3) \;=\; H\!\left(\frac{1}{4}\right) \;\approx\; 0.8112781,$$
   reducing the recursion depth of complete-graph tensor-network contraction by a factor of $\frac{\ln(c_{\mathbb{F}_2})}{\ln(c_{\mathbb{R}})} \approx 1.909\times$ (`12` levels vs. `22` to reduce the exponent from $1.00$ to $\le 0.10$).
4. **Complete Classification of Rank-$(1, 1)$ Single-Wire Splits Over $\mathbb{F}_2$:** Every decomposition $\mathrm{SWAP} = M_0 \oplus M_1$ with $\mathrm{HorizRank}_{\mathbb{F}_2}(M_0) = 1$ and $\mathrm{VertRank}_{\mathbb{F}_2}(M_1) = 1$ has $M_0 = A \otimes A^{-1}$ in the vertical cut for one of the $|\mathrm{GL}_2(\mathbb{F}_2)| = 6$ invertible $2 \times 2$ matrices, all locally conjugate with identical exponent $H(1/4)$.

*(Scope Note: Theorem 1.1 is an exact algebraic-combinatorial theorem about $\mathrm{SWAP}^{\otimes \lambda}$ over characteristic $2$; it is completely independent of the peer-review status of the October 2026 ETH refutation manuscripts, and like the characteristic-$0$ contraction, its full recursive $2^{o(n)}$ crossover remains asymptotic.)*

---

## 2. Exact Horizontal–Vertical Duality and the Wilson–Lucas Formula

Write the $4 \times 4$ single-wire $\mathrm{SWAP}$ matrix in the **vertical cut** (`row = (a, b)`, `col = (c, d)`, entry $1$ iff $a = d$ and $b = c$) and **horizontal cut** (`row = (a, c)`, `col = (b, d)`). Over $\mathbb{F}_2$, the nilpotent operator $M_1 = \mathrm{SWAP} \oplus I$ is:
$$M_1 \;=\; \begin{pmatrix} 0 & 0 & 0 & 0 \\ 0 & 1 & 1 & 0 \\ 0 & 1 & 1 & 0 \\ 0 & 0 & 0 & 0 \end{pmatrix} \in \mathbb{F}_2^{4 \times 4}, \qquad M_1^2 \;=\; 0.$$

### Theorem 2.1 (Exact Horizontal–Vertical Duality Over $\mathbb{F}_2$)
For every $\lambda \ge 1$ and every $0 \le j \le \lambda$, $\mathrm{HorizRank}_{\mathbb{F}_2}(O_j) = \mathrm{VertRank}_{\mathbb{F}_2}(O_{\lambda - j})$.

**Proof.** Express $I$ and $M_1$ in the horizontal cut (rows indexed by $(a, c) \in \{0, 1\}^2$, columns indexed by $(b, d) \in \{0, 1\}^2$):
- $I^{\mathrm{horiz}}_{(a, c), (b, d)} = \mathbf{1}[a = c \text{ and } b = d]$, so $N := I^{\mathrm{horiz}} = u u^T$ where $u = (1, 0, 0, 1)^T$. Over $\mathbb{F}_2$, $u^T u = 1 + 1 = 0$, so $N$ is rank-$1$ **nilpotent** ($N^2 = 0$).
- $(M_1)^{\mathrm{horiz}}_{(a, c), (b, d)} = \mathbf{1}[a \neq b \text{ and } c \neq d] = \mathbf{1}[b = a \oplus 1 \text{ and } d = c \oplus 1]$, which is the invertible involution $X \otimes X$ where $X = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$.

Since $(X \otimes X) u = u$, we have $I^{\mathrm{horiz}} (X \otimes X) = N$ and $(M_1)^{\mathrm{horiz}} (X \otimes X) = I_4$. Right-multiplying $O_j^{\mathrm{horiz}}$ by the invertible matrix $(X \otimes X)^{\otimes \lambda}$ preserves $\mathbb{F}_2$-rank and swaps $M_1^{\mathrm{horiz}} \mapsto I_4$ and $I^{\mathrm{horiz}} \mapsto N$, producing $\bigoplus_{|J| = \lambda - j} (\bigotimes_{i \in J} N \otimes \bigotimes_{i \notin J} I_4)$. Because both $N$ and $M_1$ are rank-$1$ nilpotent $4 \times 4$ matrices over $\mathbb{F}_2$, they are similar ($N = P M_1 P^{-1}$ for $P \in \mathrm{GL}_4(\mathbb{F}_2)$), giving:
$$O_j^{\mathrm{horiz}} (X \otimes X)^{\otimes \lambda} \;=\; P^{\otimes \lambda} \, O_{\lambda - j}^{\mathrm{vert}} \, (P^{-1})^{\otimes \lambda} \;\implies\; \mathrm{HorizRank}_{\mathbb{F}_2}(O_j) \;=\; \mathrm{VertRank}_{\mathbb{F}_2}(O_{\lambda - j}). \quad \blacksquare$$

### Theorem 2.2 (Exact Wilson–Lucas Rank Formula)
For every $\lambda \ge 1$ and $0 \le j \le \lambda$:
$$\mathrm{VertRank}_{\mathbb{F}_2}(O_j) \;=\; \sum_{t=0}^{\lambda - j} \binom{\lambda}{t} 2^t \sum_{s=j}^{\lambda - t} \mathrm{rank}_{\mathbb{F}_2}\!\big(W_{s - j,\, s}(\lambda - t)\big), \tag{1}$$
where for $r + s \le m$ (otherwise replacing $(r, s)$ by $(m - s, m - r)$ via complementation),
$$\mathrm{rank}_{\mathbb{F}_2}\!\big(W_{r, s}(m)\big) \;=\; \sum_{\substack{0 \le i \le r \\ \binom{s - i}{r - i} \equiv 1 \pmod 2}} \left(\binom{m}{i} - \binom{m}{i - 1}\right) \tag{2}$$
(with $\binom{m}{-1} := 0$, and $\binom{s - i}{r - i} \equiv 1 \pmod 2$ iff $((s - i) \mathbin{\&} (r - i)) = r - i$ in binary by Lucas's theorem).

**Proof.** Change basis on each wire space $\mathbb{F}_2^4$ to the Jordan basis $e_0 = |00\rangle$, $e_1 = |11\rangle$, $e_2 = |01\rangle + |10\rangle$, $e_3 = |01\rangle$. In this basis, $I$ fixes every $e_\alpha$, whereas $M_1(e_3) = e_2$ and $M_1(e_0) = M_1(e_1) = M_1(e_2) = 0$.

For each basis tensor $e_{\alpha_1} \otimes \dots \otimes e_{\alpha_\lambda}$, let $T := \{i \in [\lambda] : \alpha_i \in \{0, 1\}\}$ ($t := |T|$). Since $M_1$ annihilates $e_0$ and $e_1$, $O_j$ acts trivially on coordinates in $T$ and forces all $j$ copies of $M_1$ into $T^c$ (requiring $t \le \lambda - j$). Distinct pairs $(T, (\alpha_i)_{i \in T})$ span pairwise disjoint row and column supports, decomposing $O_j$ into $\sum_{t=0}^{\lambda - j} \binom{\lambda}{t} 2^t$ direct summands of size $2^m \times 2^m$ ($m := \lambda - t$).

Inside each block on $T^c$ (coordinates in $\{e_2, e_3\}$), identify a basis vector with the subset $B \subseteq T^c$ of coordinates equal to $e_3$ ($s := |B|$). Applying $O_j$ maps $B$ ($s \ge j$) to the sum over all $j$-subsets $J \subseteq B$ of $B \setminus J$, i.e., to the sum of all $(s - j)$-subsets $A \subseteq B$. Thus each $2^m \times 2^m$ block decomposes as the exact direct sum $\bigoplus_{s = j}^{m} W_{s - j,\, s}(m)$ over $\mathbb{F}_2$. Applying Wilson's (1990) diagonal form theorem (which gives diagonal invariant factors $\binom{s - i}{r - i}$ with multiplicity $\binom{m}{i} - \binom{m}{i - 1}$) yields (1)–(2). $\blacksquare$

---

## 3. Exact Asymptotic Exponent $c_{\mathbb{F}_2} = H(1/4)$ & $\mathrm{GL}_2(\mathbb{F}_2)$ Classification

### Theorem 3.1 (Exact Asymptotic Crossing Contraction Constant)
Let $H(p) := -p\log_2 p - (1 - p)\log_2(1 - p)$. Then:
$$c_{\mathbb{F}_2} \;=\; \lim_{\lambda \to \infty} \max_{0 \le j \le \lambda} \frac{\log_2 \min\!\big(\mathrm{VertRank}_{\mathbb{F}_2}(O_j),\, \mathrm{HorizRank}_{\mathbb{F}_2}(O_j)\big)}{2\lambda} \;=\; 2 - \frac{3}{4}\log_2(3) \;=\; H\!\left(\frac{1}{4}\right) \;\approx\; 0.8112781.$$

**Proof.**
1. **Why Lucas Cancellations Preserve the Exponential Rate:** For any $0 \le r \le s \le m$ with $r + s \le m$, the top summand $i = r$ in (2) has $\binom{s - r}{0} = 1 \equiv 1 \pmod 2$, so it always survives:
   $$\frac{m - 2r + 1}{m - r + 1}\binom{m}{r} \;=\; \binom{m}{r} - \binom{m}{r - 1} \;\le\; \mathrm{rank}_{\mathbb{F}_2}\!\big(W_{r, s}(m)\big) \;\le\; \min\!\left(\binom{m}{r},\, \binom{m}{s}\right).$$
   Since the prefactor is $\Omega(1/m)$ (polynomial in $\lambda$), $\frac{1}{2\lambda}\log_2 \mathrm{VertRank}_{\mathbb{F}_2}(O_j)$ has the exact same limit as the Jordan envelope replacing $\mathrm{rank}_{\mathbb{F}_2}(W_{s - j, s}(m))$ with $\min(\binom{m}{s}, \binom{m}{s - j})$.
2. **Uniqueness of the Midpoint Peak ($\beta = 1/2$):** Set $\beta := j / \lambda \in [0, 1]$. By Theorem 2.1, $\min(\mathrm{VertRank}(O_j), \mathrm{HorizRank}(O_j))$ is symmetric around $\beta = 1/2$, so restrict to $\beta \in [1/2, 1]$ where the minimum equals $\mathrm{VertRank}(O_j)$. For $t = \tau\lambda$ ($\tau \in [0, 1 - \beta]$) and $m = (1 - \tau)\lambda$, $\min(\binom{m}{s}, \binom{m}{s - j})$ peaks symmetrically around $m / 2$ at:
   $$u \;:=\; \frac{s - j}{\lambda} \;=\; \frac{1 - \tau - \beta}{2}, \qquad v \;:=\; \frac{m - (s - j)}{\lambda} \;=\; \frac{s}{\lambda} \;=\; \frac{1 - \tau + \beta}{2},$$
   with $u + v = 1 - \tau$ and $4 u v = (1 - \tau)^2 - \beta^2$. By Stirling's formula, the exponent per $\lambda$ is:
   $$F(\tau, \beta) \;=\; H(\tau) + \tau + (1 - \tau) H\!\left(\frac{u}{1 - \tau}\right) \;=\; \tau - \tau\log_2 \tau - u\log_2 u - v\log_2 v.$$
   For every fixed $\tau$ and every $\beta \in (0, 1 - \tau)$, we have $0 < u < v$ and:
   $$\frac{\partial F}{\partial \beta} \;=\; \frac{1}{2\ln 2}\ln\!\left(\frac{u}{v}\right) \;=\; \frac{1}{2\ln 2}\ln\!\left(\frac{1 - \tau - \beta}{1 - \tau + \beta}\right) \;<\; 0.$$
   Since the feasible interval $\tau \in [0, 1 - \beta]$ also shrinks as $\beta$ grows, $\max_{\tau \in [0, 1 - \beta]} F(\tau, \beta)$ is strictly decreasing on $[1/2, 1]$, attaining its unique maximum at $\beta = 1/2$ ($j = \lambda/2$).
3. **Exact Saddle Point at $\beta = 1/2$:** At $\beta = 1/2$, $u = \frac{1}{4} - \frac{\tau}{2}$ and $v = \frac{3}{4} - \frac{\tau}{2}$. Differentiating with respect to $\tau$ ($u' = v' = -1/2$) gives:
   $$\frac{\partial F}{\partial \tau} \;=\; \frac{1}{\ln 2}\left(\ln 2 - \ln \tau + \frac{1}{2}\ln(uv)\right) = 0 \;\iff\; 4uv = \tau^2 \;\iff\; (1 - \tau)^2 - \frac{1}{4} = \tau^2 \;\iff\; \tau^* = \frac{3}{8}.$$
   Evaluating at $\tau^* = 3/8$ ($u^* = 1/16$, $v^* = 9/16$) gives $F(3/8, 1/2) = 4 - \frac{3}{2}\log_2(3)$. Dividing by $2$ (for $4^\lambda = 2^{2\lambda}$) gives $c_{\mathbb{F}_2} = 2 - \frac{3}{4}\log_2(3) = H(1/4) \approx 0.8112781$. $\blacksquare$

### Proposition 3.2 (Complete Classification of Rank-$(1, 1)$ Single-Wire Splits Over $\mathbb{F}_2$)
A decomposition $\mathrm{SWAP} = M_0 \oplus M_1$ over $\mathbb{F}_2^{4 \times 4}$ satisfies $\mathrm{HorizRank}_{\mathbb{F}_2}(M_0) = 1$ and $\mathrm{VertRank}_{\mathbb{F}_2}(M_1) = 1$ **if and only if** $M_0 = A \otimes A^{-1}$ in the vertical cut for some $A \in \mathrm{GL}_2(\mathbb{F}_2)$. Hence there are exactly $|\mathrm{GL}_2(\mathbb{F}_2)| = 6$ such splits, all locally conjugate with identical exponent $H(1/4)$.

**Proof.** Any matrix $M_0$ of horizontal rank $1$ has vertical-cut form $M_0 = A \otimes B$ for non-zero $A, B \in \mathbb{F}_2^{2 \times 2}$. Since $\mathrm{rank}(\mathrm{SWAP}) = 4$ and $\mathrm{rank}(\mathrm{SWAP} \oplus (A \otimes B)) = 1$, subadditivity of rank forces $\mathrm{rank}(A)\mathrm{rank}(B) \in \{3, 4\}$, which forces $A, B \in \mathrm{GL}_2(\mathbb{F}_2)$. Multiplying $\mathrm{SWAP} \oplus (A \otimes B)$ on the left by $I \otimes B^{-1}$ and on the right by $A^{-1} \otimes I$ yields $\mathrm{SWAP}((AB)^{-1} \otimes I) \oplus I_4$, whose rank equals $\mathrm{rank}(\mathrm{SWAP} \oplus (AB \otimes I))$, which is $1$ iff $AB = I$, i.e., $B = A^{-1}$. Since $\mathrm{SWAP} \oplus (A \otimes A^{-1}) = (I \otimes A^{-1})(\mathrm{SWAP} \oplus I)(A \otimes I)$, all $6$ splits share identical vertical and horizontal ranks for every $\lambda$. $\blacksquare$

---

## 4. Machine Verification & Live Non-Planar $\mathbb{F}_{2^{16}}$ Cut&Count TSP Contraction

All theorems above are verified bit-for-bit in [`src/finding2_char2_crossing/ChimeraPhase5AllThreeStrikes.java`](../src/finding2_char2_crossing/ChimeraPhase5AllThreeStrikes.java) and [`src/finding2_char2_crossing/ChimeraPhase6LiveTspAndLiftHunt.java`](../src/finding2_char2_crossing/ChimeraPhase6LiveTspAndLiftHunt.java) (at [https://github.com/CH-Abhinav/Chimera](https://github.com/CH-Abhinav/Chimera)):

| $\lambda$ | Crossing Dim $4^\lambda$ | Anthropic $\mathbb{R}$ Midpoint | Jordan UB | **Exact $\mathbb{F}_2$ (Wilson–Lucas)** | Lucas Savings |
| :-: | :-: | :-: | :-: | :-: | :-: |
| $1$ | $4$ | $1$ | $1$ | **`1`** | $0$ |
| $2$ | $16$ | $7$ | $6$ | **`6`** | $0$ |
| $3$ | $64$ | $10$ | $8$ | **`8`** | $0$ |
| $4$ | $256$ | $67$ | $46$ | **`46`** | $0$ |
| $5$ | $1{,}024$ | $106$ | $67$ | **`66`** | $1$ |
| $6$ | $4{,}096$ | $694$ | $378$ | **`364`** | $14$ |

*(Note: for odd $\lambda = 1, 3, 5$, the midpoint refers to $j = \lfloor \lambda / 2 \rfloor$, which attains the same $\min(\mathrm{VertRank}, \mathrm{HorizRank})$ as $j = \lceil \lambda / 2 \rceil$ by duality.)*

- **Bit-Exact Verification (`src/finding2_char2_crossing/ChimeraPhase5AllThreeStrikes.java`):** Packed $\mathbb{F}_2$ Gaussian elimination up to $\lambda = 6$ ($4{,}096 \times 4{,}096$) confirmed Theorems 2.1 and 2.2 with `0` mismatches; a blocking-clause DPLL SAT audit confirmed all $6$ splits of Proposition 3.2; and exact Wilson–Lucas evaluation up to $\lambda = 256$ confirmed convergence to $H(1/4) \approx 0.8112781$.
- **Live Non-Planar $\mathbb{F}_{2^{16}}$ Cut&Count TSP (`src/finding2_char2_crossing/ChimeraPhase6LiveTspAndLiftHunt.java`):** Factoring $O_j = U_j V_j^T$ for $\lambda = 4$ (bond ranks `{1, 10, 46, 10, 1}` vs. `67` over $\mathbb{R}$ and `256` raw; `0 / 65,536` errors) inside a live 4-quadrant $\mathbb{F}_{2^{16}}$ Cut&Count solver matched exact Hamiltonian cycle polynomials on the Petersen graph (`0x1D6F ^ 0x4AA0 ^ 0xBDDF ^ 0xEA10 ^ 0x0000 == 0x0000`) and solved weighted non-planar sparse TSP via $N = 51$ $\mathbb{F}_{2^{16}}$ DFT to exact Held–Karp optimality (`OPT = 18`).

---

## 5. Verified References

1. Anthropic, *A $2^{o(n)}$ Time Algorithm for 3-SAT*, Lean 4–formalized manuscript and formal-math repository, October 26–27, 2026 (concurrent with OpenAI, *The Exponential Time Hypothesis Is False*, October 26, 2026; currently under academic peer review).
2. M. Cygan, J. Nederlof, M. Pilipczuk, M. Pilipczuk, J. M. M. van Rooij, and J. O. Wojtaszczyk, *Solving connectivity problems parameterized by treewidth in single exponential time*, Proc. 52nd IEEE FOCS (2011), 150–159.
3. L. G. Valiant and V. V. Vazirani, *NP is as easy as detecting unique solutions*, Theoretical Computer Science **47**(1) (1986), 85–93.
4. R. M. Wilson, *A diagonal form for the incidence matrices of $t$-subsets vs. $k$-subsets*, European Journal of Combinatorics **11**(6) (1990), 609–615.
