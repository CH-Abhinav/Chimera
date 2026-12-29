# Exact Determinantal Complexity of the $4$-Vertex Directed Hamiltonian Cycle Polynomial Over $\mathbb{C}$ and $\mathbb{F}_2$

- **Author:** Abhinav Ch (Independent Researcher)
- **Target arXiv Category:** `cs.CC` (Computational Complexity); cross-list `math.AG`, `math.CO`
- **Repository:** [https://github.com/CH-Abhinav/Chimera](https://github.com/CH-Abhinav/Chimera)
- **Zero-Randomness Certifier:** [`src/finding1_dc_hc4/ChimeraPhase11ExactProofCertifier.java`](../src/finding1_dc_hc4/ChimeraPhase11ExactProofCertifier.java) (pure JDK, zero external dependencies, deterministic runtime `0.08 s`)
- **Provenance / AI Disclosure:** Exploratory searches, verification scripts, and manuscript drafting were developed in collaboration with large language models (Gemini). Every algebraic identity, proof step, and deterministic `BigInteger`/finite-field certificate was verified line by line and is independently reproducible from the companion Java certifier.

---

## 1. Executive Summary (60-Second Reviewer Brief)

Let $\mathrm{HC}_4(X) \in \mathbb{Z}[x_{ij} : 0 \le i \neq j \le 3]$ be the $4$-vertex directed Hamiltonian cycle polynomial in $N = 12$ commuting variables:
$$\mathrm{HC}_4(X) \;=\; x_{01}(x_{12}x_{23}x_{30} + x_{13}x_{32}x_{20}) + x_{02}(x_{21}x_{13}x_{30} + x_{23}x_{31}x_{10}) + x_{03}(x_{31}x_{12}x_{20} + x_{32}x_{21}x_{10}).$$

For a commutative ring $R$ with $1$, the **determinantal complexity** $\mathrm{dc}_R(f)$ is the smallest integer $m \ge 1$ such that $f(X) = \det\!\left(M_0 + \sum_{e=1}^{N} x_e M_e\right)$ identically in $R[X]$ for constant matrices $M_0, \dots, M_N \in R^{m \times m}$.

Previously, the canonical Held–Karp algebraic branching program (ABP) gave $\mathrm{dc}_{\mathbb{Z}}(\mathrm{HC}_4) \le 13$, while the Mignon–Ressayre Hessian rank bound gave $\mathrm{dc}_{\mathbb{F}}(\mathrm{HC}_4) \ge 6$ over every field $\mathbb{F}$.

### Main Theorem (Theorem 1.1)
1. **Over $\mathbb{C}$ and every field $\mathbb{F}$ with $\mathrm{char}(\mathbb{F}) \neq 2$ and $\sqrt{-1} \in \mathbb{F}$** (including $\mathbb{F}_p$ for all primes $p \equiv 1 \pmod 4$):
   $$\mathrm{dc}_{\mathbb{F}}(\mathrm{HC}_4) \;=\; 10.$$
2. **Over characteristic $2$ ($\mathbb{F}_2$ and $\overline{\mathbb{F}}_2$):**
   $$\mathrm{dc}_{\mathbb{F}_2}(\mathrm{HC}_4) \;=\; \mathrm{dc}_{\overline{\mathbb{F}}_2}(\mathrm{HC}_4) \;=\; 10.$$
3. **Over $\mathbb{Z}$, $\mathbb{Q}$, $\mathbb{R}$, and every field of characteristic $0$:**
   $$10 \;\le\; \mathrm{dc}_{\mathbb{R}}(\mathrm{HC}_4) \;\le\; \mathrm{dc}_{\mathbb{Z}}(\mathrm{HC}_4) \;\le\; 11,$$
   and over every commutative ring $R$ with $1$, $\mathrm{dc}_R(\mathrm{HC}_4) \le \mathrm{dc}_{\mathbb{Z}}(\mathrm{HC}_4) \le 11$.
4. **Complete Dim-$6$ Real Obstruction:** No $10 \times 10$ affine-linear determinantal representation of $\mathrm{HC}_4$ over $\mathbb{R}$ can have a $6$-dimensional endpoint kernel $K = \ker(b, c)$ in corank-$1$ normal form.

### Why This Result Matters (Direct Contrast With $\mathrm{perm}_4$)
In November 2026, Karthik Sheshadri (`arXiv:2611.06658`) proved $\mathrm{dc}_{\mathbb{C}}(\mathrm{perm}_4) = 15$, showing that Grenet's canonical $(2^4 - 1)$ ABP is optimal for $\mathrm{perm}_4$ over $\mathbb{C}$ (while over $\mathbb{F}_2$, $\mathrm{perm}_4 = \det_4$ collapses to $\mathrm{dc}_{\mathbb{F}_2}(\mathrm{perm}_4) = 4$). Theorem 1.1 establishes the **exact opposite behavior** for $\mathrm{HC}_4$:

| Property | $\mathrm{perm}_4$ (Sheshadri, Nov 2026) | $\mathrm{HC}_4$ (This Work) |
| :--- | :---: | :---: |
| Variables $N$ | $16$ | $12$ |
| Canonical ABP upper bound | $15$ (Grenet) | $13$ (Held–Karp) |
| Mignon–Ressayre lower bound | $8$ | $6$ |
| **Exact $\mathrm{dc}_{\mathbb{C}}(f)$** | **$15$** (ABP is optimal) | **$10$** (beats Held–Karp ABP by $3$) |
| **Exact $\mathrm{dc}_{\mathbb{F}_2}(f)$** | **$4$** (collapses to $\det_4$) | **$10$** (no characteristic-$2$ collapse) |
| $\dim_{\mathbb{C}} \mathrm{Sing}(f)$ / $\dim_{\overline{\mathbb{F}}_2} \mathrm{Sing}(f)$ | $8$ / $12$ (Gröbner basis) | $6$ / $7$ (elementary binomial strata) |

*(Scope Note: Theorem 1.1 is an exact small-$n$ algebraic complexity theorem for $n = 4$; it does not imply sub-$2^n$ algorithms for general $n$-city TSP or settle $\mathrm{VP}$ vs. $\mathrm{VNP}$.)*

---

## 2. Explicit Upper Bounds: $M_{10}(X)$ and $M_{11}(X)$

Factor out the $3$ outgoing arcs and $3$ incoming arcs of vertex $0$ to write $\mathrm{HC}_4(X) = u(X)^T Q_3(X) v(X)$, where $u(X)^T = (x_{01}, x_{02}, x_{03})$, $v(X) = (x_{10}, x_{20}, x_{30})^T$, and:
$$Q_3(X) \;=\; \begin{pmatrix} 0 & x_{13} x_{32} & x_{12} x_{23} \\ x_{23} x_{31} & 0 & x_{21} x_{13} \\ x_{32} x_{21} & x_{31} x_{12} & 0 \end{pmatrix}.$$

### Lemma 2.1 (Grenet Block Determinant Identity)
Let $R$ be any commutative ring with $1$, and let $u^T \in R[X]^{1 \times w_1}$, $A \in R[X]^{w_1 \times w_2}$, $B \in R[X]^{w_2 \times w_3}$, $v \in R[X]^{w_3 \times 1}$ have entries of degree $\le 1$. Set $K := w_1 + w_2 + w_3$ and define the $(K + 1) \times (K + 1)$ matrix:
$$M(X) \;=\; \begin{pmatrix} u^T & 0 & 0 & 0 \\ -I_{w_1} & A & 0 & 0 \\ 0 & -I_{w_2} & B & 0 \\ 0 & 0 & -I_{w_3} & v \end{pmatrix}.$$
Then $\det(M(X)) = u(X)^T A(X) B(X) v(X)$ identically in $R[X]$.

**Proof.** Apply unit-determinant block row operations from bottom to top: add $B$ times Block Row $3$ to Block Row $2$, then $A$ times the new Block Row $2$ to Block Row $1$, then $u^T$ times the new Block Row $1$ to Row $0$. Row $0$ becomes $(0, 0, 0, u^T A B v)$, while the submatrix deleting Row $0$ and Column $K$ is block lower-triangular with $-I_{w_1}, -I_{w_2}, -I_{w_3}$ on the diagonal (hence determinant $(-1)^K$). Expanding along Row $0$ yields $(-1)^{0 + K} (u^T A B v) \det(-I_K) = (-1)^{2K} u^T A B v = u^T A B v$. $\blacksquare$

### Proposition 2.2 (Explicit $10 \times 10$ and $11 \times 11$ Lifts)
1. **Over any commutative ring $R$ containing $i$ with $i^2 = -1$** (including $\mathbb{C}$, $\mathbb{F}_p$ for $p \equiv 1 \pmod 4$, and $\mathbb{F}_2$ with $i = 1$), $\mathrm{dc}_R(\mathrm{HC}_4) \le 10$.
2. **Over $\mathbb{Z}$** (and hence over every commutative ring $R$ with $1$), $\mathrm{dc}_R(\mathrm{HC}_4) \le 11$.

**Proof.**
1. Define the $3 \times 3$ degree-$1$ matrices over $R[X]$:
   $$A_3(X) \;=\; \begin{pmatrix} x_{32} & 0 & -i x_{23} \\ -i x_{31} & x_{13} & 0 \\ 0 & -i x_{12} & x_{21} \end{pmatrix}, \qquad B_3(X) \;=\; \begin{pmatrix} i x_{23} & x_{13} & 0 \\ 0 & i x_{31} & x_{21} \\ x_{32} & 0 & i x_{12} \end{pmatrix}.$$
   By commutativity of $x_{uv}$ and $(-i)(i) = -i^2 = 1$, direct multiplication gives $(A_3 B_3)_{11} = i x_{32}x_{23} - i x_{23}x_{32} = 0$, $(A_3 B_3)_{22} = -i x_{31}x_{13} + i x_{13}x_{31} = 0$, $(A_3 B_3)_{33} = -i x_{12}x_{21} + i x_{21}x_{12} = 0$, and every off-diagonal entry matches $Q_3(X)$ identically. Applying Lemma 2.1 with $(w_1, w_2, w_3) = (3, 3, 3)$ yields an explicit $10 \times 10$ affine-linear matrix $M_{10}(X)$ with $\det(M_{10}(X)) = \mathrm{HC}_4(X)$.
2. Define over $\mathbb{Z}[X]$:
   $$A_{3 \times 4}(X) \;=\; \begin{pmatrix} x_{32} & 0 & -x_{23} & 0 \\ x_{31} & x_{13} & 0 & 0 \\ 0 & x_{12} & x_{21} & 2 x_{12} \end{pmatrix}, \qquad B_{4 \times 3}(X) \;=\; \begin{pmatrix} x_{23} & x_{13} & 0 \\ 0 & -x_{31} & x_{21} \\ x_{32} & 0 & -x_{12} \\ 0 & x_{31} & 0 \end{pmatrix}.$$
   Direct multiplication confirms $A_{3\times 4}(X) B_{4\times 3}(X) \equiv Q_3(X)$ over $\mathbb{Z}[X]$ (all three diagonals cancel, and entry $(3, 2)$ equals $-x_{12}x_{31} + 2 x_{12}x_{31} = x_{31}x_{12}$). Applying Lemma 2.1 with $(w_1, w_2, w_3) = (3, 4, 3)$ yields an explicit $11 \times 11$ integer matrix $M_{11}(X)$ with $\det(M_{11}(X)) = \mathrm{HC}_4(X)$. $\blacksquare$

*(Note: For $n = 3$, $\mathrm{HC}_3(X) = x_{01}x_{12}x_{20} + x_{02}x_{21}x_{10}$ already satisfies $\mathrm{dc}_{\mathbb{Z}}(\mathrm{HC}_3) = 3 < 7 = \mathrm{dc}_{\mathbb{C}}(\mathrm{perm}_3)$ via $\det\begin{pmatrix}-x_{10} & 0 & -x_{20} \\ 0 & x_{12} & x_{21} \\ x_{01} & x_{02} & 0\end{pmatrix} = \mathrm{HC}_3(X)$.)*

---

## 3. Exact Lower Bounds: $\mathrm{dc}_{\mathbb{C}}(\mathrm{HC}_4) \ge 10$ and $\mathrm{dc}_{\mathbb{F}_2}(\mathrm{HC}_4) \ge 10$

Throughout this section, let $\mathbb{K} = \overline{\mathbb{F}}$ be an algebraically closed field (of characteristic $\neq 2$ or $= 2$).

### Step 1: Exact Dimension of $\mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$ and Corank-$1$ at the Origin

Let $\mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4) := \{x \in \mathbb{K}^{12} : \frac{\partial \mathrm{HC}_4}{\partial x_{uv}}(x) = 0 \;\forall\, 0 \le u \neq v \le 3\}$.

#### Lemma 3.1 (Exact Singular Locus Dimension via Torus Strata)
$$\dim_{\mathbb{C}} \mathrm{Sing}_{\mathbb{C}}(\mathrm{HC}_4) \;=\; 6 \;<\; 8, \qquad \dim_{\overline{\mathbb{F}}_2} \mathrm{Sing}_{\overline{\mathbb{F}}_2}(\mathrm{HC}_4) \;=\; 7 \;<\; 8.$$

**Proof.** Partition $\mathbb{K}^{12}$ into all $2^{12} = 4{,}096$ disjoint torus strata $T_S := \{x \in \mathbb{K}^{12} : x_e \neq 0 \iff e \in S\}$ for $S \subseteq E(K_4)$. Every partial derivative of $\mathrm{HC}_4$ is an exact two-monomial binomial: for any arc $(u, v)$ with $\{a, b\} = \{0, 1, 2, 3\} \setminus \{u, v\}$,
$$\frac{\partial \mathrm{HC}_4}{\partial x_{uv}} \;=\; x_{va} x_{ab} x_{bu} + x_{vb} x_{ba} x_{au}.$$
On any fixed stratum $T_S$:
1. If any derivative has **exactly one** monomial supported in $S$, that derivative reduces to a single non-vanishing Laurent monomial on $T_S$, so $\mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4) \cap T_S = \emptyset$.
2. Otherwise, every active derivative has **both** monomials supported in $S$, producing a multiplicative binomial system $\prod_{v \in S} x_v^{V_{r, v}} = -1$ ($1 \le r \le q$) on the torus $(\mathbb{K}^*)^{|S|}$, where each row of the integer exponent matrix $V_S \in \{-1, 0, 1\}^{q \times |S|}$ is the difference of indicator vectors of the two surviving cubic monomials.
3. The torus homomorphism $\varphi_{V_S}: (\mathbb{K}^*)^{|S|} \to (\mathbb{K}^*)^q$ has kernel dimension $|S| - \mathrm{rank}_{\mathbb{Q}}(V_S)$ in **every** characteristic (the dimension of the kernel of an algebraic torus homomorphism equals the corank of the character-lattice map $\mathbb{Z}^q \to \mathbb{Z}^{|S|}$, which depends only on $\mathrm{rank}_{\mathbb{Q}}(V_S)$). Thus every non-empty fiber $\mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4) \cap T_S$ has exact dimension $|S| - \mathrm{rank}_{\mathbb{Q}}(V_S)$.
4. **Exact Sign Obstructions Over $\mathbb{C}$ and Over $\mathbb{R}$:**
   - Over **$\mathbb{C}$**, if there exists an exact integer vector $u \in \mathbb{Z}^q$ with $u^T V_S = 0$ and $u^T \mathbf{1}$ odd, raising the equations to powers $u_r$ and multiplying yields $+1 = \prod_{v \in S} x_v^0 = (-1)^{u^T \mathbf{1}} = -1$, a contradiction. On the full torus $S = E(K_4)$, the partial derivatives with respect to $x_{01}$, $x_{20}$, and $x_{12}$ yield the three equations
     $$\frac{x_{12}x_{23}x_{30}}{x_{13}x_{32}x_{20}} = -1, \qquad \frac{x_{01}x_{13}x_{32}}{x_{03}x_{31}x_{12}} = -1, \qquad \frac{x_{23}x_{30}x_{01}}{x_{20}x_{03}x_{31}} = -1;$$
     multiplying the first two and dividing by the third cancels every variable identically, giving $+1 = (-1)(-1)/(-1) = -1$ and proving $\mathrm{Sing}_{\mathbb{C}}(\mathrm{HC}_4) \cap T_{E(K_4)} = \emptyset$. (In characteristic $2$, $-1 = +1$, so $\mathbf{1} \in (\overline{\mathbb{F}}_2^*)^{|S|}$ always solves the system.)
   - Over **$\mathbb{R}$**, the stronger mod-$2$ condition that $V_S z \equiv \mathbf{1} \pmod 2$ be solvable over $\mathbb{F}_2$ is necessary, since every $x_v \in \mathbb{R}^*$ carries a sign $\mathrm{sgn}(x_v) = (-1)^{z_v} \in \{\pm 1\}$ (so $u^T V_S \in 2\mathbb{Z}^{|S|}$ with $u^T \mathbf{1}$ odd yields $+1 = (-1)^{u^T \mathbf{1}} = -1$).

Exhaustive fraction-free Bareiss `BigInteger` evaluation across all $4{,}096$ strata (`src/finding1_dc_hc4/ChimeraPhase11ExactProofCertifier.java`, `CERT 1`) finds $805$ combinatorially feasible strata:
- Exactly $1$ stratum has dimension $7$: the full torus $S = E(K_4)$ ($|S| = 12$, $\mathrm{rank}_{\mathbb{Q}}(V_S) = 5$), which is empty over $\mathbb{C}$ by the three-ratio contradiction above and realizes the $7$-dimensional rank-$1$ torus $x_{ij} = \alpha_i \beta_j$ over $\overline{\mathbb{F}}_2$.
- All remaining $804$ strata have dimension $\le 6$. Thus $\dim_{\mathbb{C}} \mathrm{Sing}_{\mathbb{C}}(\mathrm{HC}_4) = 6$ (realized, in particular, on the $20$ coordinate $6$-planes, the $12$ non-coordinate cubic hypersurface strata with $|S| = 7$—one per directed arc $x_{da}$, defined by $\{x_{ab}x_{bc}x_{cd} + x_{ac}x_{cb}x_{bd} = 0\} \subset \mathbb{C}^7$ with $x_{ad}$ free—and the $8$ star-complement strata with $|S| = 9$, which are non-empty over $\mathbb{C}$ via $\sqrt{-1}$ but **empty over $\mathbb{R}$** because $V_S z \equiv \mathbf{1} \pmod 2$ is inconsistent).

Since $\mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4) = \bigsqcup_S (\mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4) \cap T_S)$ is a finite union of locally closed strata, $\dim_{\mathbb{C}} \mathrm{Sing}_{\mathbb{C}}(\mathrm{HC}_4) = 6 < 8$ and $\dim_{\overline{\mathbb{F}}_2} \mathrm{Sing}_{\overline{\mathbb{F}}_2}(\mathrm{HC}_4) = 7 < 8$. $\blacksquare$

#### Lemma 3.2 (Unconditional Corank-$1$ at the Origin)
Let $A(X) = A_0 + \sum_{e=1}^{12} x_e A_e \in \mathbb{K}[X]^{m \times m}$ satisfy $\det(A(X)) = \mathrm{HC}_4(X)$. Then $\mathrm{rank}(A_0) = m - 1$.

**Proof.** Since $\mathrm{HC}_4(0) = 0$, $\mathrm{rank}(A_0) \le m - 1$. The determinantal variety $\Delta_{m - 2} = \{M \in \mathbb{K}^{m \times m} : \mathrm{rank}(M) \le m - 2\}$ is irreducible of codimension $(m - (m - 2))^2 = 4$ over every field $\mathbb{K}$. At every $x \in A^{-1}(\Delta_{m - 2})$, all $(m - 1) \times (m - 1)$ minors of $A(x)$ vanish, so $\nabla \det(A(x)) = 0$ and $A^{-1}(\Delta_{m - 2}) \subseteq \mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$. If $\mathrm{rank}(A_0) \le m - 2$, then $0 \in A^{-1}(\Delta_{m - 2}) \neq \emptyset$, so by the Affine Dimension Theorem (cf. Alper–Bogart–Velasco 2017, Proposition 2.1), $\dim_{\mathbb{K}} \mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4) \ge 12 - 4 = 8$, contradicting Lemma 3.1. $\blacksquare$

---

### Step 2: Field-Universal Corank-$1$ Normal Form & Quadratic-Form Descent

By Lemma 3.2, multiplying $A(X)$ on the left and right by constant matrices in $\mathrm{GL}_m(\mathbb{K})$ puts $A(X)$ in **corank-$1$ normal form** ($h := m - 1$):
$$A(X) \;=\; \begin{pmatrix} \ell(X) & -b(X) \\ c(X) & I_h - D(X) \end{pmatrix},$$
where $\ell(X) \in \mathbb{K}[X]_1$, $b(X) \in \mathbb{K}[X]_1^{1 \times h}$, $c(X) \in \mathbb{K}[X]_1^{h \times 1}$, and $D(X) \in \mathbb{K}[X]_1^{h \times h}$ are homogeneous linear forms. Expanding $\mathrm{HC}_4(X) = \det(I_h - D(X))\!\left(\ell(X) + \sum_{k=0}^\infty b(X) D(X)^k c(X)\right)$ in $\mathbb{K}[[X]]$ degree by degree gives:
$$\ell \equiv 0, \qquad b c \equiv 0, \qquad b D c \equiv 0, \qquad b D^2 c \equiv \mathrm{HC}_4(X). \tag{1}$$

Define the **endpoint map** $\Phi: \mathbb{K}^{12} \to W := \mathbb{K}^h \oplus \mathbb{K}^h$ by $\Phi(y) = (b(y)^T, c(y))$, with **endpoint kernel** $K := \ker(\Phi)$, image $U := \mathrm{im}(\Phi)$, and $a := \dim U = 12 - \dim K$. For every $z \in K$, $b(z) = c(z) = 0$, so $\mathrm{HC}_4(z + y) = b(y) D(z + y)^2 c(y)$ starts at degree $2$ in $y$; hence $K \subseteq \mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$, and its degree-$2$ Taylor term is the quadratic form:
$$Q_z(y) \;=\; b(y) D(z)^2 c(y),$$
with bilinear polarization $H_z(y, y') := Q_z(y + y') - Q_z(y) - Q_z(y') = b(y) D(z)^2 c(y') + b(y') D(z)^2 c(y)$ (valid in every characteristic without dividing by $2$).

**Definition 3.3 (Quadratic Rank).** For any quadratic form $Q: \mathbb{K}^N \to \mathbb{K}$ with bilinear polarization $B_Q(y, y') = Q(y + y') - Q(y) - Q(y')$, define its **radical** $\mathrm{Rad}(Q) := \{v \in \ker(B_Q) : Q(v) = 0\}$ and its **quadratic rank**:
$$\rho^{\mathrm{quad}}(Q) \;:=\; N - \dim_{\mathbb{K}} \mathrm{Rad}(Q).$$
When $\mathrm{char}(\mathbb{K}) \neq 2$, $\mathrm{Rad}(Q) = \ker(B_Q)$ and $\rho^{\mathrm{quad}}(Q) = \mathrm{rank}(B_Q)$. When $\mathrm{char}(\mathbb{K}) = 2$, $Q|_{\ker(B_Q)}$ is Frobenius-additive ($Q(u + v) = Q(u) + Q(v)$, $Q(\lambda v) = \lambda^2 Q(v)$); since $\mathbb{K}$ is algebraically closed, $\mathrm{Rad}(Q)$ has codimension $0$ or $1$ in $\ker(B_Q)$, giving:
$$\rho^{\mathrm{quad}}(Q) \;=\; \mathrm{rank}(B_Q) + \mathbf{1}\!\left[Q|_{\ker(B_Q)} \not\equiv 0\right]. \tag{2}$$

#### Lemma 3.4 (Field-Universal Quadratic-Form Descent Lemma)
Over every algebraically closed field $\mathbb{K}$ (including $\mathbb{C}$ and $\overline{\mathbb{F}}_2$), let $A(X)$ be an $m \times m$ lift of $\mathrm{HC}_4$ in corank-$1$ normal form with endpoint kernel $K = \ker(\Phi)$, and set $\rho^{\mathrm{quad}}_K := \max_{z \in K} \rho^{\mathrm{quad}}(Q_z)$. Then:
$$m \;\ge\; 13 - \dim(K) + \left\lceil \frac{\rho^{\mathrm{quad}}_K}{2} \right\rceil. \tag{3}$$

**Proof.** Equip $W = \mathbb{K}^h \oplus \mathbb{K}^h$ with the canonical quadratic form $\widetilde{Q}(\beta, \gamma) := \beta^T \gamma$ and its non-degenerate symmetric polarization $\langle (\beta, \gamma), (\beta', \gamma') \rangle := \beta^T \gamma' + (\beta')^T \gamma$.
1. By (1), $b(y) c(y) \equiv 0$, so $\widetilde{Q}|_U \equiv 0$. Polarizing gives $U \subseteq U^\perp$, hence $\dim(U^\perp / U) = 2h - 2a = 2(h - a)$.
2. For any $v \in U^\perp$ and $u \in U$,
   $$\widetilde{Q}(v + u) \;=\; \widetilde{Q}(v) + \langle v, u \rangle + \widetilde{Q}(u) \;=\; \widetilde{Q}(v) + 0 + 0 \;=\; \widetilde{Q}(v).$$
   Thus **$\widetilde{Q}$ descends to a well-defined quadratic form $\overline{Q}$ on the $2(h - a)$-dimensional quotient $U^\perp / U$ in every characteristic (including characteristic $2$)**.
3. For any $z \in K$, define $M_z: W \to W$ by $M_z(\beta, \gamma) := (D(z)^T \beta, D(z)\gamma)$. Expanding $b(z + y) D(z + y) c(z + y) \equiv 0$ from (1) to degree $1$ in $z$ and degree $2$ in $y$ gives $b(y) D(z) c(y) \equiv 0$; polarizing gives $\langle M_z(\Phi(y)), \Phi(y') \rangle = 0$ for all $y, y' \in \mathbb{K}^{12}$, so $M_z(U) \subseteq U^\perp$.
4. Defining $\psi_z: \mathbb{K}^{12} \to U^\perp / U$ by $\psi_z(y) := M_z(\Phi(y)) \bmod U$, we obtain
   $$Q_z(y) \;=\; (D(z)^T b(y)^T)^T (D(z) c(y)) \;=\; \widetilde{Q}\big(M_z(\Phi(y))\big) \;=\; \overline{Q}\big(\psi_z(y)\big).$$
   Hence $\ker(\psi_z) \subseteq \mathrm{Rad}(Q_z)$, so $\rho^{\mathrm{quad}}(Q_z) = 12 - \dim \mathrm{Rad}(Q_z) \le \mathrm{rank}(\psi_z) \le \dim(U^\perp / U) = 2(h - a)$.

Substituting $h = m - 1$ and $a = 12 - \dim(K)$ yields $2(m - 13 + \dim(K)) \ge \rho^{\mathrm{quad}}(Q_z)$, proving (3). $\blacksquare$

---

### Step 3: Torus Degeneration & Zero-Randomness Certification of All $772$ Coordinate Kernels

#### Lemma 3.5 (Zariski Closedness & Torus Degeneration)
1. For every integer $r \ge 0$, the locus $\mathcal{Q}_{\le r} := \{Q : \rho^{\mathrm{quad}}(Q) \le r\}$ is Zariski closed over every algebraically closed field $\mathbb{K}$.
2. For every $d$-dimensional linear subspace $K \subseteq \mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$, there exists a $d$-dimensional **coordinate subspace** $K_0 \subseteq \mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$ with $\rho^{\mathrm{quad}}_{K_0} \le \rho^{\mathrm{quad}}_K$.

**Proof.**
1. $\rho^{\mathrm{quad}}(Q) \le r$ holds iff there exists $L \in \mathrm{Gr}(12 - r, 12)$ with $Q|_L \equiv 0$ and $B_Q(L, \mathbb{K}^{12}) = 0$. The incidence variety $\mathcal{I}_r = \{(Q, L) : Q|_L \equiv 0,\; B_Q(L, \mathbb{K}^{12}) = 0\}$ is closed, and because $\mathrm{Gr}(12 - r, 12)$ is projective (proper over $\mathbb{K}$), $\mathcal{Q}_{\le r} = \pi_1(\mathcal{I}_r)$ is Zariski closed.
2. The row-and-column torus $T = (\mathbb{K}^*)^8$ acts by $(r, c) \cdot x_{ij} = r_i c_j x_{ij}$, scaling $\mathrm{HC}_4$ by $\prod_i r_i c_i \neq 0$, hence stabilizing $\mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$ and preserving $\rho^{\mathrm{quad}}(Q_z)$. The $1$-parameter subgroup $\lambda(t)$ with $r_i(t) = t^i, c_j(t) = t^{4j}$ ($0 \le i, j \le 3$) assigns the $12$ variables $x_{ij}$ ($i \neq j$) the **pairwise distinct** weights $\{1, 2, 3, 4, 6, 7, 8, 9, 11, 12, 13, 14\}$. Taking the flat limit $K_0 := \lim_{t \to 0} \lambda(t) \cdot K \in \mathrm{Gr}(d, 12)$ produces a $\lambda(\mathbb{K}^*)$-invariant (hence coordinate!) subspace $K_0 \subseteq \mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$ of dimension $d$. By (1), $\rho^{\mathrm{quad}}_{K_0} \le \rho^{\mathrm{quad}}_K$. $\blacksquare$

#### Completion of Proof of Theorem 1.1(1)–(3)
By Lemmas 3.2, 3.4, and 3.5:
$$\mathrm{dc}_{\mathbb{K}}(\mathrm{HC}_4) \;\ge\; \min_{\substack{K_0 \subseteq \mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4) \\ K_0 \text{ coordinate}}} \left(13 - \dim(K_0) + \left\lceil \frac{\rho^{\mathrm{quad}}_{K_0}(\mathbb{K})}{2} \right\rceil\right).$$
Exactly $772$ of the $4{,}096$ coordinate subspaces lie in $\mathrm{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$. Our deterministic, zero-randomness certifier (`src/finding1_dc_hc4/ChimeraPhase11ExactProofCertifier.java`, `CERT 2`) evaluates exact fraction-free `BigInteger` Hessian ranks at deterministic prime points $z_v = p_v$ over $\mathbb{Q}/\mathbb{C}$ and exact $\mathbb{F}_{2^{16}}$ Hessian ranks plus radical checks (2) over $\overline{\mathbb{F}}_2$, certifying the identical distribution across all $772$ kernels:
$$\{10: 100,\quad 11: 420,\quad 12: 240,\quad 13: 12\} \qquad \text{over BOTH } \mathbb{C} \text{ and } \overline{\mathbb{F}}_2.$$

**Explicit Pure-$\mathbb{F}_2$ Check on the $4$ Critical Star Kernels:** Over $\overline{\mathbb{F}}_2$, $768$ kernels already yield $\ge 10$ via $\mathrm{rank}_{\mathbb{F}_2}(H_z)$ alone. The remaining $4$ kernels are the vertex-star $6$-planes (Orbit `#7`), e.g., $K_0 = \mathrm{span}\{x_{01}, x_{02}, x_{03}, x_{10}, x_{20}, x_{30}\}$. At $z = \mathbf{1}_{K_0} = (1, 1, 1, 1, 1, 1)$, the quadratic form on the $6$ complementary variables splits into two disjoint $3$-cycles:
$$Q_{\mathbf{1}}(y) \;=\; (y_{12}y_{23} + y_{23}y_{31} + y_{31}y_{12}) + (y_{13}y_{32} + y_{32}y_{21} + y_{21}y_{13}). \tag{4}$$
Each $3 \times 3$ Hessian block is $J_3 - I_3$, which over $\mathbb{F}_2$ has rank $2$ and kernel spanned by $(1, 1, 1)^T$, giving $\mathrm{rank}_{\mathbb{F}_2}(H_{\mathbf{1}}) = 4$. Evaluating $Q_{\mathbf{1}}$ on the kernel vector $v = e_{12} + e_{23} + e_{31} \in \ker_{\mathbb{F}_2}(H_{\mathbf{1}})$ gives $Q_{\mathbf{1}}(v) = 1 + 1 + 1 \equiv 1 \pmod 2 \neq 0$. By (2), $\rho^{\mathrm{quad}}_{\overline{\mathbb{F}}_2}(Q_{\mathbf{1}}) = 4 + 1 = 5$, forcing $m \ge 13 - 6 + \lceil 5/2 \rceil = 10$. Combined with Proposition 2.2, $\mathrm{dc}_{\mathbb{C}}(\mathrm{HC}_4) = \mathrm{dc}_{\mathbb{F}_2}(\mathrm{HC}_4) = 10$. $\blacksquare$

---

## 4. Complete Dim-$6$ Real Obstruction (Proof of Theorem 1.1(4))

Under $\mathrm{Aut}(\mathrm{HC}_4) = S_4 \times \mathbb{Z}_2$ (order $48$), the $100$ tight $m = 10$ coordinate kernels collapse into $7$ symmetry orbits (`CERT 3`):

| Orbit | Size | $\dim(K_0)$ | $\rho_{\mathbb{C}}$ | $\rho^{\mathrm{quad}}_{\mathbb{F}_2}$ | Representative $K_0$ | Real $10 \times 10$ Status |
| :-: | :-: | :-: | :-: | :-: | :--- | :--- |
| `#1` | $8$ | $3$ | $0$ | $0$ | $\{x_{01}, x_{02}, x_{03}\}$ | Open ($\dim \le 5$) |
| `#2` | $24$ | $4$ | $2$ | $2$ | $\{x_{01}, x_{02}, x_{10}, x_{12}\}$ | Obstructed ($\gcd = 1$, even over $\mathbb{C}$) |
| `#3` | $24$ | $5$ | $4$ | $4$ | $\{x_{01}, x_{02}, x_{03}, x_{12}, x_{13}\}$ | Numerically obstructed (`1.09e-2`) |
| **`#4`** | **$12$** | **$6$** | **$6$** | **$6$** | $\{x_{01}, x_{02}, x_{03}, x_{10}, x_{12}, x_{13}\}$ | **PROVEN IMPOSSIBLE (Thm. 4.2)** |
| `#5` | $24$ | $5$ | $4$ | $4$ | $\{x_{01}, x_{02}, x_{03}, x_{10}, x_{20}\}$ | Numerically obstructed (`2.85e-2`) |
| **`#6`** | **$4$** | **$6$** | **$6$** | **$6$** | $\{x_{01}, x_{02}, x_{10}, x_{12}, x_{20}, x_{21}\}$ | **PROVEN IMPOSSIBLE (Thm. 4.2)** |
| **`#7`** | **$4$** | **$6$** | **$6$** | **$5$** | $\{x_{01}, x_{02}, x_{03}, x_{10}, x_{20}, x_{30}\}$ | **PROVEN IMPOSSIBLE (Lem. 4.1)** |

### Lemma 4.1 (Real Sylvester-Endpoint Theorem — Kills Orbit `#7`)
For any real $m \times m$ corank-$1$ normal-form lift of $\mathrm{HC}_4$ with real endpoint kernel $K$ of dimension $d$, every $z \in K$ satisfies $m \ge 13 - d + \max(n_+(H_z), n_-(H_z))$, where $(n_+, n_-)$ is the real Sylvester inertia of $H_z$.

**Proof.** Over $\mathbb{R}$, $\widetilde{Q}(\beta, \gamma) = \beta^T \gamma$ on $\mathbb{R}^h \oplus \mathbb{R}^h$ has neutral signature $(h, h)$, so $\overline{Q}$ on $U^\perp / U \cong \mathbb{R}^{2(h - a)}$ has exact signature $(h - a, h - a)$. Since $Q_z = \overline{Q} \circ \psi_z$ is a real linear pullback, Sylvester's Law of Inertia forces $\max(n_+(H_z), n_-(H_z)) \le h - a = m - 13 + d$. On Orbit `#7` at $z = \mathbf{1}_{K_0}$, each $J_3 - I_3$ block of (4) has real eigenvalues $\{-1, -1, +2\}$, so $H_{\mathbf{1}}$ has exact inertia $(2+, 4-)$, forcing $m \ge 13 - 6 + 4 = 11$. $\blacksquare$

### Theorem 4.2 (Spinor Factorization Obstruction — Kills Orbits `#6` and `#4`)
Let $Q(z) \in \mathbb{R}[z_1, \dots, z_6]_2^{3 \times 3}$ have $\det(Q(z)) \not\equiv 0$, and let $J_3 = \begin{pmatrix} 0 & I_3 \\ I_3 & 0 \end{pmatrix}$. If there exists $\Psi(z) \in \mathbb{R}[z]_1^{6 \times 6}$ satisfying
$$\Psi(z)^T J_3 \Psi(z) \;=\; \begin{pmatrix} 0 & Q(z) \\ Q(z)^T & 0 \end{pmatrix}, \tag{5}$$
then $\det(Q(z))$ factors in $\mathbb{R}[z]$ as
$$\det(Q(z)) \;=\; h_1(z)\, h_2(z)\, \big(\sigma_1(z) \cdot \sigma_2(z)\big)^2, \tag{6}$$
where $h_1, h_2 \in \mathbb{R}[z]$ are homogeneous with $\deg(h_1), \deg(h_2) \in \{1, 3\}$ and $\sigma_1, \sigma_2 \in \mathbb{R}[z]^4$.

**Proof.** Pick $z_0 \in \mathbb{R}^6$ with $\det(Q(z_0)) \neq 0$, write $\Psi = [\Psi_1 \mid \Psi_2]$, and set $M_0 := [\Psi_1(z_0) \mid \Psi_2(z_0) Q(z_0)^{-1}] \in \mathbb{R}^{6 \times 6}$. By (5), $M_0^T J_3 M_0 = J_3$, so $g_0 := M_0^{-1} \in O(3, 3; \mathbb{R})$. Replacing $\Psi$ by $g_0 \Psi = \begin{pmatrix} P & R \\ S & T \end{pmatrix}$ preserves (5) and gives $g_0 \Psi(z_0) = \mathrm{diag}(I_3, Q(z_0))$, explicitly certifying $\det P(z) \not\equiv 0$ and $\det T(z) \not\equiv 0$ simultaneously.

From the $(1, 1)$-block of (5), $P^T S + S^T P = 0$, so $K_1 := S P^{-1} \in \mathbb{R}(z)^{3 \times 3}$ is skew-symmetric with axial vector $u = (u_1, u_2, u_3)^T \in \mathbb{R}(z)^3$ ($K_1 x = u \times x$). By Cramer's rule, $\tilde{\sigma}_1 := \det(P) \cdot (1, u_1, u_2, u_3) \in \mathbb{R}[z]^4$ consists of cubic $3 \times 3$ minors of $\binom{P}{S}$, and Jacobi's minor theorem gives $\det(P) u_p u_q \in \mathbb{R}[z]$ for all $p, q$. Factoring $\tilde{\sigma}_1 = g_1 \sigma_1$ with $g_1 = \gcd(\tilde{\sigma}_1)$ and primitive $\sigma_1 \in \mathbb{R}[z]^4$ gives $\det(P) = g_1 \sigma_{1,0}$ and $\sigma_{1,0} \mid g_1 \sigma_{1,p} \sigma_{1,q}$ for all $p, q$; by primitivity, $\sigma_{1,0} \mid g_1$, so $\det(P) = h_1 \sigma_{1,0}^2$ with $\deg(h_1) + 2\deg(\sigma_{1,0}) = 3 \implies \deg(h_1) \in \{1, 3\}$. Symmetrically, $K_2 := R T^{-1}$ has axial vector $v$ and primitive spinor $\sigma_2$ with $\det(T) = h_2 \sigma_{2,0}^2$ and $\deg(h_2) \in \{1, 3\}$.

From the $(1, 2)$-block of (5), $Q = P^T (I_3 - K_1 K_2) T$. Since $(I_3 - K_1 K_2)x = (1 + u \cdot v)x - (u \cdot x)v$, the matrix determinant lemma gives $\det(I_3 - K_1 K_2) = (1 + u \cdot v)^2$. Multiplying $\det(P)\det(T)(1 + u \cdot v)^2$ yields (6). $\blacksquare$

### Proof of Theorem 1.1(4)
Let $K \subseteq \mathrm{Sing}_{\mathbb{R}}(\mathrm{HC}_4)$ be any $6$-dimensional real endpoint kernel. By Lemma 3.1, $\mathrm{Sing}_{\mathbb{R}}(\mathrm{HC}_4) = \bigsqcup_S (\mathrm{Sing}_{\mathbb{R}}(\mathrm{HC}_4) \cap T_S)$ excludes both $S = E(K_4)$ and the $8$ star-complement strata with $|S| = 9$ (all $9$ fail real mod-$2$ sign consistency). Hence $K$ lies in the finite union of Zariski closures of the remaining real strata, whose only $6$-dimensional components are the $20$ coordinate $6$-planes and the $12$ irreducible cubic hypersurfaces $\{F = 0\} \subset \mathbb{C}^7$ ($F \cong \mathrm{HC}_3$). By irreducibility of $K$ (its complexification $K_{\mathbb{C}}$ is Zariski-irreducible and $K$ is Zariski-dense in $K_{\mathbb{C}}$), $K_{\mathbb{C}}$ must lie in a single component; by Hilbert's Nullstellensatz, no linear hyperplane $\{\ell = 0\} \subset \mathbb{C}^7$ lies in $\{F = 0\}$ since $F$ is irreducible of degree $3$. Thus $K$ is one of the $20$ coordinate $6$-planes:
- **Orbit `#7` ($4$ planes):** Ruled out by Lemma 4.1.
- **Orbit `#6` ($4$ planes):** For the table representative $K_0 = \{x_{01}, x_{02}, x_{10}, x_{12}, x_{20}, x_{21}\}$, pairing rows $(x_{03}, x_{13}, x_{23})$ against columns $(x_{30}, x_{31}, x_{32})$ gives $\det(Q_6(z)) = (x_{01}x_{12}x_{20})^2 + (x_{02}x_{21}x_{10})^2$. Over $\mathbb{C}$ this factors into the two conjugate coprime-monomial cubics $x_{01}x_{12}x_{20} \pm i x_{02}x_{21}x_{10}$ (each irreducible over $\mathbb{C}$ and non-real), so $\det(Q_6(z))$ is irreducible of degree $6$ in $\mathbb{R}[z]$, contradicting (6) since $\deg(h_1), \deg(h_2) \in \{1, 3\}$.
- **Orbit `#4` ($12$ planes):** For $K_0 = \{x_{01}, x_{02}, x_{03}, x_{10}, x_{12}, x_{13}\}$, pairing rows $(x_{20}, x_{21}, x_{23})$ against columns $(x_{30}, x_{31}, x_{32})$ gives $\det(Q_4(z)) = x_{01}x_{10}\big((x_{03}x_{12})^2 + (x_{02}x_{13})^2\big)$, which is square-free in $\mathbb{R}[z]$, forcing $\deg(\sigma_1 \cdot \sigma_2) = 0$ and $\deg(h_1) = \deg(h_2) = 3$; yet $(x_{03}x_{12})^2 + (x_{02}x_{13})^2$ is irreducible of degree $4$ in $\mathbb{R}[z]$ (its two complex factors $x_{03}x_{12} \pm i x_{02}x_{13}$ are irreducible over $\mathbb{C}$ and non-real) and cannot divide a cubic factor. $\blacksquare$

---

## 5. Reproducible Zero-Randomness Verification

All finite audits in Lemma 3.1, Lemma 3.5, and Proposition 2.2 are verified deterministically in [`src/finding1_dc_hc4/ChimeraPhase11ExactProofCertifier.java`](../src/finding1_dc_hc4/ChimeraPhase11ExactProofCertifier.java) (available at [https://github.com/CH-Abhinav/Chimera](https://github.com/CH-Abhinav/Chimera)):

```bash
javac -d build src/finding1_dc_hc4/ChimeraPhase11ExactProofCertifier.java
java -cp build ChimeraPhase11ExactProofCertifier
```

- **CERT 1:** Exact fraction-free Bareiss `BigInteger` ranks across all `4,096 / 4,096` strata $\implies$ `805` combinatorially feasible strata, $\dim_{\overline{\mathbb{F}}_2} \mathrm{Sing}(\mathrm{HC}_4) = 7$, and real mod-$2$ sign check yielding $\dim_{\mathbb{R}} \mathrm{Sing}(\mathrm{HC}_4) = 6$ (paired with the explicit three-ratio contradiction on $E(K_4)$ proving $\dim_{\mathbb{C}} \mathrm{Sing}(\mathrm{HC}_4) = 6$).
- **CERT 2:** Deterministic exact certification of all `772 / 772` coordinate subspaces in $\mathrm{Sing}(\mathrm{HC}_4)$ over $\mathbb{Q}/\mathbb{C}$ (`BigInteger`) and $\mathbb{F}_{2^{16}}$ + pure-$\mathbb{F}_2$ verification of (4) at $z = \mathbf{1}$.
- **CERT 3:** Exact $\mathrm{Aut}(\mathrm{HC}_4) = S_4 \times \mathbb{Z}_2$ orbit classification of all $100$ tight $m = 10$ kernels into $7$ orbits.
- **CERT 4:** Exhaustive `0 / 4,096` error verification of $\det(M_{10}(X)) = \mathrm{HC}_4(X)$ over $\mathbb{F}_2$, plus deterministic checks of $M_{10}$ over $\mathbb{F}_{10^9+9}$ ($p \equiv 1 \pmod 4$) and $M_{11}$ over $\mathbb{F}_{10^9+7}$ ($p \equiv 3 \pmod 4$, where $-1$ is a non-square). Total runtime: `0.08 s`.

---

## 6. Verified References

1. J. Alper, T. Bogart, and M. Velasco, *A lower bound for the determinantal complexity of a hypersurface*, Foundations of Computational Mathematics **17**(3) (2017), 829–836 (`arXiv:1505.02205`). *(Proves $\mathrm{dc}_{\mathbb{C}}(\mathrm{perm}_3) = 7$.)*
2. J.-Y. Cai, X. Chen, and D. Li, *Quadratic lower bound for permanent vs. determinant in any characteristic*, Computational Complexity **19**(1) (2010), 37–56.
3. B. Grenet, *An upper bound for the permanent versus determinant problem*, Manuscript, 2011.
4. T. Mignon and N. Ressayre, *A quadratic bound for the determinant and permanent problem*, International Mathematics Research Notices **2004**(79) (2004), 4241–4253.
5. K. Sheshadri, *The determinantal complexity of the $4 \times 4$ permanent is $15$*, `arXiv:2611.06658` (v1 Nov 2026; v3 Dec 2026).
6. L. G. Valiant, *Completeness classes in algebra*, Proc. 11th ACM STOC (1979), 249–261.
