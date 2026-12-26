# Project Chimera — Mathematical Monograph, Volume I
## Algebraic Complexity Theorems, Explicit Constructions, and Complete Proofs

This volume presents the algebraic-complexity theorems proved and computationally certified in Project Chimera, together with self-contained proofs and links to the corresponding verification programs in `src/`.

> **Scope & Status Note.** Some results cite late-2026 preprints referenced during the research notes (see individual chapters). Independent formal verification scripts are provided in [`src/finding1_dc_hc4/`](../src/finding1_dc_hc4/), [`src/finding2_char2_crossing/`](../src/finding2_char2_crossing/), and [`src/finding4_royle18_and_lb/`](../src/finding4_royle18_and_lb/).

---

# Chapter 1. Exact Determinantal Complexity of the $4$-Vertex Hamiltonian Cycle Polynomial ($\mathrm{HC}_4$)

## 1.1 Definitions and Statement of the Main Theorem

For $n \ge 3$, let $X = (x_{ij})_{0 \le i \neq j \le n-1}$ be $N = n(n - 1)$ commuting indeterminates representing the directed off-diagonal edges of the complete digraph $K_n$. The **Directed Hamiltonian Cycle polynomial** is the homogeneous multilinear degree-$n$ polynomial:
$$\mathrm{HC}_n(X) \;=\; \sum_{\substack{\sigma \in S_n \\ \sigma \text{ is an } n\text{-cycle}}} \prod_{i=0}^{n-1} x_{i, \sigma(i)}.$$
For $n = 4$, $N = 12$, and $\mathrm{HC}_4(X)$ is the sum of the $3! = 6$ directed $4$-cycles:
$$\mathrm{HC}_4(X) \;=\; x_{01}(x_{12}x_{23}x_{30} + x_{13}x_{32}x_{20}) + x_{02}(x_{21}x_{13}x_{30} + x_{23}x_{31}x_{10}) + x_{03}(x_{31}x_{12}x_{20} + x_{32}x_{21}x_{10}).$$

**Definition 1.1 (Determinantal Complexity).** Over any commutative ring $R$ (or field $\mathbb{F}$), the *determinantal complexity* $\mathrm{dc}_R(f)$ of a polynomial $f \in R[x_1, \dots, x_N]$ is the smallest integer $m \ge 1$ for which there exists an $m \times m$ matrix $M(X) = M_0 + \sum_{e=1}^{N} x_e M_e$ with $M_0, M_1, \dots, M_N \in R^{m \times m}$ such that:
$$\det\!\big(M(X)\big) \;=\; f(X) \quad \text{identically in } R[x_1, \dots, x_N].$$

Held–Karp's canonical dynamic programming / Algebraic Branching Program (ABP) for $\mathrm{HC}_4$ has layer widths $(1, 3, 6, 3, 1)$, yielding a standard Grenet determinantal representation of size $1 + 3 + 6 + 3 = \mathbf{13}$. Meanwhile, Mignon–Ressayre's (2004) quadratic Hessian lower bound gives $\mathrm{dc}_{\mathbb{C}}(\mathrm{HC}_4) \ge 12 / 2 = \mathbf{6}$.

**Theorem 1.2 (Exact Determinantal Complexity of $\mathrm{HC}_4$).**
1. Over $\mathbb{C}$ and over every field $\mathbb{F}$ with $\operatorname{char}(\mathbb{F}) \neq 2$ and $\sqrt{-1} \in \mathbb{F}$ (including $\mathbb{F}_p$ for all primes $p \equiv 1 \pmod 4$):
   $$\mathrm{dc}_{\mathbb{F}}(\mathrm{HC}_4) \;=\; 10.$$
2. Over characteristic $2$ ($\mathbb{F}_2$ and $\overline{\mathbb{F}_2}$):
   $$\mathrm{dc}_{\mathbb{F}_2}(\mathrm{HC}_4) \;=\; \mathrm{dc}_{\overline{\mathbb{F}_2}}(\mathrm{HC}_4) \;=\; 10.$$
3. Over $\mathbb{Z}$, $\mathbb{Q}$, $\mathbb{R}$, and every commutative ring $R$ with $1$:
   $$10 \;\le\; \mathrm{dc}_{\mathbb{R}}(\mathrm{HC}_4) \;\le\; \mathrm{dc}_{\mathbb{Z}}(\mathrm{HC}_4) \;\le\; 11.$$
4. **Partial Real Separation (No Dimension-6 Real $10 \times 10$ Lift):** No $10 \times 10$ affine-linear matrix over $\mathbb{R}$ computing $\mathrm{HC}_4$ can have an endpoint kernel $K = \ker(b, c)$ of dimension $6$.

**Remark (Contrast with $\operatorname{perm}_4$).** K. Sheshadri (`arXiv:2611.06658`, November 2026) proved $\mathrm{dc}_{\mathbb{C}}(\operatorname{perm}_4) = 15$, matching Grenet's canonical $(2^4 - 1)$ ABP, whereas in characteristic $2$, $\operatorname{perm}_4 = \det_4$ collapses to $\mathrm{dc}_{\mathbb{F}_2}(\operatorname{perm}_4) = 4$. Theorem 1.2 establishes the opposite behavior for $\mathrm{HC}_4$: Held–Karp's canonical $13 \times 13$ ABP is *not* optimal (it can be reduced by $3$ dimensions via commutative cancellation), yet $\mathrm{HC}_4$ does not collapse in characteristic $2$, remaining fixed at $10$.

---

## 1.2 Proof of the Upper Bounds: Explicit $10 \times 10$ and $11 \times 11$ Matrices

Factor the edges incident to vertex $0$ out of $\mathrm{HC}_4(X)$:
$$\mathrm{HC}_4(X) \;=\; u(X)^T Q_3(X) v(X),$$
where $u(X)^T = (x_{01}, x_{02}, x_{03})$, $v(X) = (x_{10}, x_{20}, x_{30})^T$, and the $3 \times 3$ quadratic path matrix on $\{1, 2, 3\}$ is:
$$Q_3(X) \;=\; \begin{pmatrix} 0 & x_{13} x_{32} & x_{12} x_{23} \\ x_{23} x_{31} & 0 & x_{21} x_{13} \\ x_{32} x_{21} & x_{31} x_{12} & 0 \end{pmatrix}.$$

**Lemma 1.3 (Grenet Determinant Identity for $4$-Layer ABPs).** For any linear matrices $u^T \in R[X]^{1 \times w_1}$, $A \in R[X]^{w_1 \times w_2}$, $B \in R[X]^{w_2 \times w_3}$, $v \in R[X]^{w_3 \times 1}$, let $K = w_1 + w_2 + w_3$ and define the $(K + 1) \times (K + 1)$ affine-linear matrix:
$$M(X) \;=\; \begin{pmatrix} u^T & 0 & 0 & 0 \\ -I_{w_1} & A & 0 & 0 \\ 0 & -I_{w_2} & B & 0 \\ 0 & 0 & -I_{w_3} & v \end{pmatrix}.$$
Then $\det(M(X)) = u(X)^T A(X) B(X) v(X)$ identically over every commutative ring $R$.

*Proof.* Perform unit-determinant block row operations from bottom to top:
1. Add $B \cdot (\text{Block Row } 3)$ to Block Row $2$, replacing $(0, -I_{w_2}, B, 0)$ with $(0, -I_{w_2}, 0, B v)$.
2. Add $A \cdot (\text{new Block Row } 2)$ to Block Row $1$, replacing $(-I_{w_1}, A, 0, 0)$ with $(-I_{w_1}, 0, 0, A B v)$.
3. Add $u^T \cdot (\text{new Block Row } 1)$ to Row $0$, replacing $(u^T, 0, 0, 0)$ with $(0, 0, 0, u^T A B v)$.

The resulting matrix is:
$$M'(X) \;=\; \begin{pmatrix} 0 & 0 & 0 & u^T A B v \\ -I_{w_1} & 0 & 0 & A B v \\ 0 & -I_{w_2} & 0 & B v \\ 0 & 0 & -I_{w_3} & v \end{pmatrix}.$$
Expanding $\det(M'(X))$ along Row $0$ picks up the single entry $u^T A B v$ at position $(0, K)$ with cofactor sign $(-1)^{0 + K} = (-1)^K$, multiplying $\det(-I_K) = (-1)^K$. Since $(-1)^K (-1)^K = +1$, we obtain $\det(M(X)) = u^T A B v$. $\square$

### Construction 1: Exact $10 \times 10$ Lift $M_{10}(X)$ Over $\mathbb{C}$, $\mathbb{F}_p$ ($p \equiv 1 \pmod 4$), and $\mathbb{F}_2$

Let $i \in \mathbb{F}$ satisfy $i^2 = -1$ (over $\mathbb{F}_2$, set $i = 1$, since $1^2 = 1 \equiv -1 \pmod 2$). Define the $3 \times 3$ linear matrices:
$$A_3(X) \;=\; \begin{pmatrix} x_{32} & 0 & -i x_{23} \\ -i x_{31} & x_{13} & 0 \\ 0 & -i x_{12} & x_{21} \end{pmatrix}, \qquad B_3(X) \;=\; \begin{pmatrix} i x_{23} & x_{13} & 0 \\ 0 & i x_{31} & x_{21} \\ x_{32} & 0 & i x_{12} \end{pmatrix}.$$
Direct entry-by-entry multiplication (using commutativity of $x_{uv}$ and $(-i)(i) = -i^2 = +1$) gives:
* $(A_3 B_3)_{1,1} = i x_{32} x_{23} - i x_{23} x_{32} = 0$,
* $(A_3 B_3)_{1,2} = x_{32} x_{13} = x_{13} x_{32}$,
* $(A_3 B_3)_{1,3} = (-i)(i) x_{23} x_{12} = x_{12} x_{23}$,
* $(A_3 B_3)_{2,1} = (-i)(i) x_{31} x_{23} = x_{23} x_{31}$,
* $(A_3 B_3)_{2,2} = -i x_{31} x_{13} + i x_{13} x_{31} = 0$,
* $(A_3 B_3)_{2,3} = x_{13} x_{21} = x_{21} x_{13}$,
* $(A_3 B_3)_{3,1} = x_{21} x_{32} = x_{32} x_{21}$,
* $(A_3 B_3)_{3,2} = (-i)(i) x_{12} x_{31} = x_{31} x_{12}$,
* $(A_3 B_3)_{3,3} = -i x_{12} x_{21} + i x_{21} x_{12} = 0$.

Hence $A_3(X) B_3(X) \equiv Q_3(X)$ identically. Applying Lemma 1.3 with $(w_1, w_2, w_3) = (3, 3, 3)$ yields an explicit **$10 \times 10$** affine-linear matrix $M_{10}(X)$ with $\det(M_{10}(X)) = \mathrm{HC}_4(X)$, proving $\mathrm{dc}_{\mathbb{C}}(\mathrm{HC}_4) \le 10$ and $\mathrm{dc}_{\mathbb{F}_2}(\mathrm{HC}_4) \le 10$.

### Construction 2: Exact $11 \times 11$ Integer Lift $M_{11}(X)$ Over $\mathbb{Z}$ (and Every Commutative Ring $R$)

Notice why $Q_3 = A_3 B_3$ fails over $\mathbb{R}$: $\det(Q_3(X)) = (x_{21} x_{13} x_{32})^2 + (x_{12} x_{31} x_{23})^2$ is a sum of two coprime squares, which is **irreducible in $\mathbb{R}[X]$**, so no $3 \times 3$ real factorization exists. Increasing the inner width from $3$ to $4$ eliminates $i$ completely over $\mathbb{Z}$:
$$A_{3 \times 4}(X) \;=\; \begin{pmatrix} x_{32} & 0 & -x_{23} & 0 \\ x_{31} & x_{13} & 0 & 0 \\ 0 & x_{12} & x_{21} & 2 x_{12} \end{pmatrix}, \qquad B_{4 \times 3}(X) \;=\; \begin{pmatrix} x_{23} & x_{13} & 0 \\ 0 & -x_{31} & x_{21} \\ x_{32} & 0 & -x_{12} \\ 0 & x_{31} & 0 \end{pmatrix}.$$
Direct entry-by-entry multiplication over $\mathbb{Z}[X]$ gives:
* $(A B)_{1,1} = x_{32} x_{23} - x_{23} x_{32} = 0$, $\quad (A B)_{1,2} = x_{32} x_{13}$, $\quad (A B)_{1,3} = (-x_{23})(-x_{12}) = x_{12} x_{23}$,
* $(A B)_{2,1} = x_{31} x_{23}$, $\quad (A B)_{2,2} = x_{31} x_{13} - x_{13} x_{31} = 0$, $\quad (A B)_{2,3} = x_{13} x_{21}$,
* $(A B)_{3,1} = x_{21} x_{32}$, $\quad (A B)_{3,2} = -x_{12} x_{31} + 2 x_{12} x_{31} = x_{31} x_{12}$, $\quad (A B)_{3,3} = x_{12} x_{21} - x_{21} x_{12} = 0$.

Thus $A_{3 \times 4}(X) B_{4 \times 3}(X) \equiv Q_3(X)$ over $\mathbb{Z}[X]$. Applying Lemma 1.3 with $(w_1, w_2, w_3) = (3, 4, 3)$ yields an explicit **$11 \times 11$ integer matrix $M_{11}(X)$** with $\det(M_{11}(X)) = \mathrm{HC}_4(X)$, proving $\mathrm{dc}_{\mathbb{Z}}(\mathrm{HC}_4) \le 11$. $\square$

---

## 1.3 Proof of the Exact Lower Bounds ($\mathrm{dc}_{\mathbb{C}}(\mathrm{HC}_4) \ge 10$ and $\mathrm{dc}_{\mathbb{F}_2}(\mathrm{HC}_4) \ge 10$)

Let $\mathbb{K} = \overline{\mathbb{F}}$ be an algebraically closed field of arbitrary characteristic (either $\operatorname{char}(\mathbb{K}) \neq 2$ or $\operatorname{char}(\mathbb{K}) = 2$).

### Step 1: Dimension of $\operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$ and the Corank-1 Lemma

Let $\operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4) = \{x \in \mathbb{K}^{12} : \frac{\partial \mathrm{HC}_4}{\partial x_{uv}}(x) = 0 \; \forall u \neq v\}$.

**Lemma 1.4 (Exact Dimension of $\operatorname{Sing}(\mathrm{HC}_4)$).**
$$\dim_{\mathbb{C}} \operatorname{Sing}_{\mathbb{C}}(\mathrm{HC}_4) \;=\; 6 \;<\; 8, \qquad \dim_{\overline{\mathbb{F}_2}} \operatorname{Sing}_{\overline{\mathbb{F}_2}}(\mathrm{HC}_4) \;=\; 7 \;<\; 8.$$

*Proof.* Partition $\mathbb{K}^{12}$ into the $2^{12} = 4,096$ disjoint torus strata $T_S = \{x \in \mathbb{K}^{12} : x_e \neq 0 \iff e \in S\}$ for $S \subseteq E(K_4)$. Every partial derivative of $\mathrm{HC}_4$ is a **two-monomial binomial**: for any directed edge $(u, v)$ with remaining vertices $\{a, b\} = \{0, 1, 2, 3\} \setminus \{u, v\}$,
$$\frac{\partial \mathrm{HC}_4}{\partial x_{uv}} \;=\; x_{va} x_{ab} x_{bu} + x_{vb} x_{ba} x_{au}.$$
Restricting $\operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$ to any fixed stratum $T_S$:
1. If for any $e \in E(K_4)$ **exactly one** of the two monomials of $\partial \mathrm{HC}_4 / \partial x_e$ is supported inside $S$, then that derivative reduces to a single non-vanishing Laurent monomial on $T_S$, so $\operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4) \cap T_S = \emptyset$.
2. Otherwise, every surviving derivative has **both** monomials supported in $S$, producing a multiplicative binomial system on $(\mathbb{K}^*)^{|S|}$:
   $$\prod_{v \in S} x_v^{V_{r, v}} \;=\; -1 \qquad (r = 1, \dots, q),$$
   where each row of the integer exponent matrix $V_S \in \{-1, 0, 1\}^{q \times |S|}$ is the difference of the indicator vectors of the two surviving cubic monomials.
3. Since every nonzero entry of $V_S$ comes from disjoint edge triples of $K_4$, a multiplicative homomorphism $\varphi_V: (\mathbb{K}^*)^{|S|} \to (\mathbb{K}^*)^q$ with exponent matrix $V_S$ has kernel dimension $\dim \ker(\varphi_V) = |S| - \operatorname{rank}_{\mathbb{Q}}(V_S)$ (valid over both $\mathbb{C}$ and $\overline{\mathbb{F}_2}$, since the dimension of an algebraic torus kernel depends solely on the $\mathbb{Z}$-lattice rank $\operatorname{rank}_{\mathbb{Q}}(V_S)$).
4. Over $\mathbb{C}$, the coset $\varphi_V^{-1}((-1, \dots, -1))$ is empty whenever $V_S z \equiv \mathbf{1} \pmod 2$ has no solution over $\mathbb{F}_2$ (whereas in characteristic $2$, $-1 = +1$, so the identity $\mathbf{1} \in (\overline{\mathbb{F}_2}^*)^{|S|}$ always solves the system).

Exhaustive fraction-free Bareiss `BigInteger` evaluation across all $4,096$ strata ([`ChimeraPhase11ExactProofCertifier.java`](../src/finding1_dc_hc4/ChimeraPhase11ExactProofCertifier.java), `CERT 1`, deterministic) establishes that:
* $805$ strata are non-empty;
* Exactly $1$ stratum (the full torus $S = E(K_4)$, $|S| = 12$, $\operatorname{rank}_{\mathbb{Q}}(V_S) = 5$, sign-inconsistent over $\mathbb{C}$ because $\mathbf{1}$ is inconsistent mod $2$, but consistent over $\overline{\mathbb{F}_2}$) achieves dimension $12 - 5 = 7$;
* Over $\mathbb{C}$, the maximum dimension across all $4,096$ strata is $6$ (realized by $20$ coordinate $6$-planes and $12$ irreducible cubic hypersurfaces inside $7$-variable coordinate subspaces).

Since $\operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4) = \bigsqcup_{S} (\operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4) \cap T_S)$ is a finite union of locally closed strata, $\dim_{\mathbb{C}} \operatorname{Sing} = 6 < 8$ and $\dim_{\overline{\mathbb{F}_2}} \operatorname{Sing} = 7 < 8$. $\square$

**Lemma 1.5 (Unconditional Corank-1 at the Origin).** Let $A(X) = A_0 + \sum_{e=1}^{12} x_e A_e \in \mathbb{K}[X]^{m \times m}$ satisfy $\det(A(X)) = \mathrm{HC}_4(X)$. Then $\operatorname{rank}(A_0) = m - 1$.

*Proof.* Since $\mathrm{HC}_4(0) = 0$, $\operatorname{rank}(A_0) \le m - 1$. Suppose for contradiction that $\operatorname{rank}(A_0) \le m - 2$. Let $\Delta_{m-2} = \{M \in \mathbb{K}^{m \times m} : \operatorname{rank}(M) \le m - 2\}$. Over every field $\mathbb{K}$, $\Delta_{m-2}$ is an irreducible determinantal variety of codimension $(m - (m - 2))^2 = 4$. At every $x \in A^{-1}(\Delta_{m-2})$, all $(m - 1) \times (m - 1)$ minors of $A(x)$ vanish, so $\nabla \det(A(x)) = 0$, giving $A^{-1}(\Delta_{m-2}) \subseteq \operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$. Because $0 \in A^{-1}(\Delta_{m-2}) \neq \emptyset$, the Affine Dimension Theorem forces:
$$\dim_{\mathbb{K}} \operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4) \;\ge\; \dim_{\mathbb{K}} A^{-1}(\Delta_{m-2}) \;\ge\; 12 - 4 \;=\; 8,$$
contradicting Lemma 1.4 over both $\mathbb{C}$ ($6 < 8$) and $\overline{\mathbb{F}_2}$ ($7 < 8$). Hence $\operatorname{rank}(A_0) = m - 1$. $\square$

### Step 2: Field-Universal Normal Form and the Quadratic-Form Descent Lemma

By Lemma 1.5, multiplying $A(X)$ on the left and right by invertible constant matrices $P, Q \in GL_m(\mathbb{K})$ puts $A(X)$ into **Corank-1 Normal Form** ($h = m - 1$):
$$A(X) \;=\; \begin{pmatrix} \ell(X) & -b(X) \\ c(X) & I_h - D(X) \end{pmatrix},$$
where $\ell(X) \in \mathbb{K}[X]_1$, $b(X) \in \mathbb{K}[X]_1^{1 \times h}$, $c(X) \in \mathbb{K}[X]_1^{h \times 1}$, and $D(X) \in \mathbb{K}[X]_1^{h \times h}$ are homogeneous linear forms. Over the formal power series ring $\mathbb{K}[[X]]$, the Schur complement identity gives:
$$\mathrm{HC}_4(X) \;=\; \det(A(X)) \;=\; \det(I_h - D(X)) \left(\ell(X) + \sum_{k=0}^{\infty} b(X) D(X)^k c(X)\right).$$
Comparing homogeneous parts of degrees $1, 2, 3, 4$ (using $\det(I_h - D(X)) = 1 + O(X)$) yields:
$$\ell(X) \equiv 0, \qquad b(X) c(X) \equiv 0, \qquad b(X) D(X) c(X) \equiv 0, \qquad b(X) D(X)^2 c(X) \equiv \mathrm{HC}_4(X). \tag{1.1}$$
*(More generally, for $\mathrm{HC}_n$ of degree $n \ge 4$ whenever $\operatorname{rank}(A_0) = m - 1$, one obtains $\ell \equiv 0$, $b D^k c \equiv 0$ for all $0 \le k \le n - 3$, and $b D^{n-2} c \equiv \mathrm{HC}_n(X)$.)*

Define the **endpoint map** $\Phi: \mathbb{K}^{12} \to W := \mathbb{K}^h \oplus \mathbb{K}^h$ by $\Phi(y) = (b(y)^T, c(y))$, with:
$$K \;=\; \ker(\Phi) \;=\; \{z \in \mathbb{K}^{12} : b(z) = 0 \text{ and } c(z) = 0\}, \qquad U \;=\; \operatorname{im}(\Phi) \subseteq W, \qquad a \;=\; \dim U \;=\; 12 - \dim K.$$
For every $z \in K$, expanding $\mathrm{HC}_4(z + y) = b(y) D(z + y)^2 c(y)$ shows $\mathrm{HC}_4(z + y)$ starts at degree $2$ in $y$, so:
1. $K \subseteq \operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$ (since both $\mathrm{HC}_4(z) = 0$ and $\nabla \mathrm{HC}_4(z) = 0$);
2. The degree-$2$ Taylor term of $\mathrm{HC}_4(z + y)$ in $y$ is the exact quadratic form:
   $$Q_z(y) \;=\; b(y) D(z)^2 c(y), \tag{1.2}$$
   whose polarization is the bilinear Hessian $H_z(y, y') = Q_z(y + y') - Q_z(y) - Q_z(y') = b(y) D(z)^2 c(y') + b(y') D(z)^2 c(y)$ (containing no factor of $1/2$, so this identity holds identically in characteristic $2$).

**Definition 1.6 (Quadratic Rank / Essential Dimension).** For any quadratic form $Q: \mathbb{K}^N \to \mathbb{K}$ with bilinear polarization $B_Q(y, y') = Q(y + y') - Q(y) - Q(y')$, define its **radical** $\operatorname{Rad}(Q) = \{v \in \ker(B_Q) : Q(v) = 0\}$ and its **quadratic rank**:
$$\rho^{\mathrm{quad}}(Q) \;:=\; N - \dim_{\mathbb{K}} \operatorname{Rad}(Q).$$
* When $\operatorname{char}(\mathbb{K}) \neq 2$, $2 Q(v) = B_Q(v, v) = 0$ for all $v \in \ker(B_Q)$, so $\operatorname{Rad}(Q) = \ker(B_Q)$ and $\rho^{\mathrm{quad}}(Q) = \operatorname{rank}(B_Q)$.
* When $\operatorname{char}(\mathbb{K}) = 2$, $Q|_{\ker(B_Q)}$ is a Frobenius-additive map ($Q(u + v) = Q(u) + Q(v)$ and $Q(\lambda v) = \lambda^2 Q(v)$), so its zero-set $\operatorname{Rad}(Q)$ has codimension $0$ or $1$ inside $\ker(B_Q)$ (since $\mathbb{K}$ is algebraically closed, $Q(v) = \lambda(v)^2$ for a linear functional $\lambda$ on $\ker(B_Q)$). Hence:
  $$\rho^{\mathrm{quad}}(Q) \;=\; \operatorname{rank}(B_Q) + \mathbf{1}\!\left[Q|_{\ker(B_Q)} \not\equiv 0\right]. \tag{1.3}$$

**Lemma 1.7 (Field-Universal Quadratic-Form Descent Lemma).** Over every algebraically closed field $\mathbb{K}$ (including $\mathbb{C}$ and $\overline{\mathbb{F}_2}$), for every $z \in K$:
$$\rho^{\mathrm{quad}}(Q_z) \;\le\; 2(h - a) \qquad \implies \qquad m \;\ge\; 13 - \dim(K) + \left\lceil \frac{\rho^{\mathrm{quad}}_K}{2} \right\rceil, \tag{1.4}$$
where $\rho^{\mathrm{quad}}_K = \max_{z \in K} \rho^{\mathrm{quad}}(Q_z)$.

*Proof.* Equip $W = \mathbb{K}^h \oplus \mathbb{K}^h$ with the canonical quadratic form $\tilde{Q}(\beta, \gamma) = \beta^T \gamma$ and its non-degenerate symmetric bilinear polarization $\langle (\beta, \gamma), (\beta', \gamma') \rangle = \beta^T \gamma' + (\beta')^T \gamma$.
1. By (1.1), $b(y) c(y) = 0$ for all $y \in \mathbb{K}^{12}$, which means $\tilde{Q}|_U \equiv 0$. Polarizing gives $\langle u, u' \rangle = 0$ for all $u, u' \in U$, so $U \subseteq U^\perp$ is totally singular. Since $\langle \cdot, \cdot \rangle$ is non-degenerate on $W$ ($\dim W = 2h$), $\dim(U^\perp) = 2h - a$, and therefore $\dim(U^\perp / U) = 2(h - a)$.
2. For any $v \in U^\perp$ and $u \in U$:
   $$\tilde{Q}(v + u) \;=\; \tilde{Q}(v) + \langle v, u \rangle + \tilde{Q}(u) \;=\; \tilde{Q}(v).$$
   Therefore $\tilde{Q}$ descends to a well-defined quadratic form $\overline{Q}$ on the $2(h - a)$-dimensional quotient $U^\perp / U$, including in characteristic $2$.
3. For any $z \in K$, define the linear operator $M_z: W \to W$ by $M_z(\beta, \gamma) = (D(z)^T \beta, D(z) \gamma)$. Expanding $b(z + y) D(z + y) c(z + y) \equiv 0$ (from (1.1)) to degree $1$ in $z$ and degree $2$ in $y$ gives $b(y) D(z) c(y) \equiv 0$; polarizing in $y, y'$ gives:
   $$b(y) D(z) c(y') + b(y') D(z) c(y) \;=\; \langle M_z(\Phi(y)),\, \Phi(y') \rangle \;=\; 0 \quad \forall y, y' \in \mathbb{K}^{12}.$$
   Hence $M_z(U) \subseteq U^\perp$.
4. Let $\psi_z: \mathbb{K}^{12} \to U^\perp / U$ be the linear map $\psi_z(y) = M_z(\Phi(y)) \bmod U$. By (1.2):
   $$Q_z(y) \;=\; b(y) D(z)^2 c(y) \;=\; (D(z)^T b(y)^T)^T (D(z) c(y)) \;=\; \tilde{Q}\!\big(M_z(\Phi(y))\big) \;=\; \overline{Q}\!\big(\psi_z(y)\big).$$
5. Since $Q_z = \overline{Q} \circ \psi_z$ factors linearly through $U^\perp / U$, every $v \in \ker(\psi_z)$ satisfies $Q_z(v) = 0$ and $H_z(v, y') = 0$ for all $y'$, so $\ker(\psi_z) \subseteq \operatorname{Rad}(Q_z)$. By rank-nullity:
   $$\rho^{\mathrm{quad}}(Q_z) \;=\; 12 - \dim \operatorname{Rad}(Q_z) \;\le\; 12 - \dim \ker(\psi_z) \;=\; \operatorname{rank}(\psi_z) \;\le\; \dim(U^\perp / U) \;=\; 2(h - a).$$
   Substituting $a = 12 - \dim(K)$ and $h = m - 1$ gives $2(m - 13 + \dim(K)) \ge \rho^{\mathrm{quad}}(Q_z)$, which rearranges to (1.4). $\square$

*(For general degree $n \ge 4$ on $\mathrm{HC}_n$ in $N = n(n-1)$ variables, the same polarization of $b D c \equiv 0$ and $b D^{n-3} c \equiv 0$ gives $M_z(U) \subseteq U^\perp$ and $M_z^{n-3}(U) \subseteq U^\perp$, so the bilinear Hessian $H_z(y, y') = \langle M_z(\Phi(y)), M_z^{n-3}(\Phi(y')) \rangle$ still factors through $U^\perp / U$, proving $m \ge (N + 1) - \dim(K) + \lceil \operatorname{rank}(H_K) / 2 \rceil$ over every field.)*

### Step 3: Torus Degeneration to Coordinate Subspaces

**Lemma 1.8 (Zariski Closedness of Bounded Quadratic Rank & Torus Degeneration).**
1. For any integer $r \ge 0$, the locus $\mathcal{Q}_{\le r} = \{Q : \rho^{\mathrm{quad}}(Q) \le r\}$ of quadratic forms on $\mathbb{K}^{12}$ of quadratic rank $\le r$ is Zariski closed over every algebraically closed field $\mathbb{K}$ (including $\overline{\mathbb{F}_2}$).
2. Let $K \subseteq \operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$ be any linear subspace of dimension $d$. Then there exists a coordinate subspace $K_0 \subseteq \operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$ of dimension $\dim(K_0) = d$ such that $\rho^{\mathrm{quad}}_{K_0} \le \rho^{\mathrm{quad}}_K$.

*Proof.*
1. A quadratic form $Q$ satisfies $\rho^{\mathrm{quad}}(Q) \le r$ if and only if there exists a $(12 - r)$-dimensional subspace $L \in \operatorname{Gr}(12 - r, 12)$ such that $Q|_L \equiv 0$ and $B_Q(L, \mathbb{K}^{12}) = 0$. The incidence variety
   $$\mathcal{I}_r \;=\; \{(Q, L) \in \mathbb{K}^{\binom{13}{2}} \times \operatorname{Gr}(12 - r, 12) : Q|_L \equiv 0,\; B_Q(L, \mathbb{K}^{12}) = 0\}$$
   is defined by polynomial equations, hence Zariski closed. Because the Grassmannian $\operatorname{Gr}(12 - r, 12)$ is projective (proper over $\mathbb{K}$), the image $\mathcal{Q}_{\le r} = \pi_1(\mathcal{I}_r)$ is Zariski closed.
2. Let $T \cong (\mathbb{K}^*)^7$ be the row-and-column scaling torus acting on $\mathrm{HC}_4$ by $(r, c) \cdot x_{ij} = r_i c_j x_{ij}$. Clearly $T$ preserves $\mathrm{HC}_4$ up to a nonzero scalar $\prod r_i c_i$, hence stabilizes $\operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$ and preserves $\rho^{\mathrm{quad}}(Q_z)$. Choose the $1$-parameter subgroup $\lambda(t)$ with $r_i(t) = t^i$ and $c_j(t) = t^{4j}$ ($0 \le i, j \le 3$): every variable $x_{ij}$ receives a pairwise distinct integer weight $w(x_{ij}) = i + 4j \in \{1, 2, \dots, 14\}$. Taking the flat limit $K_0 = \lim_{t \to 0} \lambda(t) \cdot K$ inside the projective Grassmannian $\operatorname{Gr}(d, 12)$ yields a $\lambda(\mathbb{K}^*)$-fixed subspace $K_0 \subseteq \operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4)$ of dimension $d$. Because all $12$ weights $w(x_{ij})$ are distinct, every $\lambda(\mathbb{K}^*)$-invariant linear subspace is a coordinate subspace. Finally, since $\mathcal{Q}_{\le \rho^{\mathrm{quad}}_K}$ is Zariski closed by (1) and every $z_t \in \lambda(t) \cdot K$ satisfies $Q_{z_t} \in \mathcal{Q}_{\le \rho^{\mathrm{quad}}_K}$, the limit $K_0$ satisfies $Q_z \in \mathcal{Q}_{\le \rho^{\mathrm{quad}}_K}$ for all $z \in K_0$, hence $\rho^{\mathrm{quad}}_{K_0} \le \rho^{\mathrm{quad}}_K$. $\square$

### Step 4: Exhaustive Deterministic Certification of All $772$ Coordinate Kernels

By Lemmas 1.5, 1.7, and 1.8:
$$\mathrm{dc}_{\mathbb{K}}(\mathrm{HC}_4) \;\ge\; \min_{\substack{K_0 \subseteq \operatorname{Sing}_{\mathbb{K}}(\mathrm{HC}_4) \\ K_0 \text{ coordinate}}} \left(13 - \dim(K_0) + \left\lceil \frac{\rho^{\mathrm{quad}}_{K_0}(\mathbb{K})}{2} \right\rceil\right).$$
Exactly $772$ of the $4,096$ coordinate subspaces lie inside $\operatorname{Sing}(\mathrm{HC}_4)$ (maximum dimension $6$). Deterministic exact certification ([`ChimeraPhase11ExactProofCertifier.java`](../src/finding1_dc_hc4/ChimeraPhase11ExactProofCertifier.java), `CERT 2`, using exact `BigInteger` Bareiss elimination at prime coordinates $z_v = p_v$ over $\mathbb{Q}$ and exact $\mathbb{F}_{2^{16}}$ algebra plus quadratic radical check over $\overline{\mathbb{F}_2}$) proves:
* **Over $\mathbb{C}$ ($\operatorname{char} \neq 2$):** The exact distribution of $13 - d + \lceil \rho / 2 \rceil$ across all $772$ coordinate kernels is $\{10: 100,\; 11: 420,\; 12: 240,\; 13: 12\}$, yielding $\min = \mathbf{10}$.
* **Over $\overline{\mathbb{F}_2}$ ($\operatorname{char} = 2$):** $768$ kernels already achieve $\ge 10$ via $\operatorname{rank}_{\mathbb{F}_2}(H_z)$ alone. The remaining $4$ kernels are the vertex-star $6$-planes (Orbit `#7`), e.g. $K_0 = \operatorname{span}\{x_{01}, x_{02}, x_{03}, x_{10}, x_{20}, x_{30}\}$. Evaluating at $z = (1, 1, 1, 1, 1, 1) \in K_0$, the $6$ complementary variables split into two disjoint triangles $\{y_{12}, y_{23}, y_{31}\}$ and $\{y_{13}, y_{32}, y_{21}\}$:
  $$Q_{\mathbf{1}}(y) \;=\; (y_{12} y_{23} + y_{23} y_{31} + y_{31} y_{12}) + (y_{13} y_{32} + y_{32} y_{21} + y_{21} y_{13}).$$
  On each triangle, the Hessian is $J_3 - I_3 = \begin{pmatrix} 0 & 1 & 1 \\ 1 & 0 & 1 \\ 1 & 1 & 0 \end{pmatrix}$, which over $\mathbb{F}_2$ has rank $2$ and $1$-dimensional kernel spanned by $(1, 1, 1)^T$. Thus $\operatorname{rank}_{\mathbb{F}_2}(H_{\mathbf{1}}) = 4$, and on the kernel vector $v = e_{12} + e_{23} + e_{31} \in \ker_{\mathbb{F}_2}(H_{\mathbf{1}})$,
  $$Q_{\mathbf{1}}(v) \;=\; 1 \cdot 1 + 1 \cdot 1 + 1 \cdot 1 \;=\; 3 \;\equiv\; 1 \pmod 2 \;\neq\; 0.$$
  By (1.3), $\rho^{\mathrm{quad}}_{\overline{\mathbb{F}_2}}(Q_{\mathbf{1}}) = 4 + 1 = 5$, forcing:
  $$m \;\ge\; 13 - 6 + \left\lceil \frac{5}{2} \right\rceil \;=\; 7 + 3 \;=\; \mathbf{10}.$$

Combining the upper bound $M_{10}(X)$ with this exact lower bound completes the proof of Theorem 1.2 (Parts 1–3): $\mathrm{dc}_{\mathbb{C}}(\mathrm{HC}_4) = \mathrm{dc}_{\mathbb{F}_2}(\mathrm{HC}_4) = 10$. $\square$

---

## 1.4 Proof of Part 4: No Real $10 \times 10$ Lift of $\mathrm{HC}_4$ Has $\dim(K) = 6$

Under $\operatorname{Aut}(\mathrm{HC}_4) = S_4 \times \mathbb{Z}_2$ (order $48$), the $100$ tight $m = 10$ coordinate kernels partition into $7$ symmetry orbits (`CERT 3`):
* $\dim = 3$: Orbit `#1` ($8$ kernels, row/column, $\rho = 0$);
* $\dim = 4$: Orbit `#2` ($24$ kernels, $\rho = 2$);
* $\dim = 5$: Orbits `#3` ($24$ kernels, $\rho = 4$) and `#5` ($24$ kernels, $\rho = 4$);
* $\dim = 6$: Orbits `#4` ($12$ kernels, two rows, $\rho = 6$), `#6` ($4$ kernels, $K_3$ on $3$ vertices, $\rho = 6$), and `#7` ($4$ kernels, vertex star, $\rho = 6$).

**Theorem 1.9 (Complete Dimension-6 Real Obstruction).** No real $10 \times 10$ determinantal lift of $\mathrm{HC}_4$ has $\dim_{\mathbb{R}} \ker(b, c) = 6$.

*Proof.*
1. **No Non-Coordinate $6$-Plane Exists in $\operatorname{Sing}_{\mathbb{C}}(\mathrm{HC}_4)$:** From the exhaustive `BigInteger` audit of all $4,096$ strata ([`ChimeraPhase14LMCGDecider.java`](../src/finding1_dc_hc4/ChimeraPhase14LMCGDecider.java)), the $6$-dimensional strata of $\operatorname{Sing}_{\mathbb{C}}(\mathrm{HC}_4)$ consist solely of the $20$ coordinate $6$-planes (Orbits `#4`, `#6`, `#7`) and $12$ non-coordinate binomial $6$-strata (one per edge $e$, e.g. for $x_{31}$: the hypersurface $\{F = x_{02}x_{23}x_{10} + x_{03}x_{12}x_{20} = 0\} \subset \mathbb{C}^7$). If a linear $6$-plane $\{\ell(x) = 0\} \subset \mathbb{C}^7$ lay inside $\{F = 0\}$, Hilbert's Nullstellensatz would force $\ell(x) \mid F(x)$. Since $F$ is the sum of two disjoint cubic monomials ($\cong \mathrm{HC}_3$), $F$ is irreducible of degree $3$ and admits no linear factor. Thus any $6$-dimensional real kernel $K \subseteq \operatorname{Sing}_{\mathbb{R}}(\mathrm{HC}_4)$ must be one of the $20$ coordinate $6$-planes in Orbits `#4`, `#6`, or `#7`.
2. **Orbit `#7` ($4$ planes) Is Ruled Out by Sylvester's Law of Inertia:** On $W = \mathbb{R}^h \oplus \mathbb{R}^h$, $\tilde{Q}(\beta, \gamma) = \beta^T \gamma$ has neutral signature $(h, h)$. Since $U \subseteq U^\perp$ is isotropic of dimension $a$, the induced quadratic form $\overline{Q}$ on $U^\perp / U \cong \mathbb{R}^{2(h - a)}$ has signature $(h - a, h - a)$. Because $Q_z = \overline{Q} \circ \psi_z$ is a real linear pullback, Sylvester's Law of Inertia forces:
   $$\max\!\big(n_+(H_z),\, n_-(H_z)\big) \;\le\; h - a \quad \implies \quad m \;\ge\; 13 - d + \max\!\big(n_+(H_z),\, n_-(H_z)\big). \tag{1.5}$$
   On Orbit `#7` at $z = \mathbf{1}_{\text{star}}$, the two disjoint $J_3 - I_3$ triangles have exact real eigenvalues $\{-1, -1, +2\}$ each, giving combined signature $(2+, 4-)$ and $m \ge 13 - 6 + 4 = \mathbf{11}$.
3. **Orbits `#6` ($4$ planes) and `#4` ($12$ planes) Are Ruled Out by the Spinor Factorization Theorem:** For any real $10 \times 10$ lift with $d = 6$, we have $a = 6$ and $k = h - a = 3$, so $U^\perp / U \cong (\mathbb{R}^6, J_3)$ where $J_3 = \begin{pmatrix} 0 & I_3 \\ I_3 & 0 \end{pmatrix}$. Writing the linear map $\psi_z: \mathbb{R}^6 \to \mathbb{R}^6$ as a $6 \times 6$ matrix of real linear forms $\Psi(z) = \begin{pmatrix} P(z) & R(z) \\ S(z) & T(z) \end{pmatrix}$ ($P, R, S, T \in \mathbb{R}[z]_1^{3 \times 3}$), the identity $Q_z(y) = \overline{Q}(\psi_z(y))$ becomes:
   $$\Psi(z)^T J_3 \Psi(z) \;=\; \begin{pmatrix} 0 & Q(z) \\ Q(z)^T & 0 \end{pmatrix},$$
   where $Q(z)$ is the $3 \times 3$ quadratic path matrix for Orbit `#6` ($Q_3$) or Orbit `#4` ($Q_4$).
   * Pick $z_0 \in \mathbb{R}^6$ with $\det Q(z_0) \neq 0$ and apply the constant transformation $g_0 = [\Psi_1(z_0) \mid \Psi_2(z_0) Q(z_0)^{-1}]^{-1} \in O(3, 3; \mathbb{R})$ (preserving $J_3$) so that $g_0 \Psi(z_0) = \operatorname{diag}(I_3, Q(z_0))$, ensuring $\det P(z) \not\equiv 0$ and $\det T(z) \not\equiv 0$ simultaneously.
   * The top-left block equation $P^T S + S^T P = 0$ implies $K_1 = S P^{-1} \in \mathbb{R}(z)^{3 \times 3}$ is skew-symmetric, with axial vector $u = (a, b, c)^T \in \mathbb{R}(z)^3$ (so $K_1 x = u \times x$). By Cramer's rule, $\tilde{\sigma}_1 = \det(P) \cdot (1, a, b, c) \in \mathbb{R}[z]^4$ consists of $3 \times 3$ minors of $\begin{pmatrix} P \\ S \end{pmatrix}$ (cubic polynomials), and the $2 \times 2$ minors of $K_1$ give $\det(P) u_p u_q \in \mathbb{R}[z]$ for all $p, q$. Let $g_1 = \gcd(\tilde{\sigma}_1)$ and write $\tilde{\sigma}_1 = g_1 \sigma_1$ where $\sigma_1 \in \mathbb{R}[z]^4$ is primitive ($\gcd = 1$). Then $\det(P) = g_1 \sigma_{1,0}$ and $\sigma_{1,0} \mid g_1 \sigma_{1,p} \sigma_{1,q}$ for all $p, q$; by primitivity, $\sigma_{1,0} \mid g_1$, so $g_1 = h_1 \sigma_{1,0}$ for some $h_1 \in \mathbb{R}[z]$ and $\det(P) = h_1 \sigma_{1,0}^2$. Counting degrees gives $\deg(h_1) + 2\deg(\sigma_{1,0}) = 3$, hence $\deg(h_1) \in \{1, 3\}$.
   * Symmetrically, $K_2 = R T^{-1}$ is skew-symmetric with axial vector $v$ and primitive spinor $\sigma_2$, giving $\det(T) = h_2 \sigma_{2,0}^2$ with $\deg(h_2) \in \{1, 3\}$.
   * From the off-diagonal block $Q = P^T T + S^T R = P^T(I_3 - K_1 K_2)T$, the vector triple product identity gives $(I_3 - K_1 K_2) x = x - u \times (v \times x) = (1 + u \cdot v) x - (u \cdot x) v$, i.e., $I_3 - K_1 K_2 = (1 + u \cdot v) I_3 - v u^T$. By the matrix determinant lemma:
     $$\det(I_3 - K_1 K_2) \;=\; \det\!\big((1 + u \cdot v) I_3 - v u^T\big) \;=\; (1 + u \cdot v)^3 \left(1 - \frac{u \cdot v}{1 + u \cdot v}\right) \;=\; (1 + u \cdot v)^2.$$
   * Multiplying out yields the exact polynomial factorization in $\mathbb{R}[z]$:
     $$\det(Q(z)) \;=\; \det(P)\det(T)(1 + u \cdot v)^2 \;=\; h_1(z)\, h_2(z)\, \big(\sigma_1(z) \cdot \sigma_2(z)\big)^2. \tag{1.6}$$
   * **Contradiction on Orbit `#6`:** $\det(Q_3(z)) = (x_{21} x_{13} x_{32})^2 + (x_{12} x_{31} x_{23})^2$ is irreducible of degree $6$ in $\mathbb{R}[z]$, contradicting (1.6) because $\deg(h_1), \deg(h_2) \in \{1, 3\}$ forces a nontrivial factorization.
   * **Contradiction on Orbit `#4`:** $\det(Q_4(z)) = x_{01} x_{10}\big((x_{03} x_{12})^2 + (x_{02} x_{13})^2\big)$ is square-free in $\mathbb{R}[z]$, forcing $\deg(\sigma_1 \cdot \sigma_2) = 0$ and $\deg(h_1) = \deg(h_2) = 3$; yet $(x_{03} x_{12})^2 + (x_{02} x_{13})^2$ is an irreducible degree-$4$ factor in $\mathbb{R}[z]$ which cannot divide a cubic $h_1$ or $h_2$. $\square$

*(Remark: Orbit `#2` is also ruled out over $\mathbb{C}$ by a short GCD argument: its restricted quadratic form is $y_{23}(x_{01}x_{12} y_{30} + x_{02}x_{10} y_{31})$, which cannot factor as $\alpha(z, y)\beta(z, y)$ with both factors linear in $z$ because $\gcd(x_{01}x_{12}, x_{02}x_{10}) = 1$.)*

---

# Chapter 2. Characteristic-2 Wilson–Lucas Nilpotent Crossing Contraction Theorem

## 2.1 Background: Crossing Rank-Splitting and Characteristic $2$

In characteristic-0 subexponential `#3-SAT` tensor-network contraction (October 2026), each $\lambda$-bit crossing wire $\mathrm{SWAP}^{\otimes \lambda}$ in a 2D tensor network over $\mathbb{R}$ is decomposed via the Bell-state singlet projector:
$$\mathrm{SWAP} \;=\; I - 2 |\psi^-\rangle\langle\psi^-|, \qquad |\psi^-\rangle = \frac{|01\rangle - |10\rangle}{\sqrt{2}},$$
yielding $\mathrm{SWAP}^{\otimes \lambda} = \sum_{j=0}^{\lambda} O_j$, whose vertical and horizontal cut ranks satisfy:
$$\operatorname{VertRank}_{\mathbb{R}}(O_j) = \sum_{s=j}^{\lambda}\binom{\lambda}{s}3^{\lambda - s}, \qquad \operatorname{HorizRank}_{\mathbb{R}}(O_j) = \sum_{r=0}^{j}\binom{\lambda}{r}3^r,$$
and whose minimax crossing contraction exponent converges to:
$$c_{\mathbb{R}} \;=\; \lim_{\lambda \to \infty} \max_{0 \le j \le \lambda} \frac{\log_2 \min\!\big(\operatorname{VertRank}_{\mathbb{R}}(O_j),\, \operatorname{HorizRank}_{\mathbb{R}}(O_j)\big)}{2\lambda} \;=\; \frac{1}{2} + \frac{1}{4}\log_2(3) \;\approx\; 0.8962406.$$

In **characteristic $2$** ($\mathbb{F}_2$ and $\mathbb{F}_{2^k}$—the natural field for $\oplus$-3-SAT, Valiant–Vazirani randomized SAT, and Cut&Count Sparse Hamiltonian Cycle / Small-Weight Sparse TSP), the coefficient $-2$ vanishes, and $\mathrm{SWAP}$ splits instead as:
$$\mathrm{SWAP} \;=\; I \oplus M_1, \qquad M_1 \;=\; \mathrm{SWAP} \oplus I \;=\; \begin{pmatrix} 0 & 0 & 0 & 0 \\ 0 & 1 & 1 & 0 \\ 0 & 1 & 1 & 0 \\ 0 & 0 & 0 & 0 \end{pmatrix}.$$
Here $M_1$ is no longer a diagonalizable projector—it is a **rank-$1$ nilpotent operator ($M_1^2 = 0$)**. Expanding $\mathrm{SWAP}^{\otimes \lambda} = \bigoplus_{j=0}^{\lambda} O_j$, where $O_j$ is the sum of all $\binom{\lambda}{j}$ tensor placements of $j$ copies of $M_1$ and $\lambda - j$ copies of $I$, strictly lowers the asymptotic crossing rank exponent.

---

## 2.2 Exact Horizontal–Vertical Duality and the Wilson–Lucas Rank Theorem

**Theorem 2.1 (Exact Horizontal–Vertical Duality Over $\mathbb{F}_2$).** For all $\lambda \ge 1$ and $0 \le j \le \lambda$:
$$\operatorname{HorizRank}_{\mathbb{F}_2}(O_j) \;\equiv\; \operatorname{VertRank}_{\mathbb{F}_2}(O_{\lambda - j}).$$

*Proof.* Write the $4 \times 4$ single-wire matrices in the horizontal cut (`row = (a, c)`, `col = (b, d)`):
* $I^{\mathrm{horiz}}$ has entry $1$ iff $a = c$ and $b = d$, so $I^{\mathrm{horiz}} = u u^T$ where $u = (1, 0, 0, 1)^T$, which is rank $1$ and nilpotent ($(I^{\mathrm{horiz}})^2 = 0$ over $\mathbb{F}_2$ since $u^T u = 1 + 1 = 0$).
* $M_1^{\mathrm{horiz}}$ has entry $1$ iff $a \neq b$ and $c \neq d$, i.e. $b = a \oplus 1$ and $d = c \oplus 1$, which is the invertible involution $X \otimes X$ (where $X = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$).
* Furthermore, $(X \otimes X) u = u$, so $I^{\mathrm{horiz}} (X \otimes X) = I^{\mathrm{horiz}}$ and $M_1^{\mathrm{horiz}} (X \otimes X) = I_4$.

Right-multiplying $O_j^{\mathrm{horiz}}$ by the invertible matrix $(X \otimes X)^{\otimes \lambda}$ leaves its $\mathbb{F}_2$-rank unchanged and swaps $M_1^{\mathrm{horiz}} \mapsto I_4$ and $I^{\mathrm{horiz}} \mapsto N := u u^T$. Since $N$ and $M_1^{\mathrm{vert}}$ are both rank-$1$ nilpotent $4 \times 4$ matrices over $\mathbb{F}_2$, they are similar ($N = P M_1^{\mathrm{vert}} P^{-1}$ for $P \in GL_4(\mathbb{F}_2)$), so:
$$O_j^{\mathrm{horiz}} (X \otimes X)^{\otimes \lambda} \;=\; P^{\otimes \lambda} \, O_{\lambda - j}^{\mathrm{vert}} \, (P^{-1})^{\otimes \lambda} \implies \operatorname{HorizRank}_{\mathbb{F}_2}(O_j) \;=\; \operatorname{VertRank}_{\mathbb{F}_2}(O_{\lambda - j}). \quad \square$$

**Theorem 2.2 (Exact Wilson–Lucas Closed-Form Rank Formula Over $\mathbb{F}_2$).** For all $\lambda \ge 1$ and $0 \le j \le \lambda$, let $W_{r, s}(m)$ denote the $\binom{m}{r} \times \binom{m}{s}$ subset-inclusion matrix ($W_{r,s}[A, B] = \mathbf{1}[A \subseteq B]$). Then:
$$\operatorname{VertRank}_{\mathbb{F}_2}(O_j) \;=\; \sum_{t=0}^{\lambda - j} \binom{\lambda}{t} 2^t \sum_{s=j}^{\lambda - t} \operatorname{rank}_{\mathbb{F}_2}\!\big(W_{s - j,\, s}(\lambda - t)\big), \tag{2.1}$$
where by Wilson's (1990) Diagonal Form Theorem and Lucas's Theorem (for $r + s \le m$; if $r + s > m$, replace $(r, s)$ by $(m - s, m - r)$):
$$\operatorname{rank}_{\mathbb{F}_2}\!\big(W_{r, s}(m)\big) \;=\; \sum_{\substack{0 \le i \le r \\ \binom{s - i}{r - i} \equiv 1 \pmod 2}} \left(\binom{m}{i} - \binom{m}{i - 1}\right). \tag{2.2}$$

*Proof.* Change basis on each 2-bit wire $\mathbb{F}_2^4$ to the Jordan basis $e_0 = |00\rangle$, $e_1 = |11\rangle$, $e_2 = |01\rangle + |10\rangle$, $e_3 = |01\rangle$. In this basis, $M_1(e_0) = M_1(e_1) = M_1(e_2) = 0$ and $M_1(e_3) = e_2$, while $I$ fixes every basis vector.
* Fix any subset $T \subseteq \{1, \dots, \lambda\}$ of size $t = |T|$ coordinates assigned to $\{e_0, e_1\}$ ($2^t$ choices; $\binom{\lambda}{t}$ subsets $T$). Every coordinate in $T$ is annihilated by $M_1$, so all $j$ copies of $M_1$ must act on the remaining $m = \lambda - t$ coordinates in $T^c$ (requiring $t \le \lambda - j$).
* Distinct choices of $(T, \text{values on } T)$ have pairwise disjoint row and column supports, so $O_j$ decomposes as a direct sum over all $\sum_{t=0}^{\lambda - j} \binom{\lambda}{t} 2^t$ blocks of size $2^m \times 2^m$.
* Inside one $T^c$-block of $m$ coordinates in $\{e_2, e_3\}$, label a basis vector by the subset $B \subseteq T^c$ of coordinates equal to $e_3$. Applying $O_j$ maps $B$ (of size $s = |B| \ge j$) to the sum over all $j$-element subsets $J \subseteq B$ of $B \setminus J$, i.e., to the sum of all $(s - j)$-element subsets $A \subseteq B$.
* Thus the block further decomposes as a direct sum over $s = j, \dots, m$ of the subset-inclusion matrices $W_{s - j,\, s}(m)$ over $\mathbb{F}_2$. Summing their exact $\mathbb{F}_2$-ranks via Wilson's Theorem (diagonal invariant factors $\binom{s - i}{r - i}$ with multiplicity $\binom{m}{i} - \binom{m}{i - 1}$) establishes (2.1) and (2.2). $\square$

*(Verified deterministically by $\mathbb{F}_2$ Gaussian elimination up to $4096 \times 4096$ at $\lambda = 6$ in [`ChimeraPhase5AllThreeStrikes.java`](../src/finding2_char2_crossing/ChimeraPhase5AllThreeStrikes.java): midpoint rank `364` vs. `694` in characteristic $0$.)*

---

## 2.3 Exact Asymptotic Exponent Derivation: $c_{\mathbb{F}_2} = H(1/4) \approx 0.8112781$

**Theorem 2.3 (Exact Asymptotic Crossing Contraction Constant Over $\mathbb{F}_{2^k}$).**
$$c_{\mathbb{F}_2} \;=\; \lim_{\lambda \to \infty} \max_{0 \le j \le \lambda} \frac{\log_2 \min\!\big(\operatorname{VertRank}_{\mathbb{F}_2}(O_j),\, \operatorname{HorizRank}_{\mathbb{F}_2}(O_j)\big)}{2\lambda} \;=\; 2 - \frac{3}{4}\log_2(3) \;=\; H\!\left(\frac{1}{4}\right) \;\approx\; 0.8112781.$$

*Proof.*
1. **Lucas's Theorem Preserves the Exponential Rate:** In (2.2), for any $r \le s$ with $r + s \le m$, the top summand $i = r$ always satisfies $\binom{s - r}{0} = 1 \equiv 1 \pmod 2$. Hence:
   $$\frac{m - 2r + 1}{m - r + 1}\binom{m}{r} \;=\; \binom{m}{r} - \binom{m}{r - 1} \;\le\; \operatorname{rank}_{\mathbb{F}_2}(W_{r, s}(m)) \;\le\; \min\!\left(\binom{m}{r},\, \binom{m}{s}\right).$$
   Since the prefactor is $\Omega(1/m)$ (polynomial), $\frac{1}{\lambda}\log_2 \operatorname{VertRank}_{\mathbb{F}_2}(O_j)$ has the same asymptotic limit as the Jordan upper bound replacing $\operatorname{rank}_{\mathbb{F}_2}(W_{s-j, s}(m))$ by $\min(\binom{m}{s}, \binom{m}{s-j})$.
2. **Saddle-Point Optimization:** By Theorem 2.1, it suffices to consider $\beta := j/\lambda \in [1/2, 1]$. For $t = \tau\lambda$ ($\tau \in [0, 1 - \beta]$) and $m = (1 - \tau)\lambda$, $\min(\binom{m}{s}, \binom{m}{s-j})$ peaks symmetrically around $m/2$ at $u := \frac{s-j}{\lambda} = \frac{1-\tau-\beta}{2}$ and $v := \frac{m-(s-j)}{\lambda} = \frac{1-\tau+\beta}{2}$ ($u + v = 1 - \tau$, $4uv = (1-\tau)^2 - \beta^2$). By Stirling's formula, the exponent per $\lambda$ converges to:
   $$F(\tau, \beta) \;=\; H(\tau) + \tau + (1 - \tau) H\!\left(\frac{u}{1 - \tau}\right) \;=\; \tau - \tau\log_2 \tau - u\log_2 u - v\log_2 v.$$
   For fixed $\tau$ and every $\beta \in (0, 1 - \tau)$, $u < v$ implies $\frac{\partial F}{\partial \beta} = \frac{1}{2\ln 2}\ln\!\left(\frac{u}{v}\right) < 0$ (and the domain $[0, 1 - \beta]$ shrinks with $\beta$), so the minimax maximum occurs uniquely at the midpoint $\beta = 1/2$ ($j = \lambda/2$).
3. **Evaluation at $\beta = 1/2$:** Here $u = \frac{1}{4} - \frac{\tau}{2}$ and $v = \frac{3}{4} - \frac{\tau}{2}$. Differentiating in $\tau$ yields:
   $$\frac{\partial F}{\partial \tau} = 0 \;\iff\; 4uv = \tau^2 \;\iff\; \left(\frac{1}{2} - \tau\right)\left(\frac{3}{2} - \tau\right) = \tau^2 \;\iff\; \tau^* = \frac{3}{8}.$$
   At $\tau^* = \frac{3}{8}$, we have $u^* = \frac{1}{16}$, $v^* = \frac{9}{16}$, and $F(3/8, 1/2) = 4 - \frac{3}{2}\log_2(3)$. Dividing by $2$ (for $4^\lambda = 2^{2\lambda}$) gives:
   $$c_{\mathbb{F}_2} \;=\; \frac{F(3/8, 1/2)}{2} \;=\; 2 - \frac{3}{4}\log_2(3) \;=\; H\!\left(\frac{1}{4}\right) \;\approx\; 0.8112781. \quad \square$$

**Corollary 2.4 (Recursion-Depth Speedup & Complete 1-Wire Classification).**
1. In recursive complete-graph contraction $e(K') \le c \cdot e(K) + O(1/K)$, the $\mathbb{F}_{2^k}$ nilpotent split reduces required recursion depth by a constant factor of $\frac{\ln(c_{\mathbb{F}_2})}{\ln(c_{\mathbb{R}})} \approx 1.909\times$ ($11$ levels vs. $21$ to bring $e(K) \le 0.10$).
2. **Classification of All Rank-$(1, 1)$ Single-Wire Splits Over $\mathbb{F}_2$:** Any decomposition $\mathrm{SWAP} = M_0 \oplus M_1$ with $\operatorname{HorizRank}(M_0) = 1$ and $\operatorname{VertRank}(M_1) = 1$ satisfies $M_0 = A \otimes B$ in the vertical cut. Since $\operatorname{rank}(\mathrm{SWAP}) = 4$ and $\operatorname{rank}(\mathrm{SWAP} \oplus M_0) = 1$, we must have $\operatorname{rank}(A)\operatorname{rank}(B) \in \{3, 4\}$, forcing $A, B \in GL_2(\mathbb{F}_2)$ and $B = A^{-1}$. Because $\mathrm{SWAP} \oplus (A \otimes A^{-1}) = (I \otimes A^{-1})(\mathrm{SWAP} \oplus I)(A \otimes I)$, all $|GL_2(\mathbb{F}_2)| = 6$ solutions are locally conjugate and share the exact same exponent $H(1/4)$. $\square$

---

# Chapter 3. Unconditional $\Omega(3^n/n)$ Lower Bound & Exact `#HC_n` Ring Identities

## 3.1 Murnaghan–Nakayama Hook-Rank & Unconditional $\Omega(3^n/n)$ Lower Bound

Consider two classical algebraic computation models over any field $\mathbb{F}$ of characteristic $0$ or $p > n$ (allowing full ring subtraction):
* **Set-Multilinear Depth-3 ($\Sigma\Pi\Sigma^{\mathrm{sm}}$) Circuits:** $C(X) = \sum_{t=1}^{S} \prod_{i=0}^{n-1} L_{t, i}(x_{i, 0}, \dots, x_{i, n-1})$ (the class containing Ryser's and Glynn's $2^{n-1}$ permanent formulas).
* **Row-Ordered Non-Commutative ABPs:** Branching programs reading variables row-by-row ($i = 0, 1, \dots, n - 1$).

**Lemma 3.1 (Murnaghan–Nakayama $r$-Cycle Connection Rank).** For $r \ge 1$, define the $r! \times r!$ matrix $C_r$ indexed by $\pi, \sigma \in S_r$ with $(C_r)_{\pi, \sigma} = \mathbf{1}[\sigma \circ \pi \text{ is a single } r\text{-cycle}]$. Over any field $\mathbb{F}$ of characteristic $0$ or $p > r$:
$$\operatorname{rank}_{\mathbb{F}}(C_r) \;=\; \sum_{h=0}^{r-1} \binom{r - 1}{h}^2 \;=\; \binom{2r - 2}{r - 1}. \tag{3.1}$$

*Proof.* Reindexing rows by $\pi^{-1}$ identifies $C_r$ with left-multiplication in the group algebra $\mathbb{F}[S_r]$ by the central conjugacy-class sum $z_r = \sum_{\gamma \text{ an } r\text{-cycle}} \gamma$. By Maschke's and Wedderburn's theorems, $\mathbb{F}[S_r] \cong \bigoplus_{\lambda \vdash r} \operatorname{End}(V^\lambda)$, and $z_r$ acts on each irreducible representation $V^\lambda$ (dimension $d_\lambda$) as the scalar $\frac{(r - 1)!}{d_\lambda} \chi^\lambda(r\text{-cycle}) \cdot I_{d_\lambda}$. Thus:
$$\operatorname{rank}_{\mathbb{F}}(C_r) \;=\; \sum_{\substack{\lambda \vdash r \\ \chi^\lambda(r\text{-cycle}) \neq 0}} d_\lambda^2.$$
By the Murnaghan–Nakayama rule, $\chi^\lambda(r\text{-cycle})$ is nonzero if and only if $\lambda$ is a hook partition $(r - h, 1^h)$ ($0 \le h \le r - 1$), in which case $\chi^\lambda(r\text{-cycle}) = (-1)^h \neq 0$ and the Hook-Length Formula gives $d_\lambda = \binom{r - 1}{h}$. Summing $d_\lambda^2$ and applying Vandermonde's identity yields $\sum_{h=0}^{r-1} \binom{r-1}{h}^2 = \binom{2r-2}{r-1}$. $\square$

**Theorem 3.2 (Unconditional $\Omega(3^n/n)$ Lower Bound for $\mathrm{HC}_n$ With Subtraction).** Every Set-Multilinear Depth-3 circuit and every Row-Ordered Non-Commutative ABP computing $\mathrm{HC}_n(X)$ over $\mathbb{F}$ ($\operatorname{char} = 0$ or $p > n$) requires size:
$$S \;\ge\; \sum_{r=1}^{\min(k, n-k)} \binom{k}{r}\binom{n - k}{r}\binom{2r - 2}{r - 1} \qquad \forall k \in \{1, \dots, n - 1\}. \tag{3.2}$$
Choosing $k = \lfloor n/2 \rfloor$ gives $S = \Omega(3^n / n)$, strictly separating $\mathrm{HC}_n$ from $\operatorname{perm}_n$ and $\det_n$ (which sit at $\Theta(2^n / \sqrt{n})$ in these models).

*Proof.* Fix the row bipartition $I = \{0, \dots, k - 1\}$ and $I^c = \{k, \dots, n - 1\}$ ($|I| = k$), and form the fixed-partition Nisan Hankel communication matrix $H_k(\mathrm{HC}_n)$ whose rows index injective partial maps $\tau: I \to J$ ($|J| = k$) and columns index $\sigma: I^c \to J^c$.
1. Every $\Sigma\Pi\Sigma^{\mathrm{sm}}$ product gate $P_t = (\prod_{i \in I} L_{t, i})(\prod_{i \in I^c} L_{t, i})$ and every layer-$k$ row-ordered ABP node contributes rank $\le 1$ to $H_k$, so $S \ge \operatorname{rank}_{\mathbb{F}}(H_k(\mathrm{HC}_n))$.
2. Grouping by column-set $J$, $H_k(\mathrm{HC}_n)$ is block-diagonal over all $\binom{n}{k}$ choices of $J$. Each block with crossing size $r = |I \setminus J|$ satisfies: for $r = 0$ ($I = J$), any bijection $I \to I$ forms closed cycles of size $k < n$, so the block is zero; for $r \ge 1$, contracting internal paths inside $I \cap J$ induces bijections $\pi_\tau: A \to B$ and $\hat{\sigma}: B \to A$ ($A = I \setminus J$, $B = J \setminus I$) whose union is a single $n$-cycle iff $\hat{\sigma} \circ \pi_\tau \in S_r$ is an $r$-cycle. Thus each crossing-$r$ block has rank $\operatorname{rank}_{\mathbb{F}}(C_r) = \binom{2r - 2}{r - 1}$ by Lemma 3.1.
3. Summing over all $\binom{k}{r}\binom{n-k}{r}$ subsets $J$ with $|I \setminus J| = r$ establishes (3.2).
4. **Asymptotics:** Setting $k = m = n/2$ and $r = xm$ ($x \in (0, 1)$), Stirling's formula gives exponential base per $m$ equal to $g(x) = \frac{4^x}{(x^x (1-x)^{1-x})^2}$, uniquely maximized at $x^* = 2/3$ with $g(2/3) = 9$, yielding $9^{n/2} = 3^n$ up to the $\Theta(1/n)$ Stirling prefactor. $\square$

*(Verified over $\mathbb{F}_{10^9 + 7}$ in [`Chimera2nLowerBoundProver.java`](../src/finding4_royle18_and_lb/Chimera2nLowerBoundProver.java). Similarly, in Held–Karp's path-ordered ABP, Nisan's layer-$k$ Hankel rank is exact $(n - 1)\binom{n-2}{k-1}$, confirming Held–Karp's $\Theta(n \cdot 2^n)$ width is optimal up to constant factors among path-ordered non-commutative ABPs.)*

---

## 3.2 Exact Ring Identities for `#HC_n` (Arbitrary Commutative Rings)

**Theorem 3.3 (Determinant–Permanent Principal-Minor Identity).** For every $n \times n$ matrix $A$ over any commutative ring $R$ (including when $A_{ii} \neq 0$):
$$\mathrm{HC}_n(A) \;=\; \sum_{T \subseteq \{1, \dots, n-1\}} (-1)^{|T|} \det\!\big(A[T, T]\big) \, \operatorname{perm}\!\big(A[T^c, T^c]\big), \tag{3.3}$$
where $T^c = \{0, 1, \dots, n - 1\} \setminus T$.

*Proof.* Expand the right-hand side over all pairs $(\tau, \pi)$ with $\tau \in S_T$ and $\pi \in S_{T^c}$. Each pair forms a permutation $\sigma = \tau \cup \pi \in S_n$ whose cycle $C_0$ containing $0$ lies entirely in $T^c$, while each remaining disjoint cycle $C_1, \dots, C_r$ of $\sigma$ (including $1$-cycles) lies entirely in $T$ or entirely in $T^c$. Fix $\sigma \in S_n$. Placing a cycle $C_j$ of length $L_j \ge 1$ into $T^c$ multiplies its monomial by $+1$ (from $\operatorname{perm}$), whereas placing $C_j$ into $T$ multiplies its monomial by $(-1)^{L_j} \operatorname{sgn}(C_j) = (-1)^{L_j}(-1)^{L_j - 1} = -1$ (from $(-1)^{|T|} \det$). Summing over all $2^r$ assignments of $\{C_1, \dots, C_r\}$ to $T$ versus $T^c$ gives:
$$\prod_{j=1}^{r} (1 - 1) \;=\; \begin{cases} 1 & \text{if } r = 0 \;(\sigma \text{ is a single } n\text{-cycle}), \\ 0 & \text{if } r \ge 1. \end{cases}$$
Only single $n$-cycles survive, each with coefficient $+1$. $\square$

**Theorem 3.4 ($O(n^2)$-RAM Tutte–Ryser Determinantal Formula for `#HC_n`).** Let $A \in R^{n \times n}$ have zero diagonal ($A_{ii} = 0$). For each subset $S \subseteq \{0, \dots, n - 1\}$, let $y_i(S) = \sum_{j \in S} A_{ij}$ and $U = \{1, \dots, n-1\} \setminus S$. Then:
$$\mathrm{HC}_n(A) \;=\; (-1)^n \sum_{S \subseteq [n]} (-1)^{|S|} \left(\prod_{i \in S \cup \{0\}} y_i(S)\right) \det\!\Big(\operatorname{diag}\!\big(y_i(S)\big)_{i \in U} + A[U, U]\Big). \tag{3.4}$$

*Proof Sketch.* By Tutte's Directed Matrix-Tree Theorem, for a fixed-point-free function $f: [n] \to [n]$, the cofactor $\det(I_{n-1} - P^{(0)}(f))$ equals $1$ if $f$ forms a spanning arborescence rooted at $0$ (plus one outgoing edge from $0$) and $0$ otherwise; when $f \in S_n$ is a bijection, this holds iff $f$ is a single $n$-cycle. Applying multilinearity of the determinant together with Ryser inclusion-exclusion over $S \subseteq [n]$ to enforce surjectivity of $f$ collapses rows indexed by $S \cup \{0\}$ to the scalar product $\prod_{i \in S \cup \{0\}} y_i(S)$ and leaves the reduced principal minor on $U = \{1, \dots, n - 1\} \setminus S$, yielding (3.4). *(Verified computationally over $\mathbb{F}_{10^9 + 7}$ up to $n = 16$ in `< 1 KB` RAM.)* $\square$

**Theorem 3.5 (Subset-Logarithm & Connected-Star-Graph Binet–Minc Identities).** Over any commutative ring $R$:
1. **Subset-Logarithm of the Permanent:**
   $$\mathrm{HC}_n(A) \;=\; \sum_{\pi \in P_n} (-1)^{|\pi| - 1} (|\pi| - 1)! \prod_{B \in \pi} \operatorname{perm}(A[B, B]). \tag{3.5}$$
2. **Connected-Star-Graph Binet–Minc Identity:**
   $$\mathrm{HC}_n(A) \;=\; \sum_{\tau \in P_n} \mu(\hat{0}, \tau) \sum_{\substack{j: \tau \to [n] \\ \mathcal{G}(\tau, j) \text{ connected}}} \prod_{S \in \tau} \prod_{i \in S} A_{i, j(S)}, \tag{3.6}$$
   where $\mu(\hat{0}, \tau) = \prod_{S \in \tau} (-1)^{|S|-1} (|S|-1)!$ and $\mathcal{G}(\tau, j)$ is the graph merging each star $S \cup \{j(S)\}$ into one component.

*Proof.* Every permutation $\sigma \in S_n$ partitions $[n]$ into its cycle supports $\pi(\sigma) \in P_n$, so $\operatorname{perm}(A[B, B]) = \sum_{\pi \in P_B} \prod_{C \in \pi} \mathrm{HC}_{|C|}(A[C, C])$. Möbius inversion on the partition lattice $P_n$ (using $\mu(\pi, \hat{1}) = (-1)^{|\pi|-1}(|\pi|-1)!$) yields (3.5). Substituting the Binet–Minc identity into each $\operatorname{perm}(A[B, B])$ and reversing summation order produces a coefficient $\sum_{\pi \ge \operatorname{comp}(\mathcal{G}(\tau, j))} \mu(\pi, \hat{1})$, which equals $1$ if $\mathcal{G}(\tau, j)$ is connected ($\operatorname{comp} = \hat{1}$) and $0$ otherwise, proving (3.6). $\square$

**Proposition 3.6 (Forced-Prefix Stars with $2^{c - 1}$ Cut-Rank Yield Base $2.0000^n$).** In Curticapean's forced-prefix star-counting approach for $\operatorname{perm}_n$ (`arXiv:2611.03636`, November 2026), bounding star size by $r$ forces a covered set $S$ ($|S| = s$) to contain prefix $\{0, \dots, p - 1\}$ with $p = \lceil s / r \rceil$, compressing $\binom{n - p}{s - p}$ to $c_r^n < 2^n$ ($c_2 = 1.618^n$). Adding a $2^{c - 1}$ rank-based connectivity frontier ($c = \min(p, n - s)$) restores exact base $2.0000^n$ for every $r \ge 2$: setting $s = \frac{r}{2r - 1} n$ gives $p = \frac{1}{2r - 1} n \le n - s$ and $\frac{s - p}{n - p} = \frac{1}{2}$, so:
$$\lim_{n \to \infty} \frac{1}{n} \log_2 \!\left(\binom{n - p}{s - p} 2^p\right) \;=\; \left(1 - \frac{1}{2r - 1}\right) H\!\left(\frac{1}{2}\right) + \frac{1}{2r - 1} \;=\; 1. \quad \square$$
