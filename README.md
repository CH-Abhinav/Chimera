# Project Chimera

**Algebraic complexity theorems, exact TSP algorithms, complexity-conservation barriers, and deterministic Java/Python verification suites for Hamiltonian Cycle ($\mathrm{HC}_n$) and the Traveling Salesperson Problem (TSP).**

---

## Key Results

| Area | Prior Frontier Cited | Result in This Repository | Primary Verification |
| :--- | :--- | :--- | :--- |
| **4-City TSP Determinantal Complexity** | Held–Karp ABP $= 13$; Mignon–Ressayre LB $= 6$; Sheshadri (Nov 2026) $\mathrm{dc}_{\mathbb{C}}(\operatorname{perm}_4) = 15$ | $\mathrm{dc}_{\mathbb{C}}(\mathrm{HC}_4) = \mathrm{dc}_{\mathbb{F}_2}(\mathrm{HC}_4) = 10$, $\mathrm{dc}_{\mathbb{Z}}(\mathrm{HC}_4) \le 11$, and no dim-6 real $10 \times 10$ lift | [`ChimeraPhase11ExactProofCertifier.java`](src/finding1_dc_hc4/ChimeraPhase11ExactProofCertifier.java) |
| **Char-2 Crossing Contraction ($\mathbb{F}_{2^k}$)** | $c_{\mathbb{R}} = \frac{1}{2} + \frac{1}{4}\log_2(3) \approx 0.89624$ over $\mathbb{R}$ (Oct 2026) | $c_{\mathbb{F}_2} = 2 - \frac{3}{4}\log_2(3) = H(1/4) \approx 0.81128$ ($1.909\times$ fewer recursion levels) & Wilson–Lucas exact formula | [`ChimeraPhase5AllThreeStrikes.java`](src/finding2_char2_crossing/ChimeraPhase5AllThreeStrikes.java) |
| **Elementary Directed HC & LGV Floor** | Koana–Kumabe (`arXiv:2609.39062`, Sep 2026): $O^*(1.91327^n)$ at $d = 3$ | $O^*(1.86065^n)$ at $d = 2$ (+ Bottleneck-ATSP), exact $1.844662^n$ LGV minimax floor, $(1,2)$-ATSP $> 2^n$ barrier | [`ChimeraMoveADirectedHC18644Audit.java`](src/finding3_directed_hc/ChimeraMoveADirectedHC18644Audit.java) |
| **General-$K_n$ Price-Tightness, LBs & TSP** | FGLY (`arXiv:2610.41178`, Oct 2026): $O^*(1.9567^n)$ for $\alpha > 3/7$; Held–Karp $2^n$ DP | Royle-18 strict-metric disproof; $\Omega(3^n/n)$ Hook & Catalan LBs; 6 `#HC_n` ring identities; 5 exact TSP engines | [`ChimeraMove1UntriedAnglesLab.java`](src/finding4_royle18_and_lb/ChimeraMove1UntriedAnglesLab.java) |
| **General Dense Arbitrary-Weight Sum-TSP** | Non-elementary galactic $2^{o(n)}$ preprints; elementary still $O(2^n n^{1.855})$ | Catalog of 17 structural barriers across algebra, geometry, LP, Clifford algebras, FFT, and tropical circuits | [Master Guide §4](docs/master_guide.md#4-atlas-of-all-17-complexity-conservation-walls) |

> **Note:** The $O^*(1.86065^n)$ Directed Hamiltonicity bound applies specifically inside the elementary single-exponential $d$-group parity-isolation framework (`arXiv:2609.39062`), separate from non-elementary galactic $2^{o(n)}$ results.

---

## Standalone Papers

Prepared as paired Markdown, arXiv-ready LaTeX, and compiled PDF manuscripts:

| Paper | Target Category | PDF | LaTeX | Markdown |
| :--- | :--- | :--- | :--- | :--- |
| **Tightening $d$-Group Odd-Isolation for Directed Hamiltonicity to $O^*(1.86065^n)$ and Its Exact $1.844662^n$ LGV Minimax Floor** | `cs.DS` (cross-list `cs.CC`) | [`directed_hamiltonicity_d_group_odd_isolation.pdf`](papers/directed_hamiltonicity_d_group_odd_isolation.pdf) | [`directed_hamiltonicity_d_group_odd_isolation.tex`](papers/directed_hamiltonicity_d_group_odd_isolation.tex) | [`directed_hamiltonicity_d_group_odd_isolation.md`](papers/directed_hamiltonicity_d_group_odd_isolation.md) |
| **Characteristic-$2$ Nilpotent Crossing Contraction for Boolean Tensor Networks** | `cs.CC` (cross-list `cs.DS`) | [`char2_nilpotent_crossing_contraction.pdf`](papers/char2_nilpotent_crossing_contraction.pdf) | [`char2_nilpotent_crossing_contraction.tex`](papers/char2_nilpotent_crossing_contraction.tex) | [`char2_nilpotent_crossing_contraction.md`](papers/char2_nilpotent_crossing_contraction.md) |
| **Exact Determinantal Complexity of the $4$-Vertex Directed Hamiltonian Cycle Polynomial Over $\mathbb{C}$ and $\mathbb{F}_2$** | `cs.CC` (cross-list `math.AG`, `math.CO`) | [`determinantal_complexity_hc4.pdf`](papers/determinantal_complexity_hc4.pdf) | [`determinantal_complexity_hc4.tex`](papers/determinantal_complexity_hc4.tex) | [`determinantal_complexity_hc4.md`](papers/determinantal_complexity_hc4.md) |

---

## Documentation

- [**Master Guide (Markdown)**](docs/master_guide.md) — Executive summary, symbol glossary, four findings, all 17 complexity walls, and verification ledger.
- [**Master Guide (PDF)**](docs/Project_Chimera_Master_Guide.pdf) — Clean, typeset public PDF version of the Master Guide.
- [**Monograph Volume I**](docs/monograph_vol_i_theorems_and_proofs.md) — Complete proofs for $\mathrm{dc}(\mathrm{HC}_4) = 10$, char-2 Wilson–Lucas contraction, $\Omega(3^n/n)$ Hook lower bound, and `#HC_n` ring identities.
- [**Monograph Volume II**](docs/monograph_vol_ii_tsp_barriers_and_agenda.md) — Proofs for FGLY's $\alpha = 3/7$ threshold, Royle-18 disproof, exact TSP pruning theorems, core complexity walls, and open directions.

---

## Repository Structure

```text
Chimera/
├── README.md
├── LICENSE
├── papers/
│   ├── directed_hamiltonicity_d_group_odd_isolation.{md,tex,pdf}
│   ├── char2_nilpotent_crossing_contraction.{md,tex,pdf}
│   └── determinantal_complexity_hc4.{md,tex,pdf}
├── docs/
│   ├── master_guide.md
│   ├── Project_Chimera_Master_Guide.pdf
│   ├── monograph_vol_i_theorems_and_proofs.md
│   └── monograph_vol_ii_tsp_barriers_and_agenda.md
├── src/
│   ├── finding1_dc_hc4/          # 9 Java files: dc(HC_4)=10 certifier, dim-6 real & HC_5 audits
│   ├── finding2_char2_crossing/  # 4 Java files: Wilson-Lucas rank checks & F_{2^16} TSP
│   ├── finding3_directed_hc/     # 2 Java files: isolation falsifier & O*(1.86065^n) audit
│   ├── finding4_royle18_and_lb/  # 8 Java files: Reverse-LP, Royle-18 & Hook/Catalan provers
│   ├── tsp_engines/              # 10 Java files: Swap-Dominance, Slack-Clamping, Cut-Quotienting, Path 1–4
│   └── walls_and_labs/           # 11 Java files: algebraic, geometric, Clifford, FFT & algebra barrier labs
└── experiments/
    └── python/                   # 2 Python files: tsp_domino.py, sat_reversibility.py
```

Total: **44 standalone Java files** (default package, no external dependencies) and **2 Python scripts**.

---

## Quickstart

Requires **JDK 17+** (standard library only; no Maven/Gradle dependencies) and optionally **Python 3.10+**.

Compile and run the primary certifiers for each finding:

```bash
# Finding 1: Exact dc(HC_4) = 10 deterministic certifier (4/4 certs, ~0.08 s)
javac -d build src/finding1_dc_hc4/ChimeraPhase11ExactProofCertifier.java
java -cp build ChimeraPhase11ExactProofCertifier

# Finding 2: Char-2 Wilson-Lucas rank & duality verification up to lambda = 6
javac -d build src/finding2_char2_crossing/ChimeraPhase5AllThreeStrikes.java
java -cp build ChimeraPhase5AllThreeStrikes

# Finding 3: Directed HC O*(1.86065^n) & LGV floor audit (6/6 audits, ~3.3 s)
javac -d build src/finding3_directed_hc/ChimeraMoveADirectedHC18644Audit.java
java -cp build ChimeraMoveADirectedHC18644Audit

# Finding 4: Royle-18 strict-metric certification & Hook/Catalan lower bounds
javac -d build src/finding4_royle18_and_lb/ChimeraMove1UntriedAnglesLab.java
java -cp build ChimeraMove1UntriedAnglesLab

javac -d build src/finding4_royle18_and_lb/Chimera2nLowerBoundProver.java
java -cp build Chimera2nLowerBoundProver
```

On Windows PowerShell, the same commands work verbatim (`javac -d build ...` and `java -cp build ...`).

---

## License

Released under the [MIT License](LICENSE).
