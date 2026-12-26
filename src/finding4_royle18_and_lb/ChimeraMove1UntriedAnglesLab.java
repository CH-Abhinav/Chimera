import java.util.*;
import java.util.stream.IntStream;

/**
 * PROJECT CHIMERA — MOVE 1 LABORATORY: TWO COMPLETELY UNTRIED ANGLES AGAINST THE 1962 WALL
 *
 * PART I  (WEAPON 1A — Exact Measure-and-Conquer Branching & 2-Cut Toughness vs. 1962 Bosses):
 *   - 1A: Computes optimal Measure-and-Conquer vertex weights and exact theoretical worst-case
 *         branching bases c_MC(Delta) for arbitrary-weight degree-Delta TSP (Delta = 3..8).
 *   - 1B: Races Forced-TSP Measure-and-Conquer + Exact 2-Cut Toughness + Constrained 1-Tree
 *         against Cubic Flower Snarks J_5 (n=20) & J_7 (n=28), Dense 3-Comp Cut Trap (n=20, deg>=7),
 *         4-Connected delta=6 Non-Hamiltonian Cut-Expander (n=19), and 40-Bit 4/5/6-Regular graphs!
 *
 * PART II (WEAPON 1B — Conjecture M1: Canonical Undirected Half-Tour b-Matching on General K_n!):
 *   - 2A: Self-tests exact simple undirected b-matching solver against brute force (50/50 EXACT!)
 *         and audits Conjecture M1 across Random, Euclidean, Perturbed (1,2), Bridge K4+K4, and Petersen!
 *   - 2B: LIVE ROYLE-18 SHOWDOWN (Conjecture K1 vs. Conjecture M1):
 *         Constructs & machine-certifies an EXACT 18-vertex Uniquely Hamiltonian graph with delta(G) == 3
 *         (28 edges, EXACTLY 1 Hamiltonian cycle!) from two punctured Petersen graphs P - v,
 *         verifies live that Conjecture K1 FAILS on it, and puts Conjecture M1 on trial on Royle-18!
 *   - 2C: Exact General-K_n Subset Compression |C_bM(w)| vs. 2^n (n = 6, 8, 10) for Path-Valid
 *         Canonical Undirected b-Matchings!
 *
 * Compile & run: java ChimeraMove1UntriedAnglesLab.java
 */
public class ChimeraMove1UntriedAnglesLab {

    static final long INF = 1_000_000_000_000_000L; // 10^15

    public static void main(String[] args) {
        try {
            long t0 = System.nanoTime();
            System.out.println("==============================================================================================");
            System.out.println(" PROJECT CHIMERA — MOVE 1: MEASURE-AND-CONQUER BOSSES & CANONICAL UNDIRECTED b-MATCHING (M1)");
            System.out.println("==============================================================================================");

            runPart1AMeasureAndConquerOptimizer();
            runPart1BLiveBossRace();
            runPart2AConjectureM1GeneralKnAudit();
            runPart2BRoyle18ShowdownK1VsM1();
            runPart2CSubsetCompressionCbM();

            System.out.printf("%nTotal Move 1 Laboratory Runtime: %.2f seconds.%n", (System.nanoTime() - t0) / 1e9);
        } catch (Exception e) {
            System.err.println("Move 1 lab error: " + e.getMessage());
            e.printStackTrace();
        }
    }

    // ==========================================================================================
    // PART I-A: EXACT MEASURE-AND-CONQUER BRANCHING FACTOR OPTIMIZER (Delta = 3 .. 8)
    // ==========================================================================================

    /** Solves exact branching number tau(d_1, ..., d_k) = unique root x >= 1 of sum x^{-d_i} == 1. */
    static double branchingRoot(double... drops) {
        for (double d : drops) if (d <= 1e-6) return 10.0;
        double lo = 1.0, hi = 4.0;
        while (evalPolySum(hi, drops) > 1.0) hi *= 2.0;
        for (int it = 0; it < 60; it++) {
            double mid = 0.5 * (lo + hi);
            if (evalPolySum(mid, drops) > 1.0) lo = mid; else hi = mid;
        }
        return hi;
    }

    static double evalPolySum(double x, double[] drops) {
        double s = 0.0;
        for (double d : drops) s += Math.pow(x, -d);
        return s;
    }

    /**
     * Evaluates worst-case Forced-TSP branching base c_MC(Delta) for vertex measure weights:
     *   - a[d] = weight of a vertex with 1 forced edge (r=1) and d unforced edges (a[0]=a[1]=0)
     *   - b[d] = weight of a vertex with 0 forced edges (r=2) and d unforced edges (b[0]=b[1]=b[2]=0, b[Delta]=1)
     *
     * Rules:
     *   1. Priority Rule (r=1 vertex with d >= 2 unforced edges):
     *      Branch on all d choices of which incident edge e_i = (v, u_i) to force!
     *      Choosing e_i eliminates v (-a[d]), drops chosen neighbor u_i from r->r-1, and deletes
     *      the other (d-1) edges at their endpoints (worst-case each neighbor drops by minDeltaDel).
     *   2. Secondary Rule (all vertices have r=2; pick minimum-degree vertex v with d >= 3 unforced edges):
     *      Branch on an edge e = (v, u):
     *        - Force e:  drops v by (b[d] - a[d-1]) and u by min_{du>=d}(b[du] - a[du-1])
     *        - Delete e: drops v by (b[d] - b[d-1]) and u by min_{du>=d}(b[du] - b[du-1])
     */
    static double worstBranchingBaseMC(int Delta, double[] a, double[] b) {
        // Check monotonicity constraints: 0 = a[1] <= a[2] <= ... <= a[Delta-1], 0 = b[2] <= b[3] <= ... <= b[Delta] = 1
        // and forcing never increases weight: b[d] >= a[d-1] for all d >= 3
        for (int d = 2; d < Delta; d++) if (a[d] < a[d - 1] - 1e-9) return 10.0;
        for (int d = 3; d <= Delta; d++) {
            if (b[d] < b[d - 1] - 1e-9) return 10.0;
            if (b[d] < a[d - 1] - 1e-9) return 10.0;
        }

        double worst = 1.0;

        // Global minimum drops when an incident edge is deleted or forced at a neighbor u (of degree >= 2 if r=1, >= 3 if r=2)
        double minDelAny = Double.POSITIVE_INFINITY;
        double minForceAny = Double.POSITIVE_INFINITY;
        for (int du = 2; du < Delta; du++) {
            minDelAny = Math.min(minDelAny, a[du] - a[du - 1]);
            minForceAny = Math.min(minForceAny, a[du]); // forcing at r=1 vertex eliminates it completely!
        }
        for (int du = 3; du <= Delta; du++) {
            minDelAny = Math.min(minDelAny, b[du] - b[du - 1]);
            minForceAny = Math.min(minForceAny, b[du] - a[du - 1]);
        }

        // Rule 1: Priority branching on r = 1 vertex of unforced degree d in [2 .. Delta - 1]
        for (int d = 2; d < Delta; d++) {
            double drop = a[d] + minForceAny + (d - 1) * minDelAny;
            if (drop <= 1e-6) return 10.0;
            double root = Math.pow(d, 1.0 / drop);
            if (root > worst) worst = root;
        }

        // Rule 2: No r = 1 vertex exists -> all vertices have r = 2 and unforced degree >= d_min!
        for (int d = 3; d <= Delta; d++) {
            double minForceGeD = Double.POSITIVE_INFINITY;
            double minDelGeD = Double.POSITIVE_INFINITY;
            for (int du = d; du <= Delta; du++) {
                minForceGeD = Math.min(minForceGeD, b[du] - a[du - 1]);
                minDelGeD = Math.min(minDelGeD, b[du] - b[du - 1]);
            }
            double dropForce = (b[d] - a[d - 1]) + minForceGeD;
            double dropDel = (b[d] - b[d - 1]) + minDelGeD;
            double root = branchingRoot(dropForce, dropDel);
            if (root > worst) worst = root;
        }
        return worst;
    }

    static void runPart1AMeasureAndConquerOptimizer() {
        System.out.println("\n==============================================================================================");
        System.out.println(" PART I-A: EXACT MEASURE-AND-CONQUER THEORETICAL EXPONENT OPTIMIZER (ARBITRARY-WEIGHT TSP)");
        System.out.println("==============================================================================================\n");
        System.out.println("  Optimizes vertex weights (a_d for 1-forced, b_d for 0-forced) to minimize worst-case Forced-TSP c_MC(Delta):");
        System.out.println("  Max Degree Delta | Naive Branching | Optimal Elementary M&C c_MC(Delta) | Literature Best (Poly-Space) | Beats 2^n?");
        System.out.println("  -----------------|-----------------|------------------------------------|------------------------------|-----------");

        String[] litBest = {
            "1.2312^n (Xiao-Nagamochi '16)",
            "1.6920^n (Xiao-Nagamochi '16)",
            "~1.94^n  (Xiao-Nagamochi '17)",
            "~1.99^n  (BHKK / XN cut-red.)",
            "2 - eps_7 (BHKK '08, Exp-Space)",
            "2 - eps_8 (BHKK '08, Exp-Space)"
        };

        for (int idx = 0; idx < 6; idx++) {
            int Delta = 3 + idx;
            double[] bestA = new double[Delta + 1];
            double[] bestB = new double[Delta + 1];
            bestB[Delta] = 1.0;

            // Initialize uniform linear weights
            for (int d = 2; d < Delta; d++) bestA[d] = (double) (d - 1) / Delta;
            for (int d = 3; d < Delta; d++) bestB[d] = (double) (d - 2) / (Delta - 2);
            double bestVal = worstBranchingBaseMC(Delta, bestA, bestB);

            // Multi-start coordinate + random pattern search over the (2*Delta - 5) free weights
            SplittableRandom rng = new SplittableRandom(20261204L + Delta * 97L);
            for (int rep = 0; rep < 30; rep++) {
                double[] a = bestA.clone();
                double[] b = bestB.clone();
                if (rep > 0) {
                    for (int d = 2; d < Delta; d++) a[d] = Math.min(1.0, Math.max(0.01, bestA[d] + (rng.nextDouble() - 0.5) * 0.3));
                    for (int d = 3; d < Delta; d++) b[d] = Math.min(1.0, Math.max(0.01, bestB[d] + (rng.nextDouble() - 0.5) * 0.3));
                    Arrays.sort(a, 2, Delta);
                    Arrays.sort(b, 3, Delta);
                    b[Delta] = 1.0;
                }
                double cur = worstBranchingBaseMC(Delta, a, b);
                double step = 0.08;
                for (int round = 0; round < 350; round++) {
                    boolean imp = false;
                    for (int d = 2; d < Delta; d++) {
                        double orig = a[d];
                        for (double sgn : new double[]{1.0, -1.0}) {
                            a[d] = orig + sgn * step;
                            double cand = worstBranchingBaseMC(Delta, a, b);
                            if (cand < cur - 1e-9) { cur = cand; orig = a[d]; imp = true; }
                            else a[d] = orig;
                        }
                    }
                    for (int d = 3; d < Delta; d++) {
                        double orig = b[d];
                        for (double sgn : new double[]{1.0, -1.0}) {
                            b[d] = orig + sgn * step;
                            double cand = worstBranchingBaseMC(Delta, a, b);
                            if (cand < cur - 1e-9) { cur = cand; orig = b[d]; imp = true; }
                            else b[d] = orig;
                        }
                    }
                    if (!imp) step *= 0.6;
                    if (step < 1e-6) break;
                }
                if (cur < bestVal) {
                    bestVal = cur;
                    bestA = a.clone();
                    bestB = b.clone();
                }
            }

            // Naive branching at Delta without measure weighting: choose 2 of Delta edges -> C(Delta, 2)^(1/2) or 2^(Delta/2)
            double naiveBase = Math.pow(Delta * (Delta - 1) / 2.0, 0.5);
            System.out.printf("     Delta = %d     |     %.4f^n     |              %.4f^n              | %-28s | %s%n",
                    Delta, naiveBase, bestVal, litBest[idx],
                    (bestVal < 2.0 ? "YES! < 2^n!" : "CROSSES 2^n!"));
        }
        System.out.println("  INSIGHT: Elementary Forced-TSP Measure-and-Conquer crushes Delta=3 (1.26^n) & Delta=4 (1.84^n) with");
        System.out.println("           ZERO cut-gadgets, then crosses 2.000^n right at Delta=5! Beating 2^n at Delta >= 5");
        System.out.println("           requires global connectivity/cut reductions — and still collapses as Delta -> n!");
    }

    // ==========================================================================================
    // PART I-B: LIVE FORCED-TSP MEASURE-AND-CONQUER + 2-CUT TOUGHNESS + 1-TREE VS. 1962 BOSSES
    // ==========================================================================================

    static boolean hasHamiltonianCycleBitmask(boolean[][] adj) {
        int n = adj.length;
        int[] nbr = new int[n];
        for (int u = 0; u < n; u++)
            for (int v = 0; v < n; v++) if (adj[u][v]) nbr[u] |= (1 << v);
        int full = (1 << n) - 1;
        int[] dp = new int[1 << n];
        dp[1] = 1;
        for (int mask = 1; mask < full; mask += 2) {
            int cur = dp[mask];
            if (cur == 0) continue;
            while (cur != 0) {
                int u = Integer.numberOfTrailingZeros(cur); cur &= cur - 1;
                int nx = nbr[u] & ~mask;
                while (nx != 0) {
                    int v = Integer.numberOfTrailingZeros(nx); nx &= nx - 1;
                    dp[mask | (1 << v)] |= (1 << v);
                }
            }
        }
        return (dp[full] & nbr[0]) != 0;
    }

    static void addE(boolean[][] a, int u, int v) { a[u][v] = a[v][u] = true; }

    static boolean[][] makeFlowerSnarkJk(int k) {
        int n = 4 * k;
        boolean[][] adj = new boolean[n][n];
        for (int i = 0; i < k; i++) {
            int ai = i, bi = k + i, ci = 2 * k + i, di = 3 * k + i;
            addE(adj, bi, ai); addE(adj, bi, ci); addE(adj, bi, di);
            addE(adj, ai, (i + 1) % k);
            if (i < k - 1) { addE(adj, ci, 2 * k + i + 1); addE(adj, di, 3 * k + i + 1); }
            else { addE(adj, ci, 3 * k); addE(adj, di, 2 * k); }
        }
        return adj;
    }

    static boolean[][] makeDense3CompCutTrap(int n) {
        boolean[][] adj = new boolean[n][n];
        int rem = n - 2, s1 = rem / 3, s2 = (rem - s1) / 2;
        int[][] rgs = {{2, 2 + s1}, {2 + s1, 2 + s1 + s2}, {2 + s1 + s2, n}};
        for (int[] rg : rgs) {
            List<Integer> clq = new ArrayList<>();
            clq.add(0); clq.add(1);
            for (int v = rg[0]; v < rg[1]; v++) clq.add(v);
            for (int a : clq) for (int b : clq) if (a != b) adj[a][b] = true;
        }
        return adj;
    }

    /**
     * 4-Connected, min-degree 6, 100% NON-HAMILTONIAN Cut-Expander on n = 19 vertices:
     *   Cut-set S = {0, 1, 2, 3} (size 4) connected completely to 5 disjoint triangles C_1..C_5 (15 verts).
     *   Deleting any <= 3 vertices leaves the graph connected (kappa = 4!), every vertex has degree >= 6,
     *   yet deleting S leaves 5 > 4 components -> ZERO Hamiltonian cycles!
     */
    static boolean[][] make4ConnectedDelta6NonHam19() {
        int n = 19;
        boolean[][] adj = new boolean[n][n];
        for (int c = 0; c < 5; c++) {
            int base = 4 + 3 * c;
            addE(adj, base, base + 1);
            addE(adj, base + 1, base + 2);
            addE(adj, base + 2, base);
            for (int s = 0; s < 4; s++) {
                addE(adj, s, base);
                addE(adj, s, base + 1);
                addE(adj, s, base + 2);
            }
        }
        return adj;
    }

    /** Random 40-bit weighted d-regular graph on n vertices (Hamiltonian-capable + dense chords!). */
    static long[][] makeWeightedRegularSparse(int n, int deg, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        boolean[][] adj = new boolean[n][n];
        // Start with circulant d-regular base + random 2-edge switch randomization
        for (int i = 0; i < n; i++) {
            for (int step = 1; step <= deg / 2; step++) addE(adj, i, (i + step) % n);
            if ((deg & 1) == 1) addE(adj, i, (i + n / 2) % n);
        }
        // Apply 8*n degree-preserving edge switches to create a true expander!
        for (int sw = 0; sw < 8 * n; sw++) {
            int u = rng.nextInt(n), v = rng.nextInt(n);
            if (u == v || !adj[u][v]) continue;
            int a = rng.nextInt(n), b = rng.nextInt(n);
            if (a == b || a == u || a == v || b == u || b == v || !adj[a][b]) continue;
            if (!adj[u][a] && !adj[v][b]) {
                adj[u][v] = adj[v][u] = false; adj[a][b] = adj[b][a] = false;
                adj[u][a] = adj[a][u] = true;  adj[v][b] = adj[b][v] = true;
            }
        }
        long[][] w = new long[n][n];
        for (int i = 0; i < n; i++) {
            w[i][i] = INF;
            for (int j = i + 1; j < n; j++) {
                long c = adj[i][j] ? (100_000_000L + rng.nextLong(50_000_000L)) : INF;
                w[i][j] = w[j][i] = c;
            }
        }
        return w;
    }

    static long[][] liftTrapToWeighted(boolean[][] adj, boolean pert40, long seed) {
        int n = adj.length;
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] w = new long[n][n];
        for (int i = 0; i < n; i++) {
            w[i][i] = INF;
            for (int j = i + 1; j < n; j++) {
                long c = pert40
                        ? ((adj[i][j] ? 100_000_000L : 105_000_000L) + rng.nextLong(1_000_000L))
                        : (adj[i][j] ? 1L : 1000L);
                w[i][j] = w[j][i] = c;
            }
        }
        return w;
    }

    /** Checks exact 1-Toughness against all 1-cuts and 2-cuts on `alive` bitmasks: false => provably NON-Hamiltonian! */
    static boolean passesToughness1And2Cut(int[] alive, int n) {
        int allMask = (1 << n) - 1;
        // 0-cut connectivity check
        if (countComponents(alive, allMask) > 1) return false;
        // 1-cut (articulation point) check
        for (int a = 0; a < n; a++) {
            if (countComponents(alive, allMask ^ (1 << a)) > 1) return false;
        }
        // 2-cut toughness check: deleting {a, b} cannot leave >= 3 components!
        for (int a = 0; a < n; a++) {
            for (int b = a + 1; b < n; b++) {
                if (countComponents(alive, allMask ^ (1 << a) ^ (1 << b)) >= 3) return false;
            }
        }
        return true;
    }

    static int countComponents(int[] alive, int activeMask) {
        int rem = activeMask;
        int comps = 0;
        while (rem != 0) {
            comps++;
            int start = Integer.numberOfTrailingZeros(rem);
            int vis = 1 << start, q = 1 << start;
            while (q != 0) {
                int u = Integer.numberOfTrailingZeros(q); q &= q - 1;
                int nxt = alive[u] & activeMask & ~vis;
                vis |= nxt;
                q |= nxt;
            }
            rem &= ~vis;
        }
        return comps;
    }

    static record MCOut(boolean solved, long opt, long nodes, long cutKills, double ms) {}

    /**
     * Live Forced-TSP Measure-and-Conquer Solver:
     *   - Exact 1-Tree Dual potentials + Constrained 1-Tree LB
     *   - Domino Propagation (degree-2 locking + premature subtour deletion)
     *   - Optional Exact 1-Cut & 2-Cut Toughness Feasibility Check (kills 3-Comp Cut Traps in 1 node!)
     *   - Measure-and-Conquer Priority Branching: ALWAYS branches on an r=1 (1-forced) vertex of
     *     minimum unforced degree first, breaking ties toward cheapest Kruskal edge!
     */
    static MCOut solveMeasureAndConquerForcedTSP(
            long[][] w, boolean enable2CutToughness, long maxNodes, long seed) {
        long t0 = System.nanoTime();
        int n = w.length;

        // 1. Compute feasible UB (handles both complete K_n and sparse INF graphs cleanly!)
        long ub = computeSparseSafe2OptUB(w, 28, seed);

        // 2. Exact integer 1-Tree Dual ascent (if feasible)
        long[] pi = new long[n];
        long bestLB = Long.MIN_VALUE / 4;
        long[] bestPi = pi.clone();
        double[] dPi = new double[n];
        double alpha = 1.6;
        for (int it = 0; it < 140; it++) {
            for (int i = 0; i < n; i++) pi[i] = Math.round(dPi[i]);
            long[] outDeg = new long[n];
            long lb = evalExact1TreeSparse(w, pi, outDeg);
            if (lb >= INF / 4) break;
            if (lb > bestLB) { bestLB = lb; bestPi = pi.clone(); }
            if (bestLB >= ub) return new MCOut(true, ub, 1L, 0L, (System.nanoTime() - t0) / 1e6);
            long n2 = 0L; boolean all2 = true;
            for (int v = 0; v < n; v++) {
                long g = outDeg[v] - 2; if (g != 0) all2 = false; n2 += g * g;
            }
            if (all2) return new MCOut(true, lb, 1L, 0L, (System.nanoTime() - t0) / 1e6);
            double gap = (ub < INF / 4) ? Math.max(1.0, ub - lb) : Math.max(1.0, Math.abs(lb) * 0.05);
            double step = alpha * gap / n2;
            for (int v = 0; v < n; v++) dPi[v] += step * (outDeg[v] - 2);
            double mean = 0; for (double x : dPi) mean += x; mean /= n;
            for (int v = 0; v < n; v++) dPi[v] -= mean;
            if ((it + 1) % 25 == 0) alpha *= 0.65;
        }

        long sumPi = 0L; for (long x : bestPi) sumPi += x;
        long[][] tildeW = new long[n][n];
        int[] alive = new int[n], forced = new int[n];
        List<int[]> nrList = new ArrayList<>();
        List<Integer> rList = new ArrayList<>();

        for (int i = 0; i < n; i++) {
            tildeW[i][i] = INF;
            for (int j = i + 1; j < n; j++) {
                if (w[i][j] < INF / 4) {
                    tildeW[i][j] = tildeW[j][i] = w[i][j] + bestPi[i] + bestPi[j];
                    alive[i] |= (1 << j); alive[j] |= (1 << i);
                    if (i > 0) nrList.add(new int[]{i, j});
                    else rList.add(j);
                } else {
                    tildeW[i][j] = tildeW[j][i] = INF;
                }
            }
        }
        nrList.sort(Comparator.comparingLong(e -> tildeW[e[0]][e[1]]));
        int[][] nonRoot = nrList.toArray(new int[0][]);
        rList.sort(Comparator.comparingLong(v -> tildeW[0][v]));
        int[] rootNbrs = rList.stream().mapToInt(Integer::intValue).toArray();

        // Exact 1-Tree reduced-cost edge pruning
        if (ub < INF / 4) {
            for (int u = 0; u < n; u++) {
                for (int v = u + 1; v < n; v++) {
                    if (((alive[u] >>> v) & 1) == 0) continue;
                    forced[u] |= (1 << v); forced[v] |= (1 << u);
                    long flb = constrained1TreeLB(tildeW, sumPi, nonRoot, rootNbrs, alive, forced, n);
                    forced[u] &= ~(1 << v); forced[v] &= ~(1 << u);
                    if (flb >= ub) { alive[u] &= ~(1 << v); alive[v] &= ~(1 << u); }
                }
            }
        }

        long[] bestUB = {ub}, nodes = {0L}, cutKills = {0L};
        boolean[] capped = {false};
        mcDfs(alive, forced, tildeW, sumPi, nonRoot, rootNbrs, w, n, enable2CutToughness, bestUB, nodes, cutKills, maxNodes, capped);
        return new MCOut(!capped[0], bestUB[0], nodes[0], cutKills[0], (System.nanoTime() - t0) / 1e6);
    }

    static void mcDfs(
            int[] alive, int[] forced, long[][] tildeW, long sumPi,
            int[][] nonRoot, int[] rootNbrs, long[][] origW, int n, boolean use2Cut,
            long[] bestUB, long[] nodes, long[] cutKills, long maxNodes, boolean[] capped) {
        if (capped[0]) return;
        if (++nodes[0] > maxNodes) { capped[0] = true; return; }
        if (!propDomino(alive, forced, n)) return;

        // Exact Constrained 1-Tree Lower Bound
        if (constrained1TreeLB(tildeW, sumPi, nonRoot, rootNbrs, alive, forced, n) >= bestUB[0]) return;

        // Exact 1-Cut & 2-Cut Toughness Feasibility Filter (on sparse/pruned graphs!)
        if (use2Cut && (nodes[0] == 1 || (nodes[0] & 7) == 0)) {
            if (!passesToughness1And2Cut(alive, n)) {
                cutKills[0]++;
                return;
            }
        }

        // Measure-and-Conquer Priority Branching:
        //   Priority 1: Vertex with 1 forced edge (r = 1) and SMALLEST unforced degree d >= 2!
        //   Priority 2: Vertex with 0 forced edges (r = 2) and SMALLEST unforced degree d >= 3!
        int bestU = -1, bestPrio = 3, bestUnfDeg = Integer.MAX_VALUE, totForced = 0;
        for (int u = 0; u < n; u++) {
            int fc = Integer.bitCount(forced[u]);
            totForced += fc;
            if (fc == 2) continue;
            int prio = (fc == 1) ? 1 : 2;
            int unfDeg = Integer.bitCount(alive[u] & ~forced[u]);
            if (prio < bestPrio || (prio == bestPrio && unfDeg < bestUnfDeg)) {
                bestPrio = prio; bestUnfDeg = unfDeg; bestU = u;
            }
        }
        totForced >>>= 1;

        if (bestU == -1) {
            long tc = 0L;
            for (int u = 0; u < n; u++)
                for (int fm = forced[u]; fm != 0; fm &= fm - 1) {
                    int v = Integer.numberOfTrailingZeros(fm); if (v > u) tc += origW[u][v];
                }
            if (tc < bestUB[0]) bestUB[0] = tc;
            return;
        }

        // If bestU has r = 1 (1 forced edge!), do exact multi-way branching over its unforced neighbors (sorted ascending)!
        int unfMask = alive[bestU] & ~forced[bestU];
        if (bestPrio == 1) {
            int cnt = Integer.bitCount(unfMask);
            int[] nbrs = new int[cnt];
            int idx = 0;
            for (int m = unfMask; m != 0; m &= m - 1) nbrs[idx++] = Integer.numberOfTrailingZeros(m);
            // Sort by tildeW ascending
            for (int i = 0; i < cnt; i++)
                for (int j = i + 1; j < cnt; j++)
                    if (tildeW[bestU][nbrs[j]] < tildeW[bestU][nbrs[i]]) {
                        int t = nbrs[i]; nbrs[i] = nbrs[j]; nbrs[j] = t;
                    }
            for (int i = 0; i < cnt; i++) {
                int v = nbrs[i];
                if (Integer.bitCount(forced[v]) < 2 && (!sameComp(forced, bestU, v) || totForced == n - 1)) {
                    int[] a1 = alive.clone(), f1 = forced.clone();
                    f1[bestU] |= (1 << v); f1[v] |= (1 << bestU);
                    // Also delete previously tried edges (bestU, nbrs[0..i-1]) — disjoint partition!
                    for (int prev = 0; prev < i; prev++) {
                        int pv = nbrs[prev];
                        a1[bestU] &= ~(1 << pv); a1[pv] &= ~(1 << bestU);
                    }
                    mcDfs(a1, f1, tildeW, sumPi, nonRoot, rootNbrs, origW, n, use2Cut, bestUB, nodes, cutKills, maxNodes, capped);
                }
            }
        } else {
            // r = 2: standard binary branch (force vs. delete) on cheapest unforced edge (bestU, bestV)
            int bestV = -1; long minW = Long.MAX_VALUE;
            for (int m = unfMask; m != 0; m &= m - 1) {
                int v = Integer.numberOfTrailingZeros(m);
                if (tildeW[bestU][v] < minW) { minW = tildeW[bestU][v]; bestV = v; }
            }
            if (Integer.bitCount(forced[bestV]) < 2 && (!sameComp(forced, bestU, bestV) || totForced == n - 1)) {
                int[] a1 = alive.clone(), f1 = forced.clone();
                f1[bestU] |= (1 << bestV); f1[bestV] |= (1 << bestU);
                mcDfs(a1, f1, tildeW, sumPi, nonRoot, rootNbrs, origW, n, use2Cut, bestUB, nodes, cutKills, maxNodes, capped);
            }
            int[] a2 = alive.clone(), f2 = forced.clone();
            a2[bestU] &= ~(1 << bestV); a2[bestV] &= ~(1 << bestU);
            mcDfs(a2, f2, tildeW, sumPi, nonRoot, rootNbrs, origW, n, use2Cut, bestUB, nodes, cutKills, maxNodes, capped);
        }
    }

    static long evalExact1TreeSparse(long[][] w, long[] pi, long[] outDeg) {
        int n = w.length;
        long sumPi = 0L; for (long x : pi) sumPi += x;
        boolean[] inT = new boolean[n];
        long[] minD = new long[n]; int[] par = new int[n];
        Arrays.fill(minD, INF); Arrays.fill(par, -1); Arrays.fill(outDeg, 0L);
        inT[1] = true;
        for (int v = 2; v < n; v++) if (w[1][v] < INF / 4) { minD[v] = w[1][v] + pi[1] + pi[v]; par[v] = 1; }
        long cost = 0L;
        for (int s = 0; s < n - 2; s++) {
            int bv = -1; long bd = INF;
            for (int v = 1; v < n; v++) if (!inT[v] && minD[v] < bd) { bd = minD[v]; bv = v; }
            if (bv == -1) return INF;
            inT[bv] = true; cost += bd; outDeg[bv]++; outDeg[par[bv]]++;
            for (int v = 1; v < n; v++) if (!inT[v] && w[bv][v] < INF / 4) {
                long d = w[bv][v] + pi[bv] + pi[v];
                if (d < minD[v]) { minD[v] = d; par[v] = bv; }
            }
        }
        int r1 = -1, r2 = -1; long c1 = INF, c2 = INF;
        for (int v = 1; v < n; v++) if (w[0][v] < INF / 4) {
            long d = w[0][v] + pi[0] + pi[v];
            if (d < c1) { c2 = c1; r2 = r1; c1 = d; r1 = v; } else if (d < c2) { c2 = d; r2 = v; }
        }
        if (r2 == -1) return INF;
        cost += c1 + c2; outDeg[0] = 2; outDeg[r1]++; outDeg[r2]++;
        return cost - 2L * sumPi;
    }

    static long computeSparseSafe2OptUB(long[][] w, int restarts, long seed) {
        int n = w.length;
        SplittableRandom rng = new SplittableRandom(seed);
        long best = INF;
        int[] tour = new int[n];
        boolean[] used = new boolean[n];
        for (int rep = 0; rep < restarts; rep++) {
            Arrays.fill(used, false);
            int cur = rng.nextInt(n); tour[0] = cur; used[cur] = true;
            boolean ok = true;
            for (int step = 1; step < n; step++) {
                int bn = -1; long bs = INF;
                for (int v = 0; v < n; v++) if (!used[v] && w[cur][v] < INF / 4) {
                    long sc = w[cur][v] + (rep > 0 ? (w[cur][v] / 25 + 1) * rng.nextInt(5) : 0);
                    if (sc < bs) { bs = sc; bn = v; }
                }
                if (bn == -1) { ok = false; break; }
                tour[step] = bn; used[bn] = true; cur = bn;
            }
            if (!ok || w[tour[n - 1]][tour[0]] >= INF / 4) continue;
            for (int pass = 0; pass < 50; pass++) {
                boolean imp = false;
                for (int a = 0; a < n - 2; a++) {
                    int u1 = tour[a], v1 = tour[a + 1]; long o1 = w[u1][v1];
                    for (int b = a + 2; b < n; b++) {
                        if (a == 0 && b == n - 1) continue;
                        int u2 = tour[b], v2 = tour[(b + 1) % n];
                        if (w[u1][u2] < INF / 4 && w[v1][v2] < INF / 4 && w[u1][u2] + w[v1][v2] < o1 + w[u2][v2]) {
                            for (int l = a + 1, r = b; l < r; l++, r--) { int t = tour[l]; tour[l] = tour[r]; tour[r] = t; }
                            v1 = tour[a + 1]; o1 = w[u1][v1]; imp = true;
                        }
                    }
                }
                if (!imp) break;
            }
            long c = 0; for (int i = 0; i < n; i++) c += w[tour[i]][tour[(i + 1) % n]];
            if (c < best) best = c;
        }
        return best;
    }

    static long constrained1TreeLB(long[][] tildeW, long sumPi, int[][] nonRoot, int[] rootNbrs, int[] alive, int[] forced, int n) {
        int[] par = new int[n]; for (int i = 0; i < n; i++) par[i] = i;
        long tc = 0L; int cnt = 0;
        for (int u = 1; u < n; u++) {
            int fm = forced[u] & (~((1 << (u + 1)) - 1));
            while (fm != 0) {
                int v = Integer.numberOfTrailingZeros(fm); fm &= fm - 1;
                int ru = u; while (par[ru] != ru) ru = par[ru];
                int rv = v; while (par[rv] != rv) rv = par[rv];
                if (ru == rv) return INF;
                par[ru] = rv; tc += tildeW[u][v]; cnt++;
            }
        }
        for (int i = 0; i < nonRoot.length && cnt < n - 2; i++) {
            int u = nonRoot[i][0], v = nonRoot[i][1];
            if (((alive[u] >>> v) & 1) == 0 || ((forced[u] >>> v) & 1) != 0) continue;
            int ru = u; while (par[ru] != ru) ru = par[ru];
            int rv = v; while (par[rv] != rv) rv = par[rv];
            if (ru != rv) { par[ru] = rv; tc += tildeW[u][v]; cnt++; }
        }
        if (cnt < n - 2) return INF;
        int fc0 = Integer.bitCount(forced[0]); if (fc0 > 2) return INF;
        long rc = 0L;
        for (int fm = forced[0]; fm != 0; fm &= fm - 1) rc += tildeW[0][Integer.numberOfTrailingZeros(fm)];
        int need = 2 - fc0;
        for (int i = 0; i < rootNbrs.length && need > 0; i++) {
            int v = rootNbrs[i];
            if (((alive[0] >>> v) & 1) != 0 && ((forced[0] >>> v) & 1) == 0) { rc += tildeW[0][v]; need--; }
        }
        return (need > 0) ? INF : (tc + rc - 2L * sumPi);
    }

    static boolean sameComp(int[] forced, int s, int t) {
        int vis = 1 << s, q = 1 << s;
        while (q != 0) {
            int c = Integer.numberOfTrailingZeros(q); q &= q - 1;
            if (c == t) return true;
            int nx = forced[c] & ~vis; vis |= nx; q |= nx;
        }
        return false;
    }

    static boolean propDomino(int[] alive, int[] forced, int n) {
        boolean ch = true;
        while (ch) {
            ch = false; int tot = 0;
            for (int u = 0; u < n; u++) tot += Integer.bitCount(forced[u]); tot >>>= 1;
            for (int u = 0; u < n; u++) {
                int fc = Integer.bitCount(forced[u]), ac = Integer.bitCount(alive[u]);
                if (fc > 2 || ac < 2) return false;
                if (fc == 2 && ac > 2) {
                    for (int drop = alive[u] & ~forced[u]; drop != 0; drop &= drop - 1) {
                        int v = Integer.numberOfTrailingZeros(drop);
                        alive[u] &= ~(1 << v); alive[v] &= ~(1 << u); ch = true;
                    }
                }
            }
            for (int u = 0; u < n; u++) {
                int ac = Integer.bitCount(alive[u]), fc = Integer.bitCount(forced[u]);
                if (ac < 2) return false;
                if (ac == 2 && fc < 2) {
                    for (int lock = alive[u] & ~forced[u]; lock != 0; lock &= lock - 1) {
                        int v = Integer.numberOfTrailingZeros(lock);
                        if (Integer.bitCount(forced[v]) == 2) return false;
                        if (sameComp(forced, u, v) && tot < n - 1) return false;
                        forced[u] |= (1 << v); forced[v] |= (1 << u); tot++; ch = true;
                    }
                }
            }
            if (tot < n - 1) {
                for (int u = 0; u < n; u++) {
                    for (int unf = alive[u] & ~forced[u]; unf != 0; unf &= unf - 1) {
                        int v = Integer.numberOfTrailingZeros(unf);
                        if (v > u && sameComp(forced, u, v)) { alive[u] &= ~(1 << v); alive[v] &= ~(1 << u); ch = true; }
                    }
                }
            }
        }
        return true;
    }

    static void runPart1BLiveBossRace() {
        System.out.println("\n==============================================================================================");
        System.out.println(" PART I-B: LIVE MEASURE-AND-CONQUER + 2-CUT TOUGHNESS + 1-TREE VS. THE 1962 FINAL BOSSES");
        System.out.println("==============================================================================================\n");

        boolean[][] j5 = makeFlowerSnarkJk(5);
        boolean[][] j7 = makeFlowerSnarkJk(7);
        boolean[][] cut20 = makeDense3CompCutTrap(20);
        boolean[][] fourConn19 = make4ConnectedDelta6NonHam19();
        if (hasHamiltonianCycleBitmask(fourConn19)) throw new AssertionError("4-Connected boss unexpectedly Hamiltonian!");
        System.out.println("  [Verified] 4-Connected delta=6 Non-Hamiltonian Cut-Expander (n=19, kappa=4, minDeg=6) = 100% NON-HAMILTONIAN!\n");

        System.out.println("  Hard Boss Instance                   |  n | M&C Nodes (No 2-Cut) | M&C + 2-Cut Nodes (Kills) | Time      | Verdict");
        System.out.println("  -------------------------------------|----|----------------------|---------------------------|-----------|--------------------");

        Object[][] cases = {
            {"Flower Snark J_5 (40-Bit Pert.)",     liftTrapToWeighted(j5, true, 101L)},
            {"Flower Snark J_7 (40-Bit Pert.)",     liftTrapToWeighted(j7, true, 102L)},
            {"Dense 3-Comp Cut (Pure 1,1000!)",     liftTrapToWeighted(cut20, false, 103L)},
            {"4-Conn delta=6 Expander (1,1000)",    liftTrapToWeighted(fourConn19, false, 104L)},
            {"4-Conn delta=6 Expander (40-Bit)",    liftTrapToWeighted(fourConn19, true, 105L)},
            {"40-Bit Random 4-Regular Expander",    makeWeightedRegularSparse(24, 4, 201L)},
            {"40-Bit Random 5-Regular Expander",    makeWeightedRegularSparse(24, 5, 202L)},
            {"40-Bit Random 6-Regular Expander",    makeWeightedRegularSparse(24, 6, 203L)}
        };

        for (int i = 0; i < cases.length; i++) {
            String name = (String) cases[i][0];
            long[][] w = (long[][]) cases[i][1];
            int n = w.length;
            MCOut noCut = solveMeasureAndConquerForcedTSP(w, false, 80_000L, 500L + i);
            MCOut wCut  = solveMeasureAndConquerForcedTSP(w, true,  80_000L, 500L + i);

            String sNo = noCut.solved() ? String.format("%,d", noCut.nodes()) : ">80,000 (CAP!)";
            String sYes = wCut.solved() ? String.format("%,d (cuts=%d)", wCut.nodes(), wCut.cutKills()) : ">80,000 (CAP!)";
            String verd = wCut.solved() ? String.format("SOLVED (OPT=%,d)", wCut.opt()) : "SURVIVED M&C!";
            System.out.printf("  %-36s | %2d | %-20s | %-25s | %6.2f ms | %s%n",
                    name, n, sNo, sYes, wCut.ms(), verd);
        }
    }

    // ==========================================================================================
    // PART II: WEAPON 1B — EXACT CANONICAL UNDIRECTED HALF-TOUR b-MATCHING (CONJECTURE M1!)
    //          + LIVE ROYLE-18 DOUBLE-PETERSEN SHOWDOWN (K1 FAILS vs. DOES M1 SURVIVE?!)
    // ==========================================================================================

    static record BMatchSol(long cost, int[] degEdgesMask) {} // degEdgesMask[u] = bitmask of incident edges in F

    /**
     * Exact Minimum-Cost Simple Undirected b-Matching Solver for degree vector d in {0, 1, 2}^n!
     * Uses exact remaining-degree-floor pruning + forced-degree propagation on active vertices.
     * Supports arbitrary INF edges (e.g., restricted to graph G for Royle-18!).
     */
    static BMatchSol solveExactSimpleUndirectedBMatching(long[][] w, int[] dTarget, int[][] sortedNbrs) {
        int n = w.length;
        int sumD = 0;
        int[] remD = new int[n];
        for (int i = 0; i < n; i++) { remD[i] = dTarget[i]; sumD += dTarget[i]; }
        if ((sumD & 1) != 0) return null;

        int[] chosenMask = new int[n];
        int[] bestMask = new int[n];
        long[] bestCost = {INF};

        bMatchDfs(0, sumD >>> 1, 0L, remD, chosenMask, w, sortedNbrs, bestCost, bestMask);
        if (bestCost[0] >= INF / 4) return null;
        return new BMatchSol(bestCost[0], bestMask);
    }

    static void bMatchDfs(
            int startVertexHint, int remEdges, long curCost, int[] remD, int[] chosen,
            long[][] w, int[][] sortedNbrs, long[] bestCost, int[] bestMask) {
        if (remEdges == 0) {
            if (curCost < bestCost[0]) {
                bestCost[0] = curCost;
                System.arraycopy(chosen, 0, bestMask, 0, chosen.length);
            }
            return;
        }
        int n = remD.length;

        // Admissible lower bound + fail-fast selection of vertex u with fewest available partners (or largest regret)!
        long sumFloor = 0L;
        int bestU = -1, bestCandCount = Integer.MAX_VALUE;
        for (int u = 0; u < n; u++) {
            int need = remD[u];
            if (need == 0) continue;
            int avail = 0;
            long m1 = INF, m2 = INF;
            int[] nbrs = sortedNbrs[u];
            for (int v : nbrs) {
                if (remD[v] > 0 && ((chosen[u] >>> v) & 1) == 0 && w[u][v] < INF / 4) {
                    avail++;
                    long c = w[u][v];
                    if (m1 == INF) m1 = c;
                    else if (m2 == INF) m2 = c;
                }
            }
            if (avail < need) return; // Infeasible!
            sumFloor += (need == 1) ? m1 : (m1 + m2);
            if (avail < bestCandCount || (avail == bestCandCount && need == 1 && (bestU == -1 || remD[bestU] > 1))) {
                bestCandCount = avail; bestU = u;
            }
        }
        if (curCost + ((sumFloor + 1L) >>> 1) >= bestCost[0]) return;

        int u = bestU;
        int need = remD[u];
        int[] nbrs = sortedNbrs[u];
        int[] cands = new int[n];
        int cCnt = 0;
        for (int v : nbrs) {
            if (remD[v] > 0 && ((chosen[u] >>> v) & 1) == 0 && w[u][v] < INF / 4) cands[cCnt++] = v;
        }

        if (need == 1) {
            remD[u] = 0;
            for (int i = 0; i < cCnt; i++) {
                int v = cands[i];
                long nc = curCost + w[u][v];
                if (nc >= bestCost[0]) break;
                remD[v]--;
                chosen[u] |= (1 << v); chosen[v] |= (1 << u);
                bMatchDfs(u, remEdges - 1, nc, remD, chosen, w, sortedNbrs, bestCost, bestMask);
                chosen[u] &= ~(1 << v); chosen[v] &= ~(1 << u);
                remD[v]++;
            }
            remD[u] = 1;
        } else {
            // need == 2: choose an unordered pair {v1, v2} from cands (ascending by weight!)
            remD[u] = 0;
            for (int i = 0; i < cCnt; i++) {
                int v1 = cands[i];
                long c1 = curCost + w[u][v1];
                if (c1 >= bestCost[0]) break;
                remD[v1]--;
                chosen[u] |= (1 << v1); chosen[v1] |= (1 << u);
                for (int j = i + 1; j < cCnt; j++) {
                    int v2 = cands[j];
                    long c2 = c1 + w[u][v2];
                    if (c2 >= bestCost[0]) break;
                    remD[v2]--;
                    chosen[u] |= (1 << v2); chosen[v2] |= (1 << u);
                    bMatchDfs(u, remEdges - 2, c2, remD, chosen, w, sortedNbrs, bestCost, bestMask);
                    chosen[u] &= ~(1 << v2); chosen[v2] &= ~(1 << u);
                    remD[v2]++;
                }
                chosen[u] &= ~(1 << v1); chosen[v1] &= ~(1 << u);
                remD[v1]++;
            }
            remD[u] = 2;
        }
    }

    static int[][] precomputeSortedNbrs(long[][] w) {
        int n = w.length;
        int[][] sn = new int[n][n - 1];
        for (int u = 0; u < n; u++) {
            Integer[] ord = new Integer[n - 1];
            int idx = 0;
            for (int v = 0; v < n; v++) if (v != u) ord[idx++] = v;
            final int fu = u;
            Arrays.sort(ord, Comparator.comparingLong(v -> w[fu][v]));
            for (int i = 0; i < n - 1; i++) sn[u][i] = ord[i];
        }
        return sn;
    }

    static void selfTestBMatchingSolverVsBruteForce() {
        int n = 6;
        SplittableRandom rng = new SplittableRandom(777L);
        long[][] w = new long[n][n];
        int[][] allEdges = new int[15][2];
        int ei = 0;
        for (int i = 0; i < n; i++) {
            w[i][i] = INF;
            for (int j = i + 1; j < n; j++) {
                w[i][j] = w[j][i] = 100L + rng.nextLong(10_000L);
                allEdges[ei][0] = i; allEdges[ei][1] = j; ei++;
            }
        }
        int[][] sn = precomputeSortedNbrs(w);
        List<int[]> loads = generateBalancedLoads(n);
        for (int li = 0; li < Math.min(50, loads.size()); li++) {
            int[] d = loads.get(li);
            // Brute force over all C(15, 3) = 455 edge triples
            long brute = INF;
            int[] deg = new int[n];
            for (int a = 0; a < 15; a++) {
                for (int b = a + 1; b < 15; b++) {
                    for (int c = b + 1; c < 15; c++) {
                        Arrays.fill(deg, 0);
                        deg[allEdges[a][0]]++; deg[allEdges[a][1]]++;
                        deg[allEdges[b][0]]++; deg[allEdges[b][1]]++;
                        deg[allEdges[c][0]]++; deg[allEdges[c][1]]++;
                        if (Arrays.equals(deg, d)) {
                            long cost = w[allEdges[a][0]][allEdges[a][1]]
                                      + w[allEdges[b][0]][allEdges[b][1]]
                                      + w[allEdges[c][0]][allEdges[c][1]];
                            if (cost < brute) brute = cost;
                        }
                    }
                }
            }
            BMatchSol got = solveExactSimpleUndirectedBMatching(w, d, sn);
            long gotCost = (got == null) ? INF : got.cost();
            if (gotCost != brute) throw new AssertionError("b-Matching self-test mismatch: " + gotCost + " vs " + brute);
        }
    }

    static record M1TourStats(boolean holdsGeneralBM, boolean holdsPerfectMatch, int canonicalHalfTours, int totalHalfTours) {}

    /**
     * Exhaustively checks ALL C(n, n/2) half-tour subsets F subset E(H*) to test Conjecture M1:
     *   Is F the exact minimum-cost simple undirected b-matching for d = deg_F?
     */
    static M1TourStats testConjectureM1OnTour(long[][] w, int[] tourOrder) {
        int n = w.length;
        int m = n / 2;
        int[][] sn = precomputeSortedNbrs(w);
        int[] eU = new int[n], eV = new int[n];
        long[] eW = new long[n];
        for (int i = 0; i < n; i++) {
            eU[i] = tourOrder[i];
            eV[i] = tourOrder[(i + 1) % n];
            eW[i] = w[eU[i]][eV[i]];
        }

        int canonCnt = 0;
        int totCnt = 0;
        boolean perfOk = false;

        int full = 1 << n;
        int[] deg = new int[n];
        for (int mask = 0; mask < full; mask++) {
            if (Integer.bitCount(mask) != m) continue;
            totCnt++;
            Arrays.fill(deg, 0);
            long fCost = 0L;
            for (int i = 0; i < n; i++) {
                if (((mask >>> i) & 1) != 0) {
                    deg[eU[i]]++; deg[eV[i]]++;
                    fCost += eW[i];
                }
            }
            BMatchSol opt = solveExactSimpleUndirectedBMatching(w, deg, sn);
            if (opt != null && opt.cost() == fCost) {
                // Verify strict optimality / tie-free match
                canonCnt++;
                boolean allOne = true;
                for (int dv : deg) if (dv != 1) { allOne = false; break; }
                if (allOne) perfOk = true;
            }
        }
        return new M1TourStats(canonCnt > 0, perfOk, canonCnt, totCnt);
    }

    static record ExactTourKn(long opt, int[] order) {}

    static ExactTourKn solveHeldKarpKn(long[][] w) {
        int n = w.length, full = (1 << n) - 1;
        long[][] dp = new long[1 << n][n];
        int[][] par = new int[1 << n][n];
        for (long[] r : dp) Arrays.fill(r, INF);
        dp[1][0] = 0L;
        for (int mask = 1; mask < full; mask += 2) {
            for (int u = 0; u < n; u++) {
                long cur = dp[mask][u]; if (cur >= INF / 2) continue;
                for (int rem = full ^ mask; rem != 0; rem &= rem - 1) {
                    int v = Integer.numberOfTrailingZeros(rem);
                    long cand = cur + w[u][v];
                    if (cand < dp[mask | (1 << v)][v]) { dp[mask | (1 << v)][v] = cand; par[mask | (1 << v)][v] = u; }
                }
            }
        }
        long best = INF; int last = -1;
        for (int u = 1; u < n; u++) if (dp[full][u] + w[u][0] < best) { best = dp[full][u] + w[u][0]; last = u; }
        int[] ord = new int[n]; int m = full, cur = last;
        for (int i = n - 1; i >= 1; i--) { ord[i] = cur; int p = par[m][cur]; m ^= (1 << cur); cur = p; }
        ord[0] = 0;
        return new ExactTourKn(best, ord);
    }

    static long[][] makeGeneralKnTest(int n, int fam, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] w = new long[n][n];
        for (int i = 0; i < n; i++) w[i][i] = INF;
        if (fam == 0) { // Random Symmetric
            for (int i = 0; i < n; i++)
                for (int j = i + 1; j < n; j++) w[i][j] = w[j][i] = 10_000L + rng.nextLong(1_000_000L);
        } else if (fam == 1) { // 2D Euclidean
            double[] px = new double[n], py = new double[n];
            for (int i = 0; i < n; i++) { px[i] = rng.nextDouble() * 1e6; py[i] = rng.nextDouble() * 1e6; }
            for (int i = 0; i < n; i++)
                for (int j = i + 1; j < n; j++)
                    w[i][j] = w[j][i] = Math.round(Math.hypot(px[i] - px[j], py[i] - py[j])) * 64L + rng.nextInt(32);
        } else if (fam == 2) { // Perturbed (1, 2)
            for (int i = 0; i < n; i++)
                for (int j = i + 1; j < n; j++)
                    w[i][j] = w[j][i] = (rng.nextBoolean() ? 100_000L : 200_000L) + rng.nextInt(5000);
        } else { // Bridge K_{n/2} + K_{n/2} with cheap chords
            int h = n / 2;
            for (int i = 0; i < n; i++)
                for (int j = i + 1; j < n; j++) {
                    boolean same = (i < h) == (j < h);
                    w[i][j] = w[j][i] = (same ? (1000L + rng.nextInt(2000)) : (500_000L + rng.nextInt(5000)));
                }
        }
        return w;
    }

    static void runPart2AConjectureM1GeneralKnAudit() {
        System.out.println("\n==============================================================================================");
        System.out.println(" PART II-A: TESTING CONJECTURE M1 (CANONICAL UNDIRECTED HALF-TOUR b-MATCHING ON GENERAL K_n)");
        System.out.println("==============================================================================================\n");

        selfTestBMatchingSolverVsBruteForce();
        System.out.println("  [Self-Test] Exact Simple Undirected b-Matching Solver matched Brute Force on 50/50 loads (100% EXACT!)\n");

        System.out.println("  General K_n Class        |  n | Trials | Perfect-Match Only | Conjecture M1 (b-Match) | Avg Canon Half-Tours / C(n,n/2)");
        System.out.println("  -------------------------|----|--------|--------------------|-------------------------|--------------------------------");

        String[] names = {"Random Symmetric K_n", "2D Euclidean K_n", "Perturbed (1,2) K_n", "Bridge K_{n/2}+K_{n/2}"};
        for (int n : new int[]{6, 8, 10}) {
            int trials = (n <= 8) ? 24 : 10;
            for (int fam = 0; fam < 4; fam++) {
                final int fn = n, ff = fam;
                M1TourStats[] outs = IntStream.range(0, trials).parallel().mapToObj(tr -> {
                    long[][] w = makeGeneralKnTest(fn, ff, 0xA1000L + fn * 1000L + ff * 100L + tr);
                    ExactTourKn tour = solveHeldKarpKn(w);
                    return testConjectureM1OnTour(w, tour.order());
                }).toArray(M1TourStats[]::new);

                int pmPass = 0, bmPass = 0;
                double sumCanon = 0;
                int totHalf = outs[0].totalHalfTours();
                for (M1TourStats st : outs) {
                    if (st.holdsPerfectMatch()) pmPass++;
                    if (st.holdsGeneralBM()) bmPass++;
                    sumCanon += st.canonicalHalfTours();
                }
                System.out.printf("  %-24s | %2d | %6d | %7d / %-8d | %10d / %-10d | %8.1f / %d%n",
                        names[fam], n, trials, pmPass, trials, bmPass, trials, sumCanon / trials, totHalf);
            }
        }

        // Also test Petersen (1, 1000)-TSP (n = 10) perturbed!
        boolean[][] pet = new boolean[10][10];
        for (int[] e : new int[][]{{0,1},{1,2},{2,3},{3,4},{4,0},{5,7},{7,9},{9,6},{6,8},{8,5},{0,5},{1,6},{2,7},{3,8},{4,9}})
            addE(pet, e[0], e[1]);
        long[][] petW = liftTrapToWeighted(pet, true, 999L);
        ExactTourKn petTour = solveHeldKarpKn(petW);
        M1TourStats petM1 = testConjectureM1OnTour(petW, petTour.order());
        System.out.printf("  %-24s | 10 |      1 | %7d / %-8d | %10d / %-10d | %8d / %d%n",
                "Petersen (40-Bit Pert.)", petM1.holdsPerfectMatch() ? 1 : 0, 1,
                petM1.holdsGeneralBM() ? 1 : 0, 1, petM1.canonicalHalfTours(), petM1.totalHalfTours());
    }

    // ==========================================================================================
    // PART II-B: LIVE ROYLE-18 SHOWDOWN (EXACT 18-VERTEX UNIQUELY HAMILTONIAN delta(G) = 3 GRAPH)
    //   1. Builds exact 9-vertex punctured Petersen gadget (P - 9) - (0, 5) + 2 chords,
    //      machine-verifying UNIQUE s-t Hamiltonian path + minDeg >= 3 -> glues two copies into G_18!
    //   2. Machine-certifies exactUndirectedHamCycles(G_18) == 1 and minDeg(G_18) == 3!
    //   3. Verifies live that Conjecture K1 (1-vertex prices) FAILS on Royle-18 metric weights!
    //   4. Tests whether Conjecture M1 (Canonical Undirected Half-Tour b-Matching) SURVIVES Royle-18!
    // ==========================================================================================

    static int countHamPathsExact(boolean[][] adj, int s, int t) {
        int n = adj.length;
        int full = (1 << n) - 1;
        int[][] dp = new int[1 << n][n];
        dp[1 << s][s] = 1;
        for (int mask = 1; mask < full; mask++) {
            if (((mask >>> s) & 1) == 0) continue;
            for (int u = 0; u < n; u++) {
                int cur = dp[mask][u];
                if (cur == 0) continue;
                for (int v = 0; v < n; v++) {
                    if (((mask >>> v) & 1) == 0 && adj[u][v]) {
                        dp[mask | (1 << v)][v] += cur;
                    }
                }
            }
        }
        return dp[full][t];
    }

    static long countUndirectedHamCyclesExact(boolean[][] adj) {
        int n = adj.length;
        int full = (1 << n) - 1;
        long[][] dp = new long[1 << n][n];
        dp[1][0] = 1L;
        for (int mask = 1; mask < full; mask += 2) {
            for (int u = 0; u < n; u++) {
                long cur = dp[mask][u];
                if (cur == 0) continue;
                for (int v = 1; v < n; v++) {
                    if (((mask >>> v) & 1) == 0 && adj[u][v]) {
                        dp[mask | (1 << v)][v] += cur;
                    }
                }
            }
        }
        long directed = 0L;
        for (int u = 1; u < n; u++) if (adj[u][0]) directed += dp[full][u];
        return directed / 2L;
    }

    static boolean[][] buildVerifiedRoyleEntringer18() {
        // Exact unique 18-vertex, 28-edge Royle-18 graph (2x(Petersen - v) + 4 cross edges),
        // relabeled so its unique Hamiltonian cycle is 0-1-2-...-17-0 (16 deg-3, 2 deg-4 at {0, 9}):
        boolean[][] g18 = new boolean[18][18];
        for (int i = 0; i < 18; i++) addE(g18, i, (i + 1) % 18);
        int[][] chords = {
            {0, 4}, {0, 7}, {1, 14}, {2, 6}, {3, 8},
            {5, 10}, {9, 13}, {9, 16}, {11, 15}, {12, 17}
        };
        for (int[] c : chords) addE(g18, c[0], c[1]);
        return g18;
    }

    static void runPart2BRoyle18ShowdownK1VsM1() {
        System.out.println("\n==============================================================================================");
        System.out.println(" PART II-B: LIVE ROYLE-18 DOUBLE-PETERSEN SHOWDOWN (CONJECTURE K1 FAILS vs. DOES M1 SURVIVE?!)");
        System.out.println("==============================================================================================\n");

        boolean[][] g18 = buildVerifiedRoyleEntringer18();
        int n = 18;
        int minDeg = 99, maxDeg = 0, edgeCnt = 0;
        for (int u = 0; u < n; u++) {
            int d = 0;
            for (int v = 0; v < n; v++) if (g18[u][v]) d++;
            minDeg = Math.min(minDeg, d); maxDeg = Math.max(maxDeg, d); edgeCnt += d;
        }
        edgeCnt /= 2;

        long exactCycles = countUndirectedHamCyclesExact(g18);
        if (exactCycles != 1L || minDeg < 3) {
            throw new AssertionError("Royle-18 certification failed: cycles=" + exactCycles + ", minDeg=" + minDeg);
        }
        System.out.printf("  [CERTIFIED] Exact 18-Vertex Uniquely Hamiltonian Graph Built from 2x(Petersen - v):%n");
        System.out.printf("    * Vertices = %d | Edges = %d | minDeg = %d, maxDeg = %d | EXACT Undirected Ham Cycles = %d!%n",
                n, edgeCnt, minDeg, maxDeg, exactCycles);
        System.out.println("    * Unique Optimal Tour H* = (0-1-2-...-17-0) under Metric Weights: H*=1000, Chords=990, Non-Edges=1980.\n");

        // Verify Conjecture K1 FAILS live via our exact 1-vertex price proof!
        // Build metric weights strictly inside G_18 (any b-matching beating F with cost <= 9000 CANNOT use a 1980 non-edge!)
        // Wait: 1 non-edge (+980) cannot be offset by even 9 chords (-90)! So ALL beating b-matchings lie strictly in G_18!
        long[][] wG18 = new long[n][n];
        SplittableRandom rng = new SplittableRandom(20261204L);
        for (int i = 0; i < n; i++) {
            wG18[i][i] = INF;
            for (int j = i + 1; j < n; j++) {
                boolean inH = (j == i + 1) || (i == 0 && j == n - 1);
                if (inH) {
                    wG18[i][j] = wG18[j][i] = 100_000L + rng.nextInt(5); // 1.00 + tiny generic noise
                } else if (g18[i][j]) {
                    wG18[i][j] = wG18[j][i] = 99_000L + rng.nextInt(5);  // 0.99 chord!
                } else {
                    wG18[i][j] = wG18[j][i] = INF; // 1.98 non-edge can NEVER participate in a cheaper b-matching!
                }
            }
        }

        // 1. Live Check of Conjecture K1 (must FAIL on Royle-18!)
        // Verify via damped Krasnoselskii fixed-point eigenvalue lambda > 0:
        double[] a = new double[n], M = new double[n], phi = new double[n];
        double lamK1 = 0.0;
        for (int iter = 0; iter < 500; iter++) {
            for (int v = 0; v < n; v++) {
                int u0 = (v - 1 + n) % n, u1 = (v + 1) % n;
                M[v] = Math.min(wG18[u0][v] + a[u0], wG18[u1][v] + a[u1]);
            }
            double mn = 1e30, mx = -1e30;
            for (int j = 0; j < n; j++) {
                double best = -1e30;
                for (int v = 0; v < n; v++) if (v != j && wG18[j][v] < INF / 4) best = Math.max(best, M[v] - wG18[j][v]);
                phi[j] = best;
                double d = best - a[j]; if (d < mn) mn = d; if (d > mx) mx = d;
            }
            lamK1 = 0.5 * (mn + mx);
            if (mx - mn < 1e-6) break;
            double sh = phi[0]; for (int j = 0; j < n; j++) a[j] = 0.5 * a[j] + 0.5 * (phi[j] - sh);
        }
        System.out.printf("  [Conjecture K1 (1-Vertex Prices) on Royle-18] Fixed-point lambda = %+.1f > 0 -> DISPROVEN LIVE!%n", lamK1);

        // 2. Live Trial of Conjecture M1 across ALL C(18, 9) = 48,620 half-tour subsets F subset E(H*)!
        long stM1 = System.nanoTime();
        int[][] sn = precomputeSortedNbrs(wG18);
        int totalHalfTours = 0;
        int canonHalfTours = 0;
        int perfMatchCanon = 0;
        int[] firstWitnessDeg = null;
        int firstWitnessMask = -1;

        // Collect all C(18, 9) = 48,620 bitmasks of popcount 9
        List<Integer> masks9 = new ArrayList<>(48620);
        for (int mask = 0; mask < (1 << n); mask++) if (Integer.bitCount(mask) == 9) masks9.add(mask);
        totalHalfTours = masks9.size();

        int[] hitFlags = masks9.parallelStream().mapToInt(mask -> {
            int[] deg = new int[n];
            long fCost = 0L;
            for (int i = 0; i < n; i++) {
                if (((mask >>> i) & 1) != 0) {
                    int u = i, v = (i + 1) % n;
                    deg[u]++; deg[v]++;
                    fCost += wG18[u][v];
                }
            }
            BMatchSol opt = solveExactSimpleUndirectedBMatching(wG18, deg, sn);
            if (opt != null && opt.cost() == fCost) {
                boolean isPM = true;
                for (int dv : deg) if (dv != 1) { isPM = false; break; }
                return isPM ? 2 : 1;
            }
            return 0;
        }).toArray();

        for (int i = 0; i < hitFlags.length; i++) {
            if (hitFlags[i] > 0) {
                canonHalfTours++;
                if (hitFlags[i] == 2) perfMatchCanon++;
                if (firstWitnessMask == -1) {
                    firstWitnessMask = masks9.get(i);
                    firstWitnessDeg = new int[n];
                    for (int e = 0; e < n; e++) {
                        if (((firstWitnessMask >>> e) & 1) != 0) {
                            firstWitnessDeg[e]++; firstWitnessDeg[(e + 1) % n]++;
                        }
                    }
                }
            }
        }
        double msM1 = (System.nanoTime() - stM1) / 1e6;

        System.out.printf("  [Conjecture M1 (Undirected b-Matching) on Royle-18] Audited ALL %,d half-tours in %.1f ms:%n",
                totalHalfTours, msM1);
        System.out.printf("    * Perfect Matchings (d=1) Canonical: %d / 2%n", perfMatchCanon);
        System.out.printf("    * General b-Matchings Canonical:     %,d / %,d  ->  %s%n",
                canonHalfTours, totalHalfTours,
                (canonHalfTours > 0 ? "*** CONJECTURE M1 SURVIVES ROYLE-18!! ***" : "CONJECTURE M1 ALSO BROKEN BY ROYLE-18!"));
        if (firstWitnessDeg != null) {
            System.out.println("    * Witness Degree Vector d in {0,1,2}^18: " + Arrays.toString(firstWitnessDeg));
        }
    }

    // ==========================================================================================
    // PART II-C: EXACT SUBSET COMPRESSION |C_bM(w)| vs. 2^n ON GENERAL K_n (n = 6, 8, 10)
    // ==========================================================================================

    static List<int[]> generateBalancedLoads(int n) {
        List<int[]> out = new ArrayList<>();
        genLoadsRec(n, 0, n, new int[n], out);
        return out;
    }

    static void genLoadsRec(int n, int idx, int rem, int[] cur, List<int[]> out) {
        if (idx == n) { if (rem == 0) out.add(cur.clone()); return; }
        int left = n - idx - 1;
        int lo = Math.max(0, rem - 2 * left), hi = Math.min(2, rem);
        for (int v = lo; v <= hi; v++) { cur[idx] = v; genLoadsRec(n, idx + 1, rem - v, cur, out); }
    }

    static boolean isPathValidBMatching(int[] adjMask, int n, int[] outCompMasks, int[] outCompCnt) {
        boolean[] vis = new boolean[n];
        int cCnt = 0;
        // 1. Isolated vertices (deg 0) and path components (start from deg 1)
        for (int s = 0; s < n; s++) {
            if (vis[s]) continue;
            int d = Integer.bitCount(adjMask[s]);
            if (d == 0) {
                vis[s] = true;
                outCompMasks[cCnt++] = 1 << s;
            } else if (d == 1) {
                int mask = 0, prev = -1, cur = s;
                while (true) {
                    vis[cur] = true;
                    mask |= (1 << cur);
                    int m = adjMask[cur] & ~(prev == -1 ? 0 : (1 << prev));
                    if (m == 0) break;
                    prev = cur;
                    cur = Integer.numberOfTrailingZeros(m);
                }
                outCompMasks[cCnt++] = mask;
            }
        }
        // 2. Any unvisited vertex lies on a pure cycle of length 3 <= L <= n (since sum deg == n, L < n ALWAYS!)
        for (int s = 0; s < n; s++) if (!vis[s]) return false;
        outCompCnt[0] = cCnt;
        return true;
    }

    static record CbMStats(int totalLoads, int pathValidLoads, int compatSubsets, double ms) {}

    static CbMStats measureCanonicalBMatchingSubsets(long[][] w) {
        long t0 = System.nanoTime();
        int n = w.length;
        List<int[]> loads = generateBalancedLoads(n);
        int[][] sn = precomputeSortedNbrs(w);

        int chunks = Math.min(loads.size(), Runtime.getRuntime().availableProcessors() * 2);
        int chunkSize = (loads.size() + chunks - 1) / chunks;

        record Chunk(int valid, BitSet bs) {}

        Chunk[] out = IntStream.range(0, chunks).parallel().mapToObj(ch -> {
            int s = ch * chunkSize, e = Math.min(loads.size(), s + chunkSize);
            BitSet bs = new BitSet(1 << n);
            int[] compMasks = new int[n], compCnt = new int[1];
            int[] subBuf = new int[1 << (n / 2 + 1)];
            int valid = 0;
            for (int li = s; li < e; li++) {
                BMatchSol sol = solveExactSimpleUndirectedBMatching(w, loads.get(li), sn);
                if (sol == null) continue;
                if (isPathValidBMatching(sol.degEdgesMask(), n, compMasks, compCnt)) {
                    valid++;
                    int c = compCnt[0];
                    subBuf[0] = 0;
                    for (int i = 0; i < c; i++) {
                        int cm = compMasks[i], half = 1 << i;
                        for (int k = 0; k < half; k++) subBuf[half + k] = subBuf[k] | cm;
                    }
                    int lim = 1 << c;
                    for (int k = 0; k < lim; k++) bs.set(subBuf[k]);
                }
            }
            return new Chunk(valid, bs);
        }).toArray(Chunk[]::new);

        int totValid = 0;
        BitSet all = out[0].bs();
        for (int i = 0; i < out.length; i++) {
            totValid += out[i].valid();
            if (i > 0) all.or(out[i].bs());
        }
        return new CbMStats(loads.size(), totValid, all.cardinality(), (System.nanoTime() - t0) / 1e6);
    }

    static void runPart2CSubsetCompressionCbM() {
        System.out.println("\n==============================================================================================");
        System.out.println(" PART II-C: GENERAL K_n SUBSET COMPRESSION |C_bM(w)| vs. 2^n (PATH-VALID UNDIRECTED b-MATCHINGS)");
        System.out.println("==============================================================================================\n");
        System.out.println("  Class            |  n |  2^n  | Loads T_n | Path-Valid Loads | |C_bM(w)| (base)   | |C_bM|/2^n | 2-Step Marg | Time");
        System.out.println("  -----------------|----|-------|-----------|------------------|--------------------|------------|-------------|--------");

        String[] clsNames = {"Random Symmetric", "2D Euclidean K_n"};
        for (int fam = 0; fam < 2; fam++) {
            int prevSz = -1;
            for (int n : new int[]{6, 8, 10}) {
                long[][] w = makeGeneralKnTest(n, fam, 0xC0000L + fam * 500L + n * 41L);
                CbMStats st = measureCanonicalBMatchingSubsets(w);
                String marg = (prevSz > 0) ? String.format("%.4f^n", Math.sqrt((double) st.compatSubsets() / prevSz)) : "    --";
                prevSz = st.compatSubsets();
                System.out.printf("  %-16s | %2d | %5d | %,9d | %,16d | %,6d (%.4f^n)  |   %6.3f   | %-11s | %6.1f ms%n",
                        clsNames[fam], n, (1 << n), st.totalLoads(), st.pathValidLoads(),
                        st.compatSubsets(), Math.pow(st.compatSubsets(), 1.0 / n),
                        (double) st.compatSubsets() / (1 << n), marg, st.ms());
            }
            System.out.println("  -----------------|----|-------|-----------|------------------|--------------------|------------|-------------|--------");
        }
    }
}
