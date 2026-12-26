import java.util.*;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;

/**
 * Project Chimera — Phase II TSP Offensive (Lab 3):
 *   THE MOMENT OF TRUTH FOR GENERAL NON-BIPARTITE K_n TSP (CONJECTURES K1 & K3)
 *
 * Part I  (Conjecture K1 Torture Chamber — Trying to BREAK K1!):
 *   1. Adversarial Graph Zoo: Petersen (1,1000)-TSP (n=10), 3-Component Cut Traps,
 *      Bridge K_3+K_3 & K_4+K_4 Traps with zero-cost internal chords, Triangular Prism,
 *      and Extreme Exponential-Weight Graphs.
 *   2. Asymmetric Directed TSP (ATSP, w_{ij} != w_{ji}): Tests whether symmetry
 *      w_{ij} == w_{ji} is mathematically essential to Conjecture K1!
 *   3. Multicore Hill-Climbing Counterexample Hunter (n = 5, 6, 7, 8):
 *      Explicitly mutates symmetric K_n weight matrices to MAXIMIZE the topical
 *      fixed-point eigenvalue lambda(Phi) — hunting for ANY counterexample (lambda > 0),
 *      double-checked by exact 2^n integer Floyd-Warshall certification!
 *
 * Part II (Path-Valid Filtering & Exact General-K_n Restricted DP, n = 6 .. 13):
 *   Filters canonical loopless assignments A_d: V -> V strictly to PATH-VALID
 *   subgraphs (max undirected degree <= 2, no short cycle 3 <= L < n — the ONLY
 *   assignments that can legally sit inside a Hamiltonian cycle H*!):
 *     - Measures Path-Valid Loads T_n^{valid}(w) vs. 2^n and T_n (~3^n)
 *     - Measures Path-Valid Compatible Subsets |C_gen^{valid}(w)| vs. 2^n
 *     - Measures Unique Path-Blocks B_n(w) and verifies our Exact General-K_n
 *       Path-Block Restricted DP against Held-Karp on Random, Euclidean, & Petersen!
 *
 * Compile & run: java ChimeraPhase2Lab3KnTruthTest.java
 */
public class ChimeraPhase2Lab3KnTruthTest {

    static final long INF = 1_000_000_000_000_000_000L / 4L;

    // =========================================================================
    // SHARED EXACT HELD-KARP (SYMMETRIC & ASYMMETRIC DIRECTED)
    // =========================================================================

    static record ExactTour(long optCost, int[] order) {}

    static ExactTour solveHeldKarpKn(long[][] w) {
        int n = w.length;
        int full = (1 << n) - 1;
        long[][] dp = new long[1 << n][n];
        int[][] parent = new int[1 << n][n];
        for (long[] row : dp) Arrays.fill(row, INF);
        dp[1][0] = 0L;

        for (int mask = 1; mask < full; mask += 2) {
            for (int u = 0; u < n; u++) {
                long cur = dp[mask][u];
                if (cur >= INF / 2) continue;
                for (int v = 1; v < n; v++) {
                    if ((mask & (1 << v)) == 0 && w[u][v] < INF / 2) {
                        int nm = mask | (1 << v);
                        long cand = cur + w[u][v];
                        if (cand < dp[nm][v]) {
                            dp[nm][v] = cand;
                            parent[nm][v] = u;
                        }
                    }
                }
            }
        }
        long best = INF;
        int bestLast = -1;
        for (int u = 1; u < n; u++) {
            if (dp[full][u] < INF / 2 && w[u][0] < INF / 2) {
                long cand = dp[full][u] + w[u][0];
                if (cand < best) { best = cand; bestLast = u; }
            }
        }
        int[] order = new int[n];
        int mask = full, curV = bestLast;
        for (int i = n - 1; i >= 1; i--) {
            order[i] = curV;
            int prev = parent[mask][curV];
            mask ^= (1 << curV);
            curV = prev;
        }
        order[0] = 0;
        return new ExactTour(best, order);
    }

    // =========================================================================
    // EXACT CONJECTURE K1 VERIFIER + TOPICAL EIGENVALUE lambda(Phi) COMPUTATION
    // =========================================================================

    static boolean isAssignmentPriceTightExact(long[][] w, int[] uChoice) {
        int n = w.length;
        long[][] d = new long[n][n];
        for (int i = 0; i < n; i++) {
            Arrays.fill(d[i], INF);
            d[i][i] = 0L;
        }
        // For every v, every j != v: a[u(v)] - a[j] <= w[j][v] - w[u(v)][v]
        for (int v = 0; v < n; v++) {
            int uv = uChoice[v];
            long wuv = w[uv][v];
            for (int j = 0; j < n; j++) {
                if (j == v) continue;
                long edgeW = w[j][v] - wuv;
                if (edgeW < d[j][uv]) d[j][uv] = edgeW;
            }
        }
        for (int k = 0; k < n; k++) {
            for (int i = 0; i < n; i++) {
                long dik = d[i][k];
                if (dik >= INF / 2) continue;
                for (int j = 0; j < n; j++) {
                    long dkj = d[k][j];
                    if (dkj >= INF / 2) continue;
                    long cand = dik + dkj;
                    if (cand < d[i][j]) d[i][j] = cand;
                }
            }
            if (d[k][k] < 0) return false;
        }
        for (int i = 0; i < n; i++) if (d[i][i] < 0) return false;

        // Explicit witness check
        long[] a = new long[n];
        for (int x = 0; x < n; x++) {
            long mn = 0L;
            for (int i = 0; i < n; i++) if (d[i][x] < mn) mn = d[i][x];
            a[x] = mn;
        }
        for (int v = 0; v < n; v++) {
            int uv = uChoice[v];
            long lhs = w[uv][v] + a[uv];
            for (int j = 0; j < n; j++) {
                if (j != v && lhs > w[j][v] + a[j]) {
                    throw new AssertionError("Witness verification bug!");
                }
            }
        }
        return true;
    }

    /**
     * Computes exact topical fixed-point eigenvalue lambda(Phi) via damped Krasnoselskii
     * iteration: lambda <= 0 <=> Conjecture K1 holds (with exact 2^n fallback check!).
     */
    static record K1Audit(boolean passesExact, double lambdaEstimate, int[] tightChoice) {}

    static K1Audit auditConjectureK1Exact(long[][] w, int[] tourOrder, boolean directedOnePredOnly) {
        int n = w.length;
        int[][] nbr = new int[n][2];
        for (int i = 0; i < n; i++) {
            int v = tourOrder[i];
            nbr[v][0] = tourOrder[(i - 1 + n) % n]; // predecessor in directed cycle
            nbr[v][1] = tourOrder[(i + 1) % n];     // successor in directed cycle
        }

        if (directedOnePredOnly) {
            int[] pred = new int[n];
            for (int v = 0; v < n; v++) pred[v] = nbr[v][0];
            boolean ok = isAssignmentPriceTightExact(w, pred);
            return new K1Audit(ok, ok ? 0.0 : 1.0, ok ? pred : null);
        }

        double[] a = new double[n];
        double[] M = new double[n];
        double[] phi = new double[n];
        double lam = 0.0;

        for (int iter = 0; iter < 500; iter++) {
            for (int v = 0; v < n; v++) {
                int u0 = nbr[v][0], u1 = nbr[v][1];
                M[v] = Math.min(w[u0][v] + a[u0], w[u1][v] + a[u1]);
            }
            double minD = Double.POSITIVE_INFINITY, maxD = Double.NEGATIVE_INFINITY;
            for (int j = 0; j < n; j++) {
                double mx = Double.NEGATIVE_INFINITY;
                for (int v = 0; v < n; v++) {
                    if (v != j) mx = Math.max(mx, M[v] - w[j][v]);
                }
                phi[j] = mx;
                double diff = mx - a[j];
                if (diff < minD) minD = diff;
                if (diff > maxD) maxD = diff;
            }
            lam = 0.5 * (minD + maxD);
            if (maxD - minD < 1e-6) break;
            double shift = phi[0];
            for (int j = 0; j < n; j++) a[j] = 0.5 * a[j] + 0.5 * (phi[j] - shift);
        }

        if (lam <= 1e-4) {
            int[] uChoice = new int[n];
            for (int v = 0; v < n; v++) {
                int u0 = nbr[v][0], u1 = nbr[v][1];
                uChoice[v] = (w[u0][v] + a[u0] <= w[u1][v] + a[u1]) ? u0 : u1;
            }
            if (isAssignmentPriceTightExact(w, uChoice)) {
                return new K1Audit(true, lam, uChoice);
            }
        }

        // Exact exhaustive 2^n check (zero false negatives OR false positives!)
        int[] uChoice = new int[n];
        for (int mask = 0; mask < (1 << n); mask++) {
            for (int v = 0; v < n; v++) uChoice[v] = nbr[v][(mask >>> v) & 1];
            if (isAssignmentPriceTightExact(w, uChoice)) {
                return new K1Audit(true, lam, uChoice);
            }
        }
        return new K1Audit(false, lam, null);
    }

    // =========================================================================
    // PART I: ADVERSARIAL GRAPH ZOO + ATSP + HILL-CLIMBING COUNTEREXAMPLE HUNT
    // =========================================================================

    static long[][] fromUnweightedTrap(boolean[][] adj, long inW, long outW, long seed) {
        int n = adj.length;
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] w = new long[n][n];
        for (int i = 0; i < n; i++) {
            w[i][i] = INF;
            for (int j = i + 1; j < n; j++) {
                long base = adj[i][j] ? inW : outW;
                long val = base * 4096L + rng.nextInt(512);
                w[i][j] = w[j][i] = val;
            }
        }
        return w;
    }

    static boolean[][] makePetersenAdj() {
        boolean[][] a = new boolean[10][10];
        int[][] es = {
                {0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0},
                {5, 7}, {7, 9}, {9, 6}, {6, 8}, {8, 5},
                {0, 5}, {1, 6}, {2, 7}, {3, 8}, {4, 9}
        };
        for (int[] e : es) a[e[0]][e[1]] = a[e[1]][e[0]] = true;
        return a;
    }

    static boolean[][] makePrismAdj6() {
        boolean[][] a = new boolean[6][6];
        int[][] es = {{0, 1}, {1, 2}, {2, 0}, {3, 4}, {4, 5}, {5, 3}, {0, 3}, {1, 4}, {2, 5}};
        for (int[] e : es) a[e[0]][e[1]] = a[e[1]][e[0]] = true;
        return a;
    }

    static boolean[][] makeCut3Adj10() {
        boolean[][] a = new boolean[10][10];
        for (int[] clq : new int[][]{{0, 1, 2, 3, 4}, {0, 1, 5, 6}, {0, 1, 7, 8, 9}})
            for (int x : clq) for (int y : clq) if (x != y) a[x][y] = true;
        return a;
    }

    /** Two K_4 islands with cheap internal chords + expensive bridges (hardest cut trap!). */
    static long[][] makeBridgeChordTrap8(long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] w = new long[8][8];
        for (int i = 0; i < 8; i++) {
            w[i][i] = INF;
            for (int j = i + 1; j < 8; j++) {
                boolean same = (i < 4) == (j < 4);
                long base = same ? (10L + rng.nextInt(40)) : (100_000L + rng.nextInt(500));
                w[i][j] = w[j][i] = base * 1024L + rng.nextInt(128);
            }
        }
        // Slash one diagonal in each island to super-cheap!
        w[0][2] = w[2][0] = 100L + rng.nextInt(50);
        w[4][6] = w[6][4] = 100L + rng.nextInt(50);
        return w;
    }

    /** Extreme exponential scales: w_{ij} = 2^{rand(0..35)} (huge dynamic range!). */
    static long[][] makeExponentialScaleKn(int n, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] w = new long[n][n];
        for (int i = 0; i < n; i++) {
            w[i][i] = INF;
            for (int j = i + 1; j < n; j++) {
                long val = (1L << rng.nextInt(34)) + rng.nextInt(1024);
                w[i][j] = w[j][i] = val;
            }
        }
        return w;
    }

    /** Asymmetric Directed TSP (w[i][j] != w[j][i]). */
    static long[][] makeAsymmetricATSP(int n, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] w = new long[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                w[i][j] = (i == j) ? INF : (1L + rng.nextLong(1_000_000L));
            }
        }
        return w;
    }

    static void printCounterexample(String tag, long[][] w, ExactTour tour, double lam) {
        int n = w.length;
        System.out.printf("  *** COUNTEREXAMPLE FOUND [%s, n=%d, OPT=%,d, lambda=%.2f]! ***%n",
                tag, n, tour.optCost(), lam);
        System.out.print("      Optimal Tour H*: ");
        for (int i = 0; i < n; i++) System.out.print(tour.order()[i] + (i + 1 < n ? "-" : "-" + tour.order()[0]));
        System.out.println();
        for (int i = 0; i < n; i++) {
            System.out.print("      row " + i + ": ");
            for (int j = 0; j < n; j++) {
                System.out.printf("%9s ", (i == j) ? "INF" : Long.toString(w[i][j]));
            }
            System.out.println();
        }
    }

    static void runPart1K1TortureChamber() {
        System.out.println("==============================================================================================");
        System.out.println(" PART I: CONJECTURE K1 TORTURE CHAMBER — ADVERSARIAL ZOO, ATSP & HILL-CLIMB COUNTEREXAMPLE HUNT");
        System.out.println("==============================================================================================\n");

        // 1. Adversarial Symmetric Graph Zoo
        System.out.println("--- 1A. ADVERSARIAL SYMMETRIC K_n GRAPH ZOO (ZERO MERCY!) ---");
        String[] zooNames = {
                "Petersen (1,1000)-TSP (n=10)",
                "3-Comp Cut Trap (1,1000) (n=10)",
                "Triangular Prism (1,1000) (n=6)",
                "Bridge K_4+K_4 Cheap Chords (n=8)",
                "Exponential 2^34 Scales (n=8)",
                "Exponential 2^34 Scales (n=10)"
        };
        int[] zooTrials = {40, 40, 40, 60, 60, 40};
        boolean[][] pet = makePetersenAdj(), cut10 = makeCut3Adj10(), prism6 = makePrismAdj6();

        for (int zi = 0; zi < zooNames.length; zi++) {
            final int fzi = zi;
            int trials = zooTrials[zi];
            AtomicInteger fails = new AtomicInteger();
            long[][][] firstCeW = new long[1][][];
            ExactTour[] firstCeTour = new ExactTour[1];
            double[] firstCeLam = new double[1];

            double maxLamSeen = IntStream.range(0, trials).parallel().mapToDouble(tr -> {
                long seed = 0x20000L + fzi * 1000L + tr;
                long[][] w = switch (fzi) {
                    case 0 -> fromUnweightedTrap(pet, 1L, 1000L, seed);
                    case 1 -> fromUnweightedTrap(cut10, 1L, 1000L, seed);
                    case 2 -> fromUnweightedTrap(prism6, 1L, 1000L, seed);
                    case 3 -> makeBridgeChordTrap8(seed);
                    case 4 -> makeExponentialScaleKn(8, seed);
                    default -> makeExponentialScaleKn(10, seed);
                };
                ExactTour tour = solveHeldKarpKn(w);
                K1Audit aud = auditConjectureK1Exact(w, tour.order(), false);
                if (!aud.passesExact()) {
                    if (fails.getAndIncrement() == 0) {
                        firstCeW[0] = w;
                        firstCeTour[0] = tour;
                        firstCeLam[0] = aud.lambdaEstimate();
                    }
                }
                return aud.lambdaEstimate();
            }).max().orElse(-1e30);

            System.out.printf("  %-35s | %2d/%2d PASS | fails=%2d | maxLambda=%10.2f%n",
                    zooNames[zi], trials - fails.get(), trials, fails.get(), maxLamSeen);
            if (fails.get() > 0 && firstCeW[0] != null) {
                printCounterexample(zooNames[zi], firstCeW[0], firstCeTour[0], firstCeLam[0]);
            }
        }

        // 2. Asymmetric Directed TSP (ATSP) Test — Is Symmetry w_{ij} == w_{ji} Essential?
        System.out.println("\n--- 1B. ASYMMETRIC DIRECTED TSP (ATSP, w_{ij} != w_{ji}) — SYMMETRY NECESSITY CHECK ---");
        for (int n : new int[]{6, 7, 8}) {
            int trials = 100;
            AtomicInteger passPredOnly = new AtomicInteger();
            AtomicInteger passEitherDir = new AtomicInteger();
            IntStream.range(0, trials).parallel().forEach(tr -> {
                long[][] w = makeAsymmetricATSP(n, 0xA7590L + n * 1000L + tr);
                ExactTour tour = solveHeldKarpKn(w);
                if (auditConjectureK1Exact(w, tour.order(), true).passesExact()) passPredOnly.incrementAndGet();
                if (auditConjectureK1Exact(w, tour.order(), false).passesExact()) passEitherDir.incrementAndGet();
            });
            System.out.printf("  ATSP n=%d (%3d trials) | Directed-Pred Only: %3d/%3d PASS | Undirected 2-Nbrs: %3d/%3d PASS%n",
                    n, trials, passPredOnly.get(), trials, passEitherDir.get(), trials);
        }

        // 3. Multicore Hill-Climbing Counterexample Hunter for Symmetric K_n (Maximizing lambda(Phi)!)
        System.out.println("\n--- 1C. MULTICORE HILL-CLIMBING COUNTEREXAMPLE HUNTER FOR SYMMETRIC K_n (MAXIMIZING lambda) ---");
        int[] hcSizes = {5, 6, 7, 8};
        int[] hcRestarts = {24, 24, 20, 12};
        int[] hcSteps = {300, 300, 220, 100};

        for (int idx = 0; idx < hcSizes.length; idx++) {
            final int n = hcSizes[idx];
            final int restarts = hcRestarts[idx];
            final int steps = hcSteps[idx];
            long t0 = System.nanoTime();
            AtomicInteger ceCount = new AtomicInteger();
            long[][][] ceW = new long[1][][];
            ExactTour[] ceTour = new ExactTour[1];
            double[] ceLam = new double[1];

            double bestLam = IntStream.range(0, restarts).parallel().mapToDouble(rep -> {
                SplittableRandom rng = new SplittableRandom(0x4111CL + n * 997L + rep * 37L);
                // Initialize symmetric weights in [1000 .. 100000]
                long[][] w = new long[n][n];
                for (int i = 0; i < n; i++) {
                    w[i][i] = INF;
                    for (int j = i + 1; j < n; j++) {
                        long v = 1000L + rng.nextInt(99_000);
                        w[i][j] = w[j][i] = v;
                    }
                }
                ExactTour curTour = solveHeldKarpKn(w);
                K1Audit curAud = auditConjectureK1Exact(w, curTour.order(), false);
                double curScore = curAud.lambdaEstimate();
                if (!curAud.passesExact() && ceCount.getAndIncrement() == 0) {
                    ceW[0] = cloneMat(w); ceTour[0] = curTour; ceLam[0] = curScore;
                }

                for (int st = 0; st < steps; st++) {
                    if (ceCount.get() > 0) break; // Found verified counterexample!
                    int i = rng.nextInt(n);
                    int j = rng.nextInt(n - 1);
                    if (j >= i) j++;
                    long oldVal = w[i][j];
                    long newVal = (rng.nextInt(3) == 0)
                            ? (1000L + rng.nextInt(99_000))
                            : Math.max(1000L, Math.min(100_000L, oldVal + rng.nextLong(-25_000, 25_001)));
                    w[i][j] = w[j][i] = newVal;

                    ExactTour nxtTour = solveHeldKarpKn(w);
                    K1Audit nxtAud = auditConjectureK1Exact(w, nxtTour.order(), false);
                    double nxtScore = nxtAud.lambdaEstimate();

                    if (!nxtAud.passesExact()) {
                        if (ceCount.getAndIncrement() == 0) {
                            ceW[0] = cloneMat(w); ceTour[0] = nxtTour; ceLam[0] = nxtScore;
                        }
                        return nxtScore;
                    }
                    // Accept if lambda increases (pushes closer to 0+) OR 10% simulated-annealing hop
                    if (nxtScore >= curScore || rng.nextInt(10) == 0) {
                        curScore = nxtScore;
                    } else {
                        w[i][j] = w[j][i] = oldVal;
                    }
                }
                return curScore;
            }).max().orElse(-1e30);

            double ms = (System.nanoTime() - t0) / 1e6;
            System.out.printf("  Symmetric K_%d | %,5d mutations | counterexamples=%d | maxLambda=%9.2f | %6.1f ms%n",
                    n, restarts * steps, ceCount.get(), bestLam, ms);
            if (ceCount.get() > 0 && ceW[0] != null) {
                printCounterexample("HillClimber K_" + n, ceW[0], ceTour[0], ceLam[0]);
            }
        }
        System.out.println();
    }

    static long[][] cloneMat(long[][] A) {
        long[][] B = new long[A.length][];
        for (int i = 0; i < A.length; i++) B[i] = A[i].clone();
        return B;
    }

    // =========================================================================
    // PART II: PATH-VALID FILTERING OF GENERAL K_n CANONICAL ASSIGNMENTS (n = 6..13)
    //          + EXACT PATH-BLOCK RESTRICTED DP VERIFICATION!
    // =========================================================================

    static int[] solveCanonicalLoopless(long[][] cost, int[] load) {
        int n = cost.length;
        int[] slotToL = new int[n];
        int sIdx = 0;
        for (int l = 0; l < n; l++)
            for (int c = 0; c < load[l]; c++) slotToL[sIdx++] = l;

        long[] u = new long[n + 1], v = new long[n + 1];
        int[] p = new int[n + 1], way = new int[n + 1];
        long[] minv = new long[n + 1];
        boolean[] used = new boolean[n + 1];

        for (int i = 1; i <= n; i++) {
            p[0] = i;
            int j0 = 0;
            Arrays.fill(minv, INF);
            Arrays.fill(used, false);
            do {
                used[j0] = true;
                int i0 = p[j0];
                int lNode = slotToL[i0 - 1];
                long[] costRow = cost[lNode];
                long delta = INF;
                int j1 = 0;
                for (int j = 1; j <= n; j++) {
                    if (!used[j]) {
                        long w = costRow[j - 1];
                        long cur = (w >= INF / 2) ? INF : (w - u[i0] - v[j]);
                        if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                        if (minv[j] < delta) { delta = minv[j]; j1 = j; }
                    }
                }
                if (delta >= INF / 2) return null;
                for (int j = 0; j <= n; j++) {
                    if (used[j]) { u[p[j]] += delta; v[j] -= delta; }
                    else minv[j] -= delta;
                }
                j0 = j1;
            } while (p[j0] != 0);
            do {
                int j1 = way[j0]; p[j0] = p[j1]; j0 = j1;
            } while (j0 != 0);
        }

        int[] assign = new int[n];
        for (int r = 0; r < n; r++) {
            int l = slotToL[p[r + 1] - 1];
            if (cost[l][r] >= INF / 2) return null;
            assign[r] = l;
        }
        return assign;
    }

    static List<int[]> generateBalancedLoads(int n) {
        List<int[]> res = new ArrayList<>();
        genLoadsRec(n, 0, n, new int[n], res);
        return res;
    }

    static void genLoadsRec(int n, int idx, int rem, int[] cur, List<int[]> out) {
        if (idx == n) { if (rem == 0) out.add(cur.clone()); return; }
        int left = n - idx - 1;
        int lo = Math.max(0, rem - 2 * left);
        int hi = Math.min(2, rem);
        for (int v = lo; v <= hi; v++) { cur[idx] = v; genLoadsRec(n, idx + 1, rem - v, cur, out); }
    }

    static record PathBlock(int mask, int end1, int end2, long internalCost) {}

    /**
     * Checks if undirected graph E(assign) is a legal subgraph of SOME Hamiltonian cycle:
     *   - Every vertex has undirected degree <= 2
     *   - Zero undirected cycles of length 3 <= L < n
     * If valid, outputs the list of path components (or signals fullHamCycle = true!).
     */
    static boolean extractPathValidBlocks(
            int[] assign, long[][] w, int[] outCompMasks, int[] outCompCount,
            List<PathBlock> outBlocks, long[] outFullCycleCost) {
        int n = assign.length;
        int[] nbr0 = new int[n];
        int[] nbr1 = new int[n];
        int[] deg = new int[n];
        Arrays.fill(nbr0, -1);
        Arrays.fill(nbr1, -1);

        // Deduplicate bidirectional 2-cycles {u, v} into ONE undirected edge!
        for (int v = 0; v < n; v++) {
            int u = assign[v];
            if (u == v) return false;
            boolean already = (nbr0[v] == u || nbr1[v] == u);
            if (!already) {
                if (deg[v] == 2 || deg[u] == 2) return false; // Undirected degree >= 3 -> INVALID!
                if (deg[v] == 0) nbr0[v] = u; else nbr1[v] = u;
                deg[v]++;
                if (deg[u] == 0) nbr0[u] = v; else nbr1[u] = v;
                deg[u]++;
            }
        }

        boolean[] vis = new boolean[n];
        int cCnt = 0;

        // First trace all paths (starting from degree-1 endpoints)
        for (int s = 0; s < n; s++) {
            if (vis[s] || deg[s] != 1) continue;
            int mask = 0;
            long cost = 0L;
            int prev = -1, cur = s;
            while (true) {
                vis[cur] = true;
                mask |= (1 << cur);
                int nxt = (nbr0[cur] != prev) ? nbr0[cur] : nbr1[cur];
                if (nxt == -1) break;
                cost += w[cur][nxt];
                prev = cur;
                cur = nxt;
            }
            outCompMasks[cCnt++] = mask;
            if (outBlocks != null) {
                int e1 = Math.min(s, cur), e2 = Math.max(s, cur);
                outBlocks.add(new PathBlock(mask, e1, e2, cost));
            }
        }

        // Any remaining unvisited vertex MUST lie on a pure undirected cycle!
        for (int s = 0; s < n; s++) {
            if (vis[s]) continue;
            int len = 0;
            long cost = 0L;
            int prev = -1, cur = s;
            while (!vis[cur]) {
                vis[cur] = true;
                len++;
                int nxt = (nbr0[cur] != prev) ? nbr0[cur] : nbr1[cur];
                cost += w[cur][nxt];
                prev = cur;
                cur = nxt;
            }
            if (len < n) {
                return false; // Short undirected cycle of length 3 <= len < n -> INVALID!
            }
            // Full Hamiltonian cycle discovered directly inside A_d!
            outCompMasks[cCnt++] = (1 << n) - 1;
            if (outFullCycleCost != null && cost < outFullCycleCost[0]) outFullCycleCost[0] = cost;
        }

        outCompCount[0] = cCnt;
        return true;
    }

    static record PathValidAnalysis(
            int totalLoads,
            int validLoads,
            int rawCompatSize,
            int validCompatSize,
            int uniquePathBlocks,
            long directCycleCost,
            BitSet validCompatMask,
            Map<Long, Long> blockMinCost,
            double ms) {}

    static PathValidAnalysis analyzePathValidKn(long[][] w, boolean collectBlocks) {
        long t0 = System.nanoTime();
        int n = w.length;
        List<int[]> loads = generateBalancedLoads(n);
        int numLoads = loads.size();
        int chunks = Math.min(numLoads, Math.max(1, Runtime.getRuntime().availableProcessors() * 2));
        int chunkSize = (numLoads + chunks - 1) / chunks;

        record ChunkOut(
                int validLoads, BitSet rawBs, BitSet validBs,
                Map<Long, Long> blocks, long minFullCycle) {}

        ChunkOut[] outs = IntStream.range(0, chunks).parallel().mapToObj(ch -> {
            int start = ch * chunkSize;
            int end = Math.min(numLoads, start + chunkSize);
            BitSet rawBs = new BitSet(1 << n);
            BitSet validBs = new BitSet(1 << n);
            Map<Long, Long> bMap = collectBlocks ? new HashMap<>() : null;
            long[] fullCyc = {INF};

            int[] parent = new int[n], rootMask = new int[n], compMasks = new int[n];
            int[] subBuf = new int[1 << Math.min(n, 16)];
            int[] validCompMasks = new int[n], validCompCnt = new int[1];
            List<PathBlock> tmpBlocks = collectBlocks ? new ArrayList<>() : null;
            int validCnt = 0;

            for (int li = start; li < end; li++) {
                int[] assign = solveCanonicalLoopless(w, loads.get(li));
                if (assign == null) continue;

                // 1. Raw compatible subsets (all weak components)
                for (int i = 0; i < n; i++) { parent[i] = i; rootMask[i] = 0; }
                for (int v = 0; v < n; v++) {
                    int a = v, b = assign[v];
                    while (parent[a] != a) a = parent[a];
                    while (parent[b] != b) b = parent[b];
                    if (a != b) parent[a] = b;
                }
                for (int v = 0; v < n; v++) {
                    int r = v; while (parent[r] != r) r = parent[r];
                    rootMask[r] |= (1 << v);
                }
                int cCnt = 0;
                for (int i = 0; i < n; i++) if (rootMask[i] != 0) compMasks[cCnt++] = rootMask[i];
                subBuf[0] = 0;
                for (int i = 0; i < cCnt; i++) {
                    int cm = compMasks[i], half = 1 << i;
                    for (int s = 0; s < half; s++) subBuf[half + s] = subBuf[s] | cm;
                }
                for (int s = 0; s < (1 << cCnt); s++) rawBs.set(subBuf[s]);

                // 2. Strictly Path-Valid filtering (max undirected deg <= 2, no short cycle!)
                if (tmpBlocks != null) tmpBlocks.clear();
                if (extractPathValidBlocks(assign, w, validCompMasks, validCompCnt, tmpBlocks, fullCyc)) {
                    validCnt++;
                    int vc = validCompCnt[0];
                    subBuf[0] = 0;
                    for (int i = 0; i < vc; i++) {
                        int cm = validCompMasks[i], half = 1 << i;
                        for (int s = 0; s < half; s++) subBuf[half + s] = subBuf[s] | cm;
                    }
                    for (int s = 0; s < (1 << vc); s++) validBs.set(subBuf[s]);
                    if (bMap != null) {
                        for (PathBlock pb : tmpBlocks) {
                            long key = (((long) pb.mask()) << 10) | ((long) pb.end1() << 5) | pb.end2();
                            bMap.merge(key, pb.internalCost(), Math::min);
                        }
                    }
                }
            }
            return new ChunkOut(validCnt, rawBs, validBs, bMap, fullCyc[0]);
        }).toArray(ChunkOut[]::new);

        int totValid = 0;
        BitSet allRaw = outs[0].rawBs();
        BitSet allValid = outs[0].validBs();
        Map<Long, Long> allBlocks = collectBlocks ? new HashMap<>() : null;
        long minCyc = INF;
        for (int i = 0; i < outs.length; i++) {
            totValid += outs[i].validLoads();
            if (i > 0) { allRaw.or(outs[i].rawBs()); allValid.or(outs[i].validBs()); }
            if (outs[i].minFullCycle() < minCyc) minCyc = outs[i].minFullCycle();
            if (collectBlocks) {
                for (var e : outs[i].blocks().entrySet()) allBlocks.merge(e.getKey(), e.getValue(), Math::min);
            }
        }
        return new PathValidAnalysis(
                numLoads, totValid, allRaw.cardinality(), allValid.cardinality(),
                collectBlocks ? allBlocks.size() : -1, minCyc, allValid, allBlocks,
                (System.nanoTime() - t0) / 1e6);
    }

    /**
     * Exact General-K_n Path-Block Restricted Held-Karp DP!
     * Uses ONLY subsets U in C_gen^{valid}(w) and ONLY canonical path-blocks P from A_d!
     * Anchors the tour at the block containing vertex 0, tracks (U, startEnd, curEnd),
     * and closes curEnd -> startEnd at U = fullMask.
     */
    static long solveGeneralKnPathBlockDP(long[][] w, PathValidAnalysis pv) {
        int n = w.length;
        int full = (1 << n) - 1;
        long best = pv.directCycleCost();

        List<PathBlock> startBlocks = new ArrayList<>();
        List<PathBlock> otherBlocks = new ArrayList<>();
        for (var entry : pv.blockMinCost().entrySet()) {
            long key = entry.getKey();
            int mask = (int) (key >>> 10);
            int e1 = (int) ((key >>> 5) & 31L);
            int e2 = (int) (key & 31L);
            PathBlock pb = new PathBlock(mask, e1, e2, entry.getValue());
            if ((mask & 1) != 0) startBlocks.add(pb);
            else otherBlocks.add(pb);
        }

        // Index all valid masks containing vertex 0, grouped by popcount
        @SuppressWarnings("unchecked")
        List<Integer>[] byPop = new ArrayList[n + 1];
        for (int p = 0; p <= n; p++) byPop[p] = new ArrayList<>();
        int[] maskToId = new int[1 << n];
        Arrays.fill(maskToId, -1);
        int idCnt = 0;
        for (int mask = pv.validCompatMask().nextSetBit(1); mask >= 0;
             mask = pv.validCompatMask().nextSetBit(mask + 1)) {
            if ((mask & 1) == 0) continue;
            maskToId[mask] = idCnt++;
            byPop[Integer.bitCount(mask)].add(mask);
        }

        // dp[id][sEnd * n + curEnd] = min path cost covering U with endpoints (sEnd, curEnd)
        long[][] dp = new long[idCnt][n * n];
        for (long[] row : dp) Arrays.fill(row, INF);

        for (PathBlock sb : startBlocks) {
            int id = maskToId[sb.mask()];
            if (id < 0) continue;
            int idx1 = sb.end1() * n + sb.end2();
            int idx2 = sb.end2() * n + sb.end1();
            if (sb.internalCost() < dp[id][idx1]) dp[id][idx1] = sb.internalCost();
            if (sb.internalCost() < dp[id][idx2]) dp[id][idx2] = sb.internalCost();
        }

        for (int pop = 2; pop < n; pop++) {
            for (int mask : byPop[pop]) {
                int id = maskToId[mask];
                long[] curRow = dp[id];

                // Pre-collect active (sEnd, curEnd) pairs in this state
                for (PathBlock pb : otherBlocks) {
                    if ((mask & pb.mask()) != 0) continue;
                    int nxtMask = mask | pb.mask();
                    int nxtId = maskToId[nxtMask];
                    if (nxtId < 0) continue;

                    long[] nxtRow = dp[nxtId];
                    int b1 = pb.end1(), b2 = pb.end2();
                    long bCost = pb.internalCost();

                    for (int sEnd = 0; sEnd < n; sEnd++) {
                        if ((mask & (1 << sEnd)) == 0) continue;
                        int baseS = sEnd * n;
                        for (int cEnd = 0; cEnd < n; cEnd++) {
                            long cur = curRow[baseS + cEnd];
                            if (cur >= INF / 2) continue;
                            // Option 1: cEnd -> b1 ... b2
                            long cand1 = cur + w[cEnd][b1] + bCost;
                            if (cand1 < nxtRow[baseS + b2]) nxtRow[baseS + b2] = cand1;
                            // Option 2: cEnd -> b2 ... b1
                            long cand2 = cur + w[cEnd][b2] + bCost;
                            if (cand2 < nxtRow[baseS + b1]) nxtRow[baseS + b1] = cand2;
                        }
                    }
                }
            }
        }

        int fullId = maskToId[full];
        if (fullId >= 0) {
            long[] fRow = dp[fullId];
            for (int sEnd = 0; sEnd < n; sEnd++) {
                int baseS = sEnd * n;
                for (int cEnd = 0; cEnd < n; cEnd++) {
                    long cur = fRow[baseS + cEnd];
                    if (cur < INF / 2 && sEnd != cEnd) {
                        best = Math.min(best, cur + w[cEnd][sEnd]);
                    }
                }
            }
        }
        return best;
    }

    static long[][] makeRandomSymKn(int n, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] w = new long[n][n];
        for (int i = 0; i < n; i++) {
            w[i][i] = INF;
            for (int j = i + 1; j < n; j++) {
                long v = 1L + rng.nextLong(1_000_000_000L);
                w[i][j] = w[j][i] = v;
            }
        }
        return w;
    }

    static long[][] makeEuclideanKn(int n, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        double[] px = new double[n], py = new double[n];
        for (int i = 0; i < n; i++) { px[i] = rng.nextDouble() * 1e6; py[i] = rng.nextDouble() * 1e6; }
        long[][] w = new long[n][n];
        for (int i = 0; i < n; i++) {
            w[i][i] = INF;
            for (int j = i + 1; j < n; j++) {
                long v = Math.round(Math.hypot(px[i] - px[j], py[i] - py[j])) * 1024L + rng.nextInt(64);
                w[i][j] = w[j][i] = v;
            }
        }
        return w;
    }

    static void runPart2PathValidScalingAndDP() {
        System.out.println("==============================================================================================");
        System.out.println(" PART II: GENERAL K_n PATH-VALID CANONICAL COMPRESSION & EXACT PATH-BLOCK DP (n = 6 .. 13)");
        System.out.println("==============================================================================================\n");

        System.out.println("--- 2A. RANDOM SYMMETRIC K_n SCALING: TOTAL LOADS T_n vs. PATH-VALID LOADS vs. |C_gen^{valid}| ---");
        System.out.println("   n |   2^n  | Total T_n | Valid Loads (base)  | Raw |C_gen| | Valid |C_gen| (base)   | 2-Step Marg | DP=HK?");
        System.out.println("  ---|--------|-----------|---------------------|-------------|------------------------|-------------|--------");

        int[] prevValidC = new int[15];
        for (int n = 6; n <= 13; n++) {
            long[][] w = makeRandomSymKn(n, 7000L + n);
            boolean runDP = (n <= 12);
            PathValidAnalysis pv = analyzePathValidKn(w, runDP);
            prevValidC[n] = pv.validCompatSize();

            String dpStatus = "skip(n=13)";
            if (runDP) {
                long hk = solveHeldKarpKn(w).optCost();
                long dp = solveGeneralKnPathBlockDP(w, pv);
                dpStatus = (dp == hk) ? "EXACT!" : ("FAIL(" + dp + "!=" + hk + ")");
                if (dp != hk) throw new AssertionError("General K_n Path-Block DP mismatch at n=" + n);
            }

            String marg2 = (n >= 8)
                    ? String.format("%.4f^n", Math.sqrt((double) prevValidC[n] / prevValidC[n - 2]))
                    : "    --";
            System.out.printf("  %2d | %,6d | %,9d | %,7d (%.4f^n)   | %,11d | %,7d (%.4f^n)      | %-11s | %s%n",
                    n, 1 << n, pv.totalLoads(),
                    pv.validLoads(), Math.pow(Math.max(1, pv.validLoads()), 1.0 / n),
                    pv.rawCompatSize(),
                    pv.validCompatSize(), Math.pow(Math.max(1, pv.validCompatSize()), 1.0 / n),
                    marg2, dpStatus);
        }

        System.out.println("\n--- 2B. EUCLIDEAN 2D K_n SCALING: PATH-VALID LOADS & |C_gen^{valid}| (n = 6 .. 13) ---");
        System.out.println("   n |   2^n  | Valid Loads (base)  | Raw |C_gen| | Valid |C_gen| (base)   | Blocks B_n | 2-Step Marg | DP=HK?");
        System.out.println("  ---|--------|---------------------|-------------|------------------------|------------|-------------|--------");

        int[] prevEucC = new int[15];
        for (int n = 6; n <= 13; n++) {
            long[][] w = makeEuclideanKn(n, 8000L + n);
            boolean runDP = (n <= 12);
            PathValidAnalysis pv = analyzePathValidKn(w, runDP);
            prevEucC[n] = pv.validCompatSize();

            String dpStatus = "skip(n=13)";
            if (runDP) {
                long hk = solveHeldKarpKn(w).optCost();
                long dp = solveGeneralKnPathBlockDP(w, pv);
                dpStatus = (dp == hk) ? "EXACT!" : "FAIL!";
                if (dp != hk) throw new AssertionError("Euclidean K_n Path-Block DP mismatch at n=" + n);
            }

            String marg2 = (n >= 8)
                    ? String.format("%.4f^n", Math.sqrt((double) prevEucC[n] / prevEucC[n - 2]))
                    : "    --";
            System.out.printf("  %2d | %,6d | %,7d (%.4f^n)   | %,11d | %,7d (%.4f^n)      | %,10d | %-11s | %s%n",
                    n, 1 << n,
                    pv.validLoads(), Math.pow(Math.max(1, pv.validLoads()), 1.0 / n),
                    pv.rawCompatSize(),
                    pv.validCompatSize(), Math.pow(Math.max(1, pv.validCompatSize()), 1.0 / n),
                    pv.uniquePathBlocks(), marg2, dpStatus);
        }

        // 2C. Exact Path-Block DP Torture Test on Petersen (1,1000)-TSP & 3-Comp Cut Trap (n=10)!
        System.out.println("\n--- 2C. ADVERSARIAL GENERAL K_n EXACT PATH-BLOCK DP CHECK (PETERSEN & CUT TRAP, n=10) ---");
        long[][] petW = fromUnweightedTrap(makePetersenAdj(), 1L, 1000L, 42L);
        PathValidAnalysis pvPet = analyzePathValidKn(petW, true);
        long hkPet = solveHeldKarpKn(petW).optCost();
        long dpPet = solveGeneralKnPathBlockDP(petW, pvPet);
        System.out.printf("  Petersen (1,1000) n=10 | ValidLoads=%,d / %,d | |C_valid|=%,d / 1,024 (%.4f^n) | Blocks=%,d | DP==HK: %s%n",
                pvPet.validLoads(), pvPet.totalLoads(), pvPet.validCompatSize(),
                Math.pow(pvPet.validCompatSize(), 1.0 / 10.0), pvPet.uniquePathBlocks(),
                (dpPet == hkPet) ? "EXACT!" : "FAIL!");

        long[][] cutW = fromUnweightedTrap(makeCut3Adj10(), 1L, 1000L, 42L);
        PathValidAnalysis pvCut = analyzePathValidKn(cutW, true);
        long hkCut = solveHeldKarpKn(cutW).optCost();
        long dpCut = solveGeneralKnPathBlockDP(cutW, pvCut);
        System.out.printf("  3-Comp Cut Trap   n=10 | ValidLoads=%,d / %,d | |C_valid|=%,d / 1,024 (%.4f^n) | Blocks=%,d | DP==HK: %s%n",
                pvCut.validLoads(), pvCut.totalLoads(), pvCut.validCompatSize(),
                Math.pow(pvCut.validCompatSize(), 1.0 / 10.0), pvCut.uniquePathBlocks(),
                (dpCut == hkCut) ? "EXACT!" : "FAIL!");
    }

    public static void main(String[] args) {
        try {
            long t0 = System.nanoTime();
            runPart1K1TortureChamber();
            runPart2PathValidScalingAndDP();
            System.out.printf("%nTotal Phase II Lab 3 Runtime: %.2f seconds.%n", (System.nanoTime() - t0) / 1e9);
        } catch (Exception e) {
            System.err.println("Phase II Lab 3 error: " + e.getMessage());
            e.printStackTrace();
        }
    }
}
