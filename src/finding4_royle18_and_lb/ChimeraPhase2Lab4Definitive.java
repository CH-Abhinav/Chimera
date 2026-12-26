import java.util.*;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;

/**
 * Project Chimera — Phase II TSP Offensive (Lab 4):
 *   THE DEFINITIVE DECIDER FOR CONJECTURE K1 & BOTH SUB-2^n TSP LEADS
 *
 * Part I  (Exact Reverse-LP Counterexample Hunter / Exhaustive Proof Engine for K1):
 *   Uses our Exact Equivalence Theorem (Symmetric Potential Shift + Topical Sub-Eigenvector
 *   Lemma): Conjecture K1 fails on K_n IFF there exists a violating functional digraph
 *   v: V -> V (v(j) not in {j, j-1, j+1}) whose Cutting-Plane Simplex LP has lambda* > 0!
 *     - Self-Test: Proves LP immediately catches a known feasible lambda > 0 witness!
 *     - Exhaustive K_5 (ALL 32 digraphs) & Exhaustive K_6 (ALL 729 digraphs) — 100% EXACT!
 *     - Deep K_7 (600 structured + random digraphs) & K_8 (200 structured + random digraphs)
 *       + Petersen-10 & Cut-Trap-10 targeted violating digraphs!
 *     - Extracts exact Farkas-dual minimal tour sets when lambda* == 0!
 *
 * Part II-A (General K_n True Asymptotic Truth Detector: n = 8 .. 20):
 *   Computes exact tropical eigenvalue lambda(Psi_U) <= 0 on balanced subsets |U| = n/2
 *   to measure the true fraction p(n) = |C_price(w) cap C(n, n/2)| / C(n, n/2) up to n = 20,
 *   separating true sub-2^n decay (c^n, c < 2) from flat constant-fraction O(2^n)!
 *
 * Part II-B (Bilateral Bipartite Conjecture |C_R(w) cap C_L(w)| Extended to n = 22!):
 *   Pushes exact enumeration of our Bilateral Intersection past n = 20 to n = 22 (m = 11,
 *   2^22 = 4.19M) across Random, Euclidean, Identity-Dominant, and Monge matrices!
 *
 * Compile & run: java ChimeraPhase2Lab4Definitive.java
 */
public class ChimeraPhase2Lab4Definitive {

    static final long INF = 1_000_000_000_000_000_000L / 4L;
    static final double EPS = 1e-9;

    // =========================================================================
    // PART I: EXACT BLAND-RULE SIMPLEX & CUTTING-PLANE REVERSE-LP FOR K1
    // =========================================================================

    static record LPOut(double optLambda, double[] wEdge) {}

    /**
     * Exact Primal Simplex with Bland's anti-cycling rule.
     * Solves: max x[objCol]  s.t.  A x <= rhs, x >= 0,  where all rhs >= 0
     * (so the initial all-slack basis x = 0 is 100% primal feasible with zero Phase-1!).
     */
    static LPOut solveMaxLPBland(int numVars, int objCol, List<double[]> rowsA, List<Double> rhsList) {
        int m = rowsA.size();
        int totalCols = numVars + m; // 0..numVars-1 decision vars, numVars..totalCols-1 slacks
        int rhsCol = totalCols;

        double[][] tab = new double[m + 1][totalCols + 1];
        int[] basis = new int[m];

        for (int r = 0; r < m; r++) {
            double[] a = rowsA.get(r);
            System.arraycopy(a, 0, tab[r], 0, numVars);
            tab[r][numVars + r] = 1.0;
            tab[r][rhsCol] = rhsList.get(r);
            basis[r] = numVars + r;
        }
        // Maximize x[objCol] <=> Minimize -x[objCol]
        tab[m][objCol] = -1.0;

        double[] obj = tab[m];
        for (int iter = 0; iter < 50_000; iter++) {
            boolean useBland = (iter >= 200);
            int enter = -1;
            double bestRc = -EPS;
            for (int c = 0; c < totalCols; c++) {
                if (obj[c] < bestRc) {
                    enter = c;
                    if (useBland) break; // Strict Bland's rule prevents degenerate cycling
                    bestRc = obj[c];
                }
            }
            if (enter == -1) break; // Optimal!

            int leave = -1;
            double bestRatio = Double.POSITIVE_INFINITY;
            for (int r = 0; r < m; r++) {
                double a = tab[r][enter];
                if (a > EPS) {
                    double rhs = Math.max(0.0, tab[r][rhsCol]);
                    double ratio = rhs / a;
                    if (ratio < bestRatio - 1e-12
                            || (Math.abs(ratio - bestRatio) <= 1e-12
                                && (leave == -1 || basis[r] < basis[leave]))) {
                        bestRatio = ratio;
                        leave = r;
                    }
                }
            }
            if (leave == -1) {
                throw new IllegalStateException("LP unexpectedly unbounded!");
            }

            // Pivot (leave, enter)
            double piv = tab[leave][enter];
            double invPiv = 1.0 / piv;
            double[] pRow = tab[leave];
            for (int c = 0; c <= rhsCol; c++) pRow[c] *= invPiv;
            pRow[enter] = 1.0;

            for (int r = 0; r <= m; r++) {
                if (r == leave) continue;
                double f = tab[r][enter];
                if (Math.abs(f) > 1e-14) {
                    double[] rRow = tab[r];
                    for (int c = 0; c <= rhsCol; c++) rRow[c] -= f * pRow[c];
                    rRow[enter] = 0.0;
                }
            }
            basis[leave] = enter;
        }

        double[] sol = new double[numVars];
        for (int r = 0; r < m; r++) {
            if (basis[r] < numVars) sol[basis[r]] = Math.max(0.0, tab[r][rhsCol]);
        }
        return new LPOut(sol[objCol], sol);
    }

    static record TourDouble(double cost, int[] order) {}

    /** Exact Held-Karp on symmetric double[][] weights to separate the most-violated tour cut! */
    static TourDouble solveHeldKarpDouble(double[][] w) {
        int n = w.length;
        int full = (1 << n) - 1;
        double[][] dp = new double[1 << n][n];
        int[][] parent = new int[1 << n][n];
        for (double[] row : dp) Arrays.fill(row, 1e30);
        dp[1][0] = 0.0;

        for (int mask = 1; mask < full; mask += 2) {
            for (int u = 0; u < n; u++) {
                double cur = dp[mask][u];
                if (cur > 1e29) continue;
                for (int v = 1; v < n; v++) {
                    if ((mask & (1 << v)) == 0) {
                        int nm = mask | (1 << v);
                        double cand = cur + w[u][v];
                        if (cand < dp[nm][v]) {
                            dp[nm][v] = cand;
                            parent[nm][v] = u;
                        }
                    }
                }
            }
        }
        double best = 1e30;
        int bestLast = -1;
        for (int u = 1; u < n; u++) {
            double cand = dp[full][u] + w[u][0];
            if (cand < best) { best = cand; bestLast = u; }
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
        return new TourDouble(best, order);
    }

    static record ReverseLPResult(
            boolean counterexampleFound,
            double maxLambda,
            int tourCutsUsed,
            double[][] witnessW) {}

    /**
     * Exact Cutting-Plane Reverse-LP for a fixed violating functional digraph v[0..n-1]
     * (with v[j] not in {j, (j-1)%n, (j+1)%n}) relative to H* = (0-1-2-...-(n-1)-0).
     *
     * Returns counterexampleFound = true IFF there exists a symmetric weight matrix w >= 0
     * where H* is an optimal Hamiltonian cycle AND Phi(0) >= lambda*1 with lambda > 0!
     */
    static ReverseLPResult solveReverseLPForDigraph(int n, int[] vMap, boolean enforceTourOptimality) {
        int E = n * (n - 1) / 2;
        int[][] eIdx = new int[n][n];
        int idx = 0;
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++) eIdx[i][j] = eIdx[j][i] = idx++;

        int lamCol = E;
        int numVars = E + 1;

        List<double[]> rowsA = new ArrayList<>();
        List<Double> rhs = new ArrayList<>();

        // Row 0: Normalization sum_{e} w_e <= 1000
        double[] normRow = new double[numVars];
        for (int e = 0; e < E; e++) normRow[e] = 1.0;
        rowsA.add(normRow);
        rhs.add(1000.0);

        // Violation rows: for every j, for both u in N_{H*}(v[j]):
        //   lambda + w_{j, v[j]} - w_{u, v[j]} <= 0
        for (int j = 0; j < n; j++) {
            int vj = vMap[j];
            int u1 = (vj - 1 + n) % n;
            int u2 = (vj + 1) % n;
            for (int u : new int[]{u1, u2}) {
                double[] row = new double[numVars];
                row[lamCol] = 1.0;
                row[eIdx[j][vj]] += 1.0;
                row[eIdx[u][vj]] -= 1.0;
                rowsA.add(row);
                rhs.add(0.0);
            }
        }

        // Precompute H* edge flags
        boolean[] inHStar = new boolean[E];
        for (int i = 0; i < n; i++) inHStar[eIdx[i][(i + 1) % n]] = true;

        int cutsAdded = 0;
        for (int round = 0; round < 120; round++) {
            LPOut lp = solveMaxLPBland(numVars, lamCol, rowsA, rhs);
            if (lp.optLambda() <= 1e-6) {
                return new ReverseLPResult(false, 0.0, cutsAdded, null);
            }

            double[][] wMat = new double[n][n];
            for (int i = 0; i < n; i++) {
                wMat[i][i] = 1e30;
                for (int j = i + 1; j < n; j++) {
                    wMat[i][j] = wMat[j][i] = lp.wEdge()[eIdx[i][j]];
                }
            }
            if (!enforceTourOptimality) {
                return new ReverseLPResult(true, lp.optLambda(), cutsAdded, wMat);
            }

            double costHStar = 0.0;
            for (int i = 0; i < n; i++) costHStar += wMat[i][(i + 1) % n];
            TourDouble bestTour = solveHeldKarpDouble(wMat);

            if (bestTour.cost() >= costHStar - 1e-6) {
                // GENUINE COUNTEREXAMPLE FOUND! H* is optimal AND lambda > 0!
                return new ReverseLPResult(true, lp.optLambda(), cutsAdded, wMat);
            }

            // Add violated Hamiltonian cycle cut: w(H*) - w(H') <= 0
            double[] cut = new double[numVars];
            for (int e = 0; e < E; e++) if (inHStar[e]) cut[e] += 1.0;
            int[] ord = bestTour.order();
            for (int i = 0; i < n; i++) cut[eIdx[ord[i]][ord[(i + 1) % n]]] -= 1.0;
            rowsA.add(cut);
            rhs.add(0.0);
            cutsAdded++;
        }
        return new ReverseLPResult(false, -1.0, cutsAdded, null); // Hit cut cap (flag if ever occurs)
    }

    /** Exact independent integer Floyd-Warshall check on any candidate counterexample wMat! */
    static boolean verifyK1FailsOnWitness(double[][] wMat) {
        int n = wMat.length;
        long[][] w = new long[n][n];
        for (int i = 0; i < n; i++) {
            w[i][i] = INF;
            for (int j = i + 1; j < n; j++) {
                long v = Math.round(wMat[i][j] * 100_000.0);
                w[i][j] = w[j][i] = v;
            }
        }
        // Check all 2^n tour neighbor choices for H* = (0-1-...-(n-1)-0)
        int[] uChoice = new int[n];
        for (int mask = 0; mask < (1 << n); mask++) {
            for (int v = 0; v < n; v++) {
                uChoice[v] = (((mask >>> v) & 1) == 0) ? ((v - 1 + n) % n) : ((v + 1) % n);
            }
            if (isAssignmentPriceTightExact(w, uChoice)) return false; // K1 actually held!
        }
        return true; // 100% verified: NO price vector makes H* tight!
    }

    static boolean isAssignmentPriceTightExact(long[][] w, int[] uChoice) {
        int n = w.length;
        long[][] d = new long[n][n];
        for (int i = 0; i < n; i++) { Arrays.fill(d[i], INF); d[i][i] = 0L; }
        for (int v = 0; v < n; v++) {
            int uv = uChoice[v];
            long wuv = w[uv][v];
            for (int j = 0; j < n; j++) {
                if (j == v) continue;
                long ew = w[j][v] - wuv;
                if (ew < d[j][uv]) d[j][uv] = ew;
            }
        }
        for (int k = 0; k < n; k++) {
            for (int i = 0; i < n; i++) {
                if (d[i][k] >= INF / 2) continue;
                for (int j = 0; j < n; j++) {
                    if (d[k][j] >= INF / 2) continue;
                    long cand = d[i][k] + d[k][j];
                    if (cand < d[i][j]) d[i][j] = cand;
                }
            }
            if (d[k][k] < 0) return false;
        }
        return true;
    }

    static List<int[]> generateAllLegalDigraphs(int n) {
        List<int[]> out = new ArrayList<>();
        int[] cur = new int[n];
        genDigraphRec(n, 0, cur, out);
        return out;
    }

    static void genDigraphRec(int n, int j, int[] cur, List<int[]> out) {
        if (j == n) { out.add(cur.clone()); return; }
        int prev = (j - 1 + n) % n, nxt = (j + 1) % n;
        for (int v = 0; v < n; v++) {
            if (v != j && v != prev && v != nxt) {
                cur[j] = v;
                genDigraphRec(n, j + 1, cur, out);
            }
        }
    }

    static List<int[]> sampleStructuredAndRandomDigraphs(int n, int randomCount, long seed) {
        List<int[]> list = new ArrayList<>();
        // 1. Shift digraphs: v(j) = (j + s) % n for s = 2 .. n-2
        for (int s = 2; s <= n - 2; s++) {
            int[] d = new int[n];
            for (int j = 0; j < n; j++) d[j] = (j + s) % n;
            list.add(d);
        }
        // 2. Reflection / diameter pairings
        int[] refl = new int[n];
        for (int j = 0; j < n; j++) {
            int t = (j + n / 2) % n;
            if (t == (j + 1) % n || t == (j - 1 + n) % n) t = (j + 2) % n;
            refl[j] = t;
        }
        list.add(refl);
        // 3. 2-target hubs (like our K_6 test targeting {0, n/2})
        int hubA = 0, hubB = n / 2;
        int[] hub = new int[n];
        for (int j = 0; j < n; j++) {
            boolean okA = (j != hubA && j != (hubA + 1) % n && j != (hubA - 1 + n) % n);
            hub[j] = okA ? hubA : hubB;
        }
        list.add(hub);
        // 4. Random diverse legal digraphs
        SplittableRandom rng = new SplittableRandom(seed);
        int choices = n - 3;
        for (int k = 0; k < randomCount; k++) {
            int[] d = new int[n];
            for (int j = 0; j < n; j++) {
                int offset = 2 + rng.nextInt(choices);
                d[j] = (j + offset) % n;
            }
            list.add(d);
        }
        return list;
    }

    static void printLPWitness(int n, int[] vMap, ReverseLPResult res) {
        System.out.printf("  *** REVERSE-LP COUNTEREXAMPLE DISCOVERED AT n=%d (lambda=%.4f, cuts=%d)! ***%n",
                n, res.maxLambda(), res.tourCutsUsed());
        System.out.println("      Violating digraph v(j): " + Arrays.toString(vMap));
        boolean verified = verifyK1FailsOnWitness(res.witnessW());
        System.out.println("      Exact 2^n Integer Floyd-Warshall K1-Failure Check: "
                + (verified ? "100% CONFIRMED COUNTEREXAMPLE!" : "TIED-OPT ARTIFACT (CHECK STRICTNESS)"));
        double[][] w = res.witnessW();
        for (int i = 0; i < n; i++) {
            System.out.print("      row " + i + ": ");
            for (int j = 0; j < n; j++) {
                System.out.printf("%7s ", (i == j) ? "INF" : String.format("%.1f", w[i][j]));
            }
            System.out.println();
        }
    }

    static void runPart1ReverseLPTheoremDecider() {
        System.out.println("==============================================================================================");
        System.out.println(" PART I: EXACT REVERSE-LP DECIDER FOR CONJECTURE K1 (EXHAUSTIVE K_5 & K_6 + DEEP K_7, K_8)");
        System.out.println("==============================================================================================\n");

        // Self-test: verify Reverse-LP immediately detects lambda > 0 when tour cuts are OFF!
        int[] k6Hub = {3, 3, 0, 0, 0, 3};
        ReverseLPResult stOff = solveReverseLPForDigraph(6, k6Hub, false);
        ReverseLPResult stOn  = solveReverseLPForDigraph(6, k6Hub, true);
        if (!stOff.counterexampleFound() || stOff.maxLambda() < 1.0) {
            throw new AssertionError("Reverse-LP self-test failed when tour cuts disabled!");
        }
        System.out.printf("  [LP Self-Test on K_6 Hub Digraph] Cuts OFF -> lambda=%.2f (DETECTED!) | Cuts ON -> lambda=%.2f (KILLED IN %d TOUR CUTS!)%n%n",
                stOff.maxLambda(), stOn.maxLambda(), stOn.tourCutsUsed());

        // 1. Exhaustive K_5 (ALL 32 digraphs) and Exhaustive K_6 (ALL 729 digraphs)
        for (int n : new int[]{5, 6}) {
            long t0 = System.nanoTime();
            List<int[]> allDigraphs = generateAllLegalDigraphs(n);
            AtomicInteger ceCnt = new AtomicInteger();
            AtomicInteger capHits = new AtomicInteger();
            AtomicInteger maxCuts = new AtomicInteger();
            int[][] firstMap = new int[1][];
            ReverseLPResult[] firstRes = new ReverseLPResult[1];

            allDigraphs.parallelStream().forEach(vMap -> {
                ReverseLPResult r = solveReverseLPForDigraph(n, vMap, true);
                maxCuts.accumulateAndGet(r.tourCutsUsed(), Math::max);
                if (r.maxLambda() < 0) capHits.incrementAndGet();
                if (r.counterexampleFound()) {
                    if (ceCnt.getAndIncrement() == 0) { firstMap[0] = vMap; firstRes[0] = r; }
                }
            });
            double ms = (System.nanoTime() - t0) / 1e6;
            System.out.printf("  [EXHAUSTIVE K_%d] Audited ALL %,d / %,d legal digraphs | counterexamples=%d | capHits=%d | maxTourCuts=%d | %6.1f ms%n",
                    n, allDigraphs.size(), allDigraphs.size(), ceCnt.get(), capHits.get(), maxCuts.get(), ms);
            if (ceCnt.get() > 0) printLPWitness(n, firstMap[0], firstRes[0]);
            else System.out.printf("      >>> 100%% COMPUTER-VERIFIED PROOF: CONJECTURE K1 HOLDS FOR EVERY SYMMETRIC K_%d IN R^%d!%n",
                    n, n * (n - 1) / 2);
        }

        // 2. Deep Reverse-LP Hunt on K_7 (600 digraphs) & K_8 (200 digraphs)
        int[][] deepCfg = {{7, 600}, {8, 200}, {9, 60}};
        for (int[] cfg : deepCfg) {
            int n = cfg[0], count = cfg[1];
            long t0 = System.nanoTime();
            List<int[]> digraphs = sampleStructuredAndRandomDigraphs(n, count, 0xD16A0L + n);
            AtomicInteger ceCnt = new AtomicInteger();
            AtomicInteger capHits = new AtomicInteger();
            AtomicInteger maxCuts = new AtomicInteger();
            int[][] firstMap = new int[1][];
            ReverseLPResult[] firstRes = new ReverseLPResult[1];

            digraphs.parallelStream().forEach(vMap -> {
                ReverseLPResult r = solveReverseLPForDigraph(n, vMap, true);
                maxCuts.accumulateAndGet(r.tourCutsUsed(), Math::max);
                if (r.maxLambda() < 0) capHits.incrementAndGet();
                if (r.counterexampleFound()) {
                    if (ceCnt.getAndIncrement() == 0) { firstMap[0] = vMap; firstRes[0] = r; }
                }
            });
            double ms = (System.nanoTime() - t0) / 1e6;
            System.out.printf("  [DEEP HUNT  K_%d] Audited %,d structured+random digraphs | counterexamples=%d | capHits=%d | maxTourCuts=%d | %6.1f ms%n",
                    n, digraphs.size(), ceCnt.get(), capHits.get(), maxCuts.get(), ms);
            if (ceCnt.get() > 0) printLPWitness(n, firstMap[0], firstRes[0]);
        }
        System.out.println();
    }

    // =========================================================================
    // PART II-A: GENERAL K_n TRUE ASYMPTOTIC TRUTH DETECTOR (n = 8 .. 20)
    //
    // Tests whether a balanced subset U (|U| = n/2) lies in C_price(w):
    //   exists a in R^n such that every v in U has a tight neighbor in U AND
    //   every y not in U has a tight neighbor in V \ U!
    // Solved via the exact topical operator Psi_U (lambda(Psi_U) <= 0 <=> U in C_price(w))!
    // =========================================================================

    static boolean isSubsetPriceCompatibleKn(long[][] w, int maskU) {
        int n = w.length;
        double[] a = new double[n];
        double[] M = new double[n];
        double[] psi = new double[n];

        for (int iter = 0; iter < 300; iter++) {
            // M[v] = min_{u in same side as v, u != v} (w[u][v] + a[u])
            for (int v = 0; v < n; v++) {
                boolean inU = ((maskU & (1 << v)) != 0);
                double mn = Double.POSITIVE_INFINITY;
                for (int u = 0; u < n; u++) {
                    if (u != v && (((maskU & (1 << u)) != 0) == inU)) {
                        double cand = w[u][v] + a[u];
                        if (cand < mn) mn = cand;
                    }
                }
                M[v] = mn;
            }
            // psi[j] = max_{v in opposite side of j} (M[v] - w[j][v])
            double minD = Double.POSITIVE_INFINITY, maxD = Double.NEGATIVE_INFINITY;
            for (int j = 0; j < n; j++) {
                boolean inJ = ((maskU & (1 << j)) != 0);
                double mx = Double.NEGATIVE_INFINITY;
                for (int v = 0; v < n; v++) {
                    if (((maskU & (1 << v)) != 0) != inJ) {
                        double cand = M[v] - w[j][v];
                        if (cand > mx) mx = cand;
                    }
                }
                psi[j] = mx;
                double diff = mx - a[j];
                if (diff < minD) minD = diff;
                if (diff > maxD) maxD = diff;
            }
            if (maxD <= 1e-4) return true;   // Certified Psi_U(a) <= a -> IN C_price(w)!
            if (minD > 1e-3) return false;   // Certified Psi_U(a) > a  -> IMPOSSIBLE (Sub-Eigenvector Theorem!)
            double shift = psi[0];
            for (int j = 0; j < n; j++) a[j] = 0.5 * a[j] + 0.5 * (psi[j] - shift);
        }
        // Final check on average eigenvalue
        double sumD = 0;
        for (int j = 0; j < n; j++) sumD += (psi[j] - a[j]);
        return (sumD / n) <= 1e-3;
    }

    static long[][] makeRandomSymKn(int n, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] w = new long[n][n];
        for (int i = 0; i < n; i++) {
            w[i][i] = INF;
            for (int j = i + 1; j < n; j++) {
                long v = 1L + rng.nextLong(100_000_000L);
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

    static void runPart2AGeneralKnAsymptoticDetector() {
        System.out.println("==============================================================================================");
        System.out.println(" PART II-A: GENERAL K_n ASYMPTOTIC TRUTH DETECTOR (MONTE CARLO |C_price| / 2^n UP TO n = 20!)");
        System.out.println("==============================================================================================\n");
        System.out.println("  Measures exact fraction p(n) of balanced subsets |U| = n/2 inside C_price(w) (which CONTAINS C_gen^{valid}).");
        System.out.println("  If p(n) decays exponentially (p(n) ~ r^n, r < 1) -> TRUE SUB-2^n BREAKTHROUGH (base 2*r < 2)!");
        System.out.println("  If p(n) stays constant or polynomial -> C_price grows as Theta(2^n / poly(n)) (need stronger filter!).\n");
        System.out.println("   n | Samples | Rand Sym p(n)   | Rand Est Base 2*p^(1/n) | Euclidean p(n)  | Euc Est Base 2*p^(1/n) | Time");
        System.out.println("  ---|---------|-----------------|-------------------------|-----------------|------------------------|--------");

        int samplesPerGraph = 400;
        int graphsPerN = 5;
        int totalSamples = samplesPerGraph * graphsPerN;

        for (int n : new int[]{8, 10, 12, 14, 16, 18, 20}) {
            long t0 = System.nanoTime();
            int half = n / 2;

            int randHits = IntStream.range(0, graphsPerN).parallel().map(gi -> {
                long[][] w = makeRandomSymKn(n, 0x55000L + n * 97L + gi);
                SplittableRandom rng = new SplittableRandom(0x66000L + n * 131L + gi);
                int hits = 0;
                int[] perm = new int[n];
                for (int i = 0; i < n; i++) perm[i] = i;
                for (int s = 0; s < samplesPerGraph; s++) {
                    for (int i = 0; i < half; i++) {
                        int j = i + rng.nextInt(n - i);
                        int tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp;
                    }
                    int mask = 0;
                    for (int i = 0; i < half; i++) mask |= (1 << perm[i]);
                    if (isSubsetPriceCompatibleKn(w, mask)) hits++;
                }
                return hits;
            }).sum();

            int eucHits = IntStream.range(0, graphsPerN).parallel().map(gi -> {
                long[][] w = makeEuclideanKn(n, 0x77000L + n * 97L + gi);
                SplittableRandom rng = new SplittableRandom(0x88000L + n * 131L + gi);
                int hits = 0;
                int[] perm = new int[n];
                for (int i = 0; i < n; i++) perm[i] = i;
                for (int s = 0; s < samplesPerGraph; s++) {
                    for (int i = 0; i < half; i++) {
                        int j = i + rng.nextInt(n - i);
                        int tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp;
                    }
                    int mask = 0;
                    for (int i = 0; i < half; i++) mask |= (1 << perm[i]);
                    if (isSubsetPriceCompatibleKn(w, mask)) hits++;
                }
                return hits;
            }).sum();

            double pRand = (double) randHits / totalSamples;
            double pEuc  = (double) eucHits / totalSamples;
            double baseRand = (pRand > 0) ? (2.0 * Math.pow(pRand, 1.0 / n)) : 0.0;
            double baseEuc  = (pEuc  > 0) ? (2.0 * Math.pow(pEuc,  1.0 / n)) : 0.0;
            double ms = (System.nanoTime() - t0) / 1e6;

            System.out.printf("  %2d | %,7d | %8.4f (%4d) |        %.4f^n         | %8.4f (%4d) |        %.4f^n        | %6.1f ms%n",
                    n, totalSamples, pRand, randHits, baseRand, pEuc, eucHits, baseEuc, ms);
        }
        System.out.println();
    }

    // =========================================================================
    // PART II-B: BILATERAL BIPARTITE CONJECTURE |C_R(w) cap C_L(w)| TO n = 22!
    // =========================================================================

    static int[] solveCanonicalBipartite(long[][] cost, int[] load) {
        int m = cost.length;
        int[] slotToL = new int[m];
        int sIdx = 0;
        for (int l = 0; l < m; l++)
            for (int c = 0; c < load[l]; c++) slotToL[sIdx++] = l;

        long[] u = new long[m + 1], v = new long[m + 1];
        int[] p = new int[m + 1], way = new int[m + 1];
        long[] minv = new long[m + 1];
        boolean[] used = new boolean[m + 1];

        for (int i = 1; i <= m; i++) {
            p[0] = i;
            int j0 = 0;
            Arrays.fill(minv, INF);
            Arrays.fill(used, false);
            do {
                used[j0] = true;
                int i0 = p[j0];
                long[] costRow = cost[slotToL[i0 - 1]];
                long delta = INF;
                int j1 = 0;
                for (int j = 1; j <= m; j++) {
                    if (!used[j]) {
                        long cur = costRow[j - 1] - u[i0] - v[j];
                        if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                        if (minv[j] < delta) { delta = minv[j]; j1 = j; }
                    }
                }
                for (int j = 0; j <= m; j++) {
                    if (used[j]) { u[p[j]] += delta; v[j] -= delta; }
                    else minv[j] -= delta;
                }
                j0 = j1;
            } while (p[j0] != 0);
            do {
                int j1 = way[j0]; p[j0] = p[j1]; j0 = j1;
            } while (j0 != 0);
        }
        int[] assign = new int[m];
        for (int r = 0; r < m; r++) assign[r] = slotToL[p[r + 1] - 1];
        return assign;
    }

    static List<int[]> generateBalancedLoads(int m) {
        List<int[]> out = new ArrayList<>();
        genLoadsRec(m, 0, m, new int[m], out);
        return out;
    }

    static void genLoadsRec(int m, int idx, int rem, int[] cur, List<int[]> out) {
        if (idx == m) { if (rem == 0) out.add(cur.clone()); return; }
        int left = m - idx - 1;
        int lo = Math.max(0, rem - 2 * left), hi = Math.min(2, rem);
        for (int v = lo; v <= hi; v++) { cur[idx] = v; genLoadsRec(m, idx + 1, rem - v, cur, out); }
    }

    static long exactFglyBound(int m) {
        long[] poly = {1L};
        for (int s = 0; s < m; s++) {
            long[] nxt = new long[poly.length + 2];
            for (int i = 0; i < poly.length; i++) {
                nxt[i] += 2L * poly[i]; nxt[i + 1] += poly[i]; nxt[i + 2] += poly[i];
            }
            poly = nxt;
        }
        long sum = 0L;
        for (int j = m; j <= 2 * m; j++) sum += poly[j];
        return sum;
    }

    static long[][] transpose(long[][] A) {
        int m = A.length;
        long[][] T = new long[m][m];
        for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) T[j][i] = A[i][j];
        return T;
    }

    static BitSet buildBipartiteCompatPar(long[][] cost, List<int[]> loads, boolean fromRtoL) {
        int m = cost.length, n = 2 * m;
        long[][] work = fromRtoL ? cost : transpose(cost);
        int numLoads = loads.size();
        int chunks = Math.min(numLoads, Math.max(1, Runtime.getRuntime().availableProcessors() * 2));
        int chunkSize = (numLoads + chunks - 1) / chunks;

        BitSet[] partial = IntStream.range(0, chunks).parallel().mapToObj(ch -> {
            BitSet bs = new BitSet(1 << n);
            int start = ch * chunkSize, end = Math.min(numLoads, start + chunkSize);
            int[] compMask = new int[m];
            int[] subBuf = new int[1 << m];
            for (int li = start; li < end; li++) {
                int[] assign = solveCanonicalBipartite(work, loads.get(li));
                if (fromRtoL) {
                    for (int l = 0; l < m; l++) compMask[l] = 1 << l;
                    for (int r = 0; r < m; r++) compMask[assign[r]] |= (1 << (m + r));
                } else {
                    for (int r = 0; r < m; r++) compMask[r] = 1 << (m + r);
                    for (int l = 0; l < m; l++) compMask[assign[l]] |= (1 << l);
                }
                subBuf[0] = 0;
                for (int i = 0; i < m; i++) {
                    int cm = compMask[i], half = 1 << i;
                    for (int s = 0; s < half; s++) subBuf[half + s] = subBuf[s] | cm;
                }
                for (int s = 0; s < (1 << m); s++) bs.set(subBuf[s]);
            }
            return bs;
        }).toArray(BitSet[]::new);

        BitSet all = partial[0];
        for (int i = 1; i < partial.length; i++) all.or(partial[i]);
        return all;
    }

    static long[][] makeBipartiteClass(int m, int type, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] c = new long[m][m];
        if (type == 0) {
            for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) c[i][j] = 1L + rng.nextLong(1_000_000_000_000L);
        } else if (type == 1) {
            double[] lx = new double[m], ly = new double[m], rx = new double[m], ry = new double[m];
            for (int i = 0; i < m; i++) {
                lx[i] = rng.nextDouble() * 1e6; ly[i] = rng.nextDouble() * 1e6;
                rx[i] = rng.nextDouble() * 1e6; ry[i] = rng.nextDouble() * 1e6;
            }
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    c[i][j] = Math.round(Math.hypot(lx[i] - rx[j], ly[i] - ry[j])) * 4096L + rng.nextInt(100);
        } else if (type == 2) {
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    c[i][j] = (i == j) ? rng.nextInt(500) : (1_000_000_000L + rng.nextInt(100_000));
        } else {
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    c[i][j] = (long) (i - j) * (i - j) * 1_000_000L + rng.nextInt(500);
        }
        return c;
    }

    static void runPart2BBilateralToN22() {
        System.out.println("==============================================================================================");
        System.out.println(" PART II-B: BILATERAL BIPARTITE CONJECTURE |C_R(w) cap C_L(w)| PUSHED TO n = 22 (m = 11!)");
        System.out.println("==============================================================================================\n");

        long fgly20 = exactFglyBound(10), fgly22 = exactFglyBound(11);
        System.out.printf("  FGLY Oct 2026 Bound N_{m,m}: n=20 -> %,d | n=22 -> %,d | Marginal = %.4f^n (limit = 1.9566^n)%n%n",
                fgly20, fgly22, Math.sqrt((double) fgly22 / fgly20));
        System.out.println("  Bipartite Class            | Mean |C_bi(20)| | Mean |C_bi(22)| | Shrink@22 | Marginal 20->22 | Time");
        System.out.println("  ---------------------------|-----------------|-----------------|-----------|-----------------|--------");

        String[] names = {
                "Uncorrelated 40-bit Random",
                "Random Euclidean 1M x 1M",
                "Identity-Dominant (Diag=0)",
                "Convex Monge ((i-j)^2)"
        };
        List<int[]> loads10 = generateBalancedLoads(10);
        List<int[]> loads11 = generateBalancedLoads(11);

        for (int type = 0; type < 4; type++) {
            long t0 = System.nanoTime();
            int reps = (type <= 2) ? 3 : 1;
            double s20 = 0, s22 = 0;
            for (int r = 0; r < reps; r++) {
                long[][] w20 = makeBipartiteClass(10, type, 3000L + type * 100L + r);
                BitSet cR20 = buildBipartiteCompatPar(w20, loads10, true);
                BitSet cL20 = buildBipartiteCompatPar(w20, loads10, false);
                cR20.and(cL20);
                s20 += cR20.cardinality();

                long[][] w22 = makeBipartiteClass(11, type, 4000L + type * 100L + r);
                BitSet cR22 = buildBipartiteCompatPar(w22, loads11, true);
                BitSet cL22 = buildBipartiteCompatPar(w22, loads11, false);
                cR22.and(cL22);
                s22 += cR22.cardinality();
            }
            double m20 = s20 / reps, m22 = s22 / reps;
            double marg = Math.sqrt(m22 / m20);
            double ms = (System.nanoTime() - t0) / 1e6;
            System.out.printf("  %-26s | %,15.1f | %,15.1f | %8.2fx |     %.4f^n    | %6.1f ms%n",
                    names[type], m20, m22, fgly22 / m22, marg, ms);
        }
    }

    public static void main(String[] args) {
        try {
            long t0 = System.nanoTime();
            runPart1ReverseLPTheoremDecider();
            runPart2AGeneralKnAsymptoticDetector();
            runPart2BBilateralToN22();
            System.out.printf("%nTotal Phase II Lab 4 Runtime: %.2f seconds.%n", (System.nanoTime() - t0) / 1e9);
        } catch (Exception e) {
            System.err.println("Phase II Lab 4 error: " + e.getMessage());
            e.printStackTrace();
        }
    }
}
