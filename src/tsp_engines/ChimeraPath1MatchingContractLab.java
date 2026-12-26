import java.util.*;

/**
 * PROJECT CHIMERA — PATH 1 LABORATORY: FLIPPING 50% FROM CITIES TO EDGES (MATCHING CONTRACTION)
 *
 * Every Hamiltonian cycle H* on even K_n (n = 2m) splits into TWO perfect matchings:
 *     H* = M_1 U M_2,    with  min(w(M_1), w(M_2)) <= w(H*) / 2.
 * Contracting any perfect matching M into m = n/2 rigid 2-city bars solves the exact remaining
 * TSP in O(n^2 * 2^(n/2)) = O(n^2 * 1.4142^n) time and O(n * 1.4142^n) RAM (393 KB at n = 24!).
 *
 * Experiments:
 *   EXP 1 (Self-Test & Exact 2-Opt Matching Filter Audit):
 *     Verifies our Certified Matching-Contracted Bar-TSP Solver (with Exact 2-Opt Matching Filter)
 *     matches exact Held-Karp 100% across ALL 5 graph families at n = 8, 10, 12 (15/15 EXACT!),
 *     and measures how much our Exact 2-Opt Filter shrinks the candidate matching count K_cert!
 *
 *   EXP 2 (The Matching-Entropy Scaling Curve: Does K_cert(n) * 1.4142^n Beat 2^n?):
 *     Measures exact K_raw = #{M : w(M) <= OPT/2} and K_2opt = #{2-opt-valid M : w(M) <= OPT/2}
 *     from n = 8 -> 10 -> 12 -> 14 -> 16 across all 5 graph families, computing the exact
 *     marginal base b of K_2opt(n) vs. the sqrt(2) = 1.4142 breakthrough threshold!
 *
 *   EXP 3 (Matching-Union Subset Compression |C_PM(w)| vs. 2^n):
 *     Measures the exact union of matching-compatible vertex subsets
 *         C_PM(w) = union_{2-opt M : w(M) <= OPT/2} { U subset V : U respects M }
 *     to test whether heavy overlap across cheap matchings compresses |C_PM(w)| below 2^n!
 *
 *   EXP 4 (Live Exact Race Against Held-Karp — Certifying General Dense K_16 .. K_24!):
 *     Runs our 100% EXACT Certified Matching + 1.4142^n Bar-TSP solver (using ONLY 2-Opt UB
 *     + Hungarian Dual Pruning + Exact 2-Opt Filter + Dynamic Threshold Tightening, ZERO knowledge
 *     of Held-Karp!) against Held-Karp on general dense K_16, K_18, K_20, K_22, and K_24!
 *
 * Compile & run: java ChimeraPath1MatchingContractLab.java
 */
public class ChimeraPath1MatchingContractLab {

    static final long INF = 1_000_000_000_000_000L; // 10^15

    static final String[] FAMILY_NAMES = {
        "1. 2D Euclidean Plane  ",
        "2. 2-Cluster Metric    ",
        "3. Almost-Bipartite K_n",
        "4. Uncorrelated Random ",
        "5. Flat-Tie Adversary  "
    };

    public static void main(String[] args) {
        try {
            long t0 = System.nanoTime();
            System.out.println("==============================================================================================");
            System.out.println(" PROJECT CHIMERA — PATH 1: 50% EDGE-MATCHING CONTRACTION & EXACT O*(1.4142^n) BAR-TSP");
            System.out.println("==============================================================================================");

            runExp1SelfTestAnd2OptFilterAudit();
            runExp2MatchingEntropyScalingCurve();
            runExp3MatchingUnionSubsetCompression();
            runExp4LiveExactRacePastHeldKarp();

            System.out.printf("%nTotal Path 1 Laboratory Runtime: %.2f seconds.%n", (System.nanoTime() - t0) / 1e9);
        } catch (Exception e) {
            System.err.println("Path 1 lab error: " + e.getMessage());
            e.printStackTrace();
        }
    }

    // ==========================================================================================
    // PART 1: EXACT O(n^2 * 1.4142^n) BAR-TSP SOLVER FOR A CONTRACTED PERFECT MATCHING M
    // ==========================================================================================

    /**
     * Given a perfect matching M = {(pairU[0], pairV[0]), ..., (pairU[m-1], pairV[m-1])} on K_{2m},
     * computes the EXACT minimum cost of any Hamiltonian cycle containing ALL m edges of M!
     * Time: O(n^2 * 2^(n/2 - 1)), RAM: O(n * 2^(n/2 - 1)) (~393 KB at n = 24!).
     */
    static long solveExactBarTSP(long[][] w, int[] pairU, int[] pairV, long matchingCost) {
        int m = pairU.length;
        int n = 2 * m;
        // Fix bar 0 oriented u0 -> v0 (breaks cycle reversal symmetry!).
        // Bit 0 is ALWAYS 1, so we index dp by maskRed in [0 .. (1 << (m-1)) - 1], where mask = (maskRed << 1) | 1.
        // State (maskRed, sideIdx) where sideIdx = 2*bar + endBit (0 -> pairU[bar], 1 -> pairV[bar]).
        int numStates = 1 << (m - 1);
        long[][] dp = new long[numStates][n];
        for (long[] row : dp) Arrays.fill(row, INF);

        // Start at bar 0 exiting via pairV[0] (entry was pairU[0])
        dp[0][1] = 0L; // bar 0, endBit 1 (pairV[0])

        int fullRed = numStates - 1;
        for (int mRed = 0; mRed < fullRed; mRed++) {
            long[] curRow = dp[mRed];
            int unvisBars = fullRed ^ mRed;

            // Active bars in (mRed << 1) | 1
            int visBars = (mRed << 1) | 1;
            for (int bBits = visBars; bBits != 0; bBits &= bBits - 1) {
                int bar = Integer.numberOfTrailingZeros(bBits);
                int idx0 = bar << 1;
                int idx1 = idx0 | 1;
                long c0 = curRow[idx0];
                long c1 = curRow[idx1];
                if (c0 >= INF / 2 && c1 >= INF / 2) continue;

                int endU = pairU[bar], endV = pairV[bar];
                long[] wU = (c0 < INF / 2) ? w[endU] : null;
                long[] wV = (c1 < INF / 2) ? w[endV] : null;

                for (int uBits = unvisBars; uBits != 0; uBits &= uBits - 1) {
                    int nbBit = Integer.numberOfTrailingZeros(uBits); // 0 .. m-2 -> bar (nbBit + 1)
                    int nxtBar = nbBit + 1;
                    int nxtMRed = mRed | (1 << nbBit);
                    long[] nxtRow = dp[nxtMRed];

                    int nu = pairU[nxtBar], nv = pairV[nxtBar];
                    int outIfEnterU = (nxtBar << 1) | 1; // enter nu -> exit nv
                    int outIfEnterV = (nxtBar << 1);     // enter nv -> exit nu

                    if (wU != null) {
                        long cand1 = c0 + wU[nu];
                        if (cand1 < nxtRow[outIfEnterU]) nxtRow[outIfEnterU] = cand1;
                        long cand2 = c0 + wU[nv];
                        if (cand2 < nxtRow[outIfEnterV]) nxtRow[outIfEnterV] = cand2;
                    }
                    if (wV != null) {
                        long cand1 = c1 + wV[nu];
                        if (cand1 < nxtRow[outIfEnterU]) nxtRow[outIfEnterU] = cand1;
                        long cand2 = c1 + wV[nv];
                        if (cand2 < nxtRow[outIfEnterV]) nxtRow[outIfEnterV] = cand2;
                    }
                }
            }
        }

        // Close back to entry vertex pairU[0] of bar 0 and add matchingCost once!
        int startEntry = pairU[0];
        long bestBridge = INF;
        long[] lastRow = dp[fullRed];
        for (int bar = 1; bar < m; bar++) {
            long c0 = lastRow[bar << 1];
            if (c0 < INF / 2) {
                long cand = c0 + w[pairU[bar]][startEntry];
                if (cand < bestBridge) bestBridge = cand;
            }
            long c1 = lastRow[(bar << 1) | 1];
            if (c1 < INF / 2) {
                long cand = c1 + w[pairV[bar]][startEntry];
                if (cand < bestBridge) bestBridge = cand;
            }
        }
        return (bestBridge >= INF / 2) ? INF : (matchingCost + bestBridge);
    }

    // ==========================================================================================
    // PART 2: EXACT SYMMETRIC HUNGARIAN DUAL (GUARANTEED NON-NEGATIVE barW[i][j] >= 0!)
    // ==========================================================================================

    static record MatchingDual(long sumPi, long[] pi, long[][] barW) {}

    /**
     * Solves symmetric assignment dual u[i] + v[j] <= w[i][j] (i != j), then sets
     * pi[i] = floor((u[i] + v[i]) / 2). Because (u[i]+v[i]) + (u[j]+v[j]) <= w[i][j] + w[j][i] = 2*w[i][j],
     * barW[i][j] = w[i][j] - pi[i] - pi[j] >= 0 holds EXACTLY for all i != j!
     * For every perfect matching M: w(M) = sum(pi) + barW(M).
     */
    static MatchingDual computeExactSymmetricDual(long[][] w) {
        int n = w.length;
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
                long delta = INF;
                int j1 = 0;
                for (int j = 1; j <= n; j++) {
                    if (!used[j]) {
                        long cur = (i0 == j) ? INF : (w[i0 - 1][j - 1] - u[i0] - v[j]);
                        if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                        if (minv[j] < delta) { delta = minv[j]; j1 = j; }
                    }
                }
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

        long[] pi = new long[n];
        long sumPi = 0L;
        for (int i = 0; i < n; i++) {
            pi[i] = Math.floorDiv(u[i + 1] + v[i + 1], 2L);
            sumPi += pi[i];
        }
        long[][] barW = new long[n][n];
        for (int i = 0; i < n; i++) {
            barW[i][i] = INF;
            for (int j = i + 1; j < n; j++) {
                long rc = w[i][j] - pi[i] - pi[j];
                if (rc < 0) throw new AssertionError("Symmetric dual invariant violated: rc=" + rc);
                barW[i][j] = barW[j][i] = rc;
            }
        }
        return new MatchingDual(sumPi, pi, barW);
    }

    // ==========================================================================================
    // PART 3: FAST MULTI-START 2-OPT UPPER BOUND FOR GENERAL SYMMETRIC K_n
    // ==========================================================================================

    static long computeGeneralKn2OptUB(long[][] w, int restarts, long seed) {
        int n = w.length;
        SplittableRandom rng = new SplittableRandom(seed);
        long best = INF;
        int[] tour = new int[n];
        boolean[] used = new boolean[n];

        for (int rep = 0; rep < restarts; rep++) {
            Arrays.fill(used, false);
            int cur = rng.nextInt(n);
            tour[0] = cur;
            used[cur] = true;
            for (int step = 1; step < n; step++) {
                int bestNxt = -1;
                long bestScore = INF;
                for (int v = 0; v < n; v++) {
                    if (!used[v]) {
                        long sc = w[cur][v];
                        if (rep > 0) sc += (sc / 30 + 1) * rng.nextInt(5);
                        if (sc < bestScore) { bestScore = sc; bestNxt = v; }
                    }
                }
                tour[step] = bestNxt;
                used[bestNxt] = true;
                cur = bestNxt;
            }

            // Full 2-Opt local search
            for (int pass = 0; pass < 60; pass++) {
                boolean imp = false;
                for (int a = 0; a < n - 2; a++) {
                    int u1 = tour[a], v1 = tour[a + 1];
                    long old1 = w[u1][v1];
                    for (int b = a + 2; b < n; b++) {
                        if (a == 0 && b == n - 1) continue;
                        int u2 = tour[b], v2 = tour[(b + 1) % n];
                        if (w[u1][u2] + w[v1][v2] < old1 + w[u2][v2]) {
                            for (int l = a + 1, r = b; l < r; l++, r--) {
                                int tmp = tour[l]; tour[l] = tour[r]; tour[r] = tmp;
                            }
                            v1 = tour[a + 1];
                            old1 = w[u1][v1];
                            imp = true;
                        }
                    }
                }
                if (!imp) break;
            }
            long cost = 0L;
            for (int i = 0; i < n; i++) cost += w[tour[i]][tour[(i + 1) % n]];
            if (cost < best) best = cost;
        }
        return best;
    }

    // ==========================================================================================
    // PART 4: EXACT CERTIFIED MATCHING-CONTRACTED BAR-TSP SOLVER & MATCHING ENUMERATOR
    //         (WITH EXACT 2-OPT MATCHING FILTER + ADMISSIBLE DUAL LOWER BOUND + DYNAMIC UB!)
    // ==========================================================================================

    static record MatchingSolverResult(
            boolean certifiedComplete,
            long optCost,
            long matchingsEnumerated,
            long barTspCalls,
            long prunedBy2OptPairs,
            long prunedByCompFloor,
            long dfsNodes,
            BitSet compatUnion,
            double ms) {}

    /**
     * Exact Matching-Contracted Bar-TSP Solver / Auditor:
     *   - If `fixedThreshold >= 0`: enumerates ALL perfect matchings M with w(M) <= fixedThreshold
     *     (used to measure exact K_raw, K_2opt, and exact Matching-Union |C_PM(w)|!).
     *   - If `fixedThreshold < 0`: LIVE EXACT TSP SOLVER mode! Computes initial 2-Opt UB,
     *     dynamically tightens threshold to floor((bestUB - 1) / 2), runs exact O(n^2 * 1.414^n)
     *     Bar-TSP on surviving matchings, and CERTIFIES 100% global optimality when DFS ends!
     */
    static MatchingSolverResult runCertifiedMatchingEngine(
            long[][] w, boolean use2OptFilter, long fixedThreshold,
            boolean collectCompatUnion, long maxMatchingsCap, long seed) {
        long t0 = System.nanoTime();
        int n = w.length;
        int m = n / 2;

        MatchingDual dual = computeExactSymmetricDual(w);
        long[][] barW = dual.barW();
        long sumPi = dual.sumPi();

        // Pre-sort neighbors of every vertex u ascending by barW[u][v] for fail-fast DFS branching!
        int[][] sortedNbrs = new int[n][n - 1];
        for (int u = 0; u < n; u++) {
            Integer[] ord = new Integer[n - 1];
            int idx = 0;
            for (int v = 0; v < n; v++) if (v != u) ord[idx++] = v;
            final int fu = u;
            Arrays.sort(ord, Comparator.comparingLong(v -> barW[fu][v]));
            for (int i = 0; i < n - 1; i++) sortedNbrs[u][i] = ord[i];
        }

        boolean liveSolveMode = (fixedThreshold < 0);
        long initUB = liveSolveMode ? computeGeneralKn2OptUB(w, 24, seed) : INF;
        // Dynamic barW threshold: w(M) <= thresh  <=>  barW(M) <= thresh - sumPi
        // In live solve mode, we only need matchings with 2 * w(M) < bestUB <=> w(M) <= (bestUB - 1) / 2!
        long[] bestUB = {initUB};
        long[] barCap = {liveSolveMode ? Math.floorDiv(initUB - 1L, 2L) - sumPi : (fixedThreshold - sumPi)};

        BitSet compatUnion = collectCompatUnion ? new BitSet(1 << n) : null;
        int[] subBuf = collectCompatUnion ? new int[1 << m] : null;

        int[] pairU = new int[m];
        int[] pairV = new int[m];
        long[] stats = new long[5]; // 0:matchings, 1:barTspCalls, 2:pruned2Opt, 3:prunedComp, 4:dfsNodes
        boolean[] capped = {false};

        int fullMask = (1 << n) - 1;
        dfsMatchings(0, fullMask, 0L, w, barW, sumPi, sortedNbrs,
                pairU, pairV, use2OptFilter, liveSolveMode, bestUB, barCap,
                compatUnion, subBuf, maxMatchingsCap, stats, capped);

        double ms = (System.nanoTime() - t0) / 1e6;
        return new MatchingSolverResult(
                !capped[0], bestUB[0], stats[0], stats[1], stats[2], stats[3], stats[4], compatUnion, ms);
    }

    static void dfsMatchings(
            int depth, int unvisMask, long curBarCost,
            long[][] w, long[][] barW, long sumPi, int[][] sortedNbrs,
            int[] pairU, int[] pairV, boolean use2OptFilter, boolean liveSolveMode,
            long[] bestUB, long[] barCap, BitSet compatUnion, int[] subBuf,
            long maxCap, long[] stats, boolean[] capped) {

        if (capped[0]) return;
        stats[4]++;
        int m = pairU.length;

        if (depth == m) {
            if (curBarCost > barCap[0]) return;
            stats[0]++;
            if (stats[0] > maxCap) { capped[0] = true; return; }

            if (compatUnion != null) {
                subBuf[0] = 0;
                for (int i = 0; i < m; i++) {
                    int pm = (1 << pairU[i]) | (1 << pairV[i]);
                    int half = 1 << i;
                    for (int s = 0; s < half; s++) subBuf[half + s] = subBuf[s] | pm;
                }
                int lim = 1 << m;
                for (int s = 0; s < lim; s++) compatUnion.set(subBuf[s]);
            }

            if (liveSolveMode) {
                // Exact Complementary Degree-1 Floor Check: M_2 = H* \ M MUST avoid all edges of M!
                long compSum = 0L;
                for (int i = 0; i < m; i++) {
                    int u = pairU[i], v = pairV[i];
                    // Cheapest edge out of u avoiding v, and out of v avoiding u
                    int[] nu = sortedNbrs[u], nv = sortedNbrs[v];
                    compSum += (nu[0] != v) ? barW[u][nu[0]] : barW[u][nu[1]];
                    compSum += (nv[0] != u) ? barW[v][nv[0]] : barW[v][nv[1]];
                }
                long compBarLB = (compSum + 1L) >>> 1;
                if (2L * sumPi + curBarCost + compBarLB >= bestUB[0]) {
                    stats[3]++;
                    return;
                }

                stats[1]++;
                long candOpt = solveExactBarTSP(w, pairU, pairV, sumPi + curBarCost);
                if (candOpt < bestUB[0]) {
                    bestUB[0] = candOpt;
                    barCap[0] = Math.floorDiv(candOpt - 1L, 2L) - sumPi;
                }
            }
            return;
        }

        // Exact O(rem^2) Admissible Dual Lower Bound + Fail-Fast Most-Constrained Vertex Selection!
        // For every remaining vertex x, compute min1[x] & min2[x] among remaining vertices.
        // Sum of min1[x] divided by 2 (ceiling) is 100% admissible lower bound on remaining barW!
        // Pick the remaining vertex u with LARGEST regret (min2 - min1) or largest min1 to fail fast!
        long sumMin1 = 0L;
        int bestU = -1;
        long bestScore = -1L;

        for (int xb = unvisMask; xb != 0; xb &= xb - 1) {
            int x = Integer.numberOfTrailingZeros(xb);
            int[] nbrs = sortedNbrs[x];
            long m1 = INF, m2 = INF;
            for (int y : nbrs) {
                if (((unvisMask >>> y) & 1) != 0) {
                    long c = barW[x][y];
                    if (m1 == INF) { m1 = c; }
                    else { m2 = c; break; } // nbrs is already sorted ascending!
                }
            }
            sumMin1 += m1;
            long sc = (m2 == INF ? 0L : (m2 - m1)) + m1;
            if (sc > bestScore) { bestScore = sc; bestU = x; }
        }

        long remLB = (sumMin1 + 1L) >>> 1;
        if (curBarCost + remLB > barCap[0]) return;

        // Branch on partners v of bestU in ascending order of barW[bestU][v]
        int maskWithoutU = unvisMask ^ (1 << bestU);
        int[] uNbrs = sortedNbrs[bestU];
        for (int v : uNbrs) {
            if (((maskWithoutU >>> v) & 1) == 0) continue;
            long edgeBar = barW[bestU][v];
            if (curBarCost + edgeBar > barCap[0]) break; // Sorted ascending -> all further partners exceed cap!

            // Exact 2-Opt Matching Necessity Filter:
            // For every previously chosen edge (a, b), (bestU, v) + (a, b) CANNOT strictly exceed BOTH
            // alternative pairings (a, bestU)+(b, v) AND (a, v)+(b, bestU)!
            if (use2OptFilter) {
                long wUV = w[bestU][v];
                boolean violates2Opt = false;
                for (int prev = 0; prev < depth; prev++) {
                    int a = pairU[prev], b = pairV[prev];
                    long sumCur = w[a][b] + wUV;
                    long alt1 = w[a][bestU] + w[b][v];
                    long alt2 = w[a][v] + w[b][bestU];
                    if (sumCur > alt1 && sumCur > alt2) {
                        violates2Opt = true;
                        break;
                    }
                }
                if (violates2Opt) {
                    stats[2]++;
                    continue;
                }
            }

            pairU[depth] = bestU;
            pairV[depth] = v;
            dfsMatchings(depth + 1, maskWithoutU ^ (1 << v), curBarCost + edgeBar,
                    w, barW, sumPi, sortedNbrs, pairU, pairV, use2OptFilter, liveSolveMode,
                    bestUB, barCap, compatUnion, subBuf, maxCap, stats, capped);
            if (capped[0]) return;
        }
    }

    // ==========================================================================================
    // EXACT HELD-KARP BASELINE + 5 GRAPH GENERATORS
    // ==========================================================================================

    static long solveHeldKarpExact(long[][] w) {
        int n = w.length;
        int full = (1 << n) - 1;
        long[][] dp = new long[1 << n][n];
        for (long[] row : dp) Arrays.fill(row, INF);
        dp[1][0] = 0L;
        for (int mask = 1; mask < full; mask += 2) {
            for (int u = 0; u < n; u++) {
                long cur = dp[mask][u];
                if (cur >= INF / 2) continue;
                int rem = full ^ mask;
                while (rem != 0) {
                    int bit = rem & -rem;
                    int v = Integer.numberOfTrailingZeros(bit);
                    rem ^= bit;
                    long cand = cur + w[u][v];
                    int nm = mask | bit;
                    if (cand < dp[nm][v]) dp[nm][v] = cand;
                }
            }
        }
        long best = INF;
        for (int u = 1; u < n; u++) best = Math.min(best, dp[full][u] + w[u][0]);
        return best;
    }

    static long[][] makeGeneralKnFamily(int n, int fam, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] w = new long[n][n];
        for (int i = 0; i < n; i++) w[i][i] = INF;

        if (fam == 0) {
            double[] px = new double[n], py = new double[n];
            for (int i = 0; i < n; i++) { px[i] = rng.nextDouble() * 1e6; py[i] = rng.nextDouble() * 1e6; }
            for (int i = 0; i < n; i++)
                for (int j = i + 1; j < n; j++)
                    w[i][j] = w[j][i] = Math.round(Math.hypot(px[i] - px[j], py[i] - py[j])) * 64L + rng.nextInt(32);
        } else if (fam == 1) {
            int[] perm = randomPerm(n, rng);
            double[] px = new double[n], py = new double[n];
            for (int i = 0; i < n; i++) {
                boolean right = (i >= n / 2);
                px[perm[i]] = (right ? 700_000.0 : 0.0) + rng.nextDouble() * 250_000.0;
                py[perm[i]] = rng.nextDouble() * 400_000.0;
            }
            for (int i = 0; i < n; i++)
                for (int j = i + 1; j < n; j++)
                    w[i][j] = w[j][i] = Math.round(Math.hypot(px[i] - px[j], py[i] - py[j])) * 64L + rng.nextInt(32);
        } else if (fam == 2) {
            int[] perm = randomPerm(n, rng);
            boolean[] side = new boolean[n];
            for (int i = 0; i < n / 2; i++) side[perm[i]] = true;
            for (int i = 0; i < n; i++)
                for (int j = i + 1; j < n; j++)
                    w[i][j] = w[j][i] = (side[i] != side[j])
                            ? (10_000L + rng.nextLong(20_000L))
                            : (60_000L + rng.nextLong(40_000L));
            int a0 = perm[0], a1 = perm[1], b0 = perm[n / 2], b1 = perm[n / 2 + 1];
            w[a0][a1] = w[a1][a0] = 6_000L + rng.nextLong(1_000L);
            w[b0][b1] = w[b1][b0] = 6_000L + rng.nextLong(1_000L);
        } else if (fam == 3) {
            for (int i = 0; i < n; i++)
                for (int j = i + 1; j < n; j++)
                    w[i][j] = w[j][i] = 10_000L + rng.nextLong(1_000_000L);
        } else {
            for (int i = 0; i < n; i++)
                for (int j = i + 1; j < n; j++)
                    w[i][j] = w[j][i] = 1_000_000_000L + rng.nextInt(500);
        }
        return w;
    }

    static int[] randomPerm(int n, SplittableRandom rng) {
        int[] p = new int[n];
        for (int i = 0; i < n; i++) p[i] = i;
        for (int i = n - 1; i > 0; i--) {
            int j = rng.nextInt(i + 1);
            int t = p[i]; p[i] = p[j]; p[j] = t;
        }
        return p;
    }

    // ==========================================================================================
    // EXP 1: STRICT SELF-TEST (15/15 vs HELD-KARP) & EXACT 2-OPT MATCHING FILTER AUDIT
    // ==========================================================================================

    static void runExp1SelfTestAnd2OptFilterAudit() {
        System.out.println("\n==============================================================================================");
        System.out.println(" EXP 1: EXACTNESS SELF-TEST (ALL 5 FAMILIES, n=8,10,12) & 2-OPT MATCHING FILTER POWER");
        System.out.println("==============================================================================================\n");

        int passed = 0;
        for (int n : new int[]{8, 10, 12}) {
            for (int fam = 0; fam < 5; fam++) {
                long[][] w = makeGeneralKnFamily(n, fam, 0x1000L + n * 71L + fam * 13L);
                long hk = solveHeldKarpExact(w);
                MatchingSolverResult rNo2 = runCertifiedMatchingEngine(w, false, -1L, false, 1_000_000L, 42L + n + fam);
                MatchingSolverResult r2Opt = runCertifiedMatchingEngine(w, true, -1L, false, 1_000_000L, 42L + n + fam);
                if (!rNo2.certifiedComplete() || !r2Opt.certifiedComplete()
                        || rNo2.optCost() != hk || r2Opt.optCost() != hk) {
                    throw new AssertionError("Self-test mismatch at n=" + n + " fam=" + fam
                            + ": HK=" + hk + " no2=" + rNo2.optCost() + " 2opt=" + r2Opt.optCost());
                }
                passed++;
            }
        }
        System.out.printf("  [Self-Test] Certified Matching + 1.4142^n Bar-TSP matched Held-Karp on %d/%d graphs (BOTH raw & 2-opt = 100%% EXACT!)%n%n",
                passed, passed);

        System.out.println("  [Exact 2-Opt Matching Filter Impact at n = 14 (Total Perfect Matchings = 135,135 | 2^14 = 16,384)]");
        System.out.println("  Graph Family            | Raw K (w<=OPT/2) | 2-Opt Valid K | 2-Opt Shrink | Total Work K*2^(n/2) vs 2^n");
        System.out.println("  ------------------------|------------------|---------------|--------------|-----------------------------");

        int n = 14;
        long twoN = 1L << n;
        long halfTwoN = 1L << (n / 2);
        for (int fam = 0; fam < 5; fam++) {
            long[][] w = makeGeneralKnFamily(n, fam, 0x1400L + fam * 97L);
            long hk = solveHeldKarpExact(w);
            long thresh = hk / 2L;
            MatchingSolverResult raw = runCertifiedMatchingEngine(w, false, thresh, false, 200_000L, 1L);
            MatchingSolverResult f2o = runCertifiedMatchingEngine(w, true,  thresh, false, 200_000L, 1L);
            long work = f2o.matchingsEnumerated() * halfTwoN;
            String rawStr = raw.certifiedComplete() ? String.format("%,16d", raw.matchingsEnumerated()) : ">200,000 (CAP)";
            String f2Str  = f2o.certifiedComplete() ? String.format("%,13d", f2o.matchingsEnumerated()) : ">200,000 (CAP)";
            double shrink = (f2o.matchingsEnumerated() > 0) ? ((double) raw.matchingsEnumerated() / f2o.matchingsEnumerated()) : 1.0;
            String vs2n = (!f2o.certifiedComplete()) ? "EXCEEDS 2^n"
                        : (work < twoN ? String.format("%,d (%.2fx < 2^n!)", work, (double) twoN / Math.max(1, work))
                                       : String.format("%,d (%.1fx > 2^n)", work, (double) work / twoN));
            System.out.printf("  %-23s | %16s | %13s | %11.2fx | %s%n",
                    FAMILY_NAMES[fam], rawStr, f2Str, shrink, vs2n);
        }
    }

    // ==========================================================================================
    // EXP 2: MATCHING-ENTROPY SCALING CURVE (n = 8 .. 16) — DOES K_2opt(n) GROW < 1.4142^n?!
    // ==========================================================================================

    static void runExp2MatchingEntropyScalingCurve() {
        System.out.println("\n==============================================================================================");
        System.out.println(" EXP 2: MATCHING-ENTROPY SCALING CURVE (n = 8 .. 16) — BASE b OF K_2opt(n) vs. sqrt(2) = 1.4142!");
        System.out.println("==============================================================================================");
        System.out.println("  Breakthrough Threshold: Total Time = K_2opt(n) * 1.4142^n < 2^n  <==>  Base b(K_2opt) < 1.4142!\n");
        System.out.println("  Graph Family            |   n=8  |  n=10  |  n=12  |   n=14  |    n=16   | Marg Base (12->16) | Beats 2^n?");
        System.out.println("  ------------------------|--------|--------|--------|---------|-----------|--------------------|------------");

        int[] ns = {8, 10, 12, 14, 16};
        for (int fam = 0; fam < 5; fam++) {
            double[] avgK = new double[ns.length];
            boolean[] hitCap = new boolean[ns.length];
            for (int ni = 0; ni < ns.length; ni++) {
                int n = ns[ni];
                int reps = (n <= 12) ? 6 : ((n == 14) ? 4 : 3);
                long sumK = 0L;
                for (int r = 0; r < reps; r++) {
                    long[][] w = makeGeneralKnFamily(n, fam, 0x20000L + fam * 1000L + n * 53L + r * 19L);
                    long hk = solveHeldKarpExact(w);
                    MatchingSolverResult res = runCertifiedMatchingEngine(w, true, hk / 2L, false, 150_000L, 1L);
                    if (!res.certifiedComplete()) hitCap[ni] = true;
                    sumK += res.matchingsEnumerated();
                }
                avgK[ni] = (double) sumK / reps;
            }

            // Compute 4-step marginal base (n=12 -> n=16) or (n=10 -> n=14) if n=16 capped
            String margStr, verdict;
            if (!hitCap[4] && avgK[2] > 0.5 && avgK[4] > 0.5) {
                double b = Math.pow(avgK[4] / avgK[2], 0.25);
                double totBase = b * Math.sqrt(2.0);
                margStr = String.format("b=%.3f (tot %.3f^n)", b, totBase);
                verdict = (b < 1.4142) ? "YES! < 2^n!" : "NO (>2^n)";
            } else if (!hitCap[3] && avgK[1] > 0.5) {
                double b = Math.pow(avgK[3] / avgK[1], 0.25);
                margStr = String.format("b>=%.3f (10->14)", b);
                verdict = "NO (BLOWS UP)";
            } else {
                margStr = "EXPLODED >150k";
                verdict = "NO (BLOWS UP)";
            }

            System.out.printf("  %-23s | %6.1f | %6.1f | %6.1f | %7.1f | %9s | %-18s | %s%n",
                    FAMILY_NAMES[fam], avgK[0], avgK[1], avgK[2], avgK[3],
                    hitCap[4] ? ">150,000" : String.format("%,9.1f", avgK[4]),
                    margStr, verdict);
        }
    }

    // ==========================================================================================
    // EXP 3: MATCHING-UNION SUBSET COMPRESSION |C_PM(w)| vs. 2^n (n = 8 .. 16)
    // ==========================================================================================

    static void runExp3MatchingUnionSubsetCompression() {
        System.out.println("\n==============================================================================================");
        System.out.println(" EXP 3: MATCHING-UNION SUBSET FAMILY |C_PM(w)| vs. 2^n (DO OVERLAPPING MATCHINGS COMPRESS < 2^n?)");
        System.out.println("==============================================================================================\n");
        System.out.println("  Graph Family            | n=10 (/1024) | n=12 (/4096) | n=14 (/16384) | n=16 (/65536)      | 2-Step Marg (14->16)");
        System.out.println("  ------------------------|--------------|--------------|---------------|--------------------|---------------------");

        int[] ns = {10, 12, 14, 16};
        for (int fam = 0; fam < 5; fam++) {
            int[] sizes = new int[ns.length];
            boolean[] capped = new boolean[ns.length];
            for (int ni = 0; ni < ns.length; ni++) {
                int n = ns[ni];
                long[][] w = makeGeneralKnFamily(n, fam, 0x30000L + fam * 500L + n * 41L);
                long hk = solveHeldKarpExact(w);
                MatchingSolverResult res = runCertifiedMatchingEngine(w, true, hk / 2L, true, 80_000L, 1L);
                sizes[ni] = res.compatUnion().cardinality();
                capped[ni] = !res.certifiedComplete();
            }
            String s16 = capped[3]
                    ? String.format(">%,6d (CAP)", sizes[3])
                    : String.format("%,6d (%.4f^n)", sizes[3], Math.pow(Math.max(1, sizes[3]), 1.0 / 16.0));
            String marg = (!capped[2] && !capped[3] && sizes[2] > 0)
                    ? String.format("%.4f^n", Math.sqrt((double) sizes[3] / sizes[2]))
                    : "CAPPED (~2.0^n)";
            System.out.printf("  %-23s | %12d | %12d | %13d | %-18s | %s%n",
                    FAMILY_NAMES[fam], sizes[0], sizes[1], sizes[2], s16, marg);
        }
    }

    // ==========================================================================================
    // EXP 4: LIVE EXACT RACE — CERTIFYING GENERAL DENSE K_16 .. K_24 PAST HELD-KARP'S 3.2 GB WALL!
    // ==========================================================================================

    static void runExp4LiveExactRacePastHeldKarp() {
        System.out.println("\n==============================================================================================");
        System.out.println(" EXP 4: LIVE 100%-EXACT RACE — PATH 1 CERTIFIED MATCHING + 1.414^n BAR-TSP vs. HELD-KARP!");
        System.out.println("==============================================================================================\n");
        System.out.println("  General Dense K_n Instance   |  n | Held-Karp (RAM / Time) | Path 1 Exact (RAM / Time) | Bar-TSP Calls | Exact Cert?");
        System.out.println("  -----------------------------|----|------------------------|---------------------------|---------------|-------------");

        int[][] cases = {
            {16, 0}, {16, 1}, {16, 2}, {16, 3},
            {18, 0}, {18, 1},
            {20, 0}, {20, 1},
            {22, 0}, {22, 1},
            {24, 0}, {24, 1}
        };

        for (int[] cfg : cases) {
            int n = cfg[0], fam = cfg[1];
            long seed = 0x40000L + n * 131L + fam * 29L;
            long[][] w = makeGeneralKnFamily(n, fam, seed);
            long path1RamKB = Math.max(1L, ((1L << (n / 2 - 1)) * n * 8L) / 1024L);

            long hkOpt = -1L;
            String hkStr;
            if (n <= 18) {
                long tH = System.nanoTime();
                hkOpt = solveHeldKarpExact(w);
                double hMs = (System.nanoTime() - tH) / 1e6;
                long hkRamKB = ((1L << n) * n * 8L) / 1024L;
                hkStr = String.format("%6d KB / %6.1f ms", hkRamKB, hMs);
            } else {
                long hkMB = ((1L << n) * n * 8L) / (1024L * 1024L);
                hkStr = String.format("SKIP (%,d MB RAM!)", hkMB);
            }

            MatchingSolverResult res = runCertifiedMatchingEngine(w, true, -1L, false, 150_000L, seed + 7L);
            if (hkOpt != -1L && res.certifiedComplete() && res.optCost() != hkOpt) {
                throw new AssertionError("LIVE RACE MISMATCH at n=" + n + " fam=" + fam + ": " + res.optCost() + " vs " + hkOpt);
            }

            String certStr;
            if (!res.certifiedComplete()) {
                certStr = "CAPPED (>150k M)";
            } else if (hkOpt != -1L) {
                certStr = "EXACT == HK!";
            } else {
                certStr = String.format("100%% OPT=%,d", res.optCost());
            }

            System.out.printf("  %-28s | %2d | %-22s | %5d KB / %8.2f ms    | %,13d | %s%n",
                    FAMILY_NAMES[fam].trim(), n, hkStr, path1RamKB, res.ms(), res.barTspCalls(), certStr);
        }
    }
}
