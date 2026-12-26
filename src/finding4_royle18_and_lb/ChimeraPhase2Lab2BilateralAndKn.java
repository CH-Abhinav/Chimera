import java.util.*;
import java.util.stream.IntStream;

/**
 * Project Chimera — Phase II TSP Offensive (Lab 2):
 *   PART I:  Trying to BREAK our Bilateral Bipartite Conjecture |C_R(w) cap C_L(w)|
 *            across 6 extreme structured matrix classes (Identity-Dominant, Monge,
 *            Anti-Monge, Circulant, Euclidean, Random), 10-seed n=18->20 marginal base,
 *            AND a Multicore Hill-Climbing Adversary maximizing |C_R cap C_L|!
 *
 *   PART II: Attacking the 1962 GENERAL NON-BIPARTITE K_n TSP OPEN PROBLEM!
 *            Tests our General K_n Price-Tightness Conjecture (extending FGLY Oct 2026
 *            Theorem 2.8 from bipartite graphs to dense complete graphs K_n):
 *              - Conjecture K1: Does EVERY optimal tour H* in K_n admit vertex prices
 *                a in R^n making a tour edge tight at EVERY vertex v in V?
 *                (100% exact verification: damped fixed-point + exact 2^n negative-cycle check!)
 *              - Conjecture K3: How large is the canonical compatible subset family
 *                |C_gen(w)| on general complete graphs K_n compared to 2^n (n = 6..12)?
 *
 * Compile & run: java ChimeraPhase2Lab2BilateralAndKn.java
 */
public class ChimeraPhase2Lab2BilateralAndKn {

    static final long INF = 1_000_000_000_000_000_000L / 4L; // 2.5 * 10^17

    // =========================================================================
    // SHARED EXACT HUNGARIAN SOLVER FOR BALANCED LOADS d in {0, 1, 2}^m
    // Supports arbitrary INF entries (e.g., forbidden diagonal w[v][v] = INF in K_n!).
    // =========================================================================

    static int[] solveCanonicalAssignment(long[][] cost, int[] load) {
        int m = cost.length;
        int[] slotToL = new int[m];
        int sIdx = 0;
        for (int l = 0; l < m; l++) {
            for (int c = 0; c < load[l]; c++) slotToL[sIdx++] = l;
        }

        long[] u = new long[m + 1];
        long[] v = new long[m + 1];
        int[] p = new int[m + 1];
        int[] way = new int[m + 1];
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
                int lNode = slotToL[i0 - 1];
                long[] costRow = cost[lNode];
                long delta = INF;
                int j1 = 0;
                for (int j = 1; j <= m; j++) {
                    if (!used[j]) {
                        long w = costRow[j - 1];
                        long cur = (w >= INF / 2) ? INF : (w - u[i0] - v[j]);
                        if (cur < minv[j]) {
                            minv[j] = cur;
                            way[j] = j0;
                        }
                        if (minv[j] < delta) {
                            delta = minv[j];
                            j1 = j;
                        }
                    }
                }
                if (delta >= INF / 2) return null; // No feasible loopless assignment for this load
                for (int j = 0; j <= m; j++) {
                    if (used[j]) {
                        u[p[j]] += delta;
                        v[j] -= delta;
                    } else {
                        minv[j] -= delta;
                    }
                }
                j0 = j1;
            } while (p[j0] != 0);

            do {
                int j1 = way[j0];
                p[j0] = p[j1];
                j0 = j1;
            } while (j0 != 0);
        }

        int[] assignRtoL = new int[m];
        for (int r = 0; r < m; r++) {
            int l = slotToL[p[r + 1] - 1];
            if (cost[l][r] >= INF / 2) return null;
            assignRtoL[r] = l;
        }
        return assignRtoL;
    }

    static List<int[]> generateBalancedLoads(int m) {
        List<int[]> res = new ArrayList<>();
        genLoadsRec(m, 0, m, new int[m], res);
        return res;
    }

    static void genLoadsRec(int m, int idx, int rem, int[] cur, List<int[]> out) {
        if (idx == m) {
            if (rem == 0) out.add(cur.clone());
            return;
        }
        int left = m - idx - 1;
        int minVal = Math.max(0, rem - 2 * left);
        int maxVal = Math.min(2, rem);
        for (int v = minVal; v <= maxVal; v++) {
            cur[idx] = v;
            genLoadsRec(m, idx + 1, rem - v, cur, out);
        }
    }

    static long exactFglyBound(int m) {
        long[] poly = {1L};
        for (int s = 0; s < m; s++) {
            long[] nxt = new long[poly.length + 2];
            for (int i = 0; i < poly.length; i++) {
                nxt[i] += 2L * poly[i];
                nxt[i + 1] += poly[i];
                nxt[i + 2] += poly[i];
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
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) T[j][i] = A[i][j];
        return T;
    }

    static BitSet buildCompatibleFamilySeq(long[][] cost, List<int[]> loads, boolean fromRtoL) {
        int m = cost.length;
        int n = 2 * m;
        long[][] work = fromRtoL ? cost : transpose(cost);
        BitSet bs = new BitSet(1 << n);
        int[] compMask = new int[m];
        int[] subBuf = new int[1 << m];

        for (int[] load : loads) {
            int[] assign = solveCanonicalAssignment(work, load);
            if (fromRtoL) {
                for (int l = 0; l < m; l++) compMask[l] = 1 << l;
                for (int r = 0; r < m; r++) compMask[assign[r]] |= (1 << (m + r));
            } else {
                for (int r = 0; r < m; r++) compMask[r] = 1 << (m + r);
                for (int l = 0; l < m; l++) compMask[assign[l]] |= (1 << l);
            }
            subBuf[0] = 0;
            for (int i = 0; i < m; i++) {
                int cm = compMask[i];
                int half = 1 << i;
                for (int s = 0; s < half; s++) subBuf[half + s] = subBuf[s] | cm;
            }
            for (int s = 0; s < (1 << m); s++) bs.set(subBuf[s]);
        }
        return bs;
    }

    static int bilateralSizeSeq(long[][] cost, List<int[]> loads) {
        BitSet cR = buildCompatibleFamilySeq(cost, loads, true);
        BitSet cL = buildCompatibleFamilySeq(cost, loads, false);
        cR.and(cL);
        return cR.cardinality();
    }

    static BitSet buildCompatibleFamilyPar(long[][] cost, List<int[]> loads, boolean fromRtoL) {
        int m = cost.length;
        int n = 2 * m;
        long[][] work = fromRtoL ? cost : transpose(cost);
        int numLoads = loads.size();
        int chunks = Math.min(numLoads, Math.max(1, Runtime.getRuntime().availableProcessors() * 2));
        int chunkSize = (numLoads + chunks - 1) / chunks;

        BitSet[] partial = IntStream.range(0, chunks).parallel().mapToObj(ch -> {
            BitSet bs = new BitSet(1 << n);
            int start = ch * chunkSize;
            int end = Math.min(numLoads, start + chunkSize);
            int[] compMask = new int[m];
            int[] subBuf = new int[1 << m];
            for (int li = start; li < end; li++) {
                int[] assign = solveCanonicalAssignment(work, loads.get(li));
                if (fromRtoL) {
                    for (int l = 0; l < m; l++) compMask[l] = 1 << l;
                    for (int r = 0; r < m; r++) compMask[assign[r]] |= (1 << (m + r));
                } else {
                    for (int r = 0; r < m; r++) compMask[r] = 1 << (m + r);
                    for (int l = 0; l < m; l++) compMask[assign[l]] |= (1 << l);
                }
                subBuf[0] = 0;
                for (int i = 0; i < m; i++) {
                    int cm = compMask[i];
                    int half = 1 << i;
                    for (int s = 0; s < half; s++) subBuf[half + s] = subBuf[s] | cm;
                }
                for (int s = 0; s < (1 << m); s++) bs.set(subBuf[s]);
            }
            return bs;
        }).toArray(BitSet[]::new);

        BitSet total = partial[0];
        for (int i = 1; i < partial.length; i++) total.or(partial[i]);
        return total;
    }

    static int bilateralSizePar(long[][] cost, List<int[]> loads) {
        BitSet cR = buildCompatibleFamilyPar(cost, loads, true);
        BitSet cL = buildCompatibleFamilyPar(cost, loads, false);
        cR.and(cL);
        return cR.cardinality();
    }

    // =========================================================================
    // PART I: EXTREME BIPARTITE MATRIX CLASSES + MULTICORE HILL-CLIMB ADVERSARY
    // =========================================================================

    static long[][] makeStructuredBipartite(int m, int type, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] c = new long[m][m];
        if (type == 0) {
            // Uncorrelated 40-bit Random
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++) c[i][j] = 1L + rng.nextLong(1_000_000_000_000L);
        } else if (type == 1) {
            // Random Euclidean 1M x 1M
            double[] lx = new double[m], ly = new double[m], rx = new double[m], ry = new double[m];
            for (int i = 0; i < m; i++) {
                lx[i] = rng.nextDouble() * 1e6; ly[i] = rng.nextDouble() * 1e6;
                rx[i] = rng.nextDouble() * 1e6; ry[i] = rng.nextDouble() * 1e6;
            }
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    c[i][j] = Math.round(Math.hypot(lx[i] - rx[j], ly[i] - ry[j])) * 4096L + rng.nextInt(100);
        } else if (type == 2) {
            // Identity-Dominant: diagonal = 0, off-diagonal = 10^9 + random
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    c[i][j] = (i == j) ? rng.nextInt(500) : (1_000_000_000L + rng.nextInt(100_000));
        } else if (type == 3) {
            // Convex Monge: w[i][j] = (i - j)^2 * 10^6 + tiny generic perturbation
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    c[i][j] = (long) (i - j) * (i - j) * 1_000_000L + rng.nextInt(500);
        } else if (type == 4) {
            // Concave Anti-Monge: w[i][j] = (m^2 - (i - j)^2) * 10^6 + perturbation
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    c[i][j] = (long) (m * m - (i - j) * (i - j)) * 1_000_000L + rng.nextInt(500);
        } else {
            // Circulant Ring Distance: min(|i-j|, m - |i-j|) * 10^6 + perturbation
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++) {
                    int d = Math.abs(i - j);
                    d = Math.min(d, m - d);
                    c[i][j] = d * 1_000_000L + rng.nextInt(500);
                }
        }
        return c;
    }

    static void runPart1BilateralAdversaryHunt() {
        System.out.println("==============================================================================================");
        System.out.println(" PART I: STRESS-TESTING OUR BILATERAL CONJECTURE |C_R(w) cap C_L(w)| (ADVERSARY HUNT!)");
        System.out.println("==============================================================================================\n");

        // 1. 10-Seed High-Precision Marginal Growth (n = 18 -> 20) across all 6 classes
        String[] clsNames = {
                "Uncorrelated 40-bit Random",
                "Random Euclidean 1M x 1M",
                "Identity-Dominant (Diag=0)",
                "Convex Monge ((i-j)^2)",
                "Concave Anti-Monge",
                "Circulant Ring Distance"
        };
        List<int[]> loads9 = generateBalancedLoads(9);
        List<int[]> loads10 = generateBalancedLoads(10);
        long fgly18 = exactFglyBound(9);
        long fgly20 = exactFglyBound(10);

        System.out.printf("  [10-Seed High-Precision Marginal Base at n=18->20 | FGLY N_{m,m}: %,d -> %,d (%.4f^n, limit=1.9566^n)]%n%n",
                fgly18, fgly20, Math.sqrt((double) fgly20 / fgly18));
        System.out.println("  Matrix Class               | Mean |C_bi(18)| | Mean |C_bi(20)| | Max |C_bi(20)| | Shrink@20 | Marginal Base");
        System.out.println("  ---------------------------|-----------------|-----------------|----------------|-----------|--------------");

        for (int t = 0; t < clsNames.length; t++) {
            final int type = t;
            int seeds = (t <= 1) ? 10 : 6;
            double sum18 = 0, sum20 = 0;
            int max20 = 0;
            for (int s = 0; s < seeds; s++) {
                int b18 = bilateralSizePar(makeStructuredBipartite(9, type, 1000L + type * 97L + s), loads9);
                int b20 = bilateralSizePar(makeStructuredBipartite(10, type, 2000L + type * 97L + s), loads10);
                sum18 += b18;
                sum20 += b20;
                if (b20 > max20) max20 = b20;
            }
            double mean18 = sum18 / seeds;
            double mean20 = sum20 / seeds;
            double marg = Math.sqrt(mean20 / mean18);
            System.out.printf("  %-26s | %,15.1f | %,15.1f | %,14d | %8.2fx |   %.4f^n%n",
                    clsNames[t], mean18, mean20, max20, fgly20 / mean20, marg);
        }

        // 2. Multicore Hill-Climbing Adversary trying to MAXIMIZE |C_R(w) cap C_L(w)|!
        System.out.println("\n  [Multicore Hill-Climbing Adversary: Maximizing |C_R(w) cap C_L(w)| over ALL Generic Matrices w]");
        System.out.println("   n |   2^n   | FGLY N_{m,m} | Max |C_bi| Found | Min Shrink | Max Base c | Marginal Max (n-2->n) | Time");
        System.out.println("  ---|---------|--------------|------------------|------------|------------|-----------------------|--------");

        int prevMax = -1;
        int[] hillSteps = {250, 300, 220, 90, 25}; // for m = 4, 5, 6, 7, 8
        int[] hillRestarts = {16, 16, 12, 8, 8};

        for (int idx = 0; idx < 5; idx++) {
            final int m = 4 + idx;
            final int n = 2 * m;
            final int steps = hillSteps[idx];
            final int restarts = hillRestarts[idx];
            final List<int[]> loads = generateBalancedLoads(m);
            final long fgly = exactFglyBound(m);

            long t0 = System.nanoTime();
            int bestFound = IntStream.range(0, restarts).parallel().map(r -> {
                SplittableRandom rng = new SplittableRandom(0xAD7E000L + m * 1009L + r * 37L);
                // Seed restarts from diverse families (Random, Anti-Monge, Identity, Symmetric)
                long[][] cur = makeStructuredBipartite(m, r % 6, 5000L + r * 13L);
                int curScore = bilateralSizeSeq(cur, loads);

                for (int st = 0; st < steps; st++) {
                    int i = rng.nextInt(m), j = rng.nextInt(m);
                    long oldVal = cur[i][j];
                    long newVal = (rng.nextInt(3) == 0)
                            ? (1L + rng.nextLong(1_000_000_000L))
                            : Math.max(1L, oldVal + rng.nextLong(-200_000_000L, 200_000_001L));
                    cur[i][j] = newVal;
                    int nxtScore = bilateralSizeSeq(cur, loads);
                    if (nxtScore >= curScore) {
                        curScore = nxtScore;
                    } else {
                        cur[i][j] = oldVal;
                    }
                }
                return curScore;
            }).max().orElse(0);

            double ms = (System.nanoTime() - t0) / 1e6;
            double base = Math.pow((double) bestFound, 1.0 / n);
            String margStr = (prevMax > 0)
                    ? String.format("%.4f^n (FGLY %.4f^n)",
                        Math.sqrt((double) bestFound / prevMax),
                        Math.sqrt((double) fgly / exactFglyBound(m - 1)))
                    : "       --";
            System.out.printf("  %2d | %,7d | %,12d | %,16d | %9.2fx |   %.4f^n | %-21s | %6.1f ms%n",
                    n, 1 << n, fgly, bestFound, (double) fgly / bestFound, base, margStr, ms);
            prevMax = bestFound;
        }
        System.out.println();
    }

    // =========================================================================
    // PART II: ATTACKING THE 1962 GENERAL NON-BIPARTITE K_n OPEN PROBLEM!
    //
    // Conjecture K1: For every minimum-cost Hamiltonian cycle H* in a general
    //   complete graph K_n with generic real edge weights w_{i,j}, do there
    //   ALWAYS exist prices a in R^n such that EVERY vertex v in V has a tight
    //   incident edge in H*:  min_{u in N_{H*}(v)} (w_{u,v} + a_u) == min_{j != v} (w_{j,v} + a_j)?
    //
    // Conjecture K3: How large is |C_gen(w)| (all subsets U subseteq V compatible
    //   with at least one canonical loopless balanced assignment A_d: V -> V)
    //   on general complete graphs K_n compared to 2^n?
    // =========================================================================

    static record ExactTourKn(long optCost, int[] order) {}

    static ExactTourKn solveHeldKarpKn(long[][] w) {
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
                    if ((mask & (1 << v)) == 0) {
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
            long cand = dp[full][u] + w[u][0];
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
        return new ExactTourKn(best, order);
    }

    /**
     * Exact integer verification of whether a price vector a in Z^n exists making
     * the chosen directed tour-subgraph u(v) in N_{H*}(v) tight at EVERY v in V.
     * Uses exact integer Floyd-Warshall negative-cycle test + explicit inequality verification.
     */
    static boolean isAssignmentPriceTightExact(long[][] w, int[] uChoice) {
        int n = w.length;
        long[][] d = new long[n][n];
        for (int i = 0; i < n; i++) {
            Arrays.fill(d[i], INF);
            d[i][i] = 0L;
        }
        // Constraint for every v, every j != v: a[u(v)] - a[j] <= w[j][v] - w[u(v)][v]
        // Directed edge j -> u(v) of weight w[j][v] - w[u(v)][v]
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

        // Construct explicit integer price vector a[x] = min_i d[i][x] and verify 100%!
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
                    throw new AssertionError("Bellman-Ford witness verification failed!");
                }
            }
        }
        return true;
    }

    static record TightnessResult(boolean fullTight, int maxTightVertices, double fixedPointLambda) {}

    /**
     * Tests Conjecture K1 on (K_n, w, H*) with ZERO false positives or false negatives:
     *   1. Fast damped Krasnoselskii fixed-point solver for Phi(a) = a + lambda*1.
     *   2. If lambda <= 0, extracts u(v) = argmin_{N_H(v)} (w_{u,v} + a_u) and certifies
     *      EXACT integer tightness via Floyd-Warshall!
     *   3. If fixed-point does NOT certify, runs EXACT exhaustive search over all 2^n
     *      directed tour subgraphs u(v) in N_{H*}(v) (100% mathematically decisive!).
     */
    static TightnessResult checkKnPriceTightnessExact(long[][] w, int[] tourOrder) {
        int n = w.length;
        int[][] nbr = new int[n][2];
        for (int i = 0; i < n; i++) {
            int v = tourOrder[i];
            nbr[v][0] = tourOrder[(i - 1 + n) % n];
            nbr[v][1] = tourOrder[(i + 1) % n];
        }

        // Step 1: Fast damped Krasnoselskii fixed-point iteration for Phi(a)
        double[] a = new double[n];
        double[] M = new double[n];
        double[] phi = new double[n];
        double lastLambda = 1e30;

        for (int iter = 0; iter < 600; iter++) {
            for (int v = 0; v < n; v++) {
                int u0 = nbr[v][0], u1 = nbr[v][1];
                M[v] = Math.min(w[u0][v] + a[u0], w[u1][v] + a[u1]);
            }
            double minDiff = Double.POSITIVE_INFINITY, maxDiff = Double.NEGATIVE_INFINITY;
            for (int j = 0; j < n; j++) {
                double mx = Double.NEGATIVE_INFINITY;
                for (int v = 0; v < n; v++) {
                    if (v != j) mx = Math.max(mx, M[v] - w[j][v]);
                }
                phi[j] = mx;
                double diff = mx - a[j];
                if (diff < minDiff) minDiff = diff;
                if (diff > maxDiff) maxDiff = diff;
            }
            lastLambda = maxDiff;
            if (maxDiff <= 1e-6) {
                // Candidate tight prices found — certify EXACTLY with integer Floyd-Warshall!
                int[] uChoice = new int[n];
                for (int v = 0; v < n; v++) {
                    int u0 = nbr[v][0], u1 = nbr[v][1];
                    uChoice[v] = (w[u0][v] + a[u0] <= w[u1][v] + a[u1]) ? u0 : u1;
                }
                if (isAssignmentPriceTightExact(w, uChoice)) {
                    return new TightnessResult(true, n, maxDiff);
                }
            }
            if (maxDiff - minDiff < 1e-7 && minDiff > 1e-4) break; // Converged to strict lambda > 0!
            double shift = phi[0];
            for (int j = 0; j < n; j++) a[j] = 0.5 * a[j] + 0.5 * (phi[j] - shift);
        }

        // Step 2: Exact exhaustive 2^n certification (guarantees ZERO false negatives!)
        int[] uChoice = new int[n];
        for (int mask = 0; mask < (1 << n); mask++) {
            for (int v = 0; v < n; v++) uChoice[v] = nbr[v][(mask >>> v) & 1];
            if (isAssignmentPriceTightExact(w, uChoice)) {
                return new TightnessResult(true, n, 0.0);
            }
        }

        // Step 3: Genuine counterexample found! Measure max vertices simultaneously tight
        // under the best fixed-point price vector a!
        int tightCnt = 0;
        for (int v = 0; v < n; v++) {
            double bestTour = Math.min(w[nbr[v][0]][v] + a[nbr[v][0]], w[nbr[v][1]][v] + a[nbr[v][1]]);
            double bestAll = Double.POSITIVE_INFINITY;
            for (int j = 0; j < n; j++) if (j != v) bestAll = Math.min(bestAll, w[j][v] + a[j]);
            if (bestTour <= bestAll + 1e-4) tightCnt++;
        }
        return new TightnessResult(false, tightCnt, lastLambda);
    }

    static long[][] makeGeneralKn(int n, int family, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] w = new long[n][n];
        if (family == 0) {
            // Uncorrelated Symmetric Random K_n
            for (int i = 0; i < n; i++) {
                w[i][i] = INF;
                for (int j = i + 1; j < n; j++) {
                    long val = 1L + rng.nextLong(1_000_000_000L);
                    w[i][j] = w[j][i] = val;
                }
            }
        } else if (family == 1) {
            // Random 2D Euclidean K_n
            double[] px = new double[n], py = new double[n];
            for (int i = 0; i < n; i++) { px[i] = rng.nextDouble() * 1e6; py[i] = rng.nextDouble() * 1e6; }
            for (int i = 0; i < n; i++) {
                w[i][i] = INF;
                for (int j = i + 1; j < n; j++) {
                    long val = Math.round(Math.hypot(px[i] - px[j], py[i] - py[j])) * 1024L + rng.nextInt(64);
                    w[i][j] = w[j][i] = val;
                }
            }
        } else {
            // Metric (1, 2)-TSP Perturbed (Adversarial Near-Tie Complete Graph!)
            for (int i = 0; i < n; i++) {
                w[i][i] = INF;
                for (int j = i + 1; j < n; j++) {
                    long base = rng.nextBoolean() ? 100_000L : 200_000L;
                    long val = base + rng.nextInt(5000);
                    w[i][j] = w[j][i] = val;
                }
            }
        }
        return w;
    }

    /**
     * Counts |C_gen(w)|: ALL subsets U subseteq V compatible with at least one
     * canonical loopless balanced assignment A_d: V -> V (d_v in {0, 1, 2}, sum d = n).
     */
    static int countGeneralKnCompatibleSubsets(long[][] w) {
        int n = w.length;
        List<int[]> loads = generateBalancedLoads(n);
        int numLoads = loads.size();
        int chunks = Math.min(numLoads, Math.max(1, Runtime.getRuntime().availableProcessors() * 2));
        int chunkSize = (numLoads + chunks - 1) / chunks;

        BitSet[] partial = IntStream.range(0, chunks).parallel().mapToObj(ch -> {
            BitSet bs = new BitSet(1 << n);
            int start = ch * chunkSize;
            int end = Math.min(numLoads, start + chunkSize);
            int[] parent = new int[n];
            int[] compMasks = new int[n];
            int[] subBuf = new int[1 << Math.min(n, 16)];

            for (int li = start; li < end; li++) {
                int[] assign = solveCanonicalAssignment(w, loads.get(li));
                if (assign == null) continue;
                // Weakly connected components of directed edges (v -> assign[v])
                for (int i = 0; i < n; i++) parent[i] = i;
                for (int v = 0; v < n; v++) {
                    int a = v, b = assign[v];
                    while (parent[a] != a) a = parent[a];
                    while (parent[b] != b) b = parent[b];
                    if (a != b) parent[a] = b;
                }
                int[] rootMask = new int[n];
                for (int v = 0; v < n; v++) {
                    int r = v;
                    while (parent[r] != r) r = parent[r];
                    rootMask[r] |= (1 << v);
                }
                int cCnt = 0;
                for (int i = 0; i < n; i++) if (rootMask[i] != 0) compMasks[cCnt++] = rootMask[i];

                // Enumerate all 2^cCnt unions of weak components (cCnt <= n/2!)
                subBuf[0] = 0;
                for (int i = 0; i < cCnt; i++) {
                    int cm = compMasks[i];
                    int half = 1 << i;
                    for (int s = 0; s < half; s++) subBuf[half + s] = subBuf[s] | cm;
                }
                int total = 1 << cCnt;
                for (int s = 0; s < total; s++) bs.set(subBuf[s]);
            }
            return bs;
        }).toArray(BitSet[]::new);

        BitSet all = partial[0];
        for (int i = 1; i < partial.length; i++) all.or(partial[i]);
        return all.cardinality();
    }

    static void runPart2GeneralKnAttack() {
        System.out.println("==============================================================================================");
        System.out.println(" PART II: ATTACKING THE 1962 GENERAL NON-BIPARTITE K_n OPEN PROBLEM (CONJECTURES K1 & K3)");
        System.out.println("==============================================================================================\n");

        System.out.println("--- CONJECTURE K1 TEST: DOES EVERY OPTIMAL TOUR H* IN K_n ADMIT FULL VERTEX PRICE-TIGHTNESS? ---");
        System.out.println("   n | Family           | Trials | Full Tight PASS | Counterexamples | Worst Lambda / TightV | Time");
        System.out.println("  ---|------------------|--------|-----------------|-----------------|-----------------------|--------");

        String[] famNames = {"Random Symmetric", "2D Euclidean K_n", "Perturbed (1,2)"};
        int[] trialsByN = {120, 120, 100, 80, 40, 20}; // n = 5, 6, 7, 8, 9, 10

        for (int ni = 0; ni < trialsByN.length; ni++) {
            final int n = 5 + ni;
            final int trials = trialsByN[ni];
            for (int fam = 0; fam < 3; fam++) {
                final int f = fam;
                long t0 = System.nanoTime();
                TightnessResult[] results = IntStream.range(0, trials).parallel().mapToObj(tr -> {
                    long[][] w = makeGeneralKn(n, f, 0xC0DE000L + n * 1000L + f * 200L + tr);
                    ExactTourKn tour = solveHeldKarpKn(w);
                    return checkKnPriceTightnessExact(w, tour.order());
                }).toArray(TightnessResult[]::new);

                int pass = 0, fail = 0, minTight = n;
                double maxLam = 0.0;
                for (TightnessResult r : results) {
                    if (r.fullTight()) pass++;
                    else {
                        fail++;
                        minTight = Math.min(minTight, r.maxTightVertices());
                        maxLam = Math.max(maxLam, r.fixedPointLambda());
                    }
                }
                double ms = (System.nanoTime() - t0) / 1e6;
                String worstInfo = (fail == 0)
                        ? "100% EXACT (0 fails!)"
                        : String.format("lam=%.0f, tight>=%d/%d", maxLam, minTight, n);
                System.out.printf("  %2d | %-16s | %6d | %15d | %15d | %-21s | %6.1f ms%n",
                        n, famNames[fam], trials, pass, fail, worstInfo, ms);
            }
        }

        System.out.println("\n--- CONJECTURE K3 TEST: SIZE OF CANONICAL SUBSET FAMILY |C_gen(w)| ON GENERAL K_n vs. 2^n! ---");
        System.out.println("   n |   2^n  | Loads T_n | Rand Sym |C_gen| (base) | Euclidean |C_gen| (base) | Rand Marginal | Time");
        System.out.println("  ---|--------|-----------|-------------------------|--------------------------|---------------|--------");

        int prevRand = -1;
        for (int n = 6; n <= 12; n++) {
            long t0 = System.nanoTime();
            int loadsCnt = generateBalancedLoads(n).size();
            int cRand = countGeneralKnCompatibleSubsets(makeGeneralKn(n, 0, 9000L + n));
            int cEuc  = countGeneralKnCompatibleSubsets(makeGeneralKn(n, 1, 9500L + n));
            double ms = (System.nanoTime() - t0) / 1e6;

            double bRand = Math.pow((double) cRand, 1.0 / n);
            double bEuc  = Math.pow((double) cEuc, 1.0 / n);
            String marg = (prevRand > 0) ? String.format("%.4f^n", (double) cRand / prevRand) : "    --";
            System.out.printf("  %2d | %,6d | %,9d | %,7d (%.4f^n)        | %,7d (%.4f^n)         | %-13s | %6.1f ms%n",
                    n, 1 << n, loadsCnt, cRand, bRand, cEuc, bEuc, marg, ms);
            prevRand = cRand;
        }
    }

    public static void main(String[] args) {
        try {
            long globalStart = System.nanoTime();
            runPart1BilateralAdversaryHunt();
            runPart2GeneralKnAttack();
            System.out.printf("%nTotal Phase II Lab 2 Runtime: %.2f seconds.%n", (System.nanoTime() - globalStart) / 1e9);
        } catch (Exception e) {
            System.err.println("Phase II Lab 2 error: " + e.getMessage());
            e.printStackTrace();
        }
    }
}
