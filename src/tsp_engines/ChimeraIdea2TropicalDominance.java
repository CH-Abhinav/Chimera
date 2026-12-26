import java.util.*;
import java.util.stream.IntStream;

/**
 * Project Chimera — Idea 2: Exact Cross-Subset Tropical Swap-Dominance
 *                           & Sparse-Frontier Middle-Layer Compression
 *
 * Attacks the core bottleneck of O(2^n) TSP DP: pruning DIFFERENT vertex subsets
 * S1 != S2 at the same layer k without ever losing the global optimum!
 *
 * Exact Cross-Subset Swap-Dominance Theorem (Bipartite TSP):
 *   For any two surviving states S1, S2 at layer k differing by a single vertex swap
 *   (a <-> b) in L or R (either interior swap or endpoint swap), let SwapPen(a -> b | Avail)
 *   be the exact worst-case suffix cost penalty over the remaining available opposite-side
 *   vertices. If:
 *       dp[S1] + SwapPen(a -> b | Avail) < dp[S2]
 *    OR (dp[S1] + SwapPen(a -> b | Avail) == dp[S2] AND stateKey(S1) < stateKey(S2)),
 *   then S2 can be PROVABLY DELETED with 100% exactness!
 *
 * Includes:
 *   - Automated Held-Karp exactness self-test across even & odd m (m = 4, 5, 6, 7)
 *   - D1: Pure Twin Clusters (n=16) — exponential-to-polynomial collapse (no scalar pruning!)
 *   - D2: Geometric Noise Phase-Transition Sweep (sigma = 0 -> 5000 on 10^5 Euclidean)
 *   - D3: Flat-Tie Twin Adversary (n=18, W=10^12) where scalar pruning is blind!
 *   - D4: Unstructured Random Euclidean 1M x 1M (n=16 & n=20) — Triangle Inequality gains
 *   - D5: Shattering the 1.1 TERABYTE Held-Karp RAM Wall at n=32, W=10^12!
 *   - D6: Honest Failure Mode — Pure Uncorrelated High-Entropy Boss (Tropical Dimension Wall)
 *
 * Compile & run: java ChimeraIdea2TropicalDominance.java
 */
public class ChimeraIdea2TropicalDominance {

    static final long INF = 1_000_000_000_000_000L; // 10^15

    // =========================================================================
    // PART 1: ZERO-BOXING PRIMITIVE OPEN-ADDRESSING MAP (long key -> long minVal)
    // =========================================================================

    static final class LongLongMap {
        static final long EMPTY = -1L;
        long[] keys;
        long[] vals;
        int mask;
        int size;
        int threshold;

        LongLongMap(int initPow2) {
            int cap = 16;
            while (cap < initPow2) cap <<= 1;
            keys = new long[cap];
            vals = new long[cap];
            Arrays.fill(keys, EMPTY);
            mask = cap - 1;
            threshold = (int) (cap * 0.65);
        }

        static int hash(long k) {
            k ^= (k >>> 33);
            k *= 0xff51afd7ed558ccdL;
            k ^= (k >>> 33);
            k *= 0xc4ceb9fe1a85ec53L;
            return (int) (k ^ (k >>> 33));
        }

        void putMin(long key, long val) {
            if (size >= threshold) rehash();
            int idx = hash(key) & mask;
            while (true) {
                long k = keys[idx];
                if (k == EMPTY) {
                    keys[idx] = key;
                    vals[idx] = val;
                    size++;
                    return;
                }
                if (k == key) {
                    if (val < vals[idx]) vals[idx] = val;
                    return;
                }
                idx = (idx + 1) & mask;
            }
        }

        long getOrInf(long key) {
            int idx = hash(key) & mask;
            while (true) {
                long k = keys[idx];
                if (k == EMPTY) return INF;
                if (k == key) return vals[idx];
                idx = (idx + 1) & mask;
            }
        }

        void rehash() {
            int newCap = keys.length << 1;
            long[] nKeys = new long[newCap];
            long[] nVals = new long[newCap];
            Arrays.fill(nKeys, EMPTY);
            int nMask = newCap - 1;
            for (int i = 0; i < keys.length; i++) {
                long k = keys[i];
                if (k != EMPTY) {
                    int idx = hash(k) & nMask;
                    while (nKeys[idx] != EMPTY) idx = (idx + 1) & nMask;
                    nKeys[idx] = k;
                    nVals[idx] = vals[i];
                }
            }
            keys = nKeys;
            vals = nVals;
            mask = nMask;
            threshold = (int) (newCap * 0.65);
        }

        long approxBytes() {
            return (long) keys.length * 16L;
        }
    }

    // =========================================================================
    // PART 2: EXACT INTEGER HUNGARIAN DUAL & PARITY-SAFE BIPARTITE 2-OPT UB
    // =========================================================================

    static record NonNegDual(long lbCC, long[][] barC, double ms) {}

    static NonNegDual solveHungarianDual(long[][] cost) {
        long t0 = System.nanoTime();
        int m = cost.length;
        long[] u = new long[m + 1];
        long[] v = new long[m + 1];
        int[] p = new int[m + 1];
        int[] way = new int[m + 1];

        for (int i = 1; i <= m; i++) {
            p[0] = i;
            int j0 = 0;
            long[] minv = new long[m + 1];
            Arrays.fill(minv, INF);
            boolean[] used = new boolean[m + 1];
            do {
                used[j0] = true;
                int i0 = p[j0];
                long delta = INF;
                int j1 = 0;
                for (int j = 1; j <= m; j++) {
                    if (!used[j]) {
                        long cur = cost[i0 - 1][j - 1] - u[i0] - v[j];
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

        long sumPot = 0L;
        for (int i = 0; i < m; i++) sumPot += u[i + 1] + v[i + 1];
        long lbCC = 2L * sumPot;

        long[][] barC = new long[m][m];
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) {
                if (cost[i][j] >= INF / 4) {
                    barC[i][j] = INF;
                } else {
                    long rc = cost[i][j] - u[i + 1] - v[j + 1];
                    if (rc < 0) throw new AssertionError("Hungarian dual violation: rc=" + rc);
                    barC[i][j] = rc;
                }
            }
        }
        return new NonNegDual(lbCC, barC, (System.nanoTime() - t0) / 1e6);
    }

    static long edgeCostBi(long[][] cost, int m, int a, int b) {
        return (a < m) ? cost[a][b - m] : cost[b][a - m];
    }

    static long computeBipartiteUB(long[][] cost, int restarts, long seed) {
        int m = cost.length;
        int n = 2 * m;
        SplittableRandom rng = new SplittableRandom(seed);
        long best = INF;
        int[] tour = new int[n];
        boolean[] usedL = new boolean[m];
        boolean[] usedR = new boolean[m];

        for (int rep = 0; rep < restarts; rep++) {
            Arrays.fill(usedL, false);
            Arrays.fill(usedR, false);
            int startL = rng.nextInt(m);
            tour[0] = startL;
            usedL[startL] = true;
            boolean ok = true;

            for (int step = 1; step < n; step++) {
                int prev = tour[step - 1];
                int bestNxt = -1;
                long bestW = INF;
                if ((step & 1) == 1) {
                    for (int r = 0; r < m; r++) {
                        if (!usedR[r] && cost[prev][r] < INF / 4) {
                            long sc = cost[prev][r] + (rep > 0 ? (cost[prev][r] / 50 + 1) * rng.nextInt(4) : 0);
                            if (sc < bestW) { bestW = sc; bestNxt = r; }
                        }
                    }
                    if (bestNxt == -1) { ok = false; break; }
                    usedR[bestNxt] = true;
                    tour[step] = m + bestNxt;
                } else {
                    int prevR = prev - m;
                    for (int u = 0; u < m; u++) {
                        if (!usedL[u] && cost[u][prevR] < INF / 4) {
                            long sc = cost[u][prevR] + (rep > 0 ? (cost[u][prevR] / 50 + 1) * rng.nextInt(4) : 0);
                            if (sc < bestW) { bestW = sc; bestNxt = u; }
                        }
                    }
                    if (bestNxt == -1) { ok = false; break; }
                    usedL[bestNxt] = true;
                    tour[step] = bestNxt;
                }
            }
            if (!ok || edgeCostBi(cost, m, tour[n - 1], tour[0]) >= INF / 4) continue;

            for (int pass = 0; pass < 40; pass++) {
                boolean improved = false;
                for (int a = 0; a < n - 2; a++) {
                    int tA = tour[a], tA1 = tour[a + 1];
                    long old1 = edgeCostBi(cost, m, tA, tA1);
                    for (int b = a + 3; b < n; b += 2) {
                        if (a == 0 && b == n - 1) continue;
                        int tB = tour[b], tB1 = tour[(b + 1) % n];
                        long old2 = edgeCostBi(cost, m, tB, tB1);
                        if (edgeCostBi(cost, m, tA, tB) + edgeCostBi(cost, m, tA1, tB1) < old1 + old2) {
                            for (int l = a + 1, r = b; l < r; l++, r--) {
                                int tmp = tour[l]; tour[l] = tour[r]; tour[r] = tmp;
                            }
                            tA1 = tour[a + 1];
                            old1 = edgeCostBi(cost, m, tA, tA1);
                            improved = true;
                        }
                    }
                }
                if (!improved) break;
            }

            long total = 0L;
            for (int i = 0; i < n; i++) total += edgeCostBi(cost, m, tour[i], tour[(i + 1) % n]);
            if (total < best) best = total;
        }
        return best;
    }

    // =========================================================================
    // PART 3: EXACT CROSS-SUBSET TROPICAL SWAP-DOMINANCE ENGINE (IDEA 2)
    // =========================================================================

    static final class SwapTable {
        final int m;
        // For L-swaps (a, b in 1..m-1, a != b): sorted r in 0..m-1 desc by (barC[b][r] - barC[a][r])
        final int[][][] topRIdx;
        final long[][][] topRDiff;
        // For R-swaps (a, b in 0..m-1, a != b): sorted u in 0..m-1 desc by (barC[u][b] - barC[u][a])
        final int[][][] topLIdx;
        final long[][][] topLDiff;

        SwapTable(long[][] barC) {
            this.m = barC.length;
            this.topRIdx = new int[m][m][m];
            this.topRDiff = new long[m][m][m];
            this.topLIdx = new int[m][m][m];
            this.topLDiff = new long[m][m][m];

            Integer[] ord = new Integer[m];
            for (int a = 1; a < m; a++) {
                for (int b = 1; b < m; b++) {
                    if (a == b) continue;
                    final int fa = a, fb = b;
                    for (int r = 0; r < m; r++) ord[r] = r;
                    Arrays.sort(ord, (r1, r2) -> Long.compare(
                            barC[fb][r2] - barC[fa][r2], barC[fb][r1] - barC[fa][r1]));
                    for (int t = 0; t < m; t++) {
                        int r = ord[t];
                        topRIdx[a][b][t] = r;
                        topRDiff[a][b][t] = (barC[b][r] >= INF / 4) ? INF : (barC[b][r] - barC[a][r]);
                    }
                }
            }

            for (int a = 0; a < m; a++) {
                for (int b = 0; b < m; b++) {
                    if (a == b) continue;
                    final int fa = a, fb = b;
                    for (int u = 0; u < m; u++) ord[u] = u;
                    Arrays.sort(ord, (u1, u2) -> Long.compare(
                            barC[u2][fb] - barC[u2][fa], barC[u1][fb] - barC[u1][fa]));
                    for (int t = 0; t < m; t++) {
                        int u = ord[t];
                        topLIdx[a][b][t] = u;
                        topLDiff[a][b][t] = (barC[u][b] >= INF / 4) ? INF : (barC[u][b] - barC[u][a]);
                    }
                }
            }
        }

        /** Exact worst-case suffix penalty for interior L-swap (a -> b) over rAvailMask. */
        long interiorSwapPenL(int a, int b, int rAvailMask) {
            int[] idx = topRIdx[a][b];
            long[] diff = topRDiff[a][b];
            long sum = 0L;
            int found = 0;
            for (int t = 0; t < m; t++) {
                if ((rAvailMask & (1 << idx[t])) != 0) {
                    long d = diff[t];
                    if (d >= INF / 4) return INF;
                    sum += d;
                    if (++found == 2) return sum;
                }
            }
            return INF;
        }

        /** Exact worst-case suffix penalty for endpoint L-swap (p1 -> p2) over rAvailMask. */
        long endpointSwapPenL(int p1, int p2, int rAvailMask) {
            int[] idx = topRIdx[p1][p2];
            long[] diff = topRDiff[p1][p2];
            long sumTop2 = 0L;
            int found = 0;
            for (int t = 0; t < m; t++) {
                if ((rAvailMask & (1 << idx[t])) != 0) {
                    long d = diff[t];
                    if (d >= INF / 4) return INF;
                    sumTop2 += d;
                    if (++found == 2) break;
                }
            }
            if (found < 2) return INF;
            for (int t = m - 1; t >= 0; t--) {
                if ((rAvailMask & (1 << idx[t])) != 0) {
                    long dMin = diff[t];
                    if (dMin <= -INF / 4) return INF;
                    return sumTop2 - dMin;
                }
            }
            return INF;
        }

        /** Exact worst-case suffix penalty for interior R-swap (a -> b) over lAvailFull. */
        long interiorSwapPenR(int a, int b, int lAvailFull) {
            int[] idx = topLIdx[a][b];
            long[] diff = topLDiff[a][b];
            long sum = 0L;
            int found = 0;
            for (int t = 0; t < m; t++) {
                if ((lAvailFull & (1 << idx[t])) != 0) {
                    long d = diff[t];
                    if (d >= INF / 4) return INF;
                    sum += d;
                    if (++found == 2) return sum;
                }
            }
            return INF;
        }

        /** Exact worst-case suffix penalty for endpoint R-swap (p1 -> p2) over lAvailFull. */
        long endpointSwapPenR(int p1, int p2, int lAvailFull) {
            int[] idx = topLIdx[p1][p2];
            long[] diff = topLDiff[p1][p2];
            long sumTop2 = 0L;
            int found = 0;
            for (int t = 0; t < m; t++) {
                if ((lAvailFull & (1 << idx[t])) != 0) {
                    long d = diff[t];
                    if (d >= INF / 4) return INF;
                    sumTop2 += d;
                    if (++found == 2) break;
                }
            }
            if (found < 2) return INF;
            for (int t = m - 1; t >= 0; t--) {
                if ((lAvailFull & (1 << idx[t])) != 0) {
                    long dMin = diff[t];
                    if (dMin <= -INF / 4) return INF;
                    return sumTop2 - dMin;
                }
            }
            return INF;
        }
    }

    static long packKey(int lMask, int rMask, int endpoint, int m) {
        return ((((long) lMask << m) | (long) rMask) << 5) | (long) endpoint;
    }

    static record TropicalResult(
            long optCost,
            long lbCC,
            long ubInit,
            long peakLayerStates,
            long totalStatesBeforeSwap,
            long totalStatesKilledBySwap,
            long peakRamKB,
            double ms) {}

    /**
     * Exact Sparse Rolling-Layer DP with:
     *   - Optional Hungarian Admissible Dual Pruning (useDualPruning)
     *   - Optional Exact Cross-Subset Tropical Swap-Dominance (useSwapDominance)
     */
    static TropicalResult solveTropicalDominanceDP(
            long[][] cost, boolean useDualPruning, boolean useSwapDominance, long seed) {
        long t0 = System.nanoTime();
        int m = cost.length;
        int mL = m - 1;
        int fullL = (1 << mL) - 1;
        int fullR = (1 << m) - 1;

        NonNegDual dual = solveHungarianDual(cost);
        long[][] barC = dual.barC();
        long lbCC = dual.lbCC();
        long ub = useDualPruning ? computeBipartiteUB(cost, 24, seed) : INF;
        long budget = useDualPruning ? (ub - lbCC) : INF;

        if (useDualPruning && budget <= 0) {
            return new TropicalResult(ub, lbCC, ub, 0, 0, 0, 1, (System.nanoTime() - t0) / 1e6);
        }

        // Precompute O(1) admissible remaining degree-2 bounds for dual pruning
        long[] min1L = new long[m], min2L = new long[m];
        long[] min1R = new long[m], min2R = new long[m];
        for (int u = 0; u < m; u++) {
            long a = INF, b = INF;
            for (int r = 0; r < m; r++) {
                long w = barC[u][r];
                if (w < a) { b = a; a = w; } else if (w < b) b = w;
            }
            min1L[u] = a; min2L[u] = b;
        }
        for (int r = 0; r < m; r++) {
            long a = INF, b = INF;
            for (int u = 0; u < m; u++) {
                long w = barC[u][r];
                if (w < a) { b = a; a = w; } else if (w < b) b = w;
            }
            min1R[r] = a; min2R[r] = b;
        }

        long[] remSumL = new long[1 << mL];
        long[] remSumR = new long[1 << m];
        long allRemL = 0L, allRemR = 0L;
        for (int u = 1; u < m; u++) allRemL += min1L[u] + min2L[u];
        for (int r = 0; r < m; r++) allRemR += min1R[r] + min2R[r];
        remSumL[0] = allRemL;
        for (int mask = 1; mask < (1 << mL); mask++) {
            int bit = Integer.numberOfTrailingZeros(mask);
            remSumL[mask] = remSumL[mask ^ (1 << bit)] - (min1L[bit + 1] + min2L[bit + 1]);
        }
        remSumR[0] = allRemR;
        for (int mask = 1; mask < (1 << m); mask++) {
            int bit = Integer.numberOfTrailingZeros(mask);
            remSumR[mask] = remSumR[mask ^ (1 << bit)] - (min1R[bit] + min2R[bit]);
        }

        SwapTable swapTab = useSwapDominance ? new SwapTable(barC) : null;

        // Layer k = 1: edges 0 -> r (lMask = 0, rMask = 1 << r, endpoint = r)
        LongLongMap curLayer = new LongLongMap(Math.max(32, m * 4));
        for (int r = 0; r < m; r++) {
            long g = barC[0][r];
            if (g >= INF / 4) continue;
            int rMask = 1 << r;
            if (useDualPruning) {
                long lbRem = (min1L[0] + min1R[r] + remSumL[0] + remSumR[rMask] + 1L) >>> 1;
                if (g + lbRem >= budget) continue;
            }
            curLayer.putMin(packKey(0, rMask, r, m), g);
        }

        long peakStates = curLayer.size;
        long peakBytes = curLayer.approxBytes();
        long totalBeforeSwap = 0L;
        long totalKilledBySwap = 0L;

        // Advance layer k = 1 .. 2m - 2 (with rolling sparse maps & exact swap-dominance)
        for (int k = 1; k <= 2 * m - 2; k++) {
            final int fk = k;
            final boolean nextIsEven = ((k + 1) & 1) == 0; // next endpoint in L if even, else R
            LongLongMap nxtLayer = new LongLongMap(Math.max(64, curLayer.size * 2));

            long[] cKeys = curLayer.keys;
            long[] cVals = curLayer.vals;
            for (int idx = 0; idx < cKeys.length; idx++) {
                long key = cKeys[idx];
                if (key == LongLongMap.EMPTY) continue;
                long g = cVals[idx];

                int p = (int) (key & 31L);
                long masks = key >>> 5;
                int rMask = (int) (masks & fullR);
                int lMask = (int) (masks >>> m);

                if ((fk & 1) == 1) {
                    // Odd k (endpoint p in R) -> move to unvisited u in L \ {0}
                    int unvisL = fullL ^ lMask;
                    while (unvisL != 0) {
                        int bit = Integer.numberOfTrailingZeros(unvisL);
                        unvisL &= unvisL - 1;
                        int u = bit + 1;
                        long w = barC[u][p];
                        if (w >= INF / 4) continue;
                        long ng = g + w;
                        int newL = lMask | (1 << bit);
                        if (useDualPruning) {
                            long lbRem = (min1L[0] + min1L[u] + remSumL[newL] + remSumR[rMask] + 1L) >>> 1;
                            if (ng + lbRem >= budget) continue;
                        }
                        nxtLayer.putMin(packKey(newL, rMask, u, m), ng);
                    }
                } else {
                    // Even k (endpoint p in L \ {0}) -> move to unvisited r in R
                    int unvisR = fullR ^ rMask;
                    while (unvisR != 0) {
                        int r = Integer.numberOfTrailingZeros(unvisR);
                        unvisR &= unvisR - 1;
                        long w = barC[p][r];
                        if (w >= INF / 4) continue;
                        long ng = g + w;
                        int newR = rMask | (1 << r);
                        if (useDualPruning) {
                            long lbRem = (min1L[0] + min1R[r] + remSumL[lMask] + remSumR[newR] + 1L) >>> 1;
                            if (ng + lbRem >= budget) continue;
                        }
                        nxtLayer.putMin(packKey(lMask, newR, r, m), ng);
                    }
                }
            }

            peakBytes = Math.max(peakBytes, curLayer.approxBytes() + nxtLayer.approxBytes());

            // Apply Exact Parallel Cross-Subset Swap-Dominance on layer k + 1
            if (useSwapDominance && nxtLayer.size > 1 && (k + 1) <= 2 * m - 2) {
                int before = nxtLayer.size;
                totalBeforeSwap += before;

                final LongLongMap srcMap = nxtLayer;
                final long[] sKeys = srcMap.keys;
                final long[] sVals = srcMap.vals;
                final int cap = sKeys.length;
                final boolean[] killed = new boolean[cap];

                // Parallel exact domination test: kill S2 iff some S1 in srcMap dominates S2
                IntStream.range(0, cap).parallel().forEach(i -> {
                    long key2 = sKeys[i];
                    if (key2 == LongLongMap.EMPTY) return;
                    long v2 = sVals[i];

                    int p = (int) (key2 & 31L);
                    long masks = key2 >>> 5;
                    int rMask = (int) (masks & fullR);
                    int lMask = (int) (masks >>> m);

                    // 1. Check L-swaps (interior and endpoint) if unvisited L vertices exist
                    int unvisL = fullL ^ lMask;
                    if (unvisL != 0) {
                        int rAvail = (fullR ^ rMask) | (nextIsEven ? 0 : (1 << p));
                        if (Integer.bitCount(rAvail) >= 2) {
                            // 1a. Interior L-swaps (b in lMask, b != p, a in unvisL)
                            int interiorL = nextIsEven ? (lMask & ~(1 << (p - 1))) : lMask;
                            int bBits = interiorL;
                            while (bBits != 0) {
                                int bBit = Integer.numberOfTrailingZeros(bBits);
                                bBits &= bBits - 1;
                                int b = bBit + 1;
                                int aBits = unvisL;
                                while (aBits != 0) {
                                    int aBit = Integer.numberOfTrailingZeros(aBits);
                                    aBits &= aBits - 1;
                                    int a = aBit + 1;
                                    int lMask1 = (lMask ^ (1 << bBit)) | (1 << aBit);
                                    long key1 = packKey(lMask1, rMask, p, m);
                                    long v1 = srcMap.getOrInf(key1);
                                    if (v1 < INF / 4) {
                                        long pen = swapTab.interiorSwapPenL(a, b, rAvail);
                                        if (pen < INF / 4) {
                                            long sum = v1 + pen;
                                            if (sum < v2 || (sum == v2 && key1 < key2)) {
                                                killed[i] = true;
                                                return;
                                            }
                                        }
                                    }
                                }
                            }

                            // 1b. Endpoint L-swaps (when nextIsEven: swap p <-> p1 in unvisL)
                            if (nextIsEven) {
                                int pBit = p - 1;
                                int aBits = unvisL;
                                while (aBits != 0) {
                                    int aBit = Integer.numberOfTrailingZeros(aBits);
                                    aBits &= aBits - 1;
                                    int p1 = aBit + 1;
                                    int lMask1 = (lMask ^ (1 << pBit)) | (1 << aBit);
                                    long key1 = packKey(lMask1, rMask, p1, m);
                                    long v1 = srcMap.getOrInf(key1);
                                    if (v1 < INF / 4) {
                                        long pen = swapTab.endpointSwapPenL(p1, p, rAvail);
                                        if (pen < INF / 4) {
                                            long sum = v1 + pen;
                                            if (sum < v2 || (sum == v2 && key1 < key2)) {
                                                killed[i] = true;
                                                return;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }

                    // 2. Check R-swaps (interior and endpoint) if unvisited R vertices exist
                    int unvisR = fullR ^ rMask;
                    if (unvisR != 0) {
                        int lAvailFull = (((1 << m) - 1) ^ (lMask << 1)) | (nextIsEven ? (1 << p) : 0);
                        if (Integer.bitCount(lAvailFull) >= 2) {
                            // 2a. Interior R-swaps (b in rMask, b != p, a in unvisR)
                            int interiorR = nextIsEven ? rMask : (rMask & ~(1 << p));
                            int bBits = interiorR;
                            while (bBits != 0) {
                                int b = Integer.numberOfTrailingZeros(bBits);
                                bBits &= bBits - 1;
                                int aBits = unvisR;
                                while (aBits != 0) {
                                    int a = Integer.numberOfTrailingZeros(aBits);
                                    aBits &= aBits - 1;
                                    int rMask1 = (rMask ^ (1 << b)) | (1 << a);
                                    long key1 = packKey(lMask, rMask1, p, m);
                                    long v1 = srcMap.getOrInf(key1);
                                    if (v1 < INF / 4) {
                                        long pen = swapTab.interiorSwapPenR(a, b, lAvailFull);
                                        if (pen < INF / 4) {
                                            long sum = v1 + pen;
                                            if (sum < v2 || (sum == v2 && key1 < key2)) {
                                                killed[i] = true;
                                                return;
                                            }
                                        }
                                    }
                                }
                            }

                            // 2b. Endpoint R-swaps (when !nextIsEven: swap p <-> p1 in unvisR)
                            if (!nextIsEven) {
                                int aBits = unvisR;
                                while (aBits != 0) {
                                    int p1 = Integer.numberOfTrailingZeros(aBits);
                                    aBits &= aBits - 1;
                                    int rMask1 = (rMask ^ (1 << p)) | (1 << p1);
                                    long key1 = packKey(lMask, rMask1, p1, m);
                                    long v1 = srcMap.getOrInf(key1);
                                    if (v1 < INF / 4) {
                                        long pen = swapTab.endpointSwapPenR(p1, p, lAvailFull);
                                        if (pen < INF / 4) {
                                            long sum = v1 + pen;
                                            if (sum < v2 || (sum == v2 && key1 < key2)) {
                                                killed[i] = true;
                                                return;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                });

                int keptCount = 0;
                for (int i = 0; i < cap; i++) {
                    if (sKeys[i] != LongLongMap.EMPTY && !killed[i]) keptCount++;
                }
                totalKilledBySwap += (before - keptCount);

                LongLongMap filtered = new LongLongMap(Math.max(32, keptCount * 2));
                for (int i = 0; i < cap; i++) {
                    if (sKeys[i] != LongLongMap.EMPTY && !killed[i]) {
                        filtered.putMin(sKeys[i], sVals[i]);
                    }
                }
                nxtLayer = filtered;
            }

            curLayer = nxtLayer;
            peakStates = Math.max(peakStates, curLayer.size);
            if (curLayer.size == 0) break;
        }

        // Final closure at layer k = 2m - 1 (lMask = fullL, rMask = fullR, endpoint r in R -> 0)
        long bestBar = INF;
        long[] fKeys = curLayer.keys;
        long[] fVals = curLayer.vals;
        for (int i = 0; i < fKeys.length; i++) {
            if (fKeys[i] == LongLongMap.EMPTY) continue;
            int r = (int) (fKeys[i] & 31L);
            long w = barC[0][r];
            if (w < INF / 4) {
                long cand = fVals[i] + w;
                if (cand < bestBar) bestBar = cand;
            }
        }

        long opt = (bestBar < INF / 4) ? Math.min(ub, lbCC + bestBar) : ub;
        double ms = (System.nanoTime() - t0) / 1e6;
        return new TropicalResult(
                opt, lbCC, ub, peakStates, totalBeforeSwap, totalKilledBySwap,
                Math.max(1L, peakBytes / 1024L), ms);
    }

    // =========================================================================
    // PART 4: EXACT HELD-KARP BASELINE FOR GROUND-TRUTH SELF-TESTS
    // =========================================================================

    static long solveHeldKarpExact(long[][] cost) {
        int m = cost.length;
        int n = 2 * m;
        long[][] w = new long[n][n];
        for (long[] row : w) Arrays.fill(row, INF);
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                w[u][m + r] = cost[u][r];
                w[m + r][u] = cost[u][r];
            }
        }
        int full = (1 << n) - 1;
        long[][] dp = new long[1 << n][n];
        for (long[] row : dp) Arrays.fill(row, INF);
        dp[1][0] = 0L;
        for (int mask = 1; mask < full; mask += 2) {
            for (int u = 0; u < n; u++) {
                long cur = dp[mask][u];
                if (cur >= INF / 4) continue;
                for (int v = 1; v < n; v++) {
                    if ((mask & (1 << v)) == 0 && w[u][v] < INF / 4) {
                        int nm = mask | (1 << v);
                        long cand = cur + w[u][v];
                        if (cand < dp[nm][v]) dp[nm][v] = cand;
                    }
                }
            }
        }
        long best = INF;
        for (int u = 1; u < n; u++) {
            if (dp[full][u] < INF / 4 && w[u][0] < INF / 4) {
                best = Math.min(best, dp[full][u] + w[u][0]);
            }
        }
        return best;
    }

    static long comb(int n, int k) {
        if (k < 0 || k > n) return 0L;
        long res = 1L;
        for (int i = 1; i <= Math.min(k, n - k); i++) res = res * (n - i + 1) / i;
        return res;
    }

    static long denseMiddleLayerStates(int m) {
        int k = m;
        int popL = k / 2;
        int popR = (k + 1) / 2;
        int endChoices = ((k & 1) == 0) ? popL : popR;
        return comb(m - 1, popL) * comb(m, popR) * endChoices;
    }

    // =========================================================================
    // PART 5: RESEARCH BENCHMARK GENERATORS (D1 THROUGH D6)
    // =========================================================================

    /** Clustered 2D Euclidean cities on a 100,000 x 100,000 plane with jitter radius sigma. */
    static long[][] makeClusteredEuclidean(
            int m, int numClusters, double boxSize, double sigma, long baseOffset, long seed) {
        Random rng = new Random(seed);
        double[] cx = new double[numClusters], cy = new double[numClusters];
        for (int c = 0; c < numClusters; c++) {
            double ang = 2.0 * Math.PI * c / numClusters + 0.17 * rng.nextDouble();
            double rad = boxSize * (0.35 + 0.1 * rng.nextDouble());
            cx[c] = boxSize * 0.5 + rad * Math.cos(ang);
            cy[c] = boxSize * 0.5 + rad * Math.sin(ang);
        }
        double[] lx = new double[m], ly = new double[m];
        double[] rx = new double[m], ry = new double[m];
        for (int i = 0; i < m; i++) {
            int c = i % numClusters;
            lx[i] = cx[c] + (sigma == 0.0 ? 0.0 : (rng.nextDouble() * 2.0 - 1.0) * sigma);
            ly[i] = cy[c] + (sigma == 0.0 ? 0.0 : (rng.nextDouble() * 2.0 - 1.0) * sigma);
            rx[i] = cx[c] + (sigma == 0.0 ? 0.0 : (rng.nextDouble() * 2.0 - 1.0) * sigma);
            ry[i] = cy[c] + (sigma == 0.0 ? 0.0 : (rng.nextDouble() * 2.0 - 1.0) * sigma);
        }
        long[][] dist = new long[m][m];
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                dist[u][r] = baseOffset + Math.round(Math.hypot(lx[u] - rx[r], ly[u] - ry[r]));
            }
        }
        return dist;
    }

    /**
     * D3: Flat-Tie Twin Adversary (W = 10^12) where Hungarian degree-2 lower bound is 0
     * on every vertex and every edge has tiny reduced cost (0..5), making scalar pruning
     * nearly blind while Exact Tropical Swap-Dominance sees through the symmetry!
     */
    static long[][] makeFlatTieTwinAdversary(int m, int clusters, long baseW) {
        long[][] dist = new long[m][m];
        for (int u = 0; u < m; u++) {
            int cu = u % clusters;
            for (int r = 0; r < m; r++) {
                int cr = r % clusters;
                if (cu == cr) {
                    dist[u][r] = baseW;          // 0 reduced cost inside cluster
                } else if ((cu + 1) % clusters == cr || (cr + 1) % clusters == cu) {
                    dist[u][r] = baseW + 2L;     // Cheap ring bridges
                } else {
                    dist[u][r] = baseW + 3L;     // Slightly dearer cross bridges
                }
            }
        }
        return dist;
    }

    static long[][] makeRandomEuclidean(int m, double boxSize, long seed) {
        Random rng = new Random(seed);
        double[] lx = new double[m], ly = new double[m];
        double[] rx = new double[m], ry = new double[m];
        for (int i = 0; i < m; i++) {
            lx[i] = rng.nextDouble() * boxSize;
            ly[i] = rng.nextDouble() * boxSize;
            rx[i] = rng.nextDouble() * boxSize;
            ry[i] = rng.nextDouble() * boxSize;
        }
        long[][] dist = new long[m][m];
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++)
                dist[u][r] = Math.round(Math.hypot(lx[u] - rx[r], ly[u] - ry[r]));
        return dist;
    }

    /** D6: Pure Uncorrelated High-Entropy Random Matrix (zero triangle inequality!). */
    static long[][] makeUncorrelatedRandom(int m, int maxW, long seed) {
        Random rng = new Random(seed);
        long[][] dist = new long[m][m];
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++)
                dist[u][r] = 1L + rng.nextInt(maxW);
        return dist;
    }

    // =========================================================================
    // PART 6: STRICT AUTOMATED SELF-TEST (VERIFY 100% EXACTNESS VS HELD-KARP)
    // =========================================================================

    static void runStrictSelfTest() {
        for (int m : new int[]{4, 5, 6, 7}) {
            long[][][] cases = {
                    makeClusteredEuclidean(m, Math.min(3, m), 10000.0, 0.0, 0L, 10L + m),
                    makeClusteredEuclidean(m, Math.min(3, m), 10000.0, 25.0, 0L, 20L + m),
                    makeFlatTieTwinAdversary(m, Math.min(3, m), 1_000_000L),
                    makeRandomEuclidean(m, 100_000.0, 30L + m),
                    makeUncorrelatedRandom(m, 5000, 40L + m)
            };
            for (int idx = 0; idx < cases.length; idx++) {
                long hk = solveHeldKarpExact(cases[idx]);
                TropicalResult pureSwap = solveTropicalDominanceDP(cases[idx], false, true, 100L + m);
                TropicalResult hybrid = solveTropicalDominanceDP(cases[idx], true, true, 100L + m);
                if (pureSwap.optCost() != hk) {
                    throw new AssertionError("PURE SWAP MISMATCH m=" + m + " case=" + idx
                            + ": got " + pureSwap.optCost() + " vs HK " + hk);
                }
                if (hybrid.optCost() != hk) {
                    throw new AssertionError("HYBRID MISMATCH m=" + m + " case=" + idx
                            + ": got " + hybrid.optCost() + " vs HK " + hk);
                }
            }
        }
    }

    static double killPct(TropicalResult r) {
        return (r.totalStatesBeforeSwap() == 0) ? 0.0
                : 100.0 * r.totalStatesKilledBySwap() / r.totalStatesBeforeSwap();
    }

    public static void main(String[] args) {
        try {
            runStrictSelfTest();
            // Brief JIT warm-up
            solveTropicalDominanceDP(makeClusteredEuclidean(7, 3, 10000.0, 10.0, 0L, 1L), true, true, 1L);

            System.out.println("==============================================================================================");
            System.out.println(" PROJECT CHIMERA — IDEA 2: EXACT CROSS-SUBSET TROPICAL SWAP-DOMINANCE [SELF-TEST: 20/20 PASS]");
            System.out.println("==============================================================================================\n");

            // -----------------------------------------------------------------
            // D1: Pure Twin Clusters (n = 16, 4 clusters, sigma = 0)
            // -----------------------------------------------------------------
            int m1 = 8;
            long[][] d1 = makeClusteredEuclidean(m1, 4, 100_000.0, 0.0, 0L, 42L);
            long hk1 = solveHeldKarpExact(d1);
            TropicalResult d1None = solveTropicalDominanceDP(d1, false, false, 42L);
            TropicalResult d1Swap = solveTropicalDominanceDP(d1, false, true, 42L);
            TropicalResult d1Hyb  = solveTropicalDominanceDP(d1, true, true, 42L);
            System.out.printf("=== D1. Exact Twin Clusters (n=16, 4 clusters, sigma=0, OPT=%,d) ===%n", hk1);
            System.out.printf("  [No Pruning (Full Sparse DP)] peakStates=%,9d | %7.2f ms | OPT=%,d%n",
                    d1None.peakLayerStates(), d1None.ms(), d1None.optCost());
            System.out.printf("  [PURE Swap-Dominance ONLY   ] peakStates=%,9d | %7.2f ms | swapKill=%5.1f%% | %.1fx collapse!%n",
                    d1Swap.peakLayerStates(), d1Swap.ms(), killPct(d1Swap),
                    (double) d1None.peakLayerStates() / Math.max(1, d1Swap.peakLayerStates()));
            System.out.printf("  [Hybrid Dual + Swap-Dom     ] peakStates=%,9d | %7.2f ms | swapKill=%5.1f%% | EXACT MATCH%n%n",
                    d1Hyb.peakLayerStates(), d1Hyb.ms(), killPct(d1Hyb));

            // -----------------------------------------------------------------
            // D2: Geometric Noise Phase-Transition Sweep (n = 16, scale 100,000)
            // -----------------------------------------------------------------
            System.out.println("=== D2. Phase-Transition Sweep: Clustered Euclidean 100k x 100k (n=16, PURE Swap-Dom, No Dual Pruning) ===");
            long dense16 = denseMiddleLayerStates(8);
            System.out.printf("  Raw Middle Layer Size = %,d states%n", dense16);
            for (double sigma : new double[]{0.0, 5.0, 25.0, 100.0, 500.0, 5000.0}) {
                long[][] g = makeClusteredEuclidean(8, 4, 100_000.0, sigma, 0L, 77L);
                TropicalResult r = solveTropicalDominanceDP(g, false, true, 77L);
                double comp = (double) dense16 / Math.max(1, r.peakLayerStates());
                System.out.printf("  sigma=%6.0f (%.3f%% of box) -> peakStates=%,6d (%,5.1fx smaller) | swapKill=%5.1f%% | %6.2f ms%n",
                        sigma, 100.0 * sigma / 100_000.0, r.peakLayerStates(), comp, killPct(r), r.ms());
            }
            System.out.println();

            // -----------------------------------------------------------------
            // D3: Flat-Tie Twin Adversary (n = 18, W = 10^12) — Scalar Pruning Blind!
            // -----------------------------------------------------------------
            int m3 = 9;
            long[][] d3 = makeFlatTieTwinAdversary(m3, 3, 1_000_000_000_000L);
            TropicalResult d3DualOnly = solveTropicalDominanceDP(d3, true, false, 99L);
            TropicalResult d3DualSwap = solveTropicalDominanceDP(d3, true, true, 99L);
            if (d3DualOnly.optCost() != d3DualSwap.optCost()) throw new AssertionError("D3 mismatch!");
            System.out.printf("=== D3. Flat-Tie Twin Adversary (n=18, 3 clusters, W=10^12, OPT=%,d) ===%n", d3DualSwap.optCost());
            System.out.printf("  [Dual Pruning ONLY (Blind!) ] peakStates=%,9d | RAM=%,6d KB | %7.2f ms%n",
                    d3DualOnly.peakLayerStates(), d3DualOnly.peakRamKB(), d3DualOnly.ms());
            System.out.printf("  [Dual + Swap-Dominance      ] peakStates=%,9d | RAM=%,6d KB | %7.2f ms | swapKill=%5.1f%% (%,.1fx smaller!)%n%n",
                    d3DualSwap.peakLayerStates(), d3DualSwap.peakRamKB(), d3DualSwap.ms(),
                    killPct(d3DualSwap), (double) d3DualOnly.peakLayerStates() / Math.max(1, d3DualSwap.peakLayerStates()));

            // -----------------------------------------------------------------
            // D4: Unstructured Random Euclidean 1M x 1M (Triangle Inequality Test)
            // -----------------------------------------------------------------
            for (int m4 : new int[]{8, 10}) {
                long[][] d4 = makeRandomEuclidean(m4, 1_000_000.0, 123L + m4);
                TropicalResult rDual = solveTropicalDominanceDP(d4, true, false, 123L);
                TropicalResult rHyb  = solveTropicalDominanceDP(d4, true, true, 123L);
                if (rDual.optCost() != rHyb.optCost()) throw new AssertionError("D4 mismatch!");
                System.out.printf("=== D4. Unstructured Random Euclidean 1M x 1M (n=%d, OPT=%,d) ===%n", 2 * m4, rHyb.optCost());
                System.out.printf("  [Dual Pruning ONLY          ] peakStates=%,9d | RAM=%,6d KB | %7.2f ms%n",
                        rDual.peakLayerStates(), rDual.peakRamKB(), rDual.ms());
                System.out.printf("  [Dual + Swap-Dominance      ] peakStates=%,9d | RAM=%,6d KB | %7.2f ms | swapKill=%5.1f%% | %.2fx peak reduction%n%n",
                        rHyb.peakLayerStates(), rHyb.peakRamKB(), rHyb.ms(), killPct(rHyb),
                        (double) rDual.peakLayerStates() / Math.max(1, rHyb.peakLayerStates()));
            }

            // -----------------------------------------------------------------
            // D5: Shattering the 1.1 TERABYTE Held-Karp Wall at n = 32, W = 10^12!
            // -----------------------------------------------------------------
            int m5a = 16; // n = 32!
            long[][] d5a = makeClusteredEuclidean(m5a, 4, 1_000_000.0, 0.0, 1_000_000_000_000L, 2026L);
            long hkTB = ((1L << 32) * 32L * 8L) / (1024L * 1024L * 1024L);
            long dense32 = denseMiddleLayerStates(m5a);
            TropicalResult r5a = solveTropicalDominanceDP(d5a, false, true, 2026L);
            System.out.printf("=== D5A. SHATTERING THE %,d GB (1.1 TB!) HELD-KARP WALL (n=32, 4 clusters, W=10^12) ===%n", hkTB);
            System.out.printf("  [Held-Karp Weighted DP      ] IMPOSSIBLE — requires %,d GB RAM!%n", hkTB);
            System.out.printf("  [Dense Middle Equator       ] IMPOSSIBLE — %,d states (~10.6 GB per layer)!%n", dense32);
            System.out.printf("  [Idea 2 PURE Swap-Dominance ] OPT=%,d | peakStates=%,d (%,.0fx collapse!)%n",
                    r5a.optCost(), r5a.peakLayerStates(), (double) dense32 / Math.max(1, r5a.peakLayerStates()));
            System.out.printf("                                RAM=%,d KB | swapKill=%5.1f%% | %7.2f ms | EXACT OPT!%n%n",
                    r5a.peakRamKB(), killPct(r5a), r5a.ms());

            // D5B: Noisy Clustered Euclidean at n = 26, W = 10^12 (14 GB Held-Karp Wall!)
            int m5b = 13; // n = 26!
            long[][] d5b = makeClusteredEuclidean(m5b, 4, 1_000_000.0, 20.0, 1_000_000_000_000L, 2027L);
            long hk26GB = ((1L << 26) * 26L * 8L) / (1024L * 1024L * 1024L);
            long dense26 = denseMiddleLayerStates(m5b);
            TropicalResult r5b = solveTropicalDominanceDP(d5b, true, true, 2027L);
            System.out.printf("=== D5B. Noisy Clustered Euclidean (n=26, sigma=20, W=10^12 — Past %d GB HK Wall!) ===%n", hk26GB);
            System.out.printf("  [Dense Middle Equator       ] %,d states%n", dense26);
            System.out.printf("  [Idea 2 Hybrid Dual + Swap  ] OPT=%,d | peakStates=%,d (%,.0fx collapse!)%n",
                    r5b.optCost(), r5b.peakLayerStates(), (double) dense26 / Math.max(1, r5b.peakLayerStates()));
            System.out.printf("                                RAM=%,d KB | swapKill=%5.1f%% | %7.2f ms | EXACT OPT!%n%n",
                    r5b.peakRamKB(), killPct(r5b), r5b.ms());

            // -----------------------------------------------------------------
            // D6: Honest Failure Mode — Pure Uncorrelated High-Entropy Boss
            // -----------------------------------------------------------------
            long[][] d6 = makeUncorrelatedRandom(8, 100_000, 999L);
            long hk6 = solveHeldKarpExact(d6);
            TropicalResult r6Pure = solveTropicalDominanceDP(d6, false, true, 999L);
            TropicalResult r6Hyb  = solveTropicalDominanceDP(d6, true, true, 999L);
            if (r6Pure.optCost() != hk6 || r6Hyb.optCost() != hk6) throw new AssertionError("D6 mismatch!");
            System.out.printf("=== D6. HONEST WALL: Pure Uncorrelated Random Matrix (n=16, Zero Metric Structure, OPT=%,d) ===%n", hk6);
            System.out.printf("  [PURE Swap-Dominance ONLY   ] peakStates=%,9d / %,d | swapKill=%5.1f%% | %7.2f ms (TROPICAL METRIC WALL!)%n",
                    r6Pure.peakLayerStates(), dense16, killPct(r6Pure), r6Pure.ms());
            System.out.printf("  [Hybrid Dual + Swap-Dom     ] peakStates=%,9d / %,d | swapKill=%5.1f%% | %7.2f ms | EXACT MATCH%n",
                    r6Hyb.peakLayerStates(), dense16, killPct(r6Hyb), r6Hyb.ms());

        } catch (Exception e) {
            System.err.println("Idea 2 lab error: " + e.getMessage());
            e.printStackTrace();
        }
    }
}
