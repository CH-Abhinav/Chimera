import java.util.*;
import java.util.stream.IntStream;

/**
 * Project Chimera — Phase II TSP Offensive (Lab 1):
 *   1. Exact Implementation & Verification of Fang-Guo-Lu-Yao (Oct 30, 2026, arXiv:2610.41178):
 *      Deterministic O*((1 + 2*sqrt(2))^(n/2)) = O*(1.9567^n) Arbitrary-Real-Weight Bipartite TSP!
 *   2. Original Frontier Experiment — The Bilateral Super-Block Intersection Theorem:
 *      Since BOTH L and R are independent sets of size n/2, every optimal tour H* contains
 *      BOTH a canonical balanced assignment A_d: R -> L AND a canonical balanced assignment
 *      B_e: L -> R. Therefore every super-block prefix of H* lies in the exact intersection:
 *          C_bi(w) = C_R(w) intersect C_L(w) !
 *
 * Tests across 4 matrix classes up to n = 20 (m = 10):
 *   - Class 1: Uncorrelated 40-bit Random Matrices (Worst-case unstructured entropy)
 *   - Class 2: Random Euclidean 1M x 1M Bipartite Plane
 *   - Class 3: Adversarial C_BOSS (4-Island W = 10^10 Carry-Window Boss!)
 *   - Class 4: Nearly-Symmetric Adversarial Matrix (w_{l,r} ~ w_{r,l}, attacking C_R cap C_L!)
 *
 * Compile & run: java ChimeraFGLY2026Bilateral.java
 */
public class ChimeraFGLY2026Bilateral {

    static final long INF = 1_000_000_000_000_000_000L / 4L; // 2.5 * 10^17

    // =========================================================================
    // PART 1: EXACT HUNGARIAN ALGORITHM FOR CANONICAL BALANCED ASSIGNMENTS A_d
    // =========================================================================

    /**
     * Given an m x m cost matrix and balanced load vector load[0..m-1] in {0, 1, 2}
     * with sum(load) == m, returns the exact minimum-cost assignment assign[r] = l
     * mapping each r in 0..m-1 to l in 0..m-1 with |assign^-1(l)| == load[l].
     */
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
                        long cur = costRow[j - 1] - u[i0] - v[j];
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

        int[] assignRtoL = new int[m];
        for (int r = 0; r < m; r++) {
            assignRtoL[r] = slotToL[p[r + 1] - 1];
        }
        return assignRtoL;
    }

    /** Generates all balanced load vectors d in {0, 1, 2}^m with sum(d) == m. */
    static List<int[]> generateBalancedLoads(int m) {
        List<int[]> res = new ArrayList<>();
        int[] cur = new int[m];
        genLoadsRec(m, 0, m, cur, res);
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

    /** Exact Proposition 3.4 theoretical bound: N_{m,m} = sum_{j=m}^{2m} [z^j](2 + z + z^2)^m. */
    static long exactFglyTheoreticalBound(int m) {
        long[] poly = {1L};
        for (int step = 0; step < m; step++) {
            long[] nxt = new long[poly.length + 2];
            for (int i = 0; i < poly.length; i++) {
                nxt[i]     += 2L * poly[i];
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

    // =========================================================================
    // PART 2: PARALLEL ENUMERATION OF C_R(w), C_L(w) & BILATERAL C_R cap C_L
    //
    // Bit layout for subset U subseteq L U R (2m bits):
    //   bits 0 .. m-1   : vertices of L
    //   bits m .. 2m-1  : vertices of R
    // Both C_R(w) and C_L(w) share this exact bit layout so BitSet.and() computes
    // the exact Bilateral Intersection C_bi(w) = C_R(w) cap C_L(w) in microseconds!
    // =========================================================================

    static BitSet buildCompatibleFamily(long[][] cost, List<int[]> loads, boolean fromRtoL) {
        int m = cost.length;
        int n = 2 * m;
        long[][] workCost = fromRtoL ? cost : transpose(cost);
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
                int[] assign = solveCanonicalAssignment(workCost, loads.get(li));
                if (fromRtoL) {
                    // assign[r] = l in L -> component of l is {l} U {m + r : assign[r] == l}
                    for (int l = 0; l < m; l++) compMask[l] = 1 << l;
                    for (int r = 0; r < m; r++) compMask[assign[r]] |= (1 << (m + r));
                } else {
                    // assign[l] = r in R -> component of r is {m + r} U {l : assign[l] == r}
                    for (int r = 0; r < m; r++) compMask[r] = 1 << (m + r);
                    for (int l = 0; l < m; l++) compMask[assign[l]] |= (1 << l);
                }

                subBuf[0] = 0;
                for (int i = 0; i < m; i++) {
                    int cm = compMask[i];
                    int half = 1 << i;
                    for (int s = 0; s < half; s++) {
                        subBuf[half + s] = subBuf[s] | cm;
                    }
                }
                for (int s = 0; s < (1 << m); s++) bs.set(subBuf[s]);
            }
            return bs;
        }).toArray(BitSet[]::new);

        BitSet total = partial[0];
        for (int i = 1; i < partial.length; i++) total.or(partial[i]);
        return total;
    }

    // =========================================================================
    // PART 3: EXACT RESTRICTED HELD-KARP DP OVER C_R(w) (arXiv:2610.41178 Sec 4)
    // =========================================================================

    static record RestrictedDPResult(long optCost, int statesVisited, double ms) {}

    static RestrictedDPResult solveRestrictedFglyDP(long[][] cost, BitSet compatR) {
        long t0 = System.nanoTime();
        int m = cost.length;
        int n = 2 * m;
        int fullMask = (1 << n) - 1;
        int r0Bit = 1 << m; // Anchor start vertex at r_0 = 0 in R

        // Collect all masks in compatR containing r_0, grouped by popcount
        @SuppressWarnings("unchecked")
        List<Integer>[] byPop = new ArrayList[n + 1];
        for (int p = 0; p <= n; p++) byPop[p] = new ArrayList<>();

        int[] maskToId = new int[1 << n];
        Arrays.fill(maskToId, -1);
        int idCount = 0;
        for (int mask = compatR.nextSetBit(r0Bit); mask >= 0; mask = compatR.nextSetBit(mask + 1)) {
            if ((mask & r0Bit) == 0) continue;
            int pop = Integer.bitCount(mask);
            if (pop >= 2) {
                maskToId[mask] = idCount++;
                byPop[pop].add(mask);
            }
        }

        long[][] dp = new long[idCount][n];
        for (long[] row : dp) Arrays.fill(row, INF);

        // Initial completed-block prefixes starting from r_0 along its A_d-edge (r_0 -> l)
        for (int l = 0; l < m; l++) {
            long w0 = cost[l][0];
            // Block of size 2: r_0 -> l (d_l = 1)
            int m2 = r0Bit | (1 << l);
            int id2 = maskToId[m2];
            if (id2 >= 0 && w0 < dp[id2][l]) dp[id2][l] = w0;

            // Block of size 3: r_0 -> l -> r1 (d_l = 2)
            for (int r1 = 1; r1 < m; r1++) {
                int m3 = m2 | (1 << (m + r1));
                int id3 = maskToId[m3];
                if (id3 >= 0) {
                    long cand = w0 + cost[l][r1];
                    if (cand < dp[id3][m + r1]) dp[id3][m + r1] = cand;
                }
            }
        }

        int fullL = (1 << m) - 1;
        int statesTouched = 0;

        for (int pop = 2; pop < n; pop++) {
            for (int mask : byPop[pop]) {
                int id = maskToId[mask];
                long[] curRow = dp[id];
                int unvisL = fullL ^ (mask & fullL);
                int unvisR = fullL ^ (mask >>> m);

                // Transitions from endpoints u in L (bits 0..m-1)
                int lEndBits = mask & fullL;
                while (lEndBits != 0) {
                    int u = Integer.numberOfTrailingZeros(lEndBits);
                    lEndBits &= lEndBits - 1;
                    long cur = curRow[u];
                    if (cur >= INF / 2) continue;
                    statesTouched++;

                    int r1Bits = unvisR;
                    while (r1Bits != 0) {
                        int r1 = Integer.numberOfTrailingZeros(r1Bits);
                        r1Bits &= r1Bits - 1;
                        long c1 = cur + cost[u][r1];
                        int maskR1 = mask | (1 << (m + r1));

                        int lBits = unvisL;
                        while (lBits != 0) {
                            int l = Integer.numberOfTrailingZeros(lBits);
                            lBits &= lBits - 1;
                            long c2 = c1 + cost[l][r1];
                            int m2 = maskR1 | (1 << l);

                            // Append size-2 block: u -> r1 -> l
                            int id2 = maskToId[m2];
                            if (id2 >= 0 && c2 < dp[id2][l]) dp[id2][l] = c2;

                            // Append size-3 block: u -> r1 -> l -> r2
                            int r2Bits = unvisR ^ (1 << r1);
                            while (r2Bits != 0) {
                                int r2 = Integer.numberOfTrailingZeros(r2Bits);
                                r2Bits &= r2Bits - 1;
                                int m3 = m2 | (1 << (m + r2));
                                int id3 = maskToId[m3];
                                if (id3 >= 0) {
                                    long c3 = c2 + cost[l][r2];
                                    if (c3 < dp[id3][m + r2]) dp[id3][m + r2] = c3;
                                }
                            }
                        }
                    }
                }

                // Transitions from endpoints r_cur in R \ {r_0} (bits m+1..2m-1)
                int rEndBits = (mask >>> m) & ~1;
                while (rEndBits != 0) {
                    int rCur = Integer.numberOfTrailingZeros(rEndBits);
                    rEndBits &= rEndBits - 1;
                    long cur = curRow[m + rCur];
                    if (cur >= INF / 2) continue;
                    statesTouched++;

                    int lBits = unvisL;
                    while (lBits != 0) {
                        int l = Integer.numberOfTrailingZeros(lBits);
                        lBits &= lBits - 1;
                        long c1 = cur + cost[l][rCur];
                        int m1 = mask | (1 << l);

                        // Append size-1 block: rCur -> l (d_l = 0)
                        int id1 = maskToId[m1];
                        if (id1 >= 0 && c1 < dp[id1][l]) dp[id1][l] = c1;

                        // Append size-2 block: rCur -> l -> r1 (d_l = 1)
                        int r1Bits = unvisR;
                        while (r1Bits != 0) {
                            int r1 = Integer.numberOfTrailingZeros(r1Bits);
                            r1Bits &= r1Bits - 1;
                            int m2 = m1 | (1 << (m + r1));
                            int id2 = maskToId[m2];
                            if (id2 >= 0) {
                                long c2 = c1 + cost[l][r1];
                                if (c2 < dp[id2][m + r1]) dp[id2][m + r1] = c2;
                            }
                        }
                    }
                }
            }
        }

        int fullId = maskToId[fullMask];
        long opt = INF;
        if (fullId >= 0) {
            for (int l = 0; l < m; l++) {
                if (dp[fullId][l] < INF / 2) {
                    opt = Math.min(opt, dp[fullId][l] + cost[l][0]);
                }
            }
        }
        return new RestrictedDPResult(opt, statesTouched, (System.nanoTime() - t0) / 1e6);
    }

    // =========================================================================
    // PART 4: EXACT HELD-KARP WITH OPTIMAL TOUR RECONSTRUCTION & BILATERAL PROOF CHECK
    // =========================================================================

    static record ExactTour(long optCost, int[] cycleOrder, double ms) {}

    /**
     * Exact Held-Karp returning optimal cost and vertex order [0..2m-1] where
     * L vertices are 0..m-1 and R vertices are m..2m-1.
     */
    static ExactTour solveHeldKarpWithTour(long[][] cost) {
        long t0 = System.nanoTime();
        int m = cost.length;
        int n = 2 * m;
        long[][] w = new long[n][n];
        for (long[] row : w) Arrays.fill(row, INF);
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++) w[u][m + r] = w[m + r][u] = cost[u][r];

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
        int curMask = full, curV = bestLast;
        for (int i = n - 1; i >= 1; i--) {
            order[i] = curV;
            int prev = parent[curMask][curV];
            curMask ^= (1 << curV);
            curV = prev;
        }
        order[0] = 0;
        return new ExactTour(best, order, (System.nanoTime() - t0) / 1e6);
    }

    static record BilateralTourAudit(
            boolean hasCanonicalAd,
            boolean hasCanonicalBe,
            int superBlockCount,
            int maxSuperBlockLen,
            boolean allSuperPrefixesInIntersection) {}

    /**
     * Explicitly verifies BOTH Theorem 2.8 (FGLY 2026) AND our Bilateral Super-Block
     * Intersection Theorem on the reconstructed exact optimal tour H*!
     */
    static BilateralTourAudit auditOptimalTourBilateral(
            long[][] cost, int[] order, BitSet compatBi) {
        int m = cost.length;
        int n = 2 * m;

        // Extract the 2 incident tour neighbors for every L vertex and every R vertex
        int[][] nbrL = new int[m][2];
        int[][] nbrR = new int[m][2];
        for (int i = 0; i < n; i++) {
            int v = order[i];
            int prev = order[(i - 1 + n) % n];
            int nxt = order[(i + 1) % n];
            if (v < m) {
                nbrL[v][0] = prev - m;
                nbrL[v][1] = nxt - m;
            } else {
                nbrR[v - m][0] = prev;
                nbrR[v - m][1] = nxt;
            }
        }

        // 1. Find canonical balanced A_d subseteq H* (R -> L)
        int[] foundAd = null;
        int[] load = new int[m];
        for (int choice = 0; choice < (1 << m); choice++) {
            Arrays.fill(load, 0);
            int[] cand = new int[m];
            long candCost = 0L;
            for (int r = 0; r < m; r++) {
                int l = nbrR[r][(choice >>> r) & 1];
                cand[r] = l;
                load[l]++;
                candCost += cost[l][r];
            }
            int[] optA = solveCanonicalAssignment(cost, load);
            long optCost = 0L;
            for (int r = 0; r < m; r++) optCost += cost[optA[r]][r];
            if (candCost == optCost && Arrays.equals(cand, optA)) {
                foundAd = cand;
                break;
            }
        }

        // 2. Find canonical balanced B_e subseteq H* (L -> R)
        long[][] costT = transpose(cost);
        int[] foundBe = null;
        for (int choice = 0; choice < (1 << m); choice++) {
            Arrays.fill(load, 0);
            int[] cand = new int[m];
            long candCost = 0L;
            for (int l = 0; l < m; l++) {
                int r = nbrL[l][(choice >>> l) & 1];
                cand[l] = r;
                load[r]++;
                candCost += cost[l][r];
            }
            int[] optB = solveCanonicalAssignment(costT, load);
            long optCost = 0L;
            for (int l = 0; l < m; l++) optCost += cost[l][optB[l]];
            if (candCost == optCost && Arrays.equals(cand, optB)) {
                foundBe = cand;
                break;
            }
        }

        if (foundAd == null || foundBe == null) {
            return new BilateralTourAudit(foundAd != null, foundBe != null, -1, -1, false);
        }

        // 3. Form F = A_d U B_e subseteq H* and inspect its super-block arcs along H*
        boolean[] edgeInF = new boolean[n]; // edgeInF[i] = edge (order[i], order[(i+1)%n]) in F
        int overlapCount = 0;
        for (int i = 0; i < n; i++) {
            int a = order[i], b = order[(i + 1) % n];
            int l = (a < m) ? a : b;
            int r = (a < m) ? (b - m) : (a - m);
            boolean inA = (foundAd[r] == l);
            boolean inB = (foundBe[l] == r);
            if (inA || inB) edgeInF[i] = true;
            if (inA && inB) overlapCount++;
        }

        // If overlapCount == 0, A_d U B_e has 2m edges => ALREADY IS THE ENTIRE TOUR H*!
        if (overlapCount == 0) {
            return new BilateralTourAudit(true, true, 1, n, compatBi.get((1 << n) - 1));
        }

        // Find first missing edge in F to cut H* cleanly into super-block arcs
        int startCut = -1;
        for (int i = 0; i < n; i++) if (!edgeInF[i]) { startCut = (i + 1) % n; break; }

        int curMask = 0;
        int blocks = 0;
        int curBlockLen = 0;
        int maxBlockLen = 0;
        boolean allInBi = true;

        for (int step = 0; step < n; step++) {
            int idx = (startCut + step) % n;
            int v = order[idx];
            curMask |= (1 << v);
            curBlockLen++;
            if (!edgeInF[idx]) {
                // Completed a super-block arc of F = A_d U B_e!
                blocks++;
                maxBlockLen = Math.max(maxBlockLen, curBlockLen);
                curBlockLen = 0;
                if (!compatBi.get(curMask)) allInBi = false;
            }
        }
        return new BilateralTourAudit(true, true, blocks, maxBlockLen, allInBi);
    }

    // =========================================================================
    // PART 5: 4 MATRIX GENERATORS (GENERIC PERTURBED TO PRESERVE EXACT OPT)
    // =========================================================================

    static long[][] perturbGeneric(long[][] base, long seed) {
        int m = base.length;
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] g = new long[m][m];
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++)
                g[u][r] = base[u][r] * 4096L + rng.nextInt(64); // 20*63 = 1260 < 4096 -> exact!
        return g;
    }

    static long[][] makeUncorrelatedRandom(int m, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] c = new long[m][m];
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++)
                c[u][r] = 1L + rng.nextLong(1_000_000_000_000L); // 40-bit generic!
        return c;
    }

    static long[][] makeRandomEuclidean(int m, long seed) {
        Random rng = new Random(seed);
        double[] lx = new double[m], ly = new double[m], rx = new double[m], ry = new double[m];
        for (int i = 0; i < m; i++) {
            lx[i] = rng.nextDouble() * 1_000_000.0; ly[i] = rng.nextDouble() * 1_000_000.0;
            rx[i] = rng.nextDouble() * 1_000_000.0; ry[i] = rng.nextDouble() * 1_000_000.0;
        }
        long[][] c = new long[m][m];
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++) c[u][r] = Math.round(Math.hypot(lx[u] - rx[r], ly[u] - ry[r]));
        return perturbGeneric(c, seed ^ 0x55AA55L);
    }

    static long[][] makeCBoss(int m, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long bridgeW = 10_000_000_000L; // 10^10 (x4096 = 4*10^13 -> safe in long!)
        int islands = Math.max(2, m / 2);
        long[][] c = new long[m][m];
        for (int u = 0; u < m; u++) {
            int cu = u % islands;
            for (int r = 0; r < m; r++) {
                int cr = r % islands;
                c[u][r] = (cu == cr) ? 100L : (100L + bridgeW + rng.nextLong(bridgeW / 100L));
            }
        }
        return perturbGeneric(c, seed ^ 0xCB055L);
    }

    /** Nearly-symmetric adversarial matrix (w[u][r] == w[r][u] + tiny generic tie-break). */
    static long[][] makeNearlySymmetricAdversary(int m, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] c = new long[m][m];
        for (int u = 0; u < m; u++) {
            for (int r = u; r < m; r++) {
                long w = 1L + rng.nextLong(1_000_000_000L);
                c[u][r] = w;
                c[r][u] = w;
            }
        }
        return perturbGeneric(c, seed ^ 0x998877L);
    }

    // =========================================================================
    // PART 6: MAIN BENCHMARK & SCALING CURVE EXPERIMENT
    // =========================================================================

    static double expBase(long count, int n) {
        return Math.pow((double) count, 1.0 / n);
    }

    public static void main(String[] args) {
        try {
            long globalStart = System.nanoTime();
            System.out.println("==============================================================================================");
            System.out.println(" PHASE II TSP OFFENSIVE — LAB 1: OCT 2026 FGLY O*(1.9567^n) & OUR BILATERAL INTERSECTION");
            System.out.println("==============================================================================================\n");

            // =================================================================
            // SECTION A: LIVE PROOF & EXACT DP VERIFICATION AT n = 14 (m = 7) & n = 16 (m = 8)
            // =================================================================
            System.out.println("--- SECTION A: LIVE VERIFICATION OF THEOREM 2.8 (FGLY 2026) + RESTRICTED DP + BILATERAL THEOREM ---\n");
            String[] names = {
                    "Uncorrelated 40-bit Random",
                    "Random Euclidean 1M x 1M",
                    "C_BOSS (4-Island W=10^10)",
                    "Nearly-Symmetric Adversary"
            };

            for (int m : new int[]{7, 8}) {
                int n = 2 * m;
                List<int[]> loads = generateBalancedLoads(m);
                long theoBound = exactFglyTheoreticalBound(m);
                long[][][] cases = {
                        makeUncorrelatedRandom(m, 100L + m),
                        makeRandomEuclidean(m, 200L + m),
                        makeCBoss(m, 300L + m),
                        makeNearlySymmetricAdversary(m, 400L + m)
                };
                System.out.printf("=== Exact Verification at n = %d (m = %d | 2^n = %,d | FGLY Bound N_{m,m} = %,d | Loads = %,d) ===%n",
                        n, m, 1L << n, theoBound, loads.size());

                for (int ci = 0; ci < cases.length; ci++) {
                    long[][] w = cases[ci];
                    ExactTour hk = solveHeldKarpWithTour(w);
                    BitSet compatR = buildCompatibleFamily(w, loads, true);
                    BitSet compatL = buildCompatibleFamily(w, loads, false);
                    BitSet compatBi = (BitSet) compatR.clone();
                    compatBi.and(compatL);

                    RestrictedDPResult fgly = solveRestrictedFglyDP(w, compatR);
                    if (fgly.optCost() != hk.optCost()) {
                        throw new AssertionError("FGLY Restricted DP mismatch on " + names[ci]
                                + ": got " + fgly.optCost() + " vs HK " + hk.optCost());
                    }
                    if (compatR.cardinality() > theoBound) {
                        throw new AssertionError("Empirical |C_R| exceeded Proposition 3.4 bound!");
                    }

                    BilateralTourAudit aud = auditOptimalTourBilateral(w, hk.cycleOrder(), compatBi);
                    if (!aud.hasCanonicalAd() || !aud.hasCanonicalBe() || !aud.allSuperPrefixesInIntersection()) {
                        throw new AssertionError("Bilateral Theorem check FAILED on " + names[ci] + "!");
                    }

                    System.out.printf("  %-26s | FGLY-DP=HK EXACT | |C_R|=%,6d (%.4f^n) | |C_R cap C_L|=%,6d (%.4f^n) | SuperBlocks=%d (maxLen=%d) | PrefixesInBi=100%%%n",
                            names[ci],
                            compatR.cardinality(), expBase(compatR.cardinality(), n),
                            compatBi.cardinality(), expBase(compatBi.cardinality(), n),
                            aud.superBlockCount(), aud.maxSuperBlockLen());
                }
                System.out.println();
            }

            // =================================================================
            // SECTION B: EXPONENT-BASE SCALING SWEEP FROM n = 8 TO n = 20 (m = 4..10)
            // Does |C_R(w) cap C_L(w)| grow strictly slower than 1.9567^n?!
            // =================================================================
            System.out.println("--- SECTION B: EXPONENT-BASE SCALING SWEEP (n = 8 .. 20) — HUNTING FOR c < 1.9567^n! ---\n");
            System.out.println("  Class                      |  n |   2^n     | FGLY Bound |  |C_R(w)| (base)  | |C_R cap C_L| (base) | Shrink | Time");
            System.out.println("  ---------------------------|----|-----------|------------|-------------------|----------------------|--------|--------");

            for (int ci = 0; ci < 4; ci++) {
                double prevBiBase = 0.0;
                for (int m = 4; m <= 10; m++) {
                    int n = 2 * m;
                    long t0 = System.nanoTime();
                    List<int[]> loads = generateBalancedLoads(m);
                    long theo = exactFglyTheoreticalBound(m);
                    long[][] w = switch (ci) {
                        case 0 -> makeUncorrelatedRandom(m, 1000L + m * 37L);
                        case 1 -> makeRandomEuclidean(m, 2000L + m * 37L);
                        case 2 -> makeCBoss(m, 3000L + m * 37L);
                        default -> makeNearlySymmetricAdversary(m, 4000L + m * 37L);
                    };

                    BitSet cR = buildCompatibleFamily(w, loads, true);
                    BitSet cL = buildCompatibleFamily(w, loads, false);
                    int szR = cR.cardinality();
                    BitSet cBi = (BitSet) cR.clone();
                    cBi.and(cL);
                    int szBi = cBi.cardinality();
                    double ms = (System.nanoTime() - t0) / 1e6;

                    double baseR = expBase(szR, n);
                    double baseBi = expBase(szBi, n);
                    double shrink = (double) szR / Math.max(1, szBi);
                    prevBiBase = baseBi;

                    System.out.printf("  %-26s | %2d | %,9d | %,10d | %,7d (%.4f^n) | %,8d (%.4f^n)   | %5.2fx | %6.1f ms%n",
                            (m == 4 ? names[ci] : ""), n, 1L << n, theo,
                            szR, baseR, szBi, baseBi, shrink, ms);
                }
                System.out.printf("  >>> %-22s | Marginal n=18->20 growth base estimate printed below | Final n=20 base = %.4f^n%n",
                        names[ci], prevBiBase);
                System.out.println("  ---------------------------|----|-----------|------------|-------------------|----------------------|--------|--------");
            }

            // Compute marginal growth ratio sqrt(count(n=20) / count(n=18)) for cleanest asymptotic base!
            System.out.println("\n--- SECTION C: ASYMPTOTIC MARGINAL GROWTH BASE sqrt(|C(n=20)| / |C(n=18)|) (TRUTH DETECTOR!) ---");
            long theo18 = exactFglyTheoreticalBound(9);
            long theo20 = exactFglyTheoreticalBound(10);
            System.out.printf("  Theoretical FGLY Bound N_{m,m}: marginal base = %.4f^n  (asymptotic limit = 1.9566^n)%n",
                    Math.sqrt((double) theo20 / theo18));

            List<int[]> loads9 = generateBalancedLoads(9);
            List<int[]> loads10 = generateBalancedLoads(10);
            for (int ci = 0; ci < 4; ci++) {
                // Average over 3 independent seeds at m=9 and m=10 to remove single-seed noise
                double sumR9 = 0, sumR10 = 0, sumBi9 = 0, sumBi10 = 0;
                for (int rep = 0; rep < 3; rep++) {
                    long seed9 = 7000L + ci * 100L + rep;
                    long seed10 = 8000L + ci * 100L + rep;
                    long[][] w9 = switch (ci) {
                        case 0 -> makeUncorrelatedRandom(9, seed9);
                        case 1 -> makeRandomEuclidean(9, seed9);
                        case 2 -> makeCBoss(9, seed9);
                        default -> makeNearlySymmetricAdversary(9, seed9);
                    };
                    long[][] w10 = switch (ci) {
                        case 0 -> makeUncorrelatedRandom(10, seed10);
                        case 1 -> makeRandomEuclidean(10, seed10);
                        case 2 -> makeCBoss(10, seed10);
                        default -> makeNearlySymmetricAdversary(10, seed10);
                    };
                    BitSet r9 = buildCompatibleFamily(w9, loads9, true);
                    BitSet l9 = buildCompatibleFamily(w9, loads9, false);
                    sumR9 += r9.cardinality();
                    r9.and(l9);
                    sumBi9 += r9.cardinality();

                    BitSet r10 = buildCompatibleFamily(w10, loads10, true);
                    BitSet l10 = buildCompatibleFamily(w10, loads10, false);
                    sumR10 += r10.cardinality();
                    r10.and(l10);
                    sumBi10 += r10.cardinality();
                }
                double margR = Math.sqrt(sumR10 / sumR9);
                double margBi = Math.sqrt(sumBi10 / sumBi9);
                System.out.printf("  %-26s | One-Sided |C_R| marginal = %.4f^n | Bilateral |C_R cap C_L| marginal = %.4f^n%n",
                        names[ci], margR, margBi);
            }

            System.out.printf("%nTotal Phase II Lab 1 Runtime: %.2f seconds.%n", (System.nanoTime() - globalStart) / 1e9);

        } catch (Exception e) {
            System.err.println("Phase II Lab 1 error: " + e.getMessage());
            e.printStackTrace();
        }
    }
}
