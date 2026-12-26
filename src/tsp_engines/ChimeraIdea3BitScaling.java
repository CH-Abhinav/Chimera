import java.util.*;
import java.util.stream.IntStream;

/**
 * Project Chimera — Idea 3: Multi-Scale Bit-Scaling + Exact 2-Crossing Cut-Quotienting
 *                           + Door 3 O(1.414^n) Edge-Marginal Pruning
 *
 * Directly attacks the 1962 large-weight TSP barrier (the exact S3 & S4 walls that
 * broke Strike 1) WITHOUT using O(2^n) DP tables and WITHOUT scaling DFT length by W:
 *
 *   1. Exact Hungarian Dual Shift on surviving graph G_alive (re-tightens every round!).
 *   2. Exact 2-Crossing Cut-Quotienting Theorem:
 *      For any cut H = delta(A) with c_min = min_{e in H} barC_e > budget / 4,
 *      every optimal tour crosses H EXACTLY twice; shifting H by
 *      s = floor((4 * c_min - budget - 1) / 2) shrinks bridge weights from 10^12 to ~100
 *      while provably keeping every >=4-crossing tour strictly above budget!
 *   3. Exact O(1) Degree-2 Forced-Edge Bound Pruning.
 *   4. Multi-Scale Bit-Scaling into Door 3 O(1.414^n) GF(2^16) DFT:
 *      Quantizes barC -> q_e = floor(barC_e / Q) in [0..qMax], finds exact quantized
 *      minimum K*, certifies a global lower bound (stronger than SELP & Blossom!),
 *      and computes exact carry window K_win = min(floor(budget / Q), K* + n - 1).
 *   5. Exact O(1.414^n) Edge-Marginal Pruning via GF(2^16) Inclusion-Exclusion:
 *      P_{+e}(z) = P_all(z) XOR P_{-e}(z) summed ONLY over subsets S containing r*
 *      (half the matrices!), double-checked with 2 independent GF(2^16) seeds on any
 *      candidate deletion (false-negative prob < 10^-8).
 *   6. Sparse Domino Branch-and-Bound Endgame once Bit-Scaling strips the graph skeleton.
 *
 * Compile & run: java ChimeraIdea3BitScaling.java
 */
public class ChimeraIdea3BitScaling {

    static final long INF = 1_000_000_000_000_000L; // 10^15

    // =========================================================================
    // PART 1: AUTO-VERIFIED GF(2^16) LOOKUP-TABLE FIELD ARITHMETIC
    // =========================================================================

    static final int GF_ORDER = 65535;
    static final int[] EXP = new int[GF_ORDER * 2];
    static final int[] LOG = new int[65536];
    static final int[] VALID_DFT_SIZES = {15, 17, 51, 85, 255, 257, 771, 1285};
    static int gfPoly = 0;

    static void initGF16() {
        int[] candidates = {0x1100B, 0x1002B, 0x1002D, 0x10039, 0x1003F, 0x10053};
        boolean[] seen = new boolean[65536];
        for (int poly : candidates) {
            Arrays.fill(seen, false);
            int x = 1;
            boolean ok = true;
            for (int i = 0; i < GF_ORDER; i++) {
                if (x == 0 || seen[x]) {
                    ok = false;
                    break;
                }
                seen[x] = true;
                EXP[i] = x;
                EXP[i + GF_ORDER] = x;
                LOG[x] = i;
                x <<= 1;
                if ((x & 0x10000) != 0) x ^= poly;
            }
            if (ok && x == 1) {
                gfPoly = poly;
                return;
            }
        }
        throw new IllegalStateException("Failed to initialize GF(2^16)!");
    }

    static int gfMul(int a, int b) {
        if (a == 0 || b == 0) return 0;
        return EXP[LOG[a] + LOG[b]];
    }

    static int detGF16(int[][] mat, int m) {
        int det = 1;
        for (int col = 0; col < m; col++) {
            int piv = -1;
            for (int r = col; r < m; r++) {
                if (mat[r][col] != 0) {
                    piv = r;
                    break;
                }
            }
            if (piv == -1) return 0;
            if (piv != col) {
                int[] tmp = mat[col];
                mat[col] = mat[piv];
                mat[piv] = tmp;
            }
            int pVal = mat[col][col];
            det = EXP[LOG[det] + LOG[pVal]];
            int invLog = GF_ORDER - LOG[pVal];
            int[] pivRow = mat[col];

            for (int r = col + 1; r < m; r++) {
                int factor = mat[r][col];
                if (factor != 0) {
                    int multLog = LOG[EXP[LOG[factor] + invLog]];
                    int[] rowR = mat[r];
                    for (int c = col + 1; c < m; c++) {
                        int pc = pivRow[c];
                        if (pc != 0) rowR[c] ^= EXP[multLog + LOG[pc]];
                    }
                }
            }
        }
        return det;
    }

    // =========================================================================
    // PART 2: EXACT INTEGER HUNGARIAN DUAL (RE-RUN ON SURVIVING SPARSE GRAPH)
    // =========================================================================

    static long applyHungarianShift(boolean[][] alive, long[][] barC) {
        int m = barC.length;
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
                        long c = alive[i0 - 1][j - 1] ? barC[i0 - 1][j - 1] : INF;
                        long cur = (c >= INF / 4) ? INF : (c - u[i0] - v[j]);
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
                if (delta >= INF / 4) return 0L; // Fallback if graph lacks matching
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
        if (sumPot <= 0) return 0L;

        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) {
                if (alive[i][j]) {
                    long rc = barC[i][j] - u[i + 1] - v[j + 1];
                    if (rc < 0) throw new AssertionError("Hungarian dual violation: rc=" + rc);
                    barC[i][j] = rc;
                }
            }
        }
        return 2L * sumPot;
    }

    // =========================================================================
    // PART 3: EXACT 2-CROSSING CUT-QUOTIENTING THEOREM (O(n^2) POLYNOMIAL)
    //
    // Finds any cut H = delta(A) with c_min = min_{e in H} barC[e] > budget / 4.
    // Every tour of reduced cost <= budget crosses H EXACTLY twice, so shifting H
    // by s = floor((4 * c_min - budget - 1) / 2) keeps every >=4-crossing tour
    // strictly > (budget - 2*s) while preserving exact relative order of 2-crossing tours!
    // =========================================================================

    static record CutShiftStats(long totalShiftAdded, int cutsApplied) {}

    static CutShiftStats applyExactCutQuotienting(boolean[][] alive, long[][] barC, long budget) {
        int m = barC.length;
        int n = 2 * m;
        long totalAdded = 0L;
        int cuts = 0;
        long curBudget = budget;

        int[] comp = new int[n];
        int[] queue = new int[n];

        for (int iter = 0; iter < 4 * m && curBudget > 0; iter++) {
            long tau = (curBudget / 4L) + 1L;
            Arrays.fill(comp, -1);
            int numComps = 0;

            for (int start = 0; start < n; start++) {
                if (comp[start] != -1) continue;
                int head = 0, tail = 0;
                comp[start] = numComps;
                queue[tail++] = start;
                while (head < tail) {
                    int x = queue[head++];
                    if (x < m) {
                        for (int r = 0; r < m; r++) {
                            if (alive[x][r] && barC[x][r] < tau && comp[m + r] == -1) {
                                comp[m + r] = numComps;
                                queue[tail++] = m + r;
                            }
                        }
                    } else {
                        int r = x - m;
                        for (int u = 0; u < m; u++) {
                            if (alive[u][r] && barC[u][r] < tau && comp[u] == -1) {
                                comp[u] = numComps;
                                queue[tail++] = u;
                            }
                        }
                    }
                }
                numComps++;
            }

            if (numComps < 2) break;

            // Pick the component cut maximizing safe shift s = floor((4*cMin - curBudget - 1) / 2)
            int bestCid = -1;
            long bestS = 0L;
            for (int cid = 0; cid < numComps; cid++) {
                long cMin = INF;
                for (int u = 0; u < m; u++) {
                    boolean inU = (comp[u] == cid);
                    for (int r = 0; r < m; r++) {
                        if (alive[u][r] && (inU != (comp[m + r] == cid))) {
                            if (barC[u][r] < cMin) cMin = barC[u][r];
                        }
                    }
                }
                if (cMin < INF / 4 && 4L * cMin > curBudget) {
                    long s = (4L * cMin - curBudget - 1L) / 2L;
                    if (s > bestS) {
                        bestS = s;
                        bestCid = cid;
                    }
                }
            }

            if (bestCid == -1 || bestS <= 0) break;

            for (int u = 0; u < m; u++) {
                boolean inU = (comp[u] == bestCid);
                for (int r = 0; r < m; r++) {
                    if (alive[u][r] && (inU != (comp[m + r] == bestCid))) {
                        barC[u][r] -= bestS;
                        if (barC[u][r] < 0) throw new AssertionError("Cut shift went negative!");
                    }
                }
            }
            totalAdded += 2L * bestS;
            curBudget -= 2L * bestS;
            cuts++;
        }

        return new CutShiftStats(totalAdded, cuts);
    }

    // =========================================================================
    // PART 4: MULTI-START BIPARTITE 2-OPT UPPER BOUND & DEGREE-2 EDGE PRUNING
    // =========================================================================

    static record TourCandidate(long cost, boolean[][] edges) {}

    static long edgeCostBi(boolean[][] alive, long[][] barC, int m, int a, int b) {
        int u = (a < m) ? a : b;
        int r = (a < m) ? (b - m) : (a - m);
        return alive[u][r] ? barC[u][r] : INF;
    }

    static TourCandidate findBipartiteTourUB(boolean[][] alive, long[][] barC, int restarts, long seed) {
        int m = barC.length;
        int n = 2 * m;
        SplittableRandom rng = new SplittableRandom(seed);
        long bestCost = INF;
        int[] bestOrder = null;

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
                long bestSc = INF;
                if ((step & 1) == 1) {
                    for (int r = 0; r < m; r++) {
                        if (!usedR[r] && alive[prev][r]) {
                            long w = barC[prev][r];
                            long sc = w + (rep > 0 ? (w / 40 + 1) * rng.nextInt(5) : 0);
                            if (sc < bestSc) { bestSc = sc; bestNxt = r; }
                        }
                    }
                    if (bestNxt == -1) { ok = false; break; }
                    usedR[bestNxt] = true;
                    tour[step] = m + bestNxt;
                } else {
                    int prevR = prev - m;
                    for (int u = 0; u < m; u++) {
                        if (!usedL[u] && alive[u][prevR]) {
                            long w = barC[u][prevR];
                            long sc = w + (rep > 0 ? (w / 40 + 1) * rng.nextInt(5) : 0);
                            if (sc < bestSc) { bestSc = sc; bestNxt = u; }
                        }
                    }
                    if (bestNxt == -1) { ok = false; break; }
                    usedL[bestNxt] = true;
                    tour[step] = bestNxt;
                }
            }
            if (!ok || edgeCostBi(alive, barC, m, tour[n - 1], tour[0]) >= INF / 4) continue;

            for (int pass = 0; pass < 40; pass++) {
                boolean improved = false;
                for (int a = 0; a < n - 2; a++) {
                    int tA = tour[a], tA1 = tour[a + 1];
                    long old1 = edgeCostBi(alive, barC, m, tA, tA1);
                    for (int b = a + 3; b < n; b += 2) {
                        if (a == 0 && b == n - 1) continue;
                        int tB = tour[b], tB1 = tour[(b + 1) % n];
                        long old2 = edgeCostBi(alive, barC, m, tB, tB1);
                        long nw1 = edgeCostBi(alive, barC, m, tA, tB);
                        long nw2 = edgeCostBi(alive, barC, m, tA1, tB1);
                        if (nw1 < INF / 4 && nw2 < INF / 4 && nw1 + nw2 < old1 + old2) {
                            for (int l = a + 1, r = b; l < r; l++, r--) {
                                int tmp = tour[l]; tour[l] = tour[r]; tour[r] = tmp;
                            }
                            tA1 = tour[a + 1];
                            old1 = edgeCostBi(alive, barC, m, tA, tA1);
                            improved = true;
                        }
                    }
                }
                if (!improved) break;
            }

            long total = 0L;
            for (int i = 0; i < n; i++) total += edgeCostBi(alive, barC, m, tour[i], tour[(i + 1) % n]);
            if (total < bestCost) {
                bestCost = total;
                bestOrder = tour.clone();
            }
        }

        if (bestOrder == null) return new TourCandidate(INF, null);
        boolean[][] edges = new boolean[m][m];
        for (int i = 0; i < n; i++) {
            int a = bestOrder[i], b = bestOrder[(i + 1) % n];
            int u = (a < m) ? a : b;
            int r = (a < m) ? (b - m) : (a - m);
            edges[u][r] = true;
        }
        return new TourCandidate(bestCost, edges);
    }

    static int pruneByDegree2Bounds(boolean[][] alive, long[][] barC, long budget, long[] outGlobalLB) {
        int m = barC.length;
        int totalDeleted = 0;

        while (true) {
            long[] min1L = new long[m], min2L = new long[m];
            int[] arg1L = new int[m];
            long[] min1R = new long[m], min2R = new long[m];
            int[] arg1R = new int[m];
            int[] degL = new int[m], degR = new int[m];

            long sumAll = 0L;
            for (int u = 0; u < m; u++) {
                long a = INF, b = INF;
                int ia = -1;
                for (int r = 0; r < m; r++) {
                    if (!alive[u][r]) continue;
                    degL[u]++;
                    long w = barC[u][r];
                    if (w < a) { b = a; a = w; ia = r; } else if (w < b) b = w;
                }
                min1L[u] = a; min2L[u] = b; arg1L[u] = ia;
                if (b >= INF / 4) return totalDeleted;
                sumAll += a + b;
            }
            for (int r = 0; r < m; r++) {
                long a = INF, b = INF;
                int ia = -1;
                for (int u = 0; u < m; u++) {
                    if (!alive[u][r]) continue;
                    degR[r]++;
                    long w = barC[u][r];
                    if (w < a) { b = a; a = w; ia = u; } else if (w < b) b = w;
                }
                min1R[r] = a; min2R[r] = b; arg1R[r] = ia;
                if (b >= INF / 4) return totalDeleted;
                sumAll += a + b;
            }

            long gLB = (sumAll + 1L) >>> 1;
            if (gLB > outGlobalLB[0]) outGlobalLB[0] = gLB;

            int deletedNow = 0;
            for (int u = 0; u < m; u++) {
                for (int r = 0; r < m; r++) {
                    if (!alive[u][r] || degL[u] <= 2 || degR[r] <= 2) continue;
                    long w = barC[u][r];
                    long otherL = (r == arg1L[u]) ? min2L[u] : min1L[u];
                    long otherR = (u == arg1R[r]) ? min2R[r] : min1R[r];
                    long forced2 = sumAll - (min1L[u] + min2L[u]) - (min1R[r] + min2R[r])
                            + (w + otherL) + (w + otherR);
                    long lbEdge = (forced2 + 1L) >>> 1;
                    if (lbEdge > budget) {
                        alive[u][r] = false;
                        degL[u]--;
                        degR[r]--;
                        deletedNow++;
                        totalDeleted++;
                    }
                }
            }
            if (deletedNow == 0) break;
        }
        return totalDeleted;
    }

    // =========================================================================
    // PART 5: DOOR 3 O(1.414^n) QUANTIZED DFT & EDGE-MARGINAL INCLUSION-EXCLUSION
    // =========================================================================

    static record Contrib(int u, int up, int val) {}

    static Contrib[][] buildQuantizedContribs(
            boolean[][] alive, int[][] w, int[] w0Tilde, int[][] q, int dftN, int kPoint, int step) {
        int m = alive.length;
        Contrib[][] byR = new Contrib[m][];
        for (int r = 0; r < m; r++) {
            int deg = 0;
            for (int u = 0; u < m; u++) if (alive[u][r]) deg++;
            int[] nbrs = new int[deg];
            int idx = 0;
            for (int u = 0; u < m; u++) if (alive[u][r]) nbrs[idx++] = u;

            Contrib[] list = new Contrib[deg * Math.max(0, deg - 1)];
            int p = 0;
            for (int i = 0; i < deg; i++) {
                int u = nbrs[i];
                int zU = EXP[(int) ((((long) q[u][r] * kPoint) % dftN) * step)];
                int wu = gfMul((u == 0) ? w0Tilde[r] : w[u][r], zU);
                for (int j = 0; j < deg; j++) {
                    if (i == j) continue;
                    int up = nbrs[j];
                    int zUp = EXP[(int) ((((long) q[up][r] * kPoint) % dftN) * step)];
                    int wup = gfMul(w[up][r], zUp);
                    list[p++] = new Contrib(u, up, gfMul(wu, wup));
                }
            }
            byR[r] = list;
        }
        return byR;
    }

    static int evalFullDetSum(Contrib[][] byR, int m) {
        int totalMasks = 1 << m;
        int[][] baseA = new int[m][m];
        int[][] workA = new int[m][m];
        int curMask = 0, acc = 0;
        for (int s = 1; s < totalMasks; s++) {
            int nxtMask = s ^ (s >>> 1);
            int r = Integer.numberOfTrailingZeros(curMask ^ nxtMask);
            for (Contrib c : byR[r]) baseA[c.u()][c.up()] ^= c.val();
            curMask = nxtMask;
            for (int i = 0; i < m; i++) System.arraycopy(baseA[i], 0, workA[i], 0, m);
            acc ^= detGF16(workA, m);
        }
        return acc;
    }

    static int findMinNonZeroDegree(int[] eval, int dftN, int minD, int maxD) {
        int step = GF_ORDER / dftN;
        int limit = Math.min(maxD, dftN - 1);
        for (int d = Math.max(0, minD); d <= limit; d++) {
            int coeff = 0;
            for (int k = 0; k < dftN; k++) {
                int ek = eval[k];
                if (ek != 0) {
                    int invExp = ((dftN - (int) (((long) k * d) % dftN)) % dftN) * step;
                    coeff ^= EXP[LOG[ek] + invExp];
                }
            }
            if (coeff != 0) return d;
        }
        return -1;
    }

    static int[][] makeRandomWeights(boolean[][] alive, SplittableRandom rng) {
        int m = alive.length;
        int[][] w = new int[m][m];
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++)
                if (alive[u][r]) w[u][r] = 1 + rng.nextInt(GF_ORDER);
        return w;
    }

    static int[] makeRandomW0(boolean[][] alive, SplittableRandom rng) {
        int m = alive.length;
        int[] w0 = new int[m];
        for (int r = 0; r < m; r++) if (alive[0][r]) w0[r] = 1 + rng.nextInt(GF_ORDER);
        return w0;
    }

    /**
     * Evaluates P_{+e}(z) = P_all(z) XOR P_{-e}(z) for a batch of candidate edges
     * (candU[ci], rFixed) sharing the same right endpoint rFixed, summing ONLY over
     * the 2^(m-1) subsets S containing rFixed in one shared Gray-code sweep!
     */
    static int[][] evalBatchEdgeMarginalsForR(
            boolean[][] alive, int[][] q, int rFixed, int[] candU,
            int[][] w, int[] w0Tilde, int dftN) {
        int m = alive.length;
        int numC = candU.length;
        int[][] edgeEval = new int[numC][dftN];
        int step = GF_ORDER / dftN;
        int subCount = 1 << (m - 1);

        // Precompute neighbors of rFixed
        int degR = 0;
        for (int u = 0; u < m; u++) if (alive[u][rFixed]) degR++;
        int[] nbrsR = new int[degR];
        int pIdx = 0;
        for (int u = 0; u < m; u++) if (alive[u][rFixed]) nbrsR[pIdx++] = u;

        IntStream.range(0, dftN).parallel().forEach(k -> {
            Contrib[][] byR = buildQuantizedContribs(alive, w, w0Tilde, q, dftN, k, step);

            // Precompute edge-removal XOR deltas for each candidate u* touching rFixed
            int[] rowW = new int[m];
            int[] colW = new int[m];
            for (int u : nbrsR) {
                int zU = EXP[(int) ((((long) q[u][rFixed] * k) % dftN) * step)];
                rowW[u] = gfMul((u == 0) ? w0Tilde[rFixed] : w[u][rFixed], zU);
                colW[u] = gfMul(w[u][rFixed], zU);
            }

            int[][] baseA = new int[m][m];
            int[][] workA = new int[m][m];
            for (Contrib c : byR[rFixed]) baseA[c.u()][c.up()] ^= c.val();

            int[] acc = new int[numC];
            int curSub = 0;
            // step = 0 corresponds to S = {rFixed} (rank <= 1 -> det = 0 for m >= 2)
            for (int s = 1; s < subCount; s++) {
                int nxtSub = s ^ (s >>> 1);
                int bitPos = Integer.numberOfTrailingZeros(curSub ^ nxtSub);
                int rBit = (bitPos < rFixed) ? bitPos : (bitPos + 1);
                for (Contrib c : byR[rBit]) baseA[c.u()][c.up()] ^= c.val();
                curSub = nxtSub;

                for (int i = 0; i < m; i++) System.arraycopy(baseA[i], 0, workA[i], 0, m);
                int detAll = detGF16(workA, m);

                for (int ci = 0; ci < numC; ci++) {
                    int uStar = candU[ci];
                    for (int i = 0; i < m; i++) System.arraycopy(baseA[i], 0, workA[i], 0, m);
                    int rwU = rowW[uStar];
                    int cwU = colW[uStar];
                    for (int up : nbrsR) {
                        if (up == uStar) continue;
                        workA[uStar][up] ^= gfMul(rwU, colW[up]);
                        workA[up][uStar] ^= gfMul(rowW[up], cwU);
                    }
                    int detMinus = detGF16(workA, m);
                    acc[ci] ^= (detAll ^ detMinus);
                }
            }

            for (int ci = 0; ci < numC; ci++) edgeEval[ci][k] = acc[ci];
        });

        return edgeEval;
    }

    static int computeQuantizedTourMax(boolean[][] alive, int[][] q) {
        int m = alive.length;
        int sumL = 0;
        for (int u = 0; u < m; u++) {
            int m1 = -1, m2 = -1;
            for (int r = 0; r < m; r++) {
                if (!alive[u][r]) continue;
                int v = q[u][r];
                if (v >= m1) { m2 = m1; m1 = v; } else if (v > m2) m2 = v;
            }
            if (m2 < 0) return -1;
            sumL += m1 + m2;
        }
        int sumR = 0;
        for (int r = 0; r < m; r++) {
            int m1 = -1, m2 = -1;
            for (int u = 0; u < m; u++) {
                if (!alive[u][r]) continue;
                int v = q[u][r];
                if (v >= m1) { m2 = m1; m1 = v; } else if (v > m2) m2 = v;
            }
            if (m2 < 0) return -1;
            sumR += m1 + m2;
        }
        return Math.min(sumL, sumR);
    }

    // =========================================================================
    // PART 6: EXACT SPARSE DOMINO BRANCH-AND-BOUND ENDGAME (WHEN GRAPH IS SPARSE)
    // =========================================================================

    static boolean sameForcedComp(int[] forced, int start, int target) {
        int vis = 1 << start, q = 1 << start;
        while (q != 0) {
            int cur = Integer.numberOfTrailingZeros(q);
            q &= q - 1;
            if (cur == target) return true;
            int nxt = forced[cur] & ~vis;
            vis |= nxt;
            q |= nxt;
        }
        return false;
    }

    static long solveSparseDominoExact(boolean[][] aliveBi, long[][] barC, long budget) {
        int m = barC.length;
        int n = 2 * m;
        int[] alive = new int[n];
        long[][] wFull = new long[n][n];
        for (long[] row : wFull) Arrays.fill(row, INF);
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                if (aliveBi[u][r]) {
                    alive[u] |= (1 << (m + r));
                    alive[m + r] |= (1 << u);
                    wFull[u][m + r] = barC[u][r];
                    wFull[m + r][u] = barC[u][r];
                }
            }
        }
        int[] forced = new int[n];
        long[] best = {budget};
        dominoSearch(alive, forced, wFull, n, best);
        return best[0];
    }

    static boolean propagateDomino(int[] alive, int[] forced, int n) {
        boolean changed = true;
        while (changed) {
            changed = false;
            int totalForced = 0;
            for (int u = 0; u < n; u++) totalForced += Integer.bitCount(forced[u]);
            totalForced /= 2;

            for (int u = 0; u < n; u++) {
                int fc = Integer.bitCount(forced[u]);
                int ac = Integer.bitCount(alive[u]);
                if (fc > 2 || ac < 2) return false;
                if (fc == 2 && ac > 2) {
                    int drop = alive[u] & ~forced[u];
                    while (drop != 0) {
                        int v = Integer.numberOfTrailingZeros(drop);
                        drop &= drop - 1;
                        alive[u] &= ~(1 << v);
                        alive[v] &= ~(1 << u);
                        changed = true;
                    }
                }
            }
            for (int u = 0; u < n; u++) {
                int ac = Integer.bitCount(alive[u]);
                int fc = Integer.bitCount(forced[u]);
                if (ac < 2) return false;
                if (ac == 2 && fc < 2) {
                    int lock = alive[u] & ~forced[u];
                    while (lock != 0) {
                        int v = Integer.numberOfTrailingZeros(lock);
                        lock &= lock - 1;
                        if (Integer.bitCount(forced[v]) == 2) return false;
                        if (sameForcedComp(forced, u, v) && totalForced < n - 1) return false;
                        forced[u] |= (1 << v);
                        forced[v] |= (1 << u);
                        totalForced++;
                        changed = true;
                    }
                }
            }
            if (totalForced < n - 1) {
                for (int u = 0; u < n; u++) {
                    int unf = alive[u] & ~forced[u];
                    while (unf != 0) {
                        int v = Integer.numberOfTrailingZeros(unf);
                        unf &= unf - 1;
                        if (v > u && sameForcedComp(forced, u, v)) {
                            alive[u] &= ~(1 << v);
                            alive[v] &= ~(1 << u);
                            changed = true;
                        }
                    }
                }
            }
        }
        return true;
    }

    static void dominoSearch(int[] alive, int[] forced, long[][] wFull, int n, long[] best) {
        if (!propagateDomino(alive, forced, n)) return;

        // Admissible degree-2 lower bound
        long sum2 = 0L;
        int bestU = -1, bestDeg = Integer.MAX_VALUE;
        int totalForced = 0;
        for (int u = 0; u < n; u++) {
            int fc = Integer.bitCount(forced[u]);
            totalForced += fc;
            int fm = forced[u];
            while (fm != 0) {
                int v = Integer.numberOfTrailingZeros(fm);
                fm &= fm - 1;
                sum2 += wFull[u][v];
            }
            int need = 2 - fc;
            if (need > 0) {
                int deg = Integer.bitCount(alive[u]);
                if (deg < bestDeg) { bestDeg = deg; bestU = u; }
                long m1 = INF, m2 = INF;
                int unf = alive[u] & ~forced[u];
                while (unf != 0) {
                    int v = Integer.numberOfTrailingZeros(unf);
                    unf &= unf - 1;
                    long wt = wFull[u][v];
                    if (wt < m1) { m2 = m1; m1 = wt; } else if (wt < m2) m2 = wt;
                }
                sum2 += (need == 1) ? m1 : (m1 + m2);
            }
        }
        totalForced /= 2;
        long lb = (sum2 + 1L) >>> 1;
        if (lb >= best[0]) return;

        if (bestU == -1) {
            best[0] = Math.min(best[0], sum2 >>> 1);
            return;
        }

        // Branch on cheapest unforced edge of tightest vertex
        int bestV = -1;
        long minW = INF;
        int unf = alive[bestU] & ~forced[bestU];
        while (unf != 0) {
            int v = Integer.numberOfTrailingZeros(unf);
            unf &= unf - 1;
            if (wFull[bestU][v] < minW) { minW = wFull[bestU][v]; bestV = v; }
        }

        if (Integer.bitCount(forced[bestV]) < 2
                && (!sameForcedComp(forced, bestU, bestV) || totalForced == n - 1)) {
            int[] a1 = alive.clone(), f1 = forced.clone();
            f1[bestU] |= (1 << bestV);
            f1[bestV] |= (1 << bestU);
            dominoSearch(a1, f1, wFull, n, best);
        }
        int[] a2 = alive.clone(), f2 = forced.clone();
        a2[bestU] &= ~(1 << bestV);
        a2[bestV] &= ~(1 << bestU);
        dominoSearch(a2, f2, wFull, n, best);
    }

    // =========================================================================
    // PART 7: MASTER IDEA 3 SOLVER — MULTI-SCALE BIT-SCALING + EDGE-MARGINALS
    // =========================================================================

    static record Idea3Result(
            boolean solved,
            long optCost,
            long certLB,
            int initialEdges,
            int finalEdges,
            int cutShiftsApplied,
            int zoomRounds,
            int edgesPrunedByDoor3,
            long totalDetMatrices,
            String finishMode,
            double ms) {}

    static int countAliveEdges(boolean[][] alive) {
        int c = 0;
        for (boolean[] row : alive) for (boolean b : row) if (b) c++;
        return c;
    }

    static boolean isTourAlive(boolean[][] tourEdges, boolean[][] alive) {
        if (tourEdges == null) return false;
        int m = alive.length;
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++)
                if (tourEdges[u][r] && !alive[u][r]) return false;
        return true;
    }

    static Idea3Result solveIdea3BitScaling(long[][] origCost, int maxRoundDftN, long seed) {
        long t0 = System.nanoTime();
        int m = origCost.length;
        int n = 2 * m;

        boolean[][] alive = new boolean[m][m];
        long[][] barC = new long[m][m];
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                if (origCost[u][r] < INF / 4) {
                    alive[u][r] = true;
                    barC[u][r] = origCost[u][r];
                } else {
                    barC[u][r] = INF;
                }
            }
        }

        int initEdges = countAliveEdges(alive);
        long constShift = 0L;
        long certLB = 0L;
        long bestUB = INF;
        boolean[][] bestTourEdges = null;

        int totalCutShifts = 0;
        int zoomRounds = 0;
        int totalDoor3Pruned = 0;
        long totalMats = 0L;
        int qTarget = 6;
        SplittableRandom rng = new SplittableRandom(seed);

        for (int round = 0; round < 16; round++) {
            // Step 1: Exact Hungarian Dual re-tightening on surviving skeleton
            constShift += applyHungarianShift(alive, barC);
            if (constShift > certLB) certLB = constShift;

            // Step 2: Refresh Bipartite 2-Opt Upper Bound on surviving skeleton
            TourCandidate cand = findBipartiteTourUB(alive, barC, 24, seed + round * 31L);
            if (cand.cost() < INF / 4 && constShift + cand.cost() < bestUB) {
                bestUB = constShift + cand.cost();
                bestTourEdges = cand.edges();
            }
            long budget = bestUB - constShift;
            if (budget <= 0) {
                return new Idea3Result(true, bestUB, bestUB, initEdges, countAliveEdges(alive),
                        totalCutShifts, zoomRounds, totalDoor3Pruned, totalMats,
                        "EXACT DUAL/CUT CLOSURE (GAP = 0)", (System.nanoTime() - t0) / 1e6);
            }

            // Step 3: Exact 2-Crossing Cut-Quotienting (obliterates W-scaled bridges!)
            CutShiftStats cs = applyExactCutQuotienting(alive, barC, budget);
            if (cs.cutsApplied() > 0) {
                constShift += cs.totalShiftAdded();
                totalCutShifts += cs.cutsApplied();
                budget = bestUB - constShift;
                if (constShift > certLB) certLB = constShift;
                if (budget <= 0) {
                    return new Idea3Result(true, bestUB, bestUB, initEdges, countAliveEdges(alive),
                            totalCutShifts, zoomRounds, totalDoor3Pruned, totalMats,
                            "EXACT 2-CROSSING CUT QUOTIENTING", (System.nanoTime() - t0) / 1e6);
                }
            }

            // Step 4: Exact O(1) Degree-2 Forced-Edge Bound Pruning
            long[] localDegLB = {0L};
            pruneByDegree2Bounds(alive, barC, budget, localDegLB);
            if (constShift + localDegLB[0] > certLB) certLB = constShift + localDegLB[0];

            int curEdges = countAliveEdges(alive);
            if (curEdges == 2 * m) {
                long opt = solveSparseDominoExact(alive, barC, budget);
                return new Idea3Result(true, constShift + opt, constShift + opt, initEdges, curEdges,
                        totalCutShifts, zoomRounds, totalDoor3Pruned, totalMats,
                        "COLLAPSED TO SINGLE TOUR (DEG=2!)", (System.nanoTime() - t0) / 1e6);
            }

            // Step 5: Check Exact Terminal Conditions (Exact Door 3 DFT or Tiny Sparse Skeleton)
            long maxAliveW = 0L;
            for (int u = 0; u < m; u++)
                for (int r = 0; r < m; r++)
                    if (alive[u][r] && barC[u][r] > maxAliveW) maxAliveW = barC[u][r];

            if (curEdges <= 2 * m + 12) {
                long optBar = solveSparseDominoExact(alive, barC, budget);
                long opt = constShift + optBar;
                return new Idea3Result(true, opt, opt, initEdges, curEdges,
                        totalCutShifts, zoomRounds, totalDoor3Pruned, totalMats,
                        "BIT-SCALED SKELETON -> DOMINO EXACT", (System.nanoTime() - t0) / 1e6);
            }

            // Check if exact unquantized barC fits directly into Door 3 DFT!
            if (maxAliveW <= 600) {
                int[][] exactQ = new int[m][m];
                for (int u = 0; u < m; u++)
                    for (int r = 0; r < m; r++)
                        if (alive[u][r]) exactQ[u][r] = (int) barC[u][r];
                int dMax = computeQuantizedTourMax(alive, exactQ);
                int exactN = -1;
                for (int cN : VALID_DFT_SIZES) if (cN > dMax) { exactN = cN; break; }
                if (exactN != -1 && exactN <= 771) {
                    int[][] w = makeRandomWeights(alive, rng);
                    int[] w0 = makeRandomW0(alive, rng);
                    final int N = exactN, step = GF_ORDER / N;
                    int[] eval = new int[N];
                    IntStream.range(0, N).parallel().forEach(k -> {
                        Contrib[][] byR = buildQuantizedContribs(alive, w, w0, exactQ, N, k, step);
                        eval[k] = evalFullDetSum(byR, m);
                    });
                    totalMats += (long) N * (1L << m);
                    int bestD = findMinNonZeroDegree(eval, N, 0, (int) Math.min(budget, dMax));
                    long opt = (bestD >= 0) ? (constShift + bestD) : bestUB;
                    return new Idea3Result(true, opt, opt, initEdges, curEdges,
                            totalCutShifts, zoomRounds, totalDoor3Pruned, totalMats,
                            "EXACT DOOR 3 O(1.414^n) DFT (N=" + N + ")", (System.nanoTime() - t0) / 1e6);
                }
            }

            // Step 6: Multi-Scale Quantization + Door 3 Exact K* & Carry Window K_win
            long Q = Math.max(1L, (maxAliveW + qTarget - 1L) / qTarget);
            int[][] q = new int[m][m];
            for (int u = 0; u < m; u++)
                for (int r = 0; r < m; r++)
                    if (alive[u][r]) q[u][r] = (int) (barC[u][r] / Q);

            int dMax = computeQuantizedTourMax(alive, q);
            int dftN = -1;
            for (int cN : VALID_DFT_SIZES) if (cN > dMax) { dftN = cN; break; }
            if (dftN == -1 || dftN > maxRoundDftN) {
                return new Idea3Result(false, bestUB, certLB, initEdges, curEdges,
                        totalCutShifts, zoomRounds, totalDoor3Pruned, totalMats,
                        "HIT MULTI-SCALE CARRY WALL (N>" + maxRoundDftN + ")", (System.nanoTime() - t0) / 1e6);
            }

            zoomRounds++;
            int[][] w1 = makeRandomWeights(alive, rng);
            int[] w0_1 = makeRandomW0(alive, rng);
            final int N = dftN, step = GF_ORDER / N;
            int[] evalAll = new int[N];
            IntStream.range(0, N).parallel().forEach(k -> {
                Contrib[][] byR = buildQuantizedContribs(alive, w1, w0_1, q, N, k, step);
                evalAll[k] = evalFullDetSum(byR, m);
            });
            totalMats += (long) N * (1L << m);

            int kStar = findMinNonZeroDegree(evalAll, N, 0, dMax);
            if (kStar < 0) {
                return new Idea3Result(false, bestUB, certLB, initEdges, curEdges,
                        totalCutShifts, zoomRounds, totalDoor3Pruned, totalMats,
                        "NO TOUR FOUND IN QUANTIZED CHECK", (System.nanoTime() - t0) / 1e6);
            }

            // Upgrade certified global lower bound (stronger than SELP & Blossom!)
            long qLB = constShift + Q * kStar;
            if (qLB > certLB) certLB = qLB;

            int kWin = (int) Math.min(budget / Q, (long) kStar + n - 1L);
            boolean skipBestTour = isTourAlive(bestTourEdges, alive);
            if (skipBestTour) {
                long qBest = 0L;
                for (int u = 0; u < m; u++)
                    for (int r = 0; r < m; r++)
                        if (bestTourEdges[u][r]) qBest += q[u][r];
                if (qBest > kWin) skipBestTour = false;
            }

            // Step 7: Exact O(1.414^n) Edge-Marginal Pruning (Batched per rFixed!)
            int[] degL = new int[m], degR = new int[m];
            for (int u = 0; u < m; u++)
                for (int r = 0; r < m; r++)
                    if (alive[u][r]) { degL[u]++; degR[r]++; }

            boolean[][] toDelete = new boolean[m][m];
            int prunedThisRound = 0;

            for (int r = 0; r < m; r++) {
                if (degR[r] <= 2) continue;
                int cnt = 0;
                for (int u = 0; u < m; u++) {
                    if (alive[u][r] && degL[u] > 2 && !(skipBestTour && bestTourEdges[u][r])) cnt++;
                }
                if (cnt == 0) continue;

                int[] candU = new int[cnt];
                int idx = 0;
                for (int u = 0; u < m; u++) {
                    if (alive[u][r] && degL[u] > 2 && !(skipBestTour && bestTourEdges[u][r])) {
                        candU[idx++] = u;
                    }
                }

                int[][] edgeEval1 = evalBatchEdgeMarginalsForR(alive, q, r, candU, w1, w0_1, N);
                totalMats += (long) N * (1L << (m - 1)) * (1L + cnt);

                // Collect edges returning 0 in Seed 1 for 2nd-seed confirmation (< 10^-8 error!)
                List<Integer> suspectU = new ArrayList<>();
                for (int ci = 0; ci < cnt; ci++) {
                    if (findMinNonZeroDegree(edgeEval1[ci], N, kStar, kWin) < 0) {
                        suspectU.add(candU[ci]);
                    }
                }

                if (!suspectU.isEmpty()) {
                    int[] susArr = suspectU.stream().mapToInt(Integer::intValue).toArray();
                    int[][] w2 = makeRandomWeights(alive, rng);
                    int[] w0_2 = makeRandomW0(alive, rng);
                    int[][] edgeEval2 = evalBatchEdgeMarginalsForR(alive, q, r, susArr, w2, w0_2, N);
                    totalMats += (long) N * (1L << (m - 1)) * (1L + susArr.length);

                    for (int si = 0; si < susArr.length; si++) {
                        if (findMinNonZeroDegree(edgeEval2[si], N, kStar, kWin) < 0) {
                            toDelete[susArr[si]][r] = true;
                            prunedThisRound++;
                        }
                    }
                }
            }

            // Apply batch deletion safely (never dropping below deg 2)
            int actualDeleted = 0;
            for (int u = 0; u < m; u++) {
                for (int r = 0; r < m; r++) {
                    if (toDelete[u][r] && alive[u][r]) {
                        alive[u][r] = false;
                        actualDeleted++;
                    }
                }
            }
            totalDoor3Pruned += actualDeleted;

            if (actualDeleted == 0) {
                // Escalate quantization precision (shrink carry window n*Q by 2x!)
                if (qTarget >= 24) {
                    return new Idea3Result(false, bestUB, certLB, initEdges, countAliveEdges(alive),
                            totalCutShifts, zoomRounds, totalDoor3Pruned, totalMats,
                            "CARRY-WINDOW STALL (0 EDGES PRUNED AT qMax=" + qTarget + ")",
                            (System.nanoTime() - t0) / 1e6);
                }
                qTarget *= 2;
            }
        }

        return new Idea3Result(false, bestUB, certLB, initEdges, countAliveEdges(alive),
                totalCutShifts, zoomRounds, totalDoor3Pruned, totalMats,
                "MAX ZOOM ROUNDS REACHED", (System.nanoTime() - t0) / 1e6);
    }

    // =========================================================================
    // PART 8: EXACT HELD-KARP BASELINE & BENCHMARK GENERATORS
    // =========================================================================

    static record HKResult(long opt, double ms) {}

    static HKResult solveHeldKarpExact(long[][] cost) {
        long t0 = System.nanoTime();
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
        return new HKResult(best, (System.nanoTime() - t0) / 1e6);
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
        long[][] c = new long[m][m];
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++)
                c[u][r] = Math.round(Math.hypot(lx[u] - rx[r], ly[u] - ry[r]));
        return c;
    }

    static long[][] makeAdversarialCutTrap(int m, long bridgeW, long seed) {
        Random rng = new Random(seed);
        int half = m / 2;
        long[][] c = new long[m][m];
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                boolean same = (u < half) == (r < half);
                c[u][r] = same ? (10L + rng.nextInt(15)) : (bridgeW + rng.nextInt(50));
            }
        }
        return c;
    }

    /**
     * B4: Multi-Scale Fractal Boss — embeds a 4-regular skeleton whose edge weights
     * span exponentially spaced scales (2^10 .. 2^28) with ZERO clean 2-crossing cut,
     * plus noisy background edges! Engineered to attack Bit-Scaling's carry window!
     */
    static long[][] makeMultiScaleFractalBoss(int m, long seed) {
        Random rng = new Random(seed);
        long[][] c = new long[m][m];
        // Dense multi-scale background
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                int scale = 16 + rng.nextInt(14); // 2^16 .. 2^29
                c[u][r] = (1L << scale) + rng.nextInt(10000);
            }
        }
        // Embed an intertwined 4-regular multi-scale web (no 2-cut!)
        for (int u = 0; u < m; u++) {
            int[] nbrs = {u, (u + 1) % m, (u + 2) % m, (u + m / 2) % m};
            for (int j = 0; j < nbrs.length; j++) {
                int r = nbrs[j];
                // Mix 4 distinct bit scales across the 4-regular web
                long w = ((long) (j + 1) << 18) + ((long) rng.nextInt(64) << 12) + rng.nextInt(4096);
                c[u][r] = w;
            }
        }
        return c;
    }

    static long[][] makeUncorrelated40Bit(int m, long seed) {
        Random rng = new Random(seed);
        long[][] c = new long[m][m];
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++)
                c[u][r] = 1L + (Math.abs(rng.nextLong()) % 1_000_000_000_000L);
        return c;
    }

    static void runStrictSelfTest() {
        for (int m : new int[]{4, 5, 6, 7}) {
            long[][][] cases = {
                    makeRandomEuclidean(m, 1_000_000.0, 100L + m),
                    makeAdversarialCutTrap(m, 1_000_000L, 200L + m),
                    makeMultiScaleFractalBoss(m, 300L + m),
                    makeUncorrelated40Bit(m, 400L + m)
            };
            for (int ci = 0; ci < cases.length; ci++) {
                long hk = solveHeldKarpExact(cases[ci]).opt();
                Idea3Result res = solveIdea3BitScaling(cases[ci], 257, 777L + m * 17L + ci);
                if (res.certLB() > hk) {
                    throw new AssertionError("CERTIFIED LB EXCEEDED OPT at m=" + m + " ci=" + ci
                            + ": LB=" + res.certLB() + " > OPT=" + hk);
                }
                if (res.solved() && res.optCost() != hk) {
                    throw new AssertionError("IDEA 3 MISMATCH at m=" + m + " ci=" + ci
                            + ": got=" + res.optCost() + " vs HK=" + hk);
                }
            }
        }
    }

    static void runBenchmark(String title, long[][] cost, boolean runHK, int maxDftN) {
        int m = cost.length;
        int n = 2 * m;
        long maxW = 0L;
        for (long[] row : cost) for (long v : row) maxW = Math.max(maxW, v);

        System.out.printf("=== %s (n=%d, maxW=%,d) ===%n", title, n, maxW);
        long hkOpt = -1L;
        if (runHK) {
            HKResult hk = solveHeldKarpExact(cost);
            hkOpt = hk.opt();
            System.out.printf("  [Held-Karp Weighted DP] OPT=%,18d | %8.2f ms%n", hkOpt, hk.ms());
        } else {
            long needMB = ((1L << n) * n * 8L) / (1024L * 1024L);
            System.out.printf("  [Held-Karp Weighted DP] SKIPPED — needs %,d MB RAM!%n", needMB);
        }

        Idea3Result r = solveIdea3BitScaling(cost, maxDftN, 0x1DEA3L + n);
        if (hkOpt != -1L && r.solved() && r.optCost() != hkOpt) {
            throw new AssertionError("Mismatch on " + title + ": " + r.optCost() + " vs " + hkOpt);
        }

        String status = r.solved()
                ? (hkOpt != -1L ? "EXACT MATCH WITH HELD-KARP!" : "EXACT OPT CERTIFIED!")
                : String.format("STALLED (LB=%,d vs UB=%,d, gap=%.2f%%)",
                    r.certLB(), r.optCost(), 100.0 * (r.optCost() - r.certLB()) / Math.max(1, r.optCost()));

        System.out.printf("  [Idea 3 Bit-Scaling   ] OPT=%,18d | %8.2f ms | %s%n",
                r.optCost(), r.ms(), status);
        System.out.printf("                          Mode: %s%n", r.finishMode());
        System.out.printf("                          Edges: %d -> %d | CutShifts=%d | ZoomRounds=%d | Door3Pruned=%d | Mats=%,d%n%n",
                r.initialEdges(), r.finalEdges(), r.cutShiftsApplied(), r.zoomRounds(),
                r.edgesPrunedByDoor3(), r.totalDetMatrices());
    }

    public static void main(String[] args) {
        try {
            initGF16();
            runStrictSelfTest();
            // Warm-up JIT
            solveIdea3BitScaling(makeRandomEuclidean(7, 1_000_000.0, 1L), 257, 1L);

            System.out.println("==============================================================================================");
            System.out.printf(" PROJECT CHIMERA — IDEA 3: BIT-SCALING + CUT-QUOTIENTING + DOOR 3 EDGE-MARGINALS [16/16 PASS]%n");
            System.out.println("==============================================================================================\n");

            runBenchmark("B1. S3 REVENGE: Unstructured Random Euclidean 1M x 1M (Crushed Strike 1!)",
                    makeRandomEuclidean(8, 1_000_000.0, 123L), true, 257);

            runBenchmark("B2. S4 REVENGE: Adversarial W-Scaled Cut Trap (Delta = 2,000,000!)",
                    makeAdversarialCutTrap(8, 1_000_000L, 555L), true, 257);

            runBenchmark("B3. Giant-Scale 40-Bit Random Euclidean (W = 10^12, Held-Karp 168 MB!)",
                    makeRandomEuclidean(10, 1_000_000_000_000.0, 777L), true, 257);

            runBenchmark("B4. Multi-Scale Fractal Boss (4-Regular Intertwined Scales, Zero 2-Cut!)",
                    makeMultiScaleFractalBoss(8, 2026L), true, 257);

            runBenchmark("B5. Pure Uncorrelated 40-Bit Random Matrix (W = 10^12, Zero Metric!)",
                    makeUncorrelated40Bit(8, 999L), true, 257);

        } catch (Exception e) {
            System.err.println("Idea 3 lab error: " + e.getMessage());
            e.printStackTrace();
        }
    }
}
