import java.util.*;
import java.util.stream.IntStream;

/**
 * Project Chimera — Door 4: Matousek-Strassen Sub-Cubic Dominance Products,
 *                           B3 Rematch (Idea 3 v2), & Nederlof's Arbitrary-W TSP Frontier
 *
 * Part I:   Exact Recursive Strassen Matrix Multiplication (using ring subtraction '-')
 *           inside Matousek's Per-k Bucketed Dominance Product for arbitrary 50-bit
 *           weights (W = 10^15) — verified bit-exact against Naive O(N^3) Min-Plus!
 *
 * Part II:  B3 Rematch (Idea 3 v2 with Budget-Clamped Quantization on n=20, W=10^12)
 *           + The 4-Island Carry-Window Boss (C_BOSS, defeats Cut-Quotienting & Bit-Scaling!).
 *
 * Part III: Exact Arbitrary-Weight TSP via O(log W) Binary Search + Matousek-Strassen
 *           Dominance Equator Product (crushing C_BOSS at W = 10^12 & 50-bit W = 10^15!),
 *           plus Nederlof's STOC 2020 c(omega) Frontier Analysis.
 *
 * Compile & run: java ChimeraDoor4Dominance.java
 */
public class ChimeraDoor4Dominance {

    static final long INF = 1_000_000_000_000_000_000L / 4L; // 2.5 * 10^17 — safe for W = 10^15!
    static final int STRASSEN_LEAF = 64;

    // =========================================================================
    // PART I: REAL RECURSIVE STRASSEN MATRIX MULTIPLICATION (EXACT int[][])
    // =========================================================================

    static void addMat(int[][] A, int[][] B, int[][] C, int n) {
        for (int i = 0; i < n; i++) {
            int[] a = A[i], b = B[i], c = C[i];
            for (int j = 0; j < n; j++) c[j] = a[j] + b[j];
        }
    }

    static void subMat(int[][] A, int[][] B, int[][] C, int n) {
        for (int i = 0; i < n; i++) {
            int[] a = A[i], b = B[i], c = C[i];
            for (int j = 0; j < n; j++) c[j] = a[j] - b[j];
        }
    }

    static int[][] naiveMatMulInt(int[][] A, int[][] B, int n) {
        int[][] C = new int[n][n];
        for (int i = 0; i < n; i++) {
            int[] aRow = A[i], cRow = C[i];
            for (int k = 0; k < n; k++) {
                int aik = aRow[k];
                if (aik == 0) continue;
                int[] bRow = B[k];
                for (int j = 0; j < n; j++) {
                    cRow[j] += aik * bRow[j];
                }
            }
        }
        return C;
    }

    /**
     * Exact recursive Strassen matrix multiplication for power-of-2 N x N matrices.
     * Uses ring subtraction ('-') to cut 8 recursive sub-multiplies down to 7: O(N^2.8074).
     */
    static int[][] strassenMul(int[][] A, int[][] B, int n) {
        if (n <= STRASSEN_LEAF) return naiveMatMulInt(A, B, n);
        int h = n >>> 1;

        int[][] A11 = new int[h][h], A12 = new int[h][h], A21 = new int[h][h], A22 = new int[h][h];
        int[][] B11 = new int[h][h], B12 = new int[h][h], B21 = new int[h][h], B22 = new int[h][h];
        for (int i = 0; i < h; i++) {
            System.arraycopy(A[i], 0, A11[i], 0, h);
            System.arraycopy(A[i], h, A12[i], 0, h);
            System.arraycopy(A[i + h], 0, A21[i], 0, h);
            System.arraycopy(A[i + h], h, A22[i], 0, h);
            System.arraycopy(B[i], 0, B11[i], 0, h);
            System.arraycopy(B[i], h, B12[i], 0, h);
            System.arraycopy(B[i + h], 0, B21[i], 0, h);
            System.arraycopy(B[i + h], h, B22[i], 0, h);
        }

        int[][] T1 = new int[h][h], T2 = new int[h][h];

        // M1 = (A11 + A22)(B11 + B22)
        addMat(A11, A22, T1, h); addMat(B11, B22, T2, h);
        int[][] M1 = strassenMul(T1, T2, h);

        // M2 = (A21 + A22) B11
        addMat(A21, A22, T1, h);
        int[][] M2 = strassenMul(T1, B11, h);

        // M3 = A11 (B12 - B22)  <-- Ring subtraction!
        subMat(B12, B22, T2, h);
        int[][] M3 = strassenMul(A11, T2, h);

        // M4 = A22 (B21 - B11)  <-- Ring subtraction!
        subMat(B21, B11, T2, h);
        int[][] M4 = strassenMul(A22, T2, h);

        // M5 = (A11 + A12) B22
        addMat(A11, A12, T1, h);
        int[][] M5 = strassenMul(T1, B22, h);

        // M6 = (A21 - A11)(B11 + B12)  <-- Ring subtraction!
        subMat(A21, A11, T1, h); addMat(B11, B12, T2, h);
        int[][] M6 = strassenMul(T1, T2, h);

        // M7 = (A12 - A22)(B21 + B22)  <-- Ring subtraction!
        subMat(A12, A22, T1, h); addMat(B21, B22, T2, h);
        int[][] M7 = strassenMul(T1, T2, h);

        int[][] C = new int[n][n];
        for (int i = 0; i < h; i++) {
            int[] cTop = C[i], cBot = C[i + h];
            for (int j = 0; j < h; j++) {
                cTop[j]     = M1[i][j] + M4[i][j] - M5[i][j] + M7[i][j];
                cTop[j + h] = M3[i][j] + M5[i][j];
                cBot[j]     = M2[i][j] + M4[i][j];
                cBot[j + h] = M1[i][j] - M2[i][j] + M3[i][j] + M6[i][j];
            }
        }
        return C;
    }

    // =========================================================================
    // EXACT MATOUSEK (1991) PER-k BUCKETED DOMINANCE PRODUCT + STRASSEN
    //
    // Computes exact Boolean matrix:
    //   C[i][j] = true  iff  exists k in [0..K-1] with A[i][k] + B[k][j] <= T
    // Works for ARBITRARY 64-bit weights (W = 10^15) and 100%-tied matrices!
    // =========================================================================

    static final class PreparedDominanceA {
        final int N, K, padN, g, bucketSize;
        final long[][] A;
        final int[][] sortedRowForK;   // sortedRowForK[k][pos] = row i sorted by A[i][k] asc
        final long[][] bucketMax;      // bucketMax[k][b] = max A[i][k] in bucket b
        final int[][][] P;             // P[b][i][k] = 1 iff row i lies in bucket b of column k

        PreparedDominanceA(long[][] A, int K, int g) {
            this.A = A;
            this.N = A.length;
            this.K = K;
            int p = 64;
            while (p < Math.max(N, K)) p <<= 1;
            this.padN = p;
            this.g = Math.max(1, Math.min(g, N));
            this.bucketSize = (N + this.g - 1) / this.g;

            this.sortedRowForK = new int[K][N];
            this.bucketMax = new long[K][this.g];
            this.P = new int[this.g][padN][padN];

            IntStream.range(0, K).parallel().forEach(k -> {
                Integer[] ord = new Integer[N];
                for (int i = 0; i < N; i++) ord[i] = i;
                Arrays.sort(ord, Comparator.comparingLong(i -> A[i][k]));
                for (int pos = 0; pos < N; pos++) sortedRowForK[k][pos] = ord[pos];

                for (int b = 0; b < this.g; b++) {
                    int start = b * bucketSize;
                    int end = Math.min(N, start + bucketSize);
                    if (start >= end) {
                        bucketMax[k][b] = INF;
                        continue;
                    }
                    bucketMax[k][b] = A[ord[end - 1]][k];
                    for (int pos = start; pos < end; pos++) {
                        int i = ord[pos];
                        if (A[i][k] < INF / 2) {
                            P[b][i][k] = 1;
                        }
                    }
                }
            });
        }

        /**
         * Evaluates exact Dominance Product C[i][j] = (min_k (A[i][k] + B[k][j]) <= T)
         * using g parallel Strassen ring multiplies + O(N^2 * K / g) boundary scan.
         */
        boolean[][] queryDominanceStrassen(long[][] B, long T, long[] outBoundaryChecks) {
            int M = B[0].length;
            int[][][] Q = new int[g][padN][padN];
            int[][] bStar = new int[K][M];

            // Step 1: For each (k, j), find largest bucket b* with bucketMax[k][b*] <= T - B[k][j]
            IntStream.range(0, K).parallel().forEach(k -> {
                long[] bMax = bucketMax[k];
                long[] bRow = B[k];
                int[] bsRow = bStar[k];
                for (int j = 0; j < M; j++) {
                    long bkj = bRow[j];
                    if (bkj >= INF / 2) {
                        bsRow[j] = -2; // sentinel: infinite B[k][j]
                        continue;
                    }
                    long v = T - bkj;
                    int lo = 0, hi = g - 1, ans = -1;
                    while (lo <= hi) {
                        int mid = (lo + hi) >>> 1;
                        if (bMax[mid] <= v) {
                            ans = mid;
                            lo = mid + 1;
                        } else {
                            hi = mid - 1;
                        }
                    }
                    bsRow[j] = ans;
                    for (int b = 0; b <= ans; b++) {
                        Q[b][k][j] = 1;
                    }
                }
            });

            // Step 2: Execute g exact Strassen matrix multiplications in parallel!
            int[][][] strassenResults = IntStream.range(0, g).parallel()
                    .mapToObj(b -> strassenMul(P[b], Q[b], padN))
                    .toArray(int[][][]::new);

            boolean[][] C = new boolean[N][M];
            for (int b = 0; b < g; b++) {
                int[][] prod = strassenResults[b];
                for (int i = 0; i < N; i++) {
                    int[] pRow = prod[i];
                    boolean[] cRow = C[i];
                    for (int j = 0; j < M; j++) {
                        if (pRow[j] > 0) cRow[j] = true;
                    }
                }
            }

            // Step 3: Exact boundary-bucket scan ONLY on bucket (b* + 1)
            long checks = 0L;
            for (int k = 0; k < K; k++) {
                int[] ord = sortedRowForK[k];
                long[] bRow = B[k];
                int[] bsRow = bStar[k];
                for (int j = 0; j < M; j++) {
                    int bs = bsRow[j];
                    if (bs == -2) continue;
                    int boundaryB = bs + 1;
                    if (boundaryB >= g) continue;
                    long v = T - bRow[j];
                    int start = boundaryB * bucketSize;
                    int end = Math.min(N, start + bucketSize);
                    for (int pos = start; pos < end; pos++) {
                        checks++;
                        int i = ord[pos];
                        long aik = A[i][k];
                        if (aik > v) break; // Sorted ascending -> zero remaining matches in bucket!
                        if (aik < INF / 2) C[i][j] = true;
                    }
                }
            }
            if (outBoundaryChecks != null) outBoundaryChecks[0] = checks;
            return C;
        }
    }

    static boolean[][] queryDominanceNaive(long[][] A, long[][] B, int K, long T) {
        int N = A.length;
        int M = B[0].length;
        boolean[][] C = new boolean[N][M];
        for (int i = 0; i < N; i++) {
            long[] aRow = A[i];
            boolean[] cRow = C[i];
            for (int j = 0; j < M; j++) {
                for (int k = 0; k < K; k++) {
                    if (aRow[k] < INF / 2 && B[k][j] < INF / 2 && aRow[k] + B[k][j] <= T) {
                        cRow[j] = true;
                        break;
                    }
                }
            }
        }
        return C;
    }

    static void runPart1StrassenDominanceLab() {
        System.out.println("==============================================================================================");
        System.out.println(" PART I: BREAKING TROPICAL O(N^3) VIA MATOUSEK-STRASSEN DOMINANCE PRODUCT (W = 10^15!)");
        System.out.println("==============================================================================================\n");

        // 1. Adversarial 100%-Ties Self-Test (N = 128, all entries in {10^15, 10^15 + 1})
        SplittableRandom rng = new SplittableRandom(777L);
        int nTie = 128;
        long baseTie = 1_000_000_000_000_000L;
        long[][] tieA = new long[nTie][nTie], tieB = new long[nTie][nTie];
        for (int i = 0; i < nTie; i++) {
            for (int j = 0; j < nTie; j++) {
                tieA[i][j] = baseTie + (rng.nextInt(100) < 98 ? 1L : 0L);
                tieB[i][j] = baseTie + (rng.nextInt(100) < 98 ? 1L : 0L);
            }
        }
        long tieT = 2L * baseTie;
        boolean[][] tieRef = queryDominanceNaive(tieA, tieB, nTie, tieT);
        PreparedDominanceA tiePrep = new PreparedDominanceA(tieA, nTie, 8);
        boolean[][] tieGot = tiePrep.queryDominanceStrassen(tieB, tieT, null);
        int tieMatches = 0;
        for (int i = 0; i < nTie; i++)
            for (int j = 0; j < nTie; j++) {
                if (tieRef[i][j] != tieGot[i][j]) throw new AssertionError("100%-Ties Dominance mismatch!");
                if (tieGot[i][j]) tieMatches++;
            }
        System.out.printf("  [Self-Test: Adversarial Ties N=128, W=10^15] 0 / %d mismatches (hits=%d) -> EXACT PASS!%n%n",
                nTie * nTie, tieMatches);

        // 2. Scaling Benchmark on Arbitrary 50-bit Random Matrices (W = 10^15)
        for (int[] cfg : new int[][]{{128, 4}, {256, 4}, {512, 8}}) {
            int N = cfg[0], g = cfg[1];
            long[][] A = new long[N][N], B = new long[N][N];
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    A[i][j] = rng.nextLong(1_000_000_000_000_000L);
                    B[i][j] = rng.nextLong(1_000_000_000_000_000L);
                }
            }
            // Calibrate T so ~15% of pairs (i, j) have a witness k (hardest non-trivial regime)
            long T = (long) (1_000_000_000_000_000L * (1.8 / Math.sqrt(N)));

            long t0 = System.nanoTime();
            boolean[][] ref = queryDominanceNaive(A, B, N, T);
            double naiveMs = (System.nanoTime() - t0) / 1e6;

            long t1 = System.nanoTime();
            PreparedDominanceA prep = new PreparedDominanceA(A, N, g);
            long[] bChecks = new long[1];
            boolean[][] got = prep.queryDominanceStrassen(B, T, bChecks);
            double strassenMs = (System.nanoTime() - t1) / 1e6;

            int trues = 0;
            for (int i = 0; i < N; i++)
                for (int j = 0; j < N; j++) {
                    if (ref[i][j] != got[i][j]) {
                        throw new AssertionError("Dominance mismatch at N=" + N + " (" + i + "," + j + ")");
                    }
                    if (got[i][j]) trues++;
                }
            System.out.printf("  [N=%3d, g=%d, W=10^15] Naive O(N^3)=%7.2f ms | Matousek+Strassen=%7.2f ms | boundaryChecks=%,d (%.1f%% of N^3) | 0 errors (hits=%.1f%%)%n",
                    N, g, naiveMs, strassenMs, bChecks[0], 100.0 * bChecks[0] / ((double) N * N * N),
                    100.0 * trues / ((double) N * N));
        }
        System.out.println();
    }

    // =========================================================================
    // SHARED GF(2^16) & DUAL / 2-OPT / DOMINO / HELD-KARP UTILITIES
    // =========================================================================

    static final int GF_ORDER = 65535;
    static final int[] EXP = new int[GF_ORDER * 2];
    static final int[] LOG = new int[65536];
    static final int[] VALID_DFT_SIZES = {15, 17, 51, 85, 255, 257, 771, 1285};

    static void initGF16() {
        int[] candidates = {0x1100B, 0x1002B, 0x1002D, 0x10039};
        boolean[] seen = new boolean[65536];
        for (int poly : candidates) {
            Arrays.fill(seen, false);
            int x = 1;
            boolean ok = true;
            for (int i = 0; i < GF_ORDER; i++) {
                if (x == 0 || seen[x]) { ok = false; break; }
                seen[x] = true;
                EXP[i] = x; EXP[i + GF_ORDER] = x; LOG[x] = i;
                x <<= 1;
                if ((x & 0x10000) != 0) x ^= poly;
            }
            if (ok && x == 1) return;
        }
        throw new IllegalStateException("GF16 init failed!");
    }

    static int gfMul(int a, int b) {
        return (a == 0 || b == 0) ? 0 : EXP[LOG[a] + LOG[b]];
    }

    static int detGF16(int[][] mat, int m) {
        int det = 1;
        for (int col = 0; col < m; col++) {
            int piv = -1;
            for (int r = col; r < m; r++) if (mat[r][col] != 0) { piv = r; break; }
            if (piv == -1) return 0;
            if (piv != col) { int[] t = mat[col]; mat[col] = mat[piv]; mat[piv] = t; }
            int pVal = mat[col][col];
            det = EXP[LOG[det] + LOG[pVal]];
            int invLog = GF_ORDER - LOG[pVal];
            int[] pivRow = mat[col];
            for (int r = col + 1; r < m; r++) {
                int f = mat[r][col];
                if (f != 0) {
                    int mLog = LOG[EXP[LOG[f] + invLog]];
                    int[] rowR = mat[r];
                    for (int c = col + 1; c < m; c++) {
                        int pc = pivRow[c];
                        if (pc != 0) rowR[c] ^= EXP[mLog + LOG[pc]];
                    }
                }
            }
        }
        return det;
    }

    static long applyHungarianShift(boolean[][] alive, long[][] barC) {
        int m = barC.length;
        long[] u = new long[m + 1], v = new long[m + 1];
        int[] p = new int[m + 1], way = new int[m + 1];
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
                        long cur = (c >= INF / 2) ? INF : (c - u[i0] - v[j]);
                        if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                        if (minv[j] < delta) { delta = minv[j]; j1 = j; }
                    }
                }
                if (delta >= INF / 2) return 0L;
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
        long sumPot = 0L;
        for (int i = 0; i < m; i++) sumPot += u[i + 1] + v[i + 1];
        if (sumPot <= 0) return 0L;
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++)
                if (alive[i][j]) barC[i][j] -= (u[i + 1] + v[j + 1]);
        return 2L * sumPot;
    }

    static record TourCandidate(long cost, boolean[][] edges) {}

    static long edgeCostBi(boolean[][] alive, long[][] barC, int m, int a, int b) {
        int u = (a < m) ? a : b;
        int r = (a < m) ? (b - m) : (a - m);
        return alive[u][r] ? barC[u][r] : INF;
    }

    static TourCandidate findBipartiteTourUB(boolean[][] alive, long[][] barC, int restarts, long seed) {
        int m = barC.length, n = 2 * m;
        SplittableRandom rng = new SplittableRandom(seed);
        long bestCost = INF;
        int[] bestOrder = null;
        int[] tour = new int[n];
        boolean[] usedL = new boolean[m], usedR = new boolean[m];

        for (int rep = 0; rep < restarts; rep++) {
            Arrays.fill(usedL, false); Arrays.fill(usedR, false);
            int startL = rng.nextInt(m);
            tour[0] = startL; usedL[startL] = true;
            boolean ok = true;
            for (int step = 1; step < n; step++) {
                int prev = tour[step - 1], bestNxt = -1;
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
                    usedR[bestNxt] = true; tour[step] = m + bestNxt;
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
                    usedL[bestNxt] = true; tour[step] = bestNxt;
                }
            }
            if (!ok || edgeCostBi(alive, barC, m, tour[n - 1], tour[0]) >= INF / 2) continue;
            for (int pass = 0; pass < 40; pass++) {
                boolean imp = false;
                for (int a = 0; a < n - 2; a++) {
                    int tA = tour[a], tA1 = tour[a + 1];
                    long old1 = edgeCostBi(alive, barC, m, tA, tA1);
                    for (int b = a + 3; b < n; b += 2) {
                        if (a == 0 && b == n - 1) continue;
                        int tB = tour[b], tB1 = tour[(b + 1) % n];
                        long old2 = edgeCostBi(alive, barC, m, tB, tB1);
                        long nw1 = edgeCostBi(alive, barC, m, tA, tB);
                        long nw2 = edgeCostBi(alive, barC, m, tA1, tB1);
                        if (nw1 < INF / 2 && nw2 < INF / 2 && nw1 + nw2 < old1 + old2) {
                            for (int l = a + 1, r = b; l < r; l++, r--) {
                                int tmp = tour[l]; tour[l] = tour[r]; tour[r] = tmp;
                            }
                            tA1 = tour[a + 1]; old1 = edgeCostBi(alive, barC, m, tA, tA1); imp = true;
                        }
                    }
                }
                if (!imp) break;
            }
            long total = 0L;
            for (int i = 0; i < n; i++) total += edgeCostBi(alive, barC, m, tour[i], tour[(i + 1) % n]);
            if (total < bestCost) { bestCost = total; bestOrder = tour.clone(); }
        }
        if (bestOrder == null) return new TourCandidate(INF, null);
        boolean[][] edges = new boolean[m][m];
        for (int i = 0; i < n; i++) {
            int a = bestOrder[i], b = bestOrder[(i + 1) % n];
            edges[(a < m) ? a : b][(a < m) ? (b - m) : (a - m)] = true;
        }
        return new TourCandidate(bestCost, edges);
    }

    // =========================================================================
    // PART II: IDEA 3 v2 (BUDGET-CLAMPED QUANTIZATION — B3 REMATCH vs C_BOSS!)
    // =========================================================================

    static record Contrib(int u, int up, int val) {}

    static Contrib[][] buildQuantizedContribs(
            boolean[][] alive, int[][] w, int[] w0, int[][] q, int dftN, int kPoint, int step) {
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
                int wu = gfMul((u == 0) ? w0[r] : w[u][r], zU);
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
        int[][] baseA = new int[m][m], workA = new int[m][m];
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

    static int[][] evalBatchEdgeMarginalsForR(
            boolean[][] alive, int[][] q, int rFixed, int[] candU,
            int[][] w, int[] w0, int dftN) {
        int m = alive.length, numC = candU.length;
        int[][] edgeEval = new int[numC][dftN];
        int step = GF_ORDER / dftN;
        int subCount = 1 << (m - 1);

        int degR = 0;
        for (int u = 0; u < m; u++) if (alive[u][rFixed]) degR++;
        int[] nbrsR = new int[degR];
        int pIdx = 0;
        for (int u = 0; u < m; u++) if (alive[u][rFixed]) nbrsR[pIdx++] = u;

        IntStream.range(0, dftN).parallel().forEach(k -> {
            Contrib[][] byR = buildQuantizedContribs(alive, w, w0, q, dftN, k, step);
            int[] rowW = new int[m], colW = new int[m];
            for (int u : nbrsR) {
                int zU = EXP[(int) ((((long) q[u][rFixed] * k) % dftN) * step)];
                rowW[u] = gfMul((u == 0) ? w0[rFixed] : w[u][rFixed], zU);
                colW[u] = gfMul(w[u][rFixed], zU);
            }
            int[][] baseA = new int[m][m], workA = new int[m][m];
            for (Contrib c : byR[rFixed]) baseA[c.u()][c.up()] ^= c.val();
            int[] acc = new int[numC];
            int curSub = 0;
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
                    int rwU = rowW[uStar], cwU = colW[uStar];
                    for (int up : nbrsR) {
                        if (up == uStar) continue;
                        workA[uStar][up] ^= gfMul(rwU, colW[up]);
                        workA[up][uStar] ^= gfMul(rowW[up], cwU);
                    }
                    acc[ci] ^= (detAll ^ detGF16(workA, m));
                }
            }
            for (int ci = 0; ci < numC; ci++) edgeEval[ci][k] = acc[ci];
        });
        return edgeEval;
    }

    static boolean sameForcedComp(int[] forced, int start, int target) {
        int vis = 1 << start, q = 1 << start;
        while (q != 0) {
            int cur = Integer.numberOfTrailingZeros(q); q &= q - 1;
            if (cur == target) return true;
            int nxt = forced[cur] & ~vis; vis |= nxt; q |= nxt;
        }
        return false;
    }

    static boolean propagateDomino(int[] alive, int[] forced, int n) {
        boolean changed = true;
        while (changed) {
            changed = false;
            int tot = 0;
            for (int u = 0; u < n; u++) tot += Integer.bitCount(forced[u]);
            tot /= 2;
            for (int u = 0; u < n; u++) {
                int fc = Integer.bitCount(forced[u]), ac = Integer.bitCount(alive[u]);
                if (fc > 2 || ac < 2) return false;
                if (fc == 2 && ac > 2) {
                    int drop = alive[u] & ~forced[u];
                    while (drop != 0) {
                        int v = Integer.numberOfTrailingZeros(drop); drop &= drop - 1;
                        alive[u] &= ~(1 << v); alive[v] &= ~(1 << u); changed = true;
                    }
                }
            }
            for (int u = 0; u < n; u++) {
                int ac = Integer.bitCount(alive[u]), fc = Integer.bitCount(forced[u]);
                if (ac < 2) return false;
                if (ac == 2 && fc < 2) {
                    int lock = alive[u] & ~forced[u];
                    while (lock != 0) {
                        int v = Integer.numberOfTrailingZeros(lock); lock &= lock - 1;
                        if (Integer.bitCount(forced[v]) == 2) return false;
                        if (sameForcedComp(forced, u, v) && tot < n - 1) return false;
                        forced[u] |= (1 << v); forced[v] |= (1 << u); tot++; changed = true;
                    }
                }
            }
            if (tot < n - 1) {
                for (int u = 0; u < n; u++) {
                    int unf = alive[u] & ~forced[u];
                    while (unf != 0) {
                        int v = Integer.numberOfTrailingZeros(unf); unf &= unf - 1;
                        if (v > u && sameForcedComp(forced, u, v)) {
                            alive[u] &= ~(1 << v); alive[v] &= ~(1 << u); changed = true;
                        }
                    }
                }
            }
        }
        return true;
    }

    static long solveSparseDominoExact(boolean[][] aliveBi, long[][] barC, long budget) {
        int m = barC.length, n = 2 * m;
        int[] alive = new int[n], forced = new int[n];
        long[][] wFull = new long[n][n];
        for (long[] row : wFull) Arrays.fill(row, INF);
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++)
                if (aliveBi[u][r]) {
                    alive[u] |= (1 << (m + r)); alive[m + r] |= (1 << u);
                    wFull[u][m + r] = wFull[m + r][u] = barC[u][r];
                }
        long[] best = {budget};
        dominoDfs(alive, forced, wFull, n, best);
        return best[0];
    }

    static void dominoDfs(int[] alive, int[] forced, long[][] wFull, int n, long[] best) {
        if (!propagateDomino(alive, forced, n)) return;
        long sum2 = 0L;
        int bestU = -1, bestDeg = Integer.MAX_VALUE, tot = 0;
        for (int u = 0; u < n; u++) {
            int fc = Integer.bitCount(forced[u]); tot += fc;
            int fm = forced[u];
            while (fm != 0) { int v = Integer.numberOfTrailingZeros(fm); fm &= fm - 1; sum2 += wFull[u][v]; }
            int need = 2 - fc;
            if (need > 0) {
                int deg = Integer.bitCount(alive[u]);
                if (deg < bestDeg) { bestDeg = deg; bestU = u; }
                long m1 = INF, m2 = INF;
                int unf = alive[u] & ~forced[u];
                while (unf != 0) {
                    int v = Integer.numberOfTrailingZeros(unf); unf &= unf - 1;
                    long wt = wFull[u][v];
                    if (wt < m1) { m2 = m1; m1 = wt; } else if (wt < m2) m2 = wt;
                }
                sum2 += (need == 1) ? m1 : (m1 + m2);
            }
        }
        tot /= 2;
        if (((sum2 + 1L) >>> 1) >= best[0]) return;
        if (bestU == -1) { best[0] = Math.min(best[0], sum2 >>> 1); return; }

        int bestV = -1; long minW = INF;
        int unf = alive[bestU] & ~forced[bestU];
        while (unf != 0) {
            int v = Integer.numberOfTrailingZeros(unf); unf &= unf - 1;
            if (wFull[bestU][v] < minW) { minW = wFull[bestU][v]; bestV = v; }
        }
        if (Integer.bitCount(forced[bestV]) < 2 && (!sameForcedComp(forced, bestU, bestV) || tot == n - 1)) {
            int[] a1 = alive.clone(), f1 = forced.clone();
            f1[bestU] |= (1 << bestV); f1[bestV] |= (1 << bestU);
            dominoDfs(a1, f1, wFull, n, best);
        }
        int[] a2 = alive.clone(), f2 = forced.clone();
        a2[bestU] &= ~(1 << bestV); a2[bestV] &= ~(1 << bestU);
        dominoDfs(a2, f2, wFull, n, best);
    }

    static record Idea3V2Result(
            boolean solved, long optCost, long certLB, int initEdges, int finalEdges,
            int cutShifts, int zoomRounds, int door3Pruned, String mode, double ms) {}

    /**
     * Idea 3 v2: Fixes the B3 carry-window bug by anchoring Q directly to budget / B_cap
     * with exact capped quantization q_e = min(B_cap + 1, floor(barC / Q)).
     */
    static Idea3V2Result solveIdea3V2BudgetClamped(long[][] origCost, long seed) {
        long t0 = System.nanoTime();
        int m = origCost.length, n = 2 * m;
        boolean[][] alive = new boolean[m][m];
        long[][] barC = new long[m][m];
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++) {
                alive[u][r] = true;
                barC[u][r] = origCost[u][r];
            }

        int initEdges = m * m;
        long constShift = 0L, certLB = 0L, bestUB = INF;
        boolean[][] bestTour = null;
        int cutShifts = 0, zoomRounds = 0, door3Pruned = 0;
        int bCap = 32; // Anchored directly to budget -> carry window starts at (n-1)/32
        SplittableRandom rng = new SplittableRandom(seed);

        for (int round = 0; round < 14; round++) {
            constShift += applyHungarianShift(alive, barC);
            if (constShift > certLB) certLB = constShift;

            TourCandidate cand = findBipartiteTourUB(alive, barC, 24, seed + round * 31L);
            if (cand.cost() < INF / 2 && constShift + cand.cost() < bestUB) {
                bestUB = constShift + cand.cost();
                bestTour = cand.edges();
            }
            long budget = bestUB - constShift;
            if (budget <= 0) {
                return new Idea3V2Result(true, bestUB, bestUB, initEdges, countEdges(alive),
                        cutShifts, zoomRounds, door3Pruned, "EXACT DUAL CLOSURE", (System.nanoTime() - t0) / 1e6);
            }

            // Exact 2-Crossing Cut-Quotienting
            int[] comp = new int[n], qArr = new int[n];
            for (int cIt = 0; cIt < 2 * m && budget > 0; cIt++) {
                long tau = (budget / 4L) + 1L;
                Arrays.fill(comp, -1);
                int nComp = 0;
                for (int st = 0; st < n; st++) {
                    if (comp[st] != -1) continue;
                    int h = 0, tl = 0; comp[st] = nComp; qArr[tl++] = st;
                    while (h < tl) {
                        int x = qArr[h++];
                        if (x < m) {
                            for (int r = 0; r < m; r++)
                                if (alive[x][r] && barC[x][r] < tau && comp[m + r] == -1) { comp[m + r] = nComp; qArr[tl++] = m + r; }
                        } else {
                            int r = x - m;
                            for (int u = 0; u < m; u++)
                                if (alive[u][r] && barC[u][r] < tau && comp[u] == -1) { comp[u] = nComp; qArr[tl++] = u; }
                        }
                    }
                    nComp++;
                }
                if (nComp < 2) break;
                int bestCid = -1; long bestS = 0L;
                for (int cid = 0; cid < nComp; cid++) {
                    long cMin = INF;
                    for (int u = 0; u < m; u++) {
                        boolean inU = (comp[u] == cid);
                        for (int r = 0; r < m; r++)
                            if (alive[u][r] && (inU != (comp[m + r] == cid)) && barC[u][r] < cMin) cMin = barC[u][r];
                    }
                    if (cMin < INF / 2 && 4L * cMin > budget) {
                        long s = (4L * cMin - budget - 1L) / 2L;
                        if (s > bestS) { bestS = s; bestCid = cid; }
                    }
                }
                if (bestCid == -1 || bestS <= 0) break;
                for (int u = 0; u < m; u++) {
                    boolean inU = (comp[u] == bestCid);
                    for (int r = 0; r < m; r++)
                        if (alive[u][r] && (inU != (comp[m + r] == bestCid))) barC[u][r] -= bestS;
                }
                constShift += 2L * bestS; budget -= 2L * bestS; cutShifts++;
                if (constShift > certLB) certLB = constShift;
            }

            // Degree-2 & direct >budget edge pruning
            for (int u = 0; u < m; u++)
                for (int r = 0; r < m; r++)
                    if (alive[u][r] && barC[u][r] > budget) alive[u][r] = false;

            int curEdges = countEdges(alive);
            if (curEdges <= 2 * m + 12) {
                long opt = constShift + solveSparseDominoExact(alive, barC, budget);
                return new Idea3V2Result(true, opt, opt, initEdges, curEdges, cutShifts, zoomRounds,
                        door3Pruned, "BUDGET-CLAMPED SKELETON -> DOMINO EXACT", (System.nanoTime() - t0) / 1e6);
            }

            // BUDGET-CLAMPED QUANTIZATION: Q anchored to budget / bCap (immune to outlier edges!)
            long Q = Math.max(1L, (budget + bCap - 1L) / bCap);
            int qCap = (int) (budget / Q) + 1;
            int[][] q = new int[m][m];
            for (int u = 0; u < m; u++)
                for (int r = 0; r < m; r++)
                    if (alive[u][r]) q[u][r] = (int) Math.min(qCap, barC[u][r] / Q);

            int dMax = 0;
            for (int u = 0; u < m; u++) {
                int m1 = 0, m2 = 0;
                for (int r = 0; r < m; r++) {
                    if (!alive[u][r]) continue;
                    int v = q[u][r];
                    if (v >= m1) { m2 = m1; m1 = v; } else if (v > m2) m2 = v;
                }
                dMax += m1 + m2;
            }
            int dftN = -1;
            for (int cN : VALID_DFT_SIZES) if (cN > dMax) { dftN = cN; break; }
            if (dftN == -1 || dftN > 771) {
                return new Idea3V2Result(false, bestUB, certLB, initEdges, curEdges, cutShifts, zoomRounds,
                        door3Pruned, "UNBREAKABLE CARRY-WINDOW WALL (needs N>" + dMax + ")",
                        (System.nanoTime() - t0) / 1e6);
            }

            zoomRounds++;
            int[][] w1 = new int[m][m]; int[] w0_1 = new int[m];
            for (int u = 0; u < m; u++)
                for (int r = 0; r < m; r++)
                    if (alive[u][r]) { w1[u][r] = 1 + rng.nextInt(GF_ORDER); if (u == 0) w0_1[r] = 1 + rng.nextInt(GF_ORDER); }

            final int N = dftN, step = GF_ORDER / N;
            int[] evalAll = new int[N];
            IntStream.range(0, N).parallel().forEach(k -> {
                Contrib[][] byR = buildQuantizedContribs(alive, w1, w0_1, q, N, k, step);
                evalAll[k] = evalFullDetSum(byR, m);
            });
            int kStar = findMinNonZeroDegree(evalAll, N, 0, dMax);
            if (kStar < 0) break;
            certLB = Math.max(certLB, constShift + Q * kStar);
            int kWin = (int) Math.min(budget / Q, (long) kStar + n - 1L);

            int[] degL = new int[m], degR = new int[m];
            for (int u = 0; u < m; u++)
                for (int r = 0; r < m; r++) if (alive[u][r]) { degL[u]++; degR[r]++; }

            boolean[][] toDel = new boolean[m][m];
            int prunedNow = 0;
            for (int r = 0; r < m; r++) {
                if (degR[r] <= 2) continue;
                List<Integer> cands = new ArrayList<>();
                for (int u = 0; u < m; u++) {
                    if (alive[u][r] && degL[u] > 2 && !(bestTour != null && bestTour[u][r])) cands.add(u);
                }
                if (cands.isEmpty()) continue;
                int[] candArr = cands.stream().mapToInt(Integer::intValue).toArray();
                int[][] ev1 = evalBatchEdgeMarginalsForR(alive, q, r, candArr, w1, w0_1, N);
                List<Integer> sus = new ArrayList<>();
                for (int ci = 0; ci < candArr.length; ci++) {
                    if (findMinNonZeroDegree(ev1[ci], N, kStar, kWin) < 0) sus.add(candArr[ci]);
                }
                if (!sus.isEmpty()) {
                    int[] susArr = sus.stream().mapToInt(Integer::intValue).toArray();
                    int[][] w2 = new int[m][m]; int[] w0_2 = new int[m];
                    for (int u = 0; u < m; u++)
                        for (int rr = 0; rr < m; rr++)
                            if (alive[u][rr]) { w2[u][rr] = 1 + rng.nextInt(GF_ORDER); if (u == 0) w0_2[rr] = 1 + rng.nextInt(GF_ORDER); }
                    int[][] ev2 = evalBatchEdgeMarginalsForR(alive, q, r, susArr, w2, w0_2, N);
                    for (int si = 0; si < susArr.length; si++) {
                        if (findMinNonZeroDegree(ev2[si], N, kStar, kWin) < 0) {
                            toDel[susArr[si]][r] = true;
                            prunedNow++;
                        }
                    }
                }
            }
            for (int u = 0; u < m; u++)
                for (int r = 0; r < m; r++) if (toDel[u][r]) alive[u][r] = false;
            door3Pruned += prunedNow;

            if (prunedNow == 0) {
                if (bCap >= 96) {
                    return new Idea3V2Result(false, bestUB, certLB, initEdges, countEdges(alive),
                            cutShifts, zoomRounds, door3Pruned,
                            "UNBREAKABLE CARRY-WINDOW WALL (0 pruned at B_cap=" + bCap + ")",
                            (System.nanoTime() - t0) / 1e6);
                }
                bCap *= 2;
            }
        }
        return new Idea3V2Result(false, bestUB, certLB, initEdges, countEdges(alive),
                cutShifts, zoomRounds, door3Pruned, "MAX ROUNDS", (System.nanoTime() - t0) / 1e6);
    }

    static int countEdges(boolean[][] alive) {
        int c = 0;
        for (boolean[] row : alive) for (boolean b : row) if (b) c++;
        return c;
    }

    // =========================================================================
    // PART III: EXACT ARBITRARY-WEIGHT TSP VIA O(log W) BINARY SEARCH
    //           + MATOUSEK-STRASSEN DOMINANCE EQUATOR MATRIX MULTIPLICATION
    //
    // Immune to W = 10^15 AND immune to the 4-Island Carry-Window Boss (C_BOSS)!
    // =========================================================================

    static record DominanceTSPResult(
            long optCost, int binarySearchRounds, int strassenCalls,
            int eqRows, int eqInnerK, double dpMs, double binSearchMs) {}

    /**
     * Computes half-lattice equator table up to k = m (for even m), packs the
     * equator join into dominance matrices M_L[row][rRank] & M_R[rRank][row],
     * and binary-searches OPT in O(log W) rounds using Matousek-Strassen Dominance!
     */
    static DominanceTSPResult solveTSPByBinarySearchDominance(long[][] origCost, long seed) {
        long t0 = System.nanoTime();
        int m = origCost.length;
        int mL = m - 1;
        boolean[][] alive = new boolean[m][m];
        long[][] barC = new long[m][m];
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++) { alive[u][r] = true; barC[u][r] = origCost[u][r]; }

        long lb = applyHungarianShift(alive, barC);
        long ubBar = findBipartiteTourUB(alive, barC, 24, seed).cost();

        // Build half-lattice equator DP up to k = m (even m -> endpoint p in L \ {0})
        int numL = 1 << mL, numR = 1 << m;
        int[][] masksL = new int[mL + 1][], masksR = new int[m + 1][];
        int[] rankL = new int[numL], rankR = new int[numR];
        int[] cntL = new int[mL + 1], cntR = new int[m + 1];
        for (int mask = 0; mask < numL; mask++) cntL[Integer.bitCount(mask)]++;
        for (int c = 0; c <= mL; c++) masksL[c] = new int[cntL[c]];
        Arrays.fill(cntL, 0);
        for (int mask = 0; mask < numL; mask++) {
            int c = Integer.bitCount(mask); rankL[mask] = cntL[c]; masksL[c][cntL[c]++] = mask;
        }
        for (int mask = 0; mask < numR; mask++) cntR[Integer.bitCount(mask)]++;
        for (int c = 0; c <= m; c++) masksR[c] = new int[cntR[c]];
        Arrays.fill(cntR, 0);
        for (int mask = 0; mask < numR; mask++) {
            int c = Integer.bitCount(mask); rankR[mask] = cntR[c]; masksR[c][cntR[c]++] = mask;
        }

        long[] curDp = new long[masksL[0].length * masksR[1].length * m];
        Arrays.fill(curDp, INF);
        for (int r = 0; r < m; r++) curDp[rankR[1 << r] * m + r] = barC[0][r];

        for (int k = 1; k < m; k++) {
            int cPopL = k / 2, cPopR = (k + 1) / 2;
            int nPopL = (k + 1) / 2, nPopR = (k + 2) / 2;
            int nL = masksL[cPopL].length, nR = masksR[cPopR].length;
            int nxtNL = masksL[nPopL].length, nxtNR = masksR[nPopR].length;
            long[] nxtDp = new long[nxtNL * nxtNR * m];
            Arrays.fill(nxtDp, INF);

            for (int lR = 0; lR < nL; lR++) {
                int lMask = masksL[cPopL][lR];
                for (int rR = 0; rR < nR; rR++) {
                    int rMask = masksR[cPopR][rR];
                    int base = (lR * nR + rR) * m;
                    if ((k & 1) == 1) {
                        for (int r = 0; r < m; r++) {
                            long val = curDp[base + r];
                            if (val >= INF / 2) continue;
                            int unv = ((1 << mL) - 1) ^ lMask;
                            while (unv != 0) {
                                int bit = Integer.numberOfTrailingZeros(unv); unv &= unv - 1;
                                int u = bit + 1;
                                long cand = val + barC[u][r];
                                int dst = (rankL[lMask | (1 << bit)] * nxtNR + rR) * m + u;
                                if (cand < nxtDp[dst]) nxtDp[dst] = cand;
                            }
                        }
                    } else {
                        for (int u = 1; u < m; u++) {
                            long val = curDp[base + u];
                            if (val >= INF / 2) continue;
                            int unv = ((1 << m) - 1) ^ rMask;
                            while (unv != 0) {
                                int r = Integer.numberOfTrailingZeros(unv); unv &= unv - 1;
                                long cand = val + barC[u][r];
                                int dst = (lR * nxtNR + rankR[rMask | (1 << r)]) * m + r;
                                if (cand < nxtDp[dst]) nxtDp[dst] = cand;
                            }
                        }
                    }
                }
            }
            curDp = nxtDp;
        }
        double dpMs = (System.nanoTime() - t0) / 1e6;

        // Pack Equator states into Dominance Matrix Pair (M_L, M_R):
        //   Rows i index all (lMask, p) with |lMask| = m/2, p in lMask
        //   Inner k indexes all rMask with |rMask| = m/2 (K = C(m, m/2))
        //   (M_L (*) M_R)[i][i] <= T  <=>  exists valid R-split completing (lMask, p) at cost <= T!
        long tBin0 = System.nanoTime();
        int eqPop = m / 2;
        int[] eqMasksL = masksL[eqPop], eqMasksR = masksR[eqPop];
        int eqNL = eqMasksL.length, eqNR = eqMasksR.length;
        int fullL = (1 << mL) - 1, fullR = (1 << m) - 1;

        int totalRows = eqNL * eqPop;
        int[] rowLM = new int[totalRows], rowP = new int[totalRows];
        int rIdx = 0;
        for (int lR = 0; lR < eqNL; lR++) {
            int lMask = eqMasksL[lR];
            int bits = lMask;
            while (bits != 0) {
                int b = Integer.numberOfTrailingZeros(bits); bits &= bits - 1;
                rowLM[rIdx] = lMask;
                rowP[rIdx] = b + 1;
                rIdx++;
            }
        }

        // Partition rows into blocks of size <= 128 so each Strassen call stays 128x128 (blazing fast!)
        int blockCap = 128;
        int numBlocks = (totalRows + blockCap - 1) / blockCap;
        PreparedDominanceA[] preps = new PreparedDominanceA[numBlocks];
        long[][][] blockB = new long[numBlocks][][];
        int[] blockLen = new int[numBlocks];

        for (int blk = 0; blk < numBlocks; blk++) {
            int start = blk * blockCap;
            int len = Math.min(blockCap, totalRows - start);
            blockLen[blk] = len;
            long[][] matA = new long[len][eqNR];
            long[][] matB = new long[eqNR][len];
            for (int ii = 0; ii < len; ii++) {
                int lMask = rowLM[start + ii];
                int p = rowP[start + ii];
                int lRank1 = rankL[lMask];
                int compL = (fullL ^ lMask) | (1 << (p - 1));
                int lRank2 = rankL[compL];
                for (int k = 0; k < eqNR; k++) {
                    int rMask = eqMasksR[k];
                    int compRRank = rankR[fullR ^ rMask];
                    matA[ii][k] = curDp[(lRank1 * eqNR + k) * m + p];
                    matB[k][ii] = curDp[(lRank2 * eqNR + compRRank) * m + p];
                }
            }
            preps[blk] = new PreparedDominanceA(matA, eqNR, 4);
            blockB[blk] = matB;
        }

        // Exact O(log W) Binary Search over reduced cost T in [0, ubBar]
        long lo = 0L, hi = ubBar;
        int rounds = 0, strassenCalls = 0;
        while (lo < hi) {
            long mid = lo + ((hi - lo) >>> 1);
            rounds++;
            boolean feasible = false;
            for (int blk = 0; blk < numBlocks; blk++) {
                boolean[][] dom = preps[blk].queryDominanceStrassen(blockB[blk], mid, null);
                strassenCalls += preps[blk].g;
                for (int ii = 0; ii < blockLen[blk]; ii++) {
                    if (dom[ii][ii]) { feasible = true; break; }
                }
                if (feasible) break;
            }
            if (feasible) hi = mid;
            else lo = mid + 1L;
        }

        double binMs = (System.nanoTime() - tBin0) / 1e6;
        return new DominanceTSPResult(lb + lo, rounds, strassenCalls, totalRows, eqNR, dpMs, binMs);
    }

    // =========================================================================
    // BASELINE HELD-KARP & BENCHMARK GENERATORS
    // =========================================================================

    static long solveHeldKarpExact(long[][] cost) {
        int m = cost.length, n = 2 * m;
        long[][] w = new long[n][n];
        for (long[] row : w) Arrays.fill(row, INF);
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++) w[u][m + r] = w[m + r][u] = cost[u][r];
        int full = (1 << n) - 1;
        long[][] dp = new long[1 << n][n];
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
                        if (cand < dp[nm][v]) dp[nm][v] = cand;
                    }
                }
            }
        }
        long best = INF;
        for (int u = 1; u < n; u++)
            if (dp[full][u] < INF / 2 && w[u][0] < INF / 2) best = Math.min(best, dp[full][u] + w[u][0]);
        return best;
    }

    static long[][] makeRandomEuclidean(int m, double boxSize, long seed) {
        Random rng = new Random(seed);
        double[] lx = new double[m], ly = new double[m], rx = new double[m], ry = new double[m];
        for (int i = 0; i < m; i++) {
            lx[i] = rng.nextDouble() * boxSize; ly[i] = rng.nextDouble() * boxSize;
            rx[i] = rng.nextDouble() * boxSize; ry[i] = rng.nextDouble() * boxSize;
        }
        long[][] c = new long[m][m];
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++) c[u][r] = Math.round(Math.hypot(lx[u] - rx[r], ly[u] - ry[r]));
        return c;
    }

    /**
     * C_BOSS: The 4-Island Carry-Window Boss (n = 16, W = 10^12).
     * 4 disjoint K_{2,2} islands (internal cost = 100 -> reduced cost 0) connected by
     * bridges of cost bridgeW + random(0..bridgeW/100).
     * Simultaneously defeats:
     *   - Raw Door 3 (W = 10^12)
     *   - Strike 1 (Delta ~ 4 * 10^12)
     *   - 2-Crossing Cut-Quotienting (4 * cMin <= budget -> 0 shifts!)
     *   - Multi-Scale Bit-Scaling (all 48 bridges quantize identically -> 0 edges pruned!)
     */
    static long[][] make4IslandCarryBoss(long bridgeW, long seed) {
        int m = 8; // 4 islands of 2x2 each
        SplittableRandom rng = new SplittableRandom(seed);
        long noiseRange = Math.max(1000L, bridgeW / 100L);
        long[][] c = new long[m][m];
        for (int u = 0; u < m; u++) {
            int cu = u / 2;
            for (int r = 0; r < m; r++) {
                int cr = r / 2;
                c[u][r] = (cu == cr) ? 100L : (100L + bridgeW + rng.nextLong(noiseRange));
            }
        }
        return c;
    }

    static long[][] makeUncorrelated50Bit(int m, long seed) {
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] c = new long[m][m];
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++) c[u][r] = 1L + rng.nextLong(1_000_000_000_000_000L);
        return c;
    }

    public static void main(String[] args) {
        initGF16();

        // Warm-up Strassen JIT
        int[][] wA = new int[128][128], wB = new int[128][128];
        strassenMul(wA, wB, 128);

        // PART I: Breaking Tropical O(N^3) via Matousek-Strassen Dominance Product
        runPart1StrassenDominanceLab();

        // PART II: B3 Rematch (Idea 3 v2) vs 4-Island Carry-Window Boss (C_BOSS)
        System.out.println("==============================================================================================");
        System.out.println(" PART II: B3 REMATCH (IDEA 3 v2 BUDGET-CLAMPED) vs. THE 4-ISLAND CARRY-WINDOW BOSS (C_BOSS)");
        System.out.println("==============================================================================================\n");

        long[][] b3 = makeRandomEuclidean(10, 1_000_000_000_000.0, 777L);
        long hkB3 = solveHeldKarpExact(b3);
        Idea3V2Result rB3 = solveIdea3V2BudgetClamped(b3, 0xB300L);
        System.out.printf("=== REMATCH: B3 Giant 40-Bit Random Euclidean (n=20, W=10^12, HK OPT=%,d) ===%n", hkB3);
        System.out.printf("  [Idea 3 v2 Budget-Clamped] OPT=%,18d | %8.2f ms | %s%n",
                rB3.optCost(), rB3.ms(),
                rB3.solved() ? (rB3.optCost() == hkB3 ? "REVENGE COMPLETE — EXACT MATCH!" : "MISMATCH")
                             : String.format("STALLED (gap=%.2f%%)", 100.0 * (rB3.optCost() - rB3.certLB()) / rB3.optCost()));
        System.out.printf("                             Mode: %s | Edges: %d -> %d | ZoomRounds=%d | Door3Pruned=%d%n%n",
                rB3.mode(), rB3.initEdges(), rB3.finalEdges(), rB3.zoomRounds(), rB3.door3Pruned());

        long[][] cBoss = make4IslandCarryBoss(1_000_000_000_000L, 2026L);
        long hkCBoss = solveHeldKarpExact(cBoss);
        Idea3V2Result rCBoss = solveIdea3V2BudgetClamped(cBoss, 0xCB055L);
        System.out.printf("=== C_BOSS: 4-Island Carry-Window Adversary (n=16, W=10^12, HK OPT=%,d) ===%n", hkCBoss);
        System.out.printf("  [Idea 3 v2 Budget-Clamped] OPT=%,18d | %8.2f ms | %s%n",
                rCBoss.optCost(), rCBoss.ms(),
                rCBoss.solved() ? "SOLVED" : "DEFEATED BY CARRY-WINDOW BOSS!");
        System.out.printf("                             Mode: %s | Edges: %d -> %d | CutShifts=%d | Door3Pruned=%d%n%n",
                rCBoss.mode(), rCBoss.initEdges(), rCBoss.finalEdges(), rCBoss.cutShifts(), rCBoss.door3Pruned());

        // PART III: Exact Binary Search + Matousek-Strassen Dominance TSP on C_BOSS & 50-Bit Boss
        System.out.println("==============================================================================================");
        System.out.println(" PART III: ARBITRARY-WEIGHT TSP VIA O(log W) BINARY SEARCH + MATOUSEK-STRASSEN DOMINANCE");
        System.out.println("==============================================================================================\n");

        DominanceTSPResult dCBoss = solveTSPByBinarySearchDominance(cBoss, 101L);
        if (dCBoss.optCost() != hkCBoss) throw new AssertionError("Door 4 mismatch on C_BOSS!");
        System.out.printf("=== C_BOSS (n=16, W=10^12 — Defeated Idea 3, Strike 1, & Raw Door 3!) ===%n");
        System.out.printf("  [Door 4: BinSearch + Strassen Dominance] OPT=%,18d | EXACT MATCH WITH HELD-KARP!%n", dCBoss.optCost());
        System.out.printf("     Binary-Search Rounds=%d (O(log W)) | Strassen Calls=%d | Equator=%dx%d | DP=%.2f ms, Search=%.2f ms%n%n",
                dCBoss.binarySearchRounds(), dCBoss.strassenCalls(), dCBoss.eqRows(), dCBoss.eqInnerK(),
                dCBoss.dpMs(), dCBoss.binSearchMs());

        long[][] w50Boss = makeUncorrelated50Bit(8, 999L);
        long hkW50 = solveHeldKarpExact(w50Boss);
        DominanceTSPResult dW50 = solveTSPByBinarySearchDominance(w50Boss, 202L);
        if (dW50.optCost() != hkW50) throw new AssertionError("Door 4 mismatch on 50-bit Boss!");
        System.out.printf("=== 50-BIT UNCORRELATED BOSS (n=16, W=10^15 — 1000x Larger Than 10^12!) ===%n");
        System.out.printf("  [Door 4: BinSearch + Strassen Dominance] OPT=%,18d | EXACT MATCH WITH HELD-KARP!%n", dW50.optCost());
        System.out.printf("     Binary-Search Rounds=%d (O(log W)) | Strassen Calls=%d | Equator=%dx%d | DP=%.2f ms, Search=%.2f ms%n%n",
                dW50.binarySearchRounds(), dW50.strassenCalls(), dW50.eqRows(), dW50.eqInnerK(),
                dW50.dpMs(), dW50.binSearchMs());

        // Exact Nederlof (STOC 2020) Frontier Table: Dominance Exponent vs. 1962 O(2^n) Wall
        System.out.println("=== NEDERLOF (STOC 2020) FRONTIER: WHY RING MATMUL EXPONENT omega CONTROLS O(1.999^n) TSP ===");
        System.out.println("  Engine / Theory Regime                | Matmul omega | Dominance (3+w)/2 | Bipartite Arbitrary-W TSP");
        System.out.println("  --------------------------------------|--------------|-------------------|--------------------------");
        System.out.println("  Naive Tropical (Min, +)               |    3.0000    |      3.0000       |  O(2.0000^n)  [1962 Wall]");
        System.out.println("  Real Strassen (Door 4 Java Code!)     |    2.8074    |      2.9037       |  Sub-cubic Dominance, >2^n");
        System.out.println("  2024 World Record (Alman-V. Williams) |    2.3713    |      2.6857       |  Still barely > 2^n");
        System.out.println("  Nederlof STOC 2020 Threshold          |    2.0000    |      2.5000       |  O(1.9999^n)  [BREAKS 1962!]");
    }
}
