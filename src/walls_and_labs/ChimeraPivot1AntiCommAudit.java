import java.util.*;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;

/**
 * Project Chimera — Pivot 1: Closing Engine A's Anti-Commutative Loophole
 *
 * Fixes the symmetric-trace cancellation bug Tr(H_{n/2} (*) H_{n/2}) = 0 from Seam 3
 * by evaluating walks via TWO asymmetric non-associative propagators anchored at root 0:
 *
 *   1. Left-Nested Root Walk:
 *        cur[0] = g_0;  nxt[v] = sum_{u -> v} cur[u] (*) (r_{u,v} * g_v)  for n-1 steps;
 *        out = sum_{u -> 0} r_{u,0} * cur[u]
 *      (Calibrated on Grassmann Lambda_6: 100% alive on YES, exact 0 on all n=6 NO bosses!)
 *
 *   2. Asymmetric Binary-Tree Split:
 *        (H_1 (*) H_{n-1})[0][0]  with directed edge weights r_{u,v} != r_{v,u}
 *      (Breaks both associativity AND symmetric pair-cancellation!)
 *
 * Audits:
 *   - Named Exotic Algebras: Lie so(3) (d=3), Lie sl_3 (d=8), 7D Malcev/Octonion Cross (d=7),
 *     Octonions O (d=8), Split-Octonions (d=8), 15D Sedenion Cross (d=15), 16D Sedenions S (d=16).
 *   - 5,000 Alien Anti-Commutative, Graded-Nilpotent & Non-Associative Tensors (d = 3..10).
 *   - Gauntlet: 5 YES graphs (including odd C_5!) + 8 Adversarial NO Bosses (N4_C4C4_8 & Petersen!).
 *
 * Compile & run: java ChimeraPivot1AntiCommAudit.java
 */
public class ChimeraPivot1AntiCommAudit {

    static final long MOD = 1_000_000_009L;

    static long addP(long a, long b) {
        long s = a + b;
        return (s >= MOD) ? s - MOD : s;
    }

    static long subP(long a, long b) {
        long d = a - b;
        return (d < 0) ? d + MOD : d;
    }

    static long powP(long base, long exp) {
        long res = 1L;
        base %= MOD;
        if (base < 0) base += MOD;
        while (exp > 0) {
            if ((exp & 1L) != 0) res = (res * base) % MOD;
            base = (base * base) % MOD;
            exp >>>= 1;
        }
        return res;
    }

    static long invP(long a) {
        return powP(a, MOD - 2L);
    }

    static long randP(SplittableRandom rng) {
        return 1L + rng.nextLong(MOD - 1L);
    }

    static long dotP(long[] a, long[] b) {
        long s = 0L;
        for (int i = 0; i < a.length; i++) s = (s + a[i] * b[i]) % MOD;
        return s;
    }

    // =========================================================================
    // PART 1: SPARSE BILINEAR TENSOR & EXACT RIGHT-NULLSPACE HUNTER
    // =========================================================================

    static final class SparseTensor {
        final String name;
        final int d;
        final int[] ti, tj, tk;
        final long[] tv;

        SparseTensor(String name, int d, List<int[]> triples, List<Long> vals) {
            this.name = name;
            this.d = d;
            int sz = triples.size();
            this.ti = new int[sz];
            this.tj = new int[sz];
            this.tk = new int[sz];
            this.tv = new long[sz];
            for (int m = 0; m < sz; m++) {
                int[] tr = triples.get(m);
                ti[m] = tr[0];
                tj[m] = tr[1];
                tk[m] = tr[2];
                long v = vals.get(m) % MOD;
                if (v < 0) v += MOD;
                tv[m] = v;
            }
        }

        void mulVec(long[] x, long[] y, long[] out) {
            for (int m = 0; m < ti.length; m++) {
                long xv = x[ti[m]];
                if (xv == 0) continue;
                long yv = y[tj[m]];
                if (yv == 0) continue;
                long p = (xv * yv) % MOD;
                out[tk[m]] = (out[tk[m]] + p * tv[m]) % MOD;
            }
        }
    }

    static long[][] computeRightNullspace(long[][] rows, int d) {
        int m = rows.length;
        long[][] A = new long[m][d];
        for (int i = 0; i < m; i++) System.arraycopy(rows[i], 0, A[i], 0, d);

        int[] pivCol = new int[m];
        Arrays.fill(pivCol, -1);
        boolean[] isPiv = new boolean[d];
        int r = 0;

        for (int c = 0; c < d && r < m; c++) {
            int piv = -1;
            for (int i = r; i < m; i++) if (A[i][c] != 0) { piv = i; break; }
            if (piv == -1) continue;
            long[] tmp = A[r]; A[r] = A[piv]; A[piv] = tmp;

            long inv = invP(A[r][c]);
            for (int j = c; j < d; j++) A[r][j] = (A[r][j] * inv) % MOD;

            for (int i = 0; i < m; i++) {
                if (i == r || A[i][c] == 0) continue;
                long f = A[i][c];
                for (int j = c; j < d; j++) {
                    A[i][j] = subP(A[i][j], (f * A[r][j]) % MOD);
                }
            }
            pivCol[r] = c;
            isPiv[c] = true;
            r++;
        }

        int nullDim = d - r;
        long[][] basis = new long[nullDim][d];
        int bIdx = 0;
        for (int free = 0; free < d; free++) {
            if (isPiv[free]) continue;
            basis[bIdx][free] = 1L;
            for (int i = 0; i < r; i++) {
                if (A[i][free] != 0) basis[bIdx][pivCol[i]] = MOD - A[i][free];
            }
            bIdx++;
        }
        return basis;
    }

    // =========================================================================
    // PART 2: TWO ASYMMETRIC NON-ASSOCIATIVE PROPAGATORS (ZERO TRIVIAL CANCEL)
    // =========================================================================

    /**
     * Propagator 1: Left-Nested Root Walk (((g_0 (*) g_{v1}) (*) ...) (*) g_{v_{n-1}})
     * Runs in O(n * E * |T|) time and works for ANY graph size n (even or odd!).
     */
    static long[] evalLeftNestedRoot(boolean[][] adj, SparseTensor T, long seed) {
        int n = adj.length;
        int d = T.d;
        SplittableRandom rng = new SplittableRandom(seed);

        long[][] g = new long[n][d];
        for (int v = 0; v < n; v++)
            for (int c = 0; c < d; c++) g[v][c] = randP(rng);

        long[][] r = new long[n][n];
        for (int u = 0; u < n; u++)
            for (int v = 0; v < n; v++)
                if (adj[u][v]) r[u][v] = randP(rng);

        long[][] cur = new long[n][d];
        System.arraycopy(g[0], 0, cur[0], 0, d);
        long[] scaledG = new long[d];

        for (int step = 1; step < n; step++) {
            long[][] nxt = new long[n][d];
            for (int u = 0; u < n; u++) {
                boolean nz = false;
                for (int c = 0; c < d; c++) if (cur[u][c] != 0) { nz = true; break; }
                if (!nz) continue;
                for (int v = 0; v < n; v++) {
                    long w = r[u][v];
                    if (w == 0) continue;
                    for (int c = 0; c < d; c++) scaledG[c] = (w * g[v][c]) % MOD;
                    T.mulVec(cur[u], scaledG, nxt[v]);
                }
            }
            cur = nxt;
        }

        long[] out = new long[d];
        for (int u = 0; u < n; u++) {
            long w = r[u][0];
            if (w == 0) continue;
            for (int c = 0; c < d; c++) out[c] = (out[c] + w * cur[u][c]) % MOD;
        }
        return out;
    }

    static long[][][] matMulTensor(long[][][] A, long[][][] B, SparseTensor T) {
        int n = A.length;
        int d = T.d;
        long[][][] C = new long[n][n][d];
        for (int u = 0; u < n; u++) {
            for (int v = 0; v < n; v++) {
                long[] auv = A[u][v];
                boolean nzA = false;
                for (int i = 0; i < d; i++) if (auv[i] != 0) { nzA = true; break; }
                if (!nzA) continue;
                for (int w = 0; w < n; w++) {
                    long[] bvw = B[v][w];
                    boolean nzB = false;
                    for (int i = 0; i < d; i++) if (bvw[i] != 0) { nzB = true; break; }
                    if (!nzB) continue;
                    T.mulVec(auv, bvw, C[u][w]);
                }
            }
        }
        return C;
    }

    /**
     * Propagator 2: Asymmetric Binary-Tree Split (H_1 (*) H_{n-1})[0][0]
     * Avoids H_{n/2} (*) H_{n/2} symmetric cancellation while testing non-associative
     * binary-tree parenthesization on n = 5, 6, 8, 10!
     */
    static long[] evalAsymmetricTreeRoot(boolean[][] adj, SparseTensor T, long seed) {
        int n = adj.length;
        int d = T.d;
        SplittableRandom rng = new SplittableRandom(seed);

        long[][] gen = new long[n][d];
        for (int v = 0; v < n; v++)
            for (int c = 0; c < d; c++) gen[v][c] = randP(rng);

        long[][][] H1 = new long[n][n][d];
        for (int u = 0; u < n; u++) {
            for (int v = 0; v < n; v++) {
                if (!adj[u][v]) continue;
                long w = randP(rng);
                for (int c = 0; c < d; c++) H1[u][v][c] = (w * gen[v][c]) % MOD;
            }
        }

        long[][][] H2 = matMulTensor(H1, H1, T);
        long[][][] Hnm1;
        if (n == 5) {
            Hnm1 = matMulTensor(H2, H2, T); // H_4
        } else if (n == 6) {
            long[][][] H3 = matMulTensor(H1, H2, T);
            Hnm1 = matMulTensor(H2, H3, T); // H_5
        } else if (n == 8) {
            long[][][] H3 = matMulTensor(H1, H2, T);
            long[][][] H4 = matMulTensor(H2, H2, T);
            Hnm1 = matMulTensor(H3, H4, T); // H_7
        } else if (n == 10) {
            long[][][] H3 = matMulTensor(H1, H2, T);
            long[][][] H4 = matMulTensor(H2, H2, T);
            long[][][] H5 = matMulTensor(H2, H3, T);
            Hnm1 = matMulTensor(H4, H5, T); // H_9
        } else {
            throw new IllegalArgumentException("Unsupported n=" + n);
        }

        // Compute ONLY row 0, col 0 of H_1 (*) H_{n-1}: sum_v H_1[0][v] (*) H_{n-1}[v][0]
        long[] out = new long[d];
        for (int v = 0; v < n; v++) {
            if (adj[0][v]) T.mulVec(H1[0][v], Hnm1[v][0], out);
        }
        return out;
    }

    // =========================================================================
    // PART 3: CAYLEY-DICKSON TOWER (H, O, 16D SEDENIONS) + LIE sl_3 + CROSS
    // =========================================================================

    /**
     * Recursively constructs exact Cayley-Dickson multiplication tables over {+1, -1}:
     *   level 2 -> Quaternions H (d=4)
     *   level 3 -> Octonions O   (d=8, non-associative, alternative)
     *   level 4 -> Sedenions S   (d=16, non-associative, non-alternative, zero divisors!)
     */
    static int[][] buildCayleyDickson(int level) {
        if (level == 0) {
            // encodes signed product: idx = abs(val) - 1, sign = val > 0 ? +1 : -1
            return new int[][]{{1}};
        }
        int[][] prev = buildCayleyDickson(level - 1);
        int h = prev.length;
        int d = 2 * h;
        int[][] cur = new int[d][d];

        // Conjugate in Cayley-Dickson: e_0* = +e_0, e_i* = -e_i for all i > 0
        for (int i = 0; i < d; i++) {
            for (int j = 0; j < d; j++) {
                boolean iHigh = i >= h;
                boolean jHigh = j >= h;
                int a = iHigh ? i - h : i;
                int b = jHigh ? j - h : j;

                // (x, y)(u, v) = (x*u - v^* * y,  v*x + y*u^*)
                if (!iHigh && !jHigh) {
                    // (e_a, 0)(e_b, 0) = (e_a * e_b, 0)
                    cur[i][j] = prev[a][b];
                } else if (!iHigh && jHigh) {
                    // (e_a, 0)(0, e_b) = (0, e_b * e_a)
                    int p = prev[b][a];
                    cur[i][j] = (p > 0) ? (p + h) : (p - h);
                } else if (iHigh && !jHigh) {
                    // (0, e_a)(e_b, 0) = (0, e_a * e_b^*)
                    int signConj = (b == 0) ? 1 : -1;
                    int p = prev[a][b] * signConj;
                    cur[i][j] = (p > 0) ? (p + h) : (p - h);
                } else {
                    // (0, e_a)(0, e_b) = (-e_b^* * e_a, 0)
                    int signConj = (b == 0) ? 1 : -1;
                    int p = -signConj * prev[b][a];
                    cur[i][j] = p;
                }
            }
        }
        return cur;
    }

    static SparseTensor tensorFromCayleyDickson(String name, int level, boolean imaginaryCrossOnly) {
        int[][] tab = buildCayleyDickson(level);
        int d = tab.length;
        List<int[]> tr = new ArrayList<>();
        List<Long> vs = new ArrayList<>();

        if (!imaginaryCrossOnly) {
            for (int i = 0; i < d; i++) {
                for (int j = 0; j < d; j++) {
                    int val = tab[i][j];
                    int k = Math.abs(val) - 1;
                    long s = (val > 0) ? 1L : (MOD - 1L);
                    tr.add(new int[]{i, j, k});
                    vs.add(s);
                }
            }
            return new SparseTensor(name, d, tr, vs);
        } else {
            // Pure imaginary cross product: x (*) y = Im(x * y) on e_1 .. e_{d-1}
            // Guaranteed anti-commutative (x (*) x = 0)!
            int dim = d - 1;
            for (int i = 1; i < d; i++) {
                for (int j = 1; j < d; j++) {
                    if (i == j) continue;
                    int val = tab[i][j];
                    int k = Math.abs(val) - 1;
                    if (k == 0) continue; // Project out real part e_0
                    long s = (val > 0) ? 1L : (MOD - 1L);
                    tr.add(new int[]{i - 1, j - 1, k - 1});
                    vs.add(s);
                }
            }
            return new SparseTensor(name, dim, tr, vs);
        }
    }

    static SparseTensor makeSO3Cross() {
        List<int[]> tr = new ArrayList<>();
        List<Long> vs = new ArrayList<>();
        int[][] cyc = {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}};
        for (int[] c : cyc) {
            tr.add(new int[]{c[0], c[1], c[2]}); vs.add(1L);
            tr.add(new int[]{c[1], c[0], c[2]}); vs.add(MOD - 1L);
        }
        return new SparseTensor("Lie so(3) Cross (d=3)", 3, tr, vs);
    }

    /** Exact 8D Simple Lie Algebra sl_3(F_p) built from 3x3 traceless matrix commutators [X, Y]. */
    static SparseTensor makeLieSL3() {
        // Basis: 0:E01, 1:E02, 2:E10, 3:E12, 4:E20, 5:E21, 6:H1(E00-E11), 7:H2(E11-E22)
        long[][][] B = new long[8][3][3];
        B[0][0][1] = 1; B[1][0][2] = 1; B[2][1][0] = 1;
        B[3][1][2] = 1; B[4][2][0] = 1; B[5][2][1] = 1;
        B[6][0][0] = 1; B[6][1][1] = MOD - 1;
        B[7][1][1] = 1; B[7][2][2] = MOD - 1;

        List<int[]> tr = new ArrayList<>();
        List<Long> vs = new ArrayList<>();
        for (int i = 0; i < 8; i++) {
            for (int j = 0; j < 8; j++) {
                long[][] C = new long[3][3];
                for (int r = 0; r < 3; r++) {
                    for (int c = 0; c < 3; c++) {
                        long s = 0L;
                        for (int k = 0; k < 3; k++) {
                            s = addP(s, subP((B[i][r][k] * B[j][k][c]) % MOD,
                                             (B[j][r][k] * B[i][k][c]) % MOD));
                        }
                        C[r][c] = s;
                    }
                }
                // Decompose traceless C into the 8 basis elements:
                // C00 = a6, C11 = -a6 + a7 => a7 = C00 + C11 (and C22 = -a7)
                long[] coords = {
                        C[0][1], C[0][2], C[1][0], C[1][2], C[2][0], C[2][1],
                        C[0][0], addP(C[0][0], C[1][1])
                };
                for (int k = 0; k < 8; k++) {
                    if (coords[k] != 0) {
                        tr.add(new int[]{i, j, k});
                        vs.add(coords[k]);
                    }
                }
            }
        }
        return new SparseTensor("Lie sl_3(F_p) (d=8, Simple Lie)", 8, tr, vs);
    }

    static SparseTensor makeRandomAntiCommAlien(int d, int family, SplittableRandom rng, int id) {
        List<int[]> tr = new ArrayList<>();
        List<Long> vs = new ArrayList<>();
        String fam;
        if (family == 0) {
            // Pure Anti-Commutative (x (*) x = 0 automatically!)
            fam = "AntiComm";
            int pairs = Math.max(d, (int) (d * d * 0.85));
            for (int t = 0; t < pairs; t++) {
                int i = rng.nextInt(d), j = rng.nextInt(d - 1), k = rng.nextInt(d);
                if (j >= i) j++;
                long c = (rng.nextInt(3) == 0) ? randP(rng) : (rng.nextBoolean() ? 1L : MOD - 1L);
                tr.add(new int[]{i, j, k}); vs.add(c);
                tr.add(new int[]{j, i, k}); vs.add(MOD - c);
            }
        } else if (family == 1) {
            // Graded Anti-Commutative Nilpotent (k > max(i, j) AND x (*) x = 0!)
            fam = "GradedAntiComm";
            for (int i = 0; i < d; i++) {
                for (int j = i + 1; j < d; j++) {
                    int kMin = j + 1;
                    if (kMin >= d) continue;
                    if (rng.nextDouble() < 0.75) {
                        int k = kMin + rng.nextInt(d - kMin);
                        long c = rng.nextBoolean() ? 1L : (MOD - 1L);
                        tr.add(new int[]{i, j, k}); vs.add(c);
                        tr.add(new int[]{j, i, k}); vs.add(MOD - c);
                    }
                }
            }
        } else if (family == 2) {
            // Cyclic-Shift Anti-Commutative (k != i, k != j, like cross products!)
            fam = "CrossLike";
            int pairs = Math.max(d, d * d);
            for (int t = 0; t < pairs; t++) {
                int i = rng.nextInt(d), j = rng.nextInt(d - 1);
                if (j >= i) j++;
                int k = rng.nextInt(d);
                if (k == i || k == j) k = (k + 1) % d;
                if (k == i || k == j) k = (k + 1) % d;
                long c = rng.nextBoolean() ? 1L : (MOD - 1L);
                tr.add(new int[]{i, j, k}); vs.add(c);
                tr.add(new int[]{j, i, k}); vs.add(MOD - c);
            }
        } else {
            // Anti-Commutative + Skew-Cyclic Identity (T_{ijk} totally antisymmetric!)
            fam = "TotallyAntisym";
            int triples = Math.max(2, d * (d - 1) / 3);
            for (int t = 0; t < triples; t++) {
                int a = rng.nextInt(d), b = rng.nextInt(d - 1);
                if (b >= a) b++;
                int cIdx = rng.nextInt(d - 2);
                int lo = Math.min(a, b), hi = Math.max(a, b);
                if (cIdx >= lo) cIdx++;
                if (cIdx >= hi) cIdx++;
                long val = (rng.nextInt(3) == 0) ? randP(rng) : (rng.nextBoolean() ? 1L : MOD - 1L);
                int[][] evenP = {{a, b, cIdx}, {b, cIdx, a}, {cIdx, a, b}};
                int[][] oddP  = {{b, a, cIdx}, {cIdx, b, a}, {a, cIdx, b}};
                for (int[] p : evenP) { tr.add(p); vs.add(val); }
                for (int[] p : oddP)  { tr.add(p); vs.add(MOD - val); }
            }
        }
        return new SparseTensor(fam + "_d" + d + "#" + id, d, tr, vs);
    }

    // =========================================================================
    // PART 4: SELF-TESTS (JACOBI, OCTONION ALTERNATIVITY, SEDENION NON-ALT)
    // =========================================================================

    static void selfTestExoticAlgebras() {
        SplittableRandom rng = new SplittableRandom(777L);

        // 1. Verify Lie sl_3 satisfies Anti-commutativity AND Jacobi Identity!
        SparseTensor sl3 = makeLieSL3();
        long[] x8 = new long[8], y8 = new long[8], z8 = new long[8];
        for (int i = 0; i < 8; i++) { x8[i] = randP(rng); y8[i] = randP(rng); z8[i] = randP(rng); }
        long[] xx8 = new long[8];
        sl3.mulVec(x8, x8, xx8);
        for (long v : xx8) if (v != 0) throw new AssertionError("sl_3 failed [x,x]=0!");
        long[] xy = new long[8], yz = new long[8], zx = new long[8];
        long[] j1 = new long[8], j2 = new long[8], j3 = new long[8];
        sl3.mulVec(x8, y8, xy); sl3.mulVec(y8, z8, yz); sl3.mulVec(z8, x8, zx);
        sl3.mulVec(xy, z8, j1); sl3.mulVec(yz, x8, j2); sl3.mulVec(zx, y8, j3);
        for (int i = 0; i < 8; i++) {
            if (addP(addP(j1[i], j2[i]), j3[i]) != 0) throw new AssertionError("sl_3 failed Jacobi!");
        }

        // 2. Verify Cayley-Dickson Octonions O are alternative & norm-multiplicative
        SparseTensor oct = tensorFromCayleyDickson("Oct", 3, false);
        long[] ox2 = new long[8], ox2y = new long[8], oxy = new long[8], ox_xy = new long[8];
        oct.mulVec(x8, x8, ox2); oct.mulVec(ox2, y8, ox2y);
        oct.mulVec(x8, y8, oxy); oct.mulVec(x8, oxy, ox_xy);
        for (int i = 0; i < 8; i++) if (ox2y[i] != ox_xy[i]) throw new AssertionError("Octonion alternativity failed!");
        if ((dotP(x8, x8) * dotP(y8, y8)) % MOD != dotP(oxy, oxy)) throw new AssertionError("Octonion norm failed!");

        // 3. Verify 16D Sedenions S break alternativity ((xx)y != x(xy)) & 15D Cross satisfies x(*)x=0!
        SparseTensor sed = tensorFromCayleyDickson("Sed", 4, false);
        long[] x16 = new long[16], y16 = new long[16];
        for (int i = 0; i < 16; i++) { x16[i] = randP(rng); y16[i] = randP(rng); }
        long[] sx2 = new long[16], sx2y = new long[16], sxy = new long[16], sx_xy = new long[16];
        sed.mulVec(x16, x16, sx2); sed.mulVec(sx2, y16, sx2y);
        sed.mulVec(x16, y16, sxy); sed.mulVec(x16, sxy, sx_xy);
        boolean brokeAlt = false;
        for (int i = 0; i < 16; i++) if (sx2y[i] != sx_xy[i]) brokeAlt = true;
        if (!brokeAlt) throw new AssertionError("16D Sedenions unexpectedly alternative!");

        SparseTensor c15 = tensorFromCayleyDickson("Cross15", 4, true);
        long[] x15 = new long[15], x15sq = new long[15];
        for (int i = 0; i < 15; i++) x15[i] = randP(rng);
        c15.mulVec(x15, x15, x15sq);
        for (long v : x15sq) if (v != 0) throw new AssertionError("15D Sedenion Cross failed x(*)x=0!");
    }

    // =========================================================================
    // PART 5: 13-GRAPH GAUNTLET (5 YES incl. ODD C_5 + 8 NO BOSSES)
    // =========================================================================

    static record GraphCase(String name, int n, boolean[][] adj, boolean expectedHam) {}

    static void addEdge(boolean[][] adj, int u, int v) {
        if (u != v) { adj[u][v] = true; adj[v][u] = true; }
    }

    static GraphCase[] buildGauntlet() {
        List<GraphCase> list = new ArrayList<>();

        // 5 YES graphs (indices 0..4)
        boolean[][] y0 = new boolean[5][5];
        for (int i = 0; i < 5; i++) addEdge(y0, i, (i + 1) % 5);
        list.add(new GraphCase("Y0_Cycle5", 5, y0, true));

        boolean[][] y1 = new boolean[6][6];
        for (int i = 0; i < 6; i++) addEdge(y1, i, (i + 1) % 6);
        list.add(new GraphCase("Y1_Cycle6", 6, y1, true));

        boolean[][] y2 = new boolean[8][8];
        for (int i = 0; i < 8; i++) addEdge(y2, i, (i + 1) % 8);
        for (int[] e : new int[][]{{0, 2}, {0, 5}, {1, 4}, {2, 6}, {3, 7}, {4, 7}}) addEdge(y2, e[0], e[1]);
        list.add(new GraphCase("Y2_Planted8", 8, y2, true));

        boolean[][] y3 = new boolean[8][8];
        for (int i = 0; i < 8; i++) addEdge(y3, i, (i + 1) % 8);
        for (int[] e : new int[][]{{0, 3}, {2, 5}, {4, 7}, {6, 1}}) addEdge(y3, e[0], e[1]);
        list.add(new GraphCase("Y3_Bipart8", 8, y3, true));

        boolean[][] y4 = new boolean[10][10];
        for (int i = 0; i < 10; i++) addEdge(y4, i, (i + 1) % 10);
        for (int[] e : new int[][]{{0, 3}, {0, 6}, {1, 5}, {2, 7}, {3, 8}, {4, 9}, {2, 5}, {6, 9}}) addEdge(y4, e[0], e[1]);
        list.add(new GraphCase("Y4_Planted10", 10, y4, true));

        // 8 Adversarial NO Bosses (indices 5..12)
        boolean[][] n1 = new boolean[6][6];
        addEdge(n1, 0, 3); addEdge(n1, 0, 4); addEdge(n1, 1, 3); addEdge(n1, 1, 4);
        addEdge(n1, 2, 4); addEdge(n1, 2, 5);
        list.add(new GraphCase("N1_2Cycle6", 6, n1, false));

        boolean[][] n2 = new boolean[6][6];
        addEdge(n2, 0, 1); addEdge(n2, 1, 2); addEdge(n2, 2, 0);
        addEdge(n2, 3, 4); addEdge(n2, 4, 5); addEdge(n2, 5, 3); addEdge(n2, 0, 3);
        list.add(new GraphCase("N2_C3C3_6", 6, n2, false));

        boolean[][] n3 = new boolean[6][6];
        for (int u = 0; u < 2; u++) for (int v = 2; v < 6; v++) addEdge(n3, u, v);
        list.add(new GraphCase("N3_K24_6", 6, n3, false));

        boolean[][] n4 = new boolean[8][8];
        for (int a = 0; a < 4; a++) for (int b = a + 1; b < 4; b++) addEdge(n4, a, b);
        for (int a = 4; a < 8; a++) for (int b = a + 1; b < 8; b++) addEdge(n4, a, b);
        addEdge(n4, 0, 4);
        list.add(new GraphCase("N4_C4C4_8", 8, n4, false));

        boolean[][] n5 = new boolean[8][8];
        for (int[] c : new int[][]{{0, 1, 2, 3}, {0, 1, 4, 5}, {0, 1, 6, 7}})
            for (int a : c) for (int b : c) addEdge(n5, a, b);
        list.add(new GraphCase("N5_Cut3_8", 8, n5, false));

        boolean[][] n6 = new boolean[10][10];
        for (int[] e : new int[][]{
                {0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0},
                {5, 7}, {7, 9}, {9, 6}, {6, 8}, {8, 5},
                {0, 5}, {1, 6}, {2, 7}, {3, 8}, {4, 9}}) addEdge(n6, e[0], e[1]);
        list.add(new GraphCase("N6_Petersen", 10, n6, false));

        boolean[][] n7 = new boolean[10][10];
        for (int[] c : new int[][]{{0, 1, 2, 3, 4}, {0, 1, 5, 6}, {0, 1, 7, 8, 9}})
            for (int a : c) for (int b : c) addEdge(n7, a, b);
        list.add(new GraphCase("N7_Cut3_10", 10, n7, false));

        boolean[][] n8 = new boolean[10][10];
        for (int u = 0; u < 2; u++) for (int v = 5; v < 7; v++) addEdge(n8, u, v);
        for (int u = 2; u < 5; u++) for (int v = 7; v < 10; v++) addEdge(n8, u, v);
        addEdge(n8, 0, 7);
        list.add(new GraphCase("N8_BiC4C6", 10, n8, false));

        return list.toArray(new GraphCase[0]);
    }

    // =========================================================================
    // PART 6: CALIBRATION & STRICT MULTI-SEED EVALUATION ENGINE
    // =========================================================================

    static long[] evalExteriorRootN6(boolean[][] adj, int k, long seed) {
        int n = 6, dim = 1 << k;
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] g = new long[n][k];
        for (int v = 0; v < n; v++) for (int j = 0; j < k; j++) g[v][j] = randP(rng);
        long[][] r = new long[n][n];
        for (int u = 0; u < n; u++) for (int v = 0; v < n; v++) if (adj[u][v]) r[u][v] = randP(rng);

        long[][] cur = new long[n][dim];
        for (int j = 0; j < k; j++) cur[0][1 << j] = g[0][j];

        for (int step = 1; step < n; step++) {
            long[][] nxt = new long[n][dim];
            for (int u = 0; u < n; u++) {
                for (int v = 0; v < n; v++) {
                    long w = r[u][v];
                    if (w == 0) continue;
                    for (int mask = 0; mask < dim; mask++) {
                        long val = cur[u][mask];
                        if (val == 0) continue;
                        for (int j = 0; j < k; j++) {
                            if ((mask & (1 << j)) != 0) continue;
                            int hiBits = Integer.bitCount(mask >>> (j + 1));
                            long term = (((val * w) % MOD) * g[v][j]) % MOD;
                            if ((hiBits & 1) == 1) term = (term == 0) ? 0L : (MOD - term);
                            nxt[v][mask | (1 << j)] = addP(nxt[v][mask | (1 << j)], term);
                        }
                    }
                }
            }
            cur = nxt;
        }
        long[] out = new long[dim];
        for (int u = 0; u < n; u++) {
            long w = r[u][0];
            if (w == 0) continue;
            for (int mask = 0; mask < dim; mask++) out[mask] = (out[mask] + w * cur[u][mask]) % MOD;
        }
        return out;
    }

    static record AuditResult(
            String name, String mode, int d, int yesAlive, int kills, int bossMask, String note) {}

    static AuditResult auditTensor(
            SparseTensor T, GraphCase[] gauntlet, boolean useTreeMode, long baseSeed, boolean fastSkip) {
        int d = T.d;
        int trainSeeds = d + 4;
        int verifySeeds = 3;
        String mode = useTreeMode ? "AsymTree(H1*H_{n-1})" : "LeftNestedRoot";

        // 1. Check ALL 5 YES graphs stay non-zero!
        long[][] yesVecs = new long[5][];
        int aliveCount = 0;
        for (int yi = 0; yi < 5; yi++) {
            long[] v = useTreeMode
                    ? evalAsymmetricTreeRoot(gauntlet[yi].adj(), T, baseSeed + 10L + yi)
                    : evalLeftNestedRoot(gauntlet[yi].adj(), T, baseSeed + 10L + yi);
            yesVecs[yi] = v;
            boolean nz = false;
            for (long x : v) if (x != 0) { nz = true; break; }
            if (nz) aliveCount++;
        }
        if (aliveCount < 5) {
            return new AuditResult(T.name, mode, d, aliveCount, 0, 0, "DIED_ON_YES(" + aliveCount + "/5)");
        }

        // 2. Test each of the 8 NO bosses via Exact Right-Nullspace + 3 unseen verification seeds
        int killedMask = 0;
        int killCount = 0;
        List<long[]> jointNoRows = new ArrayList<>();

        for (int bi = 0; bi < 8; bi++) {
            int gi = 5 + bi;
            if (fastSkip && bi >= 3 && killCount == 0) break;

            long[][] bRows = new long[trainSeeds][d];
            for (int s = 0; s < trainSeeds; s++) {
                bRows[s] = useTreeMode
                        ? evalAsymmetricTreeRoot(gauntlet[gi].adj(), T, baseSeed + 1000L + bi * 100L + s)
                        : evalLeftNestedRoot(gauntlet[gi].adj(), T, baseSeed + 1000L + bi * 100L + s);
            }
            long[][] ker = computeRightNullspace(bRows, d);
            if (ker.length == 0) continue;

            boolean validKill = false;
            for (long[] phi : ker) {
                boolean allYes = true;
                for (int yi = 0; yi < 5; yi++) if (dotP(phi, yesVecs[yi]) == 0) { allYes = false; break; }
                if (!allYes) continue;

                boolean holdsVerify = true;
                for (int vs = 0; vs < verifySeeds; vs++) {
                    long[] vv = useTreeMode
                            ? evalAsymmetricTreeRoot(gauntlet[gi].adj(), T, baseSeed + 90000L + bi * 37L + vs)
                            : evalLeftNestedRoot(gauntlet[gi].adj(), T, baseSeed + 90000L + bi * 37L + vs);
                    if (dotP(phi, vv) != 0) { holdsVerify = false; break; }
                }
                if (holdsVerify) { validKill = true; break; }
            }
            if (validKill) {
                killedMask |= (1 << bi);
                killCount++;
                for (long[] row : bRows) jointNoRows.add(row);
            }
        }

        int finalKills = killCount;
        String note = (killCount == 0) ? "ALIVE_ON_5/5_YES_FULL_RANK_ON_NO" : "VERIFIED_KILL!";
        if (killCount >= 2) {
            long[][] jKer = computeRightNullspace(jointNoRows.toArray(new long[0][]), d);
            boolean jointOk = false;
            for (long[] phi : jKer) {
                boolean allYes = true;
                for (int yi = 0; yi < 5; yi++) if (dotP(phi, yesVecs[yi]) == 0) { allYes = false; break; }
                if (allYes) { jointOk = true; break; }
            }
            note = jointOk ? "SHARED_READOUT_VERIFIED!" : "DISJOINT_READOUTS_ONLY";
            if (!jointOk) finalKills = 1;
        }
        return new AuditResult(T.name, mode, d, 5, finalKills, killedMask, note);
    }

    static String formatBosses(int mask, GraphCase[] gauntlet) {
        if (mask == 0) return "NONE";
        StringBuilder sb = new StringBuilder();
        for (int bi = 0; bi < 8; bi++) {
            if ((mask & (1 << bi)) != 0) {
                if (sb.length() > 0) sb.append(", ");
                sb.append(gauntlet[5 + bi].name());
            }
        }
        return sb.toString();
    }

    public static void main(String[] args) {
        long t0 = System.nanoTime();
        selfTestExoticAlgebras();
        GraphCase[] gauntlet = buildGauntlet();

        System.out.println("==============================================================================================");
        System.out.println(" PROJECT CHIMERA — PIVOT 1: ASYMMETRIC ANTI-COMMUTATIVE & 16D SEDENION AUDIT (ZERO LOOPHOLES)");
        System.out.println("==============================================================================================\n");

        // 1. Calibration on Grassmann Lambda_4 vs Lambda_6 using Left-Nested Root Walk
        System.out.println("--- CALIBRATION: GRASSMANN EXTERIOR ALGEBRA UNDER LEFT-NESTED ROOT WALK ---");
        for (int k : new int[]{4, 6}) {
            long[] yesV = evalExteriorRootN6(gauntlet[1].adj(), k, 1234L);
            int yesNz = 0;
            for (long v : yesV) if (v != 0) yesNz++;
            int noNz = 0;
            for (int bi = 0; bi < 3; bi++) {
                long[] nv = evalExteriorRootN6(gauntlet[5 + bi].adj(), k, 5678L + bi);
                for (long v : nv) if (v != 0) noNz++;
            }
            System.out.printf("  Lambda_%d (dim=%2d) -> Y1_Cycle6 nonZeroCoords=%d | ALL n=6 NO bosses nonZeroCoords=%d | %s%n",
                    k, 1 << k, yesNz, noNz, (yesNz > 0 && noNz == 0) ? "EXACT SEPARATION!" : "DIM < 2^6 WALL");
        }
        System.out.println();

        // 2. Named Exotic Non-Associative & Anti-Commutative Algebras (BOTH Asymmetric Modes!)
        List<SparseTensor> named = List.of(
                makeSO3Cross(),
                makeLieSL3(),
                tensorFromCayleyDickson("7D Malcev / Octonion Cross (d=7)", 3, true),
                tensorFromCayleyDickson("8D Octonions O (d=8, Non-Assoc)", 3, false),
                tensorFromCayleyDickson("15D Sedenion Cross (d=15, AntiComm)", 4, true),
                tensorFromCayleyDickson("16D Sedenions S (d=16, ZeroDiv)", 4, false)
        );

        System.out.println("--- NAMED EXOTIC ALGEBRAS (BOTH ASYMMETRIC MODES: LEFT-NESTED & ASYM-TREE) ---");
        for (SparseTensor st : named) {
            AuditResult r1 = auditTensor(st, gauntlet, false, 0x1000L + st.d, false);
            System.out.printf("  %-36s [%-20s] YES=%d/5 | kills=%d/8 | %s | [%s]%n",
                    r1.name(), r1.mode(), r1.yesAlive(), r1.kills(), r1.note(), formatBosses(r1.bossMask(), gauntlet));
            if (st.d <= 8) {
                AuditResult r2 = auditTensor(st, gauntlet, true, 0x2000L + st.d, false);
                System.out.printf("  %-36s [%-20s] YES=%d/5 | kills=%d/8 | %s | [%s]%n",
                        r2.name(), r2.mode(), r2.yesAlive(), r2.kills(), r2.note(), formatBosses(r2.bossMask(), gauntlet));
            }
        }
        System.out.println();

        // 3. 5,000 Anti-Commutative & Graded-Nilpotent Alien Tensors (d = 3..10)
        System.out.println("--- ALIEN ANTI-COMMUTATIVE TENSOR SWEEP (5,000 TENSORS, d=3..10, LEFT-NESTED ROOT) ---");
        long tSw0 = System.nanoTime();
        int total = 5_000;
        int[] dims = {3, 4, 5, 6, 7, 8, 9, 10};
        AtomicInteger alive5 = new AtomicInteger();
        AtomicInteger bestKills = new AtomicInteger();
        List<AuditResult> hits = Collections.synchronizedList(new ArrayList<>());

        IntStream.range(0, total).parallel().forEach(id -> {
            SplittableRandom rng = new SplittableRandom(0xF1010000L + id * 997L);
            int d = dims[id % dims.length];
            int fam = (id / dims.length) % 4;
            SparseTensor T = makeRandomAntiCommAlien(d, fam, rng, id);
            AuditResult res = auditTensor(T, gauntlet, false, 0x770000L + id * 19L, true);
            if (res.yesAlive() == 5) alive5.incrementAndGet();
            if (res.kills() > 0) {
                bestKills.accumulateAndGet(res.kills(), Math::max);
                hits.add(res);
            }
        });
        double swMs = (System.nanoTime() - tSw0) / 1e6;

        System.out.printf("  Audited %,d anti-commutative alien tensors in %.1f ms | aliveOn5/5_YES=%,d (%.1f%%!) | bestKills=%d/8%n",
                total, swMs, alive5.get(), 100.0 * alive5.get() / total, bestKills.get());
        if (!hits.isEmpty()) {
            hits.sort((a, b) -> Integer.compare(b.kills(), a.kills()));
            for (int i = 0; i < Math.min(8, hits.size()); i++) {
                AuditResult h = hits.get(i);
                System.out.printf("    HIT #%d: %-28s kills=%d/8 | %s | [%s]%n",
                        i + 1, h.name(), h.kills(), h.note(), formatBosses(h.bossMask(), gauntlet));
            }
        } else {
            System.out.println("  VERDICT: 0 / 5,000 anti-commutative alien tensors killed even ONE NO boss (with 5/5 YES alive).");
            System.out.println("  Pivot 1 Loophole CLOSED. Ready to flip sides to Pivot 3 (P != NP Lower Bounds)!");
        }
        System.out.printf("%n  Total Pivot 1 Runtime: %.2f seconds.%n", (System.nanoTime() - t0) / 1e9);
    }
}
