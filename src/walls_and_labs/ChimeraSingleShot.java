import java.util.*;

public class ChimeraSingleShot {

    // Irreducible pentanomial for GF(2^32): x^32 + x^7 + x^3 + x^2 + 1
    static final int GF_POLY = 0x8D;

    static int gfMul(int a, int b) {
        int res = 0;
        while (b != 0) {
            if ((b & 1) != 0) res ^= a;
            int carry = a & 0x80000000;
            a <<= 1;
            if (carry != 0) a ^= GF_POLY;
            b >>>= 1;
        }
        return res;
    }

    static int gfInv(int a) {
        int res = 1;
        int sq = a;
        for (int i = 0; i < 31; i++) {
            sq = gfMul(sq, sq);
            res = gfMul(res, sq);
        }
        return res;
    }

    static int randNonZero(SplittableRandom rng) {
        int v = rng.nextInt();
        return (v == 0) ? 1 : v;
    }

    static int detGF(int[][] mat) {
        int n = mat.length;
        int det = 1;
        for (int col = 0; col < n; col++) {
            int piv = -1;
            for (int r = col; r < n; r++) {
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
            det = gfMul(det, pVal);
            int invP = gfInv(pVal);
            for (int r = col + 1; r < n; r++) {
                int factor = mat[r][col];
                if (factor != 0) {
                    int mult = gfMul(factor, invP);
                    for (int c = col; c < n; c++) {
                        mat[r][c] ^= gfMul(mult, mat[col][c]);
                    }
                }
            }
        }
        return det;
    }

    static boolean computeCofactors(
            int[][] mat, int rows, int cols,
            int[] cofactors, int[] pivotColForRow, boolean[] isPivotCol) {
        Arrays.fill(isPivotCol, false);
        int prodPivots = 1;
        int r = 0;

        for (int col = 0; col < cols && r < rows; col++) {
            int piv = -1;
            for (int i = r; i < rows; i++) {
                if (mat[i][col] != 0) {
                    piv = i;
                    break;
                }
            }
            if (piv == -1) continue;

            int[] tmp = mat[r];
            mat[r] = mat[piv];
            mat[piv] = tmp;

            int pVal = mat[r][col];
            prodPivots = gfMul(prodPivots, pVal);
            int invP = gfInv(pVal);

            int[] rowR = mat[r];
            for (int c = col; c < cols; c++) {
                rowR[c] = gfMul(rowR[c], invP);
            }

            for (int i = 0; i < rows; i++) {
                if (i == r) continue;
                int factor = mat[i][col];
                if (factor != 0) {
                    int[] rowI = mat[i];
                    for (int c = col; c < cols; c++) {
                        rowI[c] ^= gfMul(factor, rowR[c]);
                    }
                }
            }
            pivotColForRow[r] = col;
            isPivotCol[col] = true;
            r++;
        }

        if (r < rows) return false;

        int freeCol = -1;
        for (int col = 0; col < cols; col++) {
            if (!isPivotCol[col]) {
                freeCol = col;
                break;
            }
        }

        cofactors[freeCol] = prodPivots;
        for (int i = 0; i < rows; i++) {
            cofactors[pivotColForRow[i]] = gfMul(prodPivots, mat[i][freeCol]);
        }
        return true;
    }

    static record EngineResult(boolean detected, int digest, String note, double ms) {}

    // =========================================================================
    // GROUND TRUTH: EXACT CHIMERA GF(2^32) — 3^(m-1) MATRICES
    // =========================================================================

    static EngineResult solveExactChimera(boolean[][] biAdj, long seed) {
        long t0 = System.nanoTime();
        int m = biAdj.length;
        SplittableRandom rng = new SplittableRandom(seed);

        int[][] x = new int[m][m];
        int[][] y = new int[m][m];
        for (int u = 0; u < m; u++) {
            for (int v = 0; v < m; v++) {
                if (biAdj[u][v]) {
                    x[u][v] = randNonZero(rng);
                    y[u][v] = randNonZero(rng);
                }
            }
        }

        int totalCombos = 1;
        for (int i = 0; i < m - 1; i++) totalCombos *= 3;

        int[][] mat = new int[m - 1][m];
        int[] cof = new int[m];
        int[] piv = new int[m - 1];
        boolean[] isPiv = new boolean[m];

        int digest = 0;
        for (int idx = 0; idx < totalCombos; idx++) {
            int tmp = idx;
            for (int u = 1; u < m; u++) {
                int choice = tmp % 3;
                tmp /= 3;
                int[] row = mat[u - 1];
                if (choice == 0) {
                    System.arraycopy(x[u], 0, row, 0, m);
                } else if (choice == 1) {
                    System.arraycopy(y[u], 0, row, 0, m);
                } else {
                    for (int v = 0; v < m; v++) row[v] = x[u][v] ^ y[u][v];
                }
            }
            if (!computeCofactors(mat, m - 1, m, cof, piv, isPiv)) continue;

            for (int a = 0; a < m; a++) {
                if (!biAdj[0][a] || cof[a] == 0) continue;
                for (int b = a + 1; b < m; b++) {
                    if (!biAdj[0][b] || cof[b] == 0) continue;
                    int pairW = gfMul(x[0][a], y[0][b]) ^ gfMul(y[0][a], x[0][b]);
                    digest ^= gfMul(pairW, gfMul(cof[a], cof[b]));
                }
            }
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        return new EngineResult(digest != 0, digest, totalCombos + " matrices", ms);
    }

    // =========================================================================
    // ATTEMPT 1: SINGLE SCALAR MATRIX (LOOP = 1, O(m^3))
    // Kills all cycles of length >= 4 automatically, but 2-cycles (M[u][v]^2) survive!
    // =========================================================================

    static EngineResult solveAttempt1SingleScalar(boolean[][] biAdj, long seed) {
        long t0 = System.nanoTime();
        int m = biAdj.length;
        SplittableRandom rng = new SplittableRandom(seed);

        int[] x0 = new int[m];
        int[] y0 = new int[m];
        for (int v = 0; v < m; v++) {
            if (biAdj[0][v]) {
                x0[v] = randNonZero(rng);
                y0[v] = randNonZero(rng);
            }
        }

        int[][] mat = new int[m - 1][m];
        for (int u = 1; u < m; u++) {
            for (int v = 0; v < m; v++) {
                if (biAdj[u][v]) mat[u - 1][v] = randNonZero(rng);
            }
        }

        int[] cof = new int[m];
        int[] piv = new int[m - 1];
        boolean[] isPiv = new boolean[m];
        int digest = 0;
        if (computeCofactors(mat, m - 1, m, cof, piv, isPiv)) {
            for (int a = 0; a < m; a++) {
                if (!biAdj[0][a] || cof[a] == 0) continue;
                for (int b = a + 1; b < m; b++) {
                    if (!biAdj[0][b] || cof[b] == 0) continue;
                    int pairW = gfMul(x0[a], y0[b]) ^ gfMul(y0[a], x0[b]);
                    digest ^= gfMul(pairW, gfMul(cof[a], cof[b]));
                }
            }
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        return new EngineResult(digest != 0, digest, "1 matrix, O(m^3)", ms);
    }

    // =========================================================================
    // ATTEMPT 2: SINGLE 2m x 2m RANK-1 BLOCK MATRIX (LOOP = 1, O(m^3))
    // Each edge becomes a rank-1 2x2 block W_{u,v} = p_{u,v} * q_{u,v}^T.
    // Because det(W_{u,v}) = 0, ALL 2-cycles die in ONE pass --
    // BUT disconnected cycles of length >= 4 stop canceling!
    // =========================================================================

    static EngineResult solveAttempt2Rank1BlockDet(boolean[][] biAdj, long seed) {
        long t0 = System.nanoTime();
        int m = biAdj.length;
        SplittableRandom rng = new SplittableRandom(seed);
        int[][] mat = new int[2 * m][2 * m];

        for (int u = 0; u < m; u++) {
            for (int v = 0; v < m; v++) {
                if (!biAdj[u][v]) continue;
                int p0 = randNonZero(rng);
                int p1 = randNonZero(rng);
                int q0 = randNonZero(rng);
                int q1 = randNonZero(rng);
                mat[2 * u][2 * v]         = gfMul(p0, q0);
                mat[2 * u][2 * v + 1]     = gfMul(p0, q1);
                mat[2 * u + 1][2 * v]     = gfMul(p1, q0);
                mat[2 * u + 1][2 * v + 1] = gfMul(p1, q1);
            }
        }

        int digest = detGF(mat);
        double ms = (System.nanoTime() - t0) / 1e6;
        return new EngineResult(digest != 0, digest, "1 block-matrix, O(m^3)", ms);
    }

    // =========================================================================
    // ATTEMPT 3: SINGLE MATRIX OVER COMMUTATIVE NILPOTENT RING
    // R_k = GF(2^32)[eps_0, ..., eps_{k-1}] / (eps_i^2 = 0)
    // Every edge weight is degree-1 -> w^2 = 0 (2-cycles die) AND char-2
    // commutativity kills >=4-cycles in ONE matrix!
    // Watch the exact Pigeonhole Wall: fails if k < 2(m-1), succeeds at k = 2(m-1),
    // forcing ring dimension dim(R_k) = 2^(2m-2) = 2^(n-2).
    // =========================================================================

    static void accumNilpotentCofactor(
            boolean[][] biAdj, int[][][] M, int m, int k,
            int u, int usedCols, int skipCol,
            int[] curPoly, int[] outPoly) {
        if (u == m) {
            for (int mask = 0; mask < curPoly.length; mask++) {
                outPoly[mask] ^= curPoly[mask];
            }
            return;
        }
        int size = 1 << k;
        for (int v = 0; v < m; v++) {
            if (v == skipCol || ((usedCols & (1 << v)) != 0) || !biAdj[u][v]) continue;
            int[] edgeVec = M[u][v];
            int[] nextPoly = new int[size];
            for (int mask = 0; mask < size; mask++) {
                int val = curPoly[mask];
                if (val == 0) continue;
                for (int bit = 0; bit < k; bit++) {
                    // Enforce eps_bit^2 = 0 by forbidding repeated bits
                    if ((mask & (1 << bit)) == 0) {
                        nextPoly[mask | (1 << bit)] ^= gfMul(val, edgeVec[bit]);
                    }
                }
            }
            accumNilpotentCofactor(biAdj, M, m, k, u + 1, usedCols | (1 << v), skipCol, nextPoly, outPoly);
        }
    }

    static EngineResult solveAttempt3NilpotentRing(boolean[][] biAdj, int k, long seed) {
        long t0 = System.nanoTime();
        int m = biAdj.length;
        int dim = 1 << k;
        SplittableRandom rng = new SplittableRandom(seed);

        int[] x0 = new int[m];
        int[] y0 = new int[m];
        for (int v = 0; v < m; v++) {
            if (biAdj[0][v]) {
                x0[v] = randNonZero(rng);
                y0[v] = randNonZero(rng);
            }
        }

        // Each edge (u, v) for u >= 1 gets a random degree-1 nilpotent element in R_k
        int[][][] M = new int[m][m][k];
        for (int u = 1; u < m; u++) {
            for (int v = 0; v < m; v++) {
                if (biAdj[u][v]) {
                    for (int bit = 0; bit < k; bit++) {
                        M[u][v][bit] = randNonZero(rng);
                    }
                }
            }
        }

        int[][] cof = new int[m][dim];
        int[] one = new int[dim];
        one[0] = 1;
        for (int a = 0; a < m; a++) {
            if (biAdj[0][a]) {
                accumNilpotentCofactor(biAdj, M, m, k, 1, 0, a, one, cof[a]);
            }
        }

        int[] digestVec = new int[dim];
        for (int a = 0; a < m; a++) {
            if (!biAdj[0][a]) continue;
            for (int b = a + 1; b < m; b++) {
                if (!biAdj[0][b]) continue;
                int pairW = gfMul(x0[a], y0[b]) ^ gfMul(y0[a], x0[b]);
                // Multiply cof[a] and cof[b] in R_k (disjoint masks only, since eps_i^2 = 0)
                for (int m1 = 0; m1 < dim; m1++) {
                    int v1 = cof[a][m1];
                    if (v1 == 0) continue;
                    for (int m2 = 0; m2 < dim; m2++) {
                        if ((m1 & m2) == 0) {
                            int v2 = cof[b][m2];
                            if (v2 != 0) {
                                digestVec[m1 | m2] ^= gfMul(pairW, gfMul(v1, v2));
                            }
                        }
                    }
                }
            }
        }

        boolean nonZero = false;
        int fold = 0;
        for (int val : digestVec) {
            if (val != 0) nonZero = true;
            fold ^= val;
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        return new EngineResult(nonZero, fold, "1 matrix, dim=2^" + k + "=" + dim, ms);
    }

    // =========================================================================
    // ADVERSARIAL TEST SUITE
    // =========================================================================

    static boolean[][] makePlantedYes(int m, long seed) {
        boolean[][] adj = new boolean[m][m];
        Random rng = new Random(seed);
        for (int i = 0; i < m; i++) {
            adj[i][i] = true;
            adj[i][(i + m - 1) % m] = true;
        }
        for (int u = 0; u < m; u++) {
            adj[u][rng.nextInt(m)] = true;
            adj[u][rng.nextInt(m)] = true;
        }
        return adj;
    }

    static boolean[][] make2CycleTrapNo(int m) {
        // Connected, has perfect matchings, ZERO simple 2-factors, NO Hamiltonian cycle.
        // Designed to fool Attempt 1 (Single Scalar) while Attempt 2 (Rank-1 Block) catches it.
        boolean[][] adj = new boolean[m][m];
        // K_{2,2} on {0,1} x {0,1}
        adj[0][0] = adj[0][1] = adj[1][0] = adj[1][1] = true;
        // Chain of 2-cycle dead-ends (L_i - R_i) attached via one-way bridges
        for (int i = 2; i < m; i++) {
            adj[i][i] = true;
            adj[i][i - 1] = true;
        }
        return adj;
    }

    static boolean[][] makeDisjointCycleTrapNo(int m) {
        // K_{2,2} + K_{m-2, m-2} linked by a single bridge edge (L0, R2).
        // Has a spanning simple 2-factor (4-cycle + 6-cycle, ZERO 2-cycles), NO Hamiltonian cycle.
        // Designed to fool Attempt 2 (Rank-1 Block) while Exact Chimera & Nilpotent R_{2m-2} catch it.
        boolean[][] adj = new boolean[m][m];
        for (int u = 0; u < 2; u++)
            for (int v = 0; v < 2; v++) adj[u][v] = true;
        for (int u = 2; u < m; u++)
            for (int v = 2; v < m; v++) adj[u][v] = true;
        adj[0][2] = true; // Single cut-bridge
        return adj;
    }

    static boolean[][] makeHonestBossNo(int m) {
        // 2-connected, min degree >= 3, exponentially many cycle covers, NO Hamiltonian cycle.
        boolean[][] adj = new boolean[m][m];
        for (int v = 0; v < m; v++) {
            adj[0][v] = true;
            adj[1][v] = true;
        }
        for (int u = 2; u <= 3; u++)
            for (int v = 0; v <= 2; v++) adj[u][v] = true;
        for (int u = 4; u <= 5; u++)
            for (int v = 3; v <= 5; v++) adj[u][v] = true;
        for (int u = 6; u < m; u++)
            for (int v = 6; v < m; v++) adj[u][v] = true;
        return adj;
    }

    static String verdict(boolean got, boolean expected) {
        if (got == expected) return "PASS";
        return got ? "FOOLED (FALSE POS)" : "DEAD (FALSE NEG)";
    }

    static void runSmallSuite(String name, boolean[][] biAdj, boolean expected) {
        int m = biAdj.length;
        int n = 2 * m;
        int kExact = 2 * (m - 1);
        System.out.printf("=== %s (n=%d, expected=%s) ===%n", name, n, expected);

        EngineResult gt = solveExactChimera(biAdj, 101L);
        EngineResult a1 = solveAttempt1SingleScalar(biAdj, 202L);
        EngineResult a2 = solveAttempt2Rank1BlockDet(biAdj, 303L);
        EngineResult a3Short = solveAttempt3NilpotentRing(biAdj, kExact - 1, 404L);
        EngineResult a3Full  = solveAttempt3NilpotentRing(biAdj, kExact, 505L);

        System.out.printf("  [Ground Truth 3^(m-1)] %-5s | 0x%08X | %-22s | %6.2f ms | %s%n",
                gt.detected(), gt.digest(), gt.note(), gt.ms(), verdict(gt.detected(), expected));
        System.out.printf("  [Attempt 1: 1-Scalar ] %-5s | 0x%08X | %-22s | %6.2f ms | %s%n",
                a1.detected(), a1.digest(), a1.note(), a1.ms(), verdict(a1.detected(), expected));
        System.out.printf("  [Attempt 2: 2x2 Block] %-5s | 0x%08X | %-22s | %6.2f ms | %s%n",
                a2.detected(), a2.digest(), a2.note(), a2.ms(), verdict(a2.detected(), expected));
        System.out.printf("  [Attempt 3: R_%d Short] %-5s | 0x%08X | %-22s | %6.2f ms | %s%n",
                kExact - 1, a3Short.detected(), a3Short.digest(), a3Short.note(), a3Short.ms(), verdict(a3Short.detected(), expected));
        System.out.printf("  [Attempt 3: R_%d Exact] %-5s | 0x%08X | %-22s | %6.2f ms | %s%n%n",
                kExact, a3Full.detected(), a3Full.digest(), a3Full.note(), a3Full.ms(), verdict(a3Full.detected(), expected));
    }

    public static void main(String[] args) {
        if (gfMul(0x13579BDF, gfInv(0x13579BDF)) != 1) {
            throw new AssertionError("GF(2^32) inverse check failed!");
        }

        // Part 1: Full head-to-head on n=10 (m=5, threshold k = 2(m-1) = 8)
        runSmallSuite("1. Planted YES (Hidden Tour + Decoys)", makePlantedYes(5, 42L), true);
        runSmallSuite("2. 2-Cycle Trap NO (Matchings Only)", make2CycleTrapNo(5), false);
        runSmallSuite("3. Disjoint 4+6-Cycle Trap NO (No 2-Cycles)", makeDisjointCycleTrapNo(5), false);

        // Part 2: Scaling check on Honest Boss NO (n=18, m=9)
        boolean[][] boss18 = makeHonestBossNo(9);
        System.out.println("=== 4. Honest Boss NO Scaling Check (n=18, expected=false) ===");
        EngineResult gt18 = solveExactChimera(boss18, 101L);
        EngineResult a1_18 = solveAttempt1SingleScalar(boss18, 202L);
        EngineResult a2_18 = solveAttempt2Rank1BlockDet(boss18, 303L);
        System.out.printf("  [Ground Truth 3^8    ] %-5s | 0x%08X | %-22s | %6.2f ms | %s%n",
                gt18.detected(), gt18.digest(), gt18.note(), gt18.ms(), verdict(gt18.detected(), false));
        System.out.printf("  [Attempt 1: 1-Scalar ] %-5s | 0x%08X | %-22s | %6.2f ms | %s%n",
                a1_18.detected(), a1_18.digest(), a1_18.note(), a1_18.ms(), verdict(a1_18.detected(), false));
        System.out.printf("  [Attempt 2: 2x2 Block] %-5s | 0x%08X | %-22s | %6.2f ms | %s%n",
                a2_18.detected(), a2_18.digest(), a2_18.note(), a2_18.ms(), verdict(a2_18.detected(), false));
    }
}
