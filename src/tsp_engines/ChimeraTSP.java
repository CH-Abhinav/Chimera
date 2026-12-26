import java.util.*;
import java.util.stream.IntStream;

public class ChimeraTSP {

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
        // Fermat's Little Theorem in GF(2^32): a^(-1) = a^(2^32 - 2)
        int res = 1;
        int sq = a;
        for (int i = 0; i < 31; i++) {
            sq = gfMul(sq, sq);
            res = gfMul(res, sq);
        }
        return res;
    }

    // =========================================================================
    // ENGINE 1: CHIMERA GF(2^32) DETERMINANT CANCELLATION — O(n^3 * 1.732^n)
    // Zero DP table, zero backtracking, O(n^2) memory, parallelized across cores
    // =========================================================================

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

            // Full Gauss-Jordan to RREF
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

        if (r < rows) return false; // Rank deficient -> all (m-1)x(m-1) minors are 0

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

    static record ChimeraResult(boolean hamiltonian, int digest, int matricesEvaluated, double ms) {}

    static ChimeraResult solveChimeraAlgebraic(boolean[][] biAdj, long seed) {
        long t0 = System.nanoTime();
        int m = biAdj.length;
        SplittableRandom rng = new SplittableRandom(seed);

        int[][] x = new int[m][m];
        int[][] y = new int[m][m];
        for (int u = 0; u < m; u++) {
            for (int v = 0; v < m; v++) {
                if (biAdj[u][v]) {
                    int rx = rng.nextInt();
                    int ry = rng.nextInt();
                    x[u][v] = (rx == 0) ? 1 : rx;
                    y[u][v] = (ry == 0) ? 2 : ry;
                }
            }
        }

        int totalCombos = 1;
        for (int i = 0; i < m - 1; i++) totalCombos *= 3;

        ThreadLocal<int[][]> matBuf = ThreadLocal.withInitial(() -> new int[m - 1][m]);
        ThreadLocal<int[]> cofBuf = ThreadLocal.withInitial(() -> new int[m]);
        ThreadLocal<int[]> pivBuf = ThreadLocal.withInitial(() -> new int[m - 1]);
        ThreadLocal<boolean[]> isPivBuf = ThreadLocal.withInitial(() -> new boolean[m]);

        int digest = IntStream.range(0, totalCombos).parallel().map(idx -> {
            int[][] mat = matBuf.get();
            int[] cof = cofBuf.get();
            int[] piv = pivBuf.get();
            boolean[] isPiv = isPivBuf.get();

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

            if (!computeCofactors(mat, m - 1, m, cof, piv, isPiv)) return 0;

            int acc = 0;
            for (int a = 0; a < m; a++) {
                if (!biAdj[0][a] || cof[a] == 0) continue;
                for (int b = a + 1; b < m; b++) {
                    if (!biAdj[0][b] || cof[b] == 0) continue;
                    int pairW = gfMul(x[0][a], y[0][b]) ^ gfMul(y[0][a], x[0][b]);
                    acc ^= gfMul(pairW, gfMul(cof[a], cof[b]));
                }
            }
            return acc;
        }).reduce(0, (a, b) -> a ^ b);

        double ms = (System.nanoTime() - t0) / 1e6;
        return new ChimeraResult(digest != 0, digest, totalCombos, ms);
    }

    // =========================================================================
    // ENGINE 2: HELD-KARP BITMASK DP — O(n * 2^n) time, O(2^n) RAM
    // =========================================================================

    static int[] toFullAdjMasks(boolean[][] biAdj) {
        int m = biAdj.length;
        int n = 2 * m;
        int[] adj = new int[n];
        for (int u = 0; u < m; u++) {
            for (int v = 0; v < m; v++) {
                if (biAdj[u][v]) {
                    int rNode = m + v;
                    adj[u] |= (1 << rNode);
                    adj[rNode] |= (1 << u);
                }
            }
        }
        return adj;
    }

    static record HeldKarpResult(boolean hamiltonian, int subsetStates, double ms) {}

    static HeldKarpResult solveHeldKarp(boolean[][] biAdj) {
        long t0 = System.nanoTime();
        int n = 2 * biAdj.length;
        int[] adj = toFullAdjMasks(biAdj);
        int fullMask = (1 << n) - 1;
        int[] dp = new int[1 << n];
        dp[1] = 1;

        int activeStates = 0;
        for (int mask = 1; mask < fullMask; mask += 2) {
            int cur = dp[mask];
            if (cur == 0) continue;
            activeStates++;
            while (cur != 0) {
                int u = Integer.numberOfTrailingZeros(cur);
                cur &= cur - 1;
                int nexts = adj[u] & ~mask;
                while (nexts != 0) {
                    int v = Integer.numberOfTrailingZeros(nexts);
                    nexts &= nexts - 1;
                    dp[mask | (1 << v)] |= (1 << v);
                }
            }
        }
        boolean found = (dp[fullMask] & adj[0]) != 0;
        double ms = (System.nanoTime() - t0) / 1e6;
        return new HeldKarpResult(found, activeStates, ms);
    }

    // =========================================================================
    // ENGINE 3: FORCED-EDGE DOMINO BACKTRACKING (Capped at 200,000 branches)
    // =========================================================================

    static boolean sameForcedComp(int[] forced, int start, int target) {
        int visited = 1 << start;
        int queue = 1 << start;
        while (queue != 0) {
            int cur = Integer.numberOfTrailingZeros(queue);
            queue &= queue - 1;
            if (cur == target) return true;
            int next = forced[cur] & ~visited;
            visited |= next;
            queue |= next;
        }
        return false;
    }

    static boolean propagateDominoes(int[] alive, int[] forced, int n) {
        boolean changed = true;
        while (changed) {
            changed = false;
            int totalForced = 0;
            for (int u = 0; u < n; u++) totalForced += Integer.bitCount(forced[u]);
            totalForced /= 2;

            // Rule A: Degree saturation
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

            // Rule B: Forced fall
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

            // Rule C: Subtour ban
            if (totalForced < n - 1) {
                for (int u = 0; u < n; u++) {
                    int unforced = alive[u] & ~forced[u];
                    while (unforced != 0) {
                        int v = Integer.numberOfTrailingZeros(unforced);
                        unforced &= unforced - 1;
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

    static record DominoResult(String status, int branches, double ms) {}

    static DominoResult solveDomino(boolean[][] biAdj, int maxBranches) {
        long t0 = System.nanoTime();
        int n = 2 * biAdj.length;
        int[] alive = toFullAdjMasks(biAdj);
        int[] forced = new int[n];
        int[] branches = {0};
        boolean[] capped = {false};

        boolean found = dominoDfs(alive, forced, n, branches, capped, maxBranches);
        double ms = (System.nanoTime() - t0) / 1e6;
        String status = found ? "TRUE" : (capped[0] ? "CAPPED" : "FALSE");
        return new DominoResult(status, branches[0], ms);
    }

    static boolean dominoDfs(
            int[] alive, int[] forced, int n,
            int[] branches, boolean[] capped, int maxBranches) {
        if (capped[0]) return false;
        if (!propagateDominoes(alive, forced, n)) return false;

        int bestU = -1;
        int bestDeg = Integer.MAX_VALUE;
        int totalForced = 0;
        for (int u = 0; u < n; u++) {
            int fc = Integer.bitCount(forced[u]);
            totalForced += fc;
            if (fc < 2) {
                int deg = Integer.bitCount(alive[u]);
                if (deg < bestDeg) {
                    bestDeg = deg;
                    bestU = u;
                }
            }
        }
        totalForced /= 2;
        if (bestU == -1) return true; // All degrees locked at 2 with no subtour!

        if (branches[0] >= maxBranches) {
            capped[0] = true;
            return false;
        }
        branches[0]++;

        int v = Integer.numberOfTrailingZeros(alive[bestU] & ~forced[bestU]);

        // Branch 1: Force (bestU, v)
        if (Integer.bitCount(forced[v]) < 2
                && (!sameForcedComp(forced, bestU, v) || totalForced == n - 1)) {
            int[] a1 = alive.clone();
            int[] f1 = forced.clone();
            f1[bestU] |= (1 << v);
            f1[v] |= (1 << bestU);
            if (dominoDfs(a1, f1, n, branches, capped, maxBranches)) return true;
        }

        // Branch 2: Forbid (bestU, v)
        int[] a2 = alive.clone();
        int[] f2 = forced.clone();
        a2[bestU] &= ~(1 << v);
        a2[v] &= ~(1 << bestU);
        return dominoDfs(a2, f2, n, branches, capped, maxBranches);
    }

    // =========================================================================
    // GRAPH GENERATORS: PLANTED YES vs. HONEST ADVERSARIAL NO BOSSES
    // =========================================================================

    static boolean[][] makePlantedYes(int m, int extraPerNode, long seed) {
        boolean[][] adj = new boolean[m][m];
        Random rng = new Random(seed);
        // Plant Hamiltonian cycle: L0-R0-L1-R1-...-L(m-1)-R(m-1)-L0
        for (int i = 0; i < m; i++) {
            adj[i][i] = true;
            adj[i][(i + m - 1) % m] = true;
        }
        // Bury in identical decoy edges
        for (int u = 0; u < m; u++) {
            for (int k = 0; k < extraPerNode; k++) {
                adj[u][rng.nextInt(m)] = true;
            }
        }
        return adj;
    }

    static boolean[][] makeHonestAdversarialNo(int m) {
        // 2-connected, min degree >= 3 everywhere, exponentially many valid cycle covers,
        // 0 initial dominoes, yet PROVABLY NON-HAMILTONIAN (deleting {L0, L1} splits into 3 components).
        boolean[][] adj = new boolean[m][m];
        // Cut vertices L0, L1 connect to all R vertices
        for (int v = 0; v < m; v++) {
            adj[0][v] = true;
            adj[1][v] = true;
        }
        // Component 1: L={2,3} x R={0,1,2} (K_{2,3})
        for (int u = 2; u <= 3; u++)
            for (int v = 0; v <= 2; v++) adj[u][v] = true;
        // Component 2: L={4,5} x R={3,4,5} (K_{2,3})
        for (int u = 4; u <= 5; u++)
            for (int v = 3; v <= 5; v++) adj[u][v] = true;
        // Component 3: L={6..m-1} x R={6..m-1} (complete K_{m-6, m-6})
        for (int u = 6; u < m; u++)
            for (int v = 6; v < m; v++) adj[u][v] = true;
        return adj;
    }

    static void runBenchmark(String title, boolean[][] biAdj) {
        int n = 2 * biAdj.length;
        int edges = 0;
        for (boolean[] row : biAdj) for (boolean e : row) if (e) edges++;

        System.out.printf("=== %s (n=%d, edges=%d) ===%n", title, n, edges);
        ChimeraResult ch = solveChimeraAlgebraic(biAdj, 0xCAFEBABEL + n);
        HeldKarpResult hk = solveHeldKarp(biAdj);
        DominoResult dm = solveDomino(biAdj, 200_000);

        System.out.printf("  [Chimera GF(2^32)] result=%-6s | digest=0x%08X | matrices=%,-9d | %7.2f ms%n",
                ch.hamiltonian(), ch.digest(), ch.matricesEvaluated(), ch.ms());
        System.out.printf("  [Held-Karp DP    ] result=%-6s | states=%,-11d | RAM ~%4d KB     | %7.2f ms%n",
                hk.hamiltonian(), hk.subsetStates(), (1 << n) * 4 / 1024, hk.ms());
        System.out.printf("  [Domino Branch   ] result=%-6s | branches=%,-9d |                  | %7.2f ms%n%n",
                dm.status(), dm.branches(), dm.ms());
    }

    public static void main(String[] args) {
        // Finite-field sanity self-test
        int testA = 0x13579BDF;
        if (gfMul(testA, gfInv(testA)) != 1) {
            throw new AssertionError("GF(2^32) inverse check failed!");
        }
        // Warm up JIT
        solveChimeraAlgebraic(makePlantedYes(6, 2, 1L), 1L);

        runBenchmark("Planted YES (Hidden Tour + Decoys)", makePlantedYes(9, 2, 42L));
        runBenchmark("Honest Boss NO (Dense Cycle-Cover Trap)", makeHonestAdversarialNo(9));
        runBenchmark("Planted YES (Hidden Tour + Decoys)", makePlantedYes(10, 2, 99L));
        runBenchmark("Honest Boss NO (Dense Cycle-Cover Trap)", makeHonestAdversarialNo(10));
        runBenchmark("Honest Boss NO (Scaling Cliff)", makeHonestAdversarialNo(11));
    }
}
