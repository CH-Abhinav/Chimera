import java.util.*;
import java.util.stream.IntStream;

/**
 * Project Chimera — Experiment #4: Polynomial Matrix Multiplications + NTT-FFT
 *
 * Tests whether we can replace exponential loops with polynomial-many matrix
 * multiplications (A^n and Hashimoto non-backtracking B^n in O(log n) matmuls)
 * paired with exact Number-Theoretic Transform (FFT over F_p) filtering.
 *
 * Part I  (Weighted TSP):
 *   - Engine 1: Cost-Matrix Powering A(x)^n + NTT-FFT  [Polynomial]
 *   - Engine 2: Hashimoto Non-Backtracking B(x)^n + NTT-FFT [Polynomial]
 *
 * Part II (Unweighted Hamiltonian Cycle):
 *   - Engine 3A: Linear Vertex-Tag Hashimoto NTT-FFT   (L = 128)  [Polynomial]
 *   - Engine 3B: Random Vertex-Tag Hashimoto NTT-FFT   (L = 256)  [Polynomial]
 *   - Engine 3C: Binary Vertex-Tag A(x)^n NTT-FFT      (L = 8192) [Exact O(2^n) FFT]
 */
public class ChimeraMatmulFFT {

    // Exact NTT prime: 998244353 = 119 * 2^23 + 1, primitive root G = 3
    static final long MOD = 998244353L;
    static final long G = 3L;
    static final int INF = 1_000_000_000;

    // =========================================================================
    // MODULAR ARITHMETIC & EXACT INTEGER FFT (NUMBER-THEORETIC TRANSFORM)
    // =========================================================================

    static long powMod(long base, long exp) {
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

    /**
     * In-place radix-2 Cooley-Tukey NTT (exact FFT over Z / 998244353 Z).
     * Zero floating-point rounding error, even when walk counts reach millions.
     */
    static void ntt(long[] a, boolean invert) {
        int n = a.length;
        // Bit-reversal permutation
        for (int i = 1, j = 0; i < n; i++) {
            int bit = n >>> 1;
            for (; (j & bit) != 0; bit >>>= 1) j ^= bit;
            j ^= bit;
            if (i < j) {
                long tmp = a[i];
                a[i] = a[j];
                a[j] = tmp;
            }
        }

        // Butterfly stages
        for (int len = 2; len <= n; len <<= 1) {
            long wlen = powMod(G, (MOD - 1) / len);
            if (invert) wlen = powMod(wlen, MOD - 2);
            int half = len >>> 1;
            for (int i = 0; i < n; i += len) {
                long w = 1L;
                for (int j = 0; j < half; j++) {
                    long u = a[i + j];
                    long v = (a[i + j + half] * w) % MOD;
                    long sum = u + v;
                    if (sum >= MOD) sum -= MOD;
                    long diff = u - v;
                    if (diff < 0) diff += MOD;
                    a[i + j] = sum;
                    a[i + j + half] = diff;
                    w = (w * wlen) % MOD;
                }
            }
        }

        if (invert) {
            long invN = powMod(n, MOD - 2);
            for (int i = 0; i < n; i++) {
                a[i] = (a[i] * invN) % MOD;
            }
        }
    }

    // =========================================================================
    // MATRIX MULTIPLICATION & O(log n) BINARY POWERING
    // =========================================================================

    static long[][] matMul(long[][] A, long[][] B) {
        int n = A.length;
        long[][] C = new long[n][n];
        for (int i = 0; i < n; i++) {
            long[] aRow = A[i];
            long[] cRow = C[i];
            for (int k = 0; k < n; k++) {
                long aik = aRow[k];
                if (aik == 0) continue; // Exploits sparsity in Hashimoto matrices
                long[] bRow = B[k];
                for (int j = 0; j < n; j++) {
                    long bkj = bRow[j];
                    if (bkj != 0) {
                        cRow[j] = (cRow[j] + aik * bkj) % MOD;
                    }
                }
            }
        }
        return C;
    }

    /**
     * Computes Tr(M^exp) mod MOD in O(log exp) matrix multiplications.
     */
    static long matPowTrace(long[][] base, int exp) {
        int n = base.length;
        long[][] res = null;
        long[][] cur = base;
        int e = exp;
        while (e > 0) {
            if ((e & 1) != 0) {
                res = (res == null) ? cur : matMul(res, cur);
            }
            e >>>= 1;
            if (e > 0) {
                cur = matMul(cur, cur);
            }
        }
        long tr = 0L;
        for (int i = 0; i < n; i++) {
            tr += res[i][i];
            if (tr >= MOD) tr -= MOD;
        }
        return tr;
    }

    // =========================================================================
    // GROUND TRUTH: EXACT HELD-KARP BITMASK DP FOR WEIGHTED TSP
    // =========================================================================

    static record WeightedResult(int minCost, long witnessCount, String note, double ms) {}

    static WeightedResult solveHeldKarpWeighted(int[][] w) {
        long t0 = System.nanoTime();
        int n = w.length;
        int fullMask = (1 << n) - 1;
        int[][] dp = new int[1 << n][n];
        for (int[] row : dp) Arrays.fill(row, INF);
        dp[1][0] = 0;

        for (int mask = 1; mask < fullMask; mask += 2) {
            for (int u = 0; u < n; u++) {
                int cur = dp[mask][u];
                if (cur >= INF) continue;
                for (int v = 1; v < n; v++) {
                    if ((mask & (1 << v)) == 0 && w[u][v] < INF) {
                        int nxt = cur + w[u][v];
                        int nMask = mask | (1 << v);
                        if (nxt < dp[nMask][v]) {
                            dp[nMask][v] = nxt;
                        }
                    }
                }
            }
        }

        int best = INF;
        for (int u = 1; u < n; u++) {
            if (dp[fullMask][u] < INF && w[u][0] < INF) {
                best = Math.min(best, dp[fullMask][u] + w[u][0]);
            }
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        return new WeightedResult(best, best < INF ? 1 : 0, "Exact O(n^2 2^n)", ms);
    }

    // =========================================================================
    // PART I — ENGINE 1: COST-MATRIX POWERING A(x)^n + NTT-FFT [POLYNOMIAL]
    // Lifts cost_mat * adj_mat to P_{u,v}(x) = x^{w[u][v]} and extracts exact
    // counts of closed n-walks at every cost W via O(L log n) matmuls + Inv-NTT.
    // =========================================================================

    static WeightedResult solveCostMatrixFFT(int[][] w, int fftLen) {
        long t0 = System.nanoTime();
        int n = w.length;
        long omega = powMod(G, (MOD - 1) / fftLen);
        long[] eval = new long[fftLen];

        IntStream.range(0, fftLen).parallel().forEach(k -> {
            long x = powMod(omega, k);
            long[][] M = new long[n][n];
            for (int u = 0; u < n; u++) {
                for (int v = 0; v < n; v++) {
                    if (w[u][v] < INF) {
                        M[u][v] = powMod(x, w[u][v]);
                    }
                }
            }
            eval[k] = matPowTrace(M, n);
        });

        // Inverse NTT recovers exact closed n-walk counts for every cost W
        ntt(eval, true);

        int minCost = INF;
        long countAtMin = 0;
        for (int cost = 0; cost < fftLen; cost++) {
            if (eval[cost] != 0) {
                minCost = cost;
                countAtMin = eval[cost];
                break;
            }
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        return new WeightedResult(minCost, countAtMin, "L=" + fftLen + ", " + n + "x" + n + " A^n", ms);
    }

    // =========================================================================
    // PART I — ENGINE 2: HASHIMOTO NON-BACKTRACKING B(x)^n + NTT-FFT [POLYNOMIAL]
    // Works on directed edges e = (u -> v) and forbids immediate backtracks
    // (u -> v -> u), killing ALL 2-cycle bounces in polynomial time!
    // =========================================================================

    static record DirEdge(int u, int v, int weight) {}

    static List<DirEdge> buildDirEdges(int[][] w) {
        int n = w.length;
        List<DirEdge> edges = new ArrayList<>();
        for (int u = 0; u < n; u++) {
            for (int v = 0; v < n; v++) {
                if (u != v && w[u][v] < INF) {
                    edges.add(new DirEdge(u, v, w[u][v]));
                }
            }
        }
        return edges;
    }

    static WeightedResult solveHashimotoCostFFT(int[][] w, int fftLen) {
        long t0 = System.nanoTime();
        int n = w.length;
        List<DirEdge> edges = buildDirEdges(w);
        int E = edges.size();
        long omega = powMod(G, (MOD - 1) / fftLen);
        long[] eval = new long[fftLen];

        IntStream.range(0, fftLen).parallel().forEach(k -> {
            long x = powMod(omega, k);
            long[][] B = new long[E][E];
            for (int i = 0; i < E; i++) {
                DirEdge e1 = edges.get(i);
                for (int j = 0; j < E; j++) {
                    DirEdge e2 = edges.get(j);
                    // Non-backtracking transition: e1=(u->v) followed by e2=(v->w) with w != u
                    if (e1.v == e2.u && e2.v != e1.u) {
                        B[i][j] = powMod(x, e2.weight);
                    }
                }
            }
            eval[k] = matPowTrace(B, n);
        });

        ntt(eval, true);

        int minCost = INF;
        long countAtMin = 0;
        for (int cost = 0; cost < fftLen; cost++) {
            if (eval[cost] != 0) {
                minCost = cost;
                countAtMin = eval[cost];
                break;
            }
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        return new WeightedResult(minCost, countAtMin, "L=" + fftLen + ", " + E + "x" + E + " B^n", ms);
    }

    // =========================================================================
    // PART II — ENGINE 3: VERTEX-TAG NTT-FFT FILTER (POLYNOMIAL vs. EXACT 2^n)
    // Assigns each vertex v an integer tag t[v], lifts transitions by x^{t[v]},
    // and reads off coefficient at target sum T* = sum(t[v]).
    //   - Polynomial tags (L = 128, 256): suffers Pigeonhole additive collisions!
    //   - Binary tags t[v] = 2^v (L = 8192): zero collisions, exact tour count!
    // =========================================================================

    static record TagFilterResult(boolean detected, long walkCountAtTarget, String note, double ms) {}

    static TagFilterResult solveHashimotoTagFFT(boolean[][] adj, int[] tags, int fftLen, String label) {
        long t0 = System.nanoTime();
        int n = adj.length;
        int[][] w = new int[n][n];
        for (int u = 0; u < n; u++) {
            Arrays.fill(w[u], INF);
            for (int v = 0; v < n; v++) {
                if (adj[u][v]) w[u][v] = 1;
            }
        }
        List<DirEdge> edges = buildDirEdges(w);
        int E = edges.size();

        int targetSum = 0;
        for (int t : tags) targetSum += t;
        long omega = powMod(G, (MOD - 1) / fftLen);
        long[] eval = new long[fftLen];

        IntStream.range(0, fftLen).parallel().forEach(k -> {
            long x = powMod(omega, k);
            long[] xTag = new long[n];
            for (int v = 0; v < n; v++) xTag[v] = powMod(x, tags[v]);

            long[][] B = new long[E][E];
            for (int i = 0; i < E; i++) {
                DirEdge e1 = edges.get(i);
                for (int j = 0; j < E; j++) {
                    DirEdge e2 = edges.get(j);
                    if (e1.v == e2.u && e2.v != e1.u) {
                        B[i][j] = xTag[e2.v];
                    }
                }
            }
            eval[k] = matPowTrace(B, n);
        });

        ntt(eval, true);
        long count = eval[targetSum];
        double ms = (System.nanoTime() - t0) / 1e6;
        return new TagFilterResult(count != 0, count, label + " L=" + fftLen + ", T*=" + targetSum, ms);
    }

    /**
     * Exact Binary-Tag NTT-FFT using ONLY ordinary n x n matrix powering A(x)^n!
     * With t[v] = 2^v, Binary Carry Conservation guarantees that an n-walk hits
     * sum T* = 2^n - 1 IF AND ONLY IF every vertex is visited exactly once.
     */
    static TagFilterResult solveExactBinaryTagMatrixFFT(boolean[][] adj) {
        long t0 = System.nanoTime();
        int n = adj.length;
        int targetSum = (1 << n) - 1;
        // Ensure fftLen > max possible n-walk sum (n * 2^(n-1)) to prevent wrap-around
        int maxPossibleSum = n * (1 << (n - 1));
        int fftLen = 1;
        while (fftLen <= maxPossibleSum) fftLen <<= 1;

        long omega = powMod(G, (MOD - 1) / fftLen);
        long[] eval = new long[fftLen];

        IntStream.range(0, fftLen).parallel().forEach(k -> {
            long x = powMod(omega, k);
            // Compute x^(2^v) for v = 0..n-1 via repeated squaring
            long[] xPow2 = new long[n];
            xPow2[0] = x;
            for (int v = 1; v < n; v++) {
                xPow2[v] = (xPow2[v - 1] * xPow2[v - 1]) % MOD;
            }
            long[][] M = new long[n][n];
            for (int u = 0; u < n; u++) {
                for (int v = 0; v < n; v++) {
                    if (adj[u][v]) M[u][v] = xPow2[v];
                }
            }
            eval[k] = matPowTrace(M, n);
        });

        ntt(eval, true);
        long directedCount = eval[targetSum];
        long undirectedTours = directedCount / (2L * n);
        double ms = (System.nanoTime() - t0) / 1e6;
        return new TagFilterResult(
                directedCount != 0,
                undirectedTours,
                "Binary 2^v L=" + fftLen + ", " + n + "x" + n + " A^n",
                ms);
    }

    // =========================================================================
    // GRAPH CONSTRUCTORS
    // =========================================================================

    static int[][] emptyWeighted(int n) {
        int[][] w = new int[n][n];
        for (int[] row : w) Arrays.fill(row, INF);
        return w;
    }

    static void addUndirected(int[][] w, int u, int v, int cost) {
        w[u][v] = Math.min(w[u][v], cost);
        w[v][u] = Math.min(w[v][u], cost);
    }

    static int[][] makeWeighted2CycleBounceTrap() {
        // n=10 cycle (weight 2, OPT = 20) + cheap diameter chord (0,5) weight 1
        // + expensive decoy chord (2,7) weight 5.
        int n = 10;
        int[][] w = emptyWeighted(n);
        for (int i = 0; i < n; i++) addUndirected(w, i, (i + 1) % n, 2);
        addUndirected(w, 0, 5, 1);
        addUndirected(w, 2, 7, 5);
        return w;
    }

    static int[][] makeWeightedRepeated5CycleTrap() {
        // n=10 cycle (weight 2; odd nodes have degree 2 so UNIQUE TSP tour costs 20)
        // + cheap 5-cycle on even nodes 0-2-4-6-8-0 (weight 1 each -> 2 laps = cost 10!).
        int n = 10;
        int[][] w = emptyWeighted(n);
        for (int i = 0; i < n; i++) addUndirected(w, i, (i + 1) % n, 2);
        int[] evens = {0, 2, 4, 6, 8};
        for (int i = 0; i < 5; i++) addUndirected(w, evens[i], evens[(i + 1) % 5], 1);
        return w;
    }

    static boolean[][] makePlantedYesGraph(int n, long seed) {
        boolean[][] adj = new boolean[n][n];
        Random rng = new Random(seed);
        for (int i = 0; i < n; i++) {
            int j = (i + 1) % n;
            adj[i][j] = adj[j][i] = true;
        }
        for (int k = 0; k < n; k++) {
            int u = rng.nextInt(n), v = rng.nextInt(n);
            if (u != v) adj[u][v] = adj[v][u] = true;
        }
        return adj;
    }

    static boolean[][] makePetersenGraph() {
        // Famous 3-regular, girth-5, 10-vertex non-Hamiltonian graph.
        boolean[][] adj = new boolean[10][10];
        int[][] edges = {
                {0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0}, // outer 5-cycle
                {5, 7}, {7, 9}, {9, 6}, {6, 8}, {8, 5}, // inner pentagram
                {0, 5}, {1, 6}, {2, 7}, {3, 8}, {4, 9}  // spokes
        };
        for (int[] e : edges) adj[e[0]][e[1]] = adj[e[1]][e[0]] = true;
        return adj;
    }

    static boolean[][] make3ComponentCutTrap() {
        // 2-connected, min degree >= 3, 24 edges, NO Hamiltonian cycle:
        // Deleting cut-set {0, 1} splits into 3 components {2,3,4}, {5,6}, {7,8,9}.
        boolean[][] adj = new boolean[10][10];
        int[][] cliques = {
                {0, 1, 2, 3, 4},
                {0, 1, 5, 6},
                {0, 1, 7, 8, 9}
        };
        for (int[] clq : cliques) {
            for (int a : clq) {
                for (int b : clq) {
                    if (a != b) adj[a][b] = true;
                }
            }
        }
        return adj;
    }

    static boolean hasHamiltonianCycleGroundTruth(boolean[][] adj) {
        int n = adj.length;
        int[][] w = emptyWeighted(n);
        for (int u = 0; u < n; u++)
            for (int v = 0; v < n; v++)
                if (adj[u][v]) w[u][v] = 1;
        return solveHeldKarpWeighted(w).minCost() < INF;
    }

    // =========================================================================
    // BENCHMARK RUNNERS
    // =========================================================================

    static void runWeightedBench(String title, int[][] w) {
        System.out.printf("=== %s (n=%d) ===%n", title, w.length);
        WeightedResult gt = solveHeldKarpWeighted(w);
        WeightedResult e1 = solveCostMatrixFFT(w, 64);
        WeightedResult e2 = solveHashimotoCostFFT(w, 64);

        System.out.printf("  [Ground Truth Held-Karp] OPT=%-4d | %-22s | %6.2f ms | EXACT%n",
                gt.minCost(), gt.note(), gt.ms());
        System.out.printf("  [Engine 1: A(x)^n FFT  ] min=%-4d | walks=%,-8d | %-16s | %6.2f ms | %s%n",
                e1.minCost(), e1.witnessCount(), e1.note(), e1.ms(),
                e1.minCost() == gt.minCost() ? "PASS" : "FOOLED (CHEAP WALK)");
        System.out.printf("  [Engine 2: B(x)^n FFT  ] min=%-4d | walks=%,-8d | %-16s | %6.2f ms | %s%n%n",
                e2.minCost(), e2.witnessCount(), e2.note(), e2.ms(),
                e2.minCost() == gt.minCost() ? "PASS" : "FOOLED (REPEATED CYCLE)");
    }

    static void runTagBench(String title, boolean[][] adj) {
        int n = adj.length;
        boolean expected = hasHamiltonianCycleGroundTruth(adj);
        int[] linearTags = new int[n];
        for (int i = 0; i < n; i++) linearTags[i] = i + 1;

        // Deterministic distinct random tags in [1..20] (polynomial tag range)
        int[] randPolyTags = {3, 17, 6, 12, 19, 2, 14, 8, 20, 11};

        System.out.printf("=== %s (n=%d, expected=%s) ===%n", title, n, expected);
        TagFilterResult tA = solveHashimotoTagFFT(adj, linearTags, 128, "Linear 1..10");
        TagFilterResult tB = solveHashimotoTagFFT(adj, randPolyTags, 256, "Rand 1..20");
        TagFilterResult tC = solveExactBinaryTagMatrixFFT(adj);

        String vA = (tA.detected() == expected) ? "PASS" : "FOOLED (SUM COLLISION)";
        String vB = (tB.detected() == expected) ? "PASS" : "FOOLED (SUM COLLISION)";
        String vC = (tC.detected() == expected) ? "PASS" : "FAIL";

        System.out.printf("  [Engine 3A: Poly Linear FFT] %-5s | walks@T*=%,-10d | %-26s | %6.2f ms | %s%n",
                tA.detected(), tA.walkCountAtTarget(), tA.note(), tA.ms(), vA);
        System.out.printf("  [Engine 3B: Poly Rand   FFT] %-5s | walks@T*=%,-10d | %-26s | %6.2f ms | %s%n",
                tB.detected(), tB.walkCountAtTarget(), tB.note(), tB.ms(), vB);
        System.out.printf("  [Engine 3C: Exact 2^v   FFT] %-5s | tours   =%,-10d | %-26s | %6.2f ms | %s%n%n",
                tC.detected(), tC.walkCountAtTarget(), tC.note(), tC.ms(), vC);
    }

    static void selfTestNTT() {
        if (powMod(G, (MOD - 1) / 2) != MOD - 1) {
            throw new AssertionError("Primitive root check failed!");
        }
        // Verify (1 + 2x + 3x^2) * (4 + 5x) = 4 + 13x + 22x^2 + 15x^3 via NTT
        long[] a = {1, 2, 3, 0, 0, 0, 0, 0};
        long[] b = {4, 5, 0, 0, 0, 0, 0, 0};
        ntt(a, false);
        ntt(b, false);
        for (int i = 0; i < 8; i++) a[i] = (a[i] * b[i]) % MOD;
        ntt(a, true);
        if (a[0] != 4 || a[1] != 13 || a[2] != 22 || a[3] != 15) {
            throw new AssertionError("NTT convolution self-test failed!");
        }
    }

    public static void main(String[] args) {
        try {
            selfTestNTT();
            // Brief JIT warm-up
            solveCostMatrixFFT(makeWeighted2CycleBounceTrap(), 64);

            System.out.println("============================================================================");
            System.out.println(" PART I: WEIGHTED TSP — POLYNOMIAL MATMULS (A^n & HASHIMOTO B^n) + NTT-FFT");
            System.out.println("============================================================================\n");
            runWeightedBench("W1. Weighted 2-Cycle Bounce Trap (Cheap Chord)", makeWeighted2CycleBounceTrap());
            runWeightedBench("W2. Weighted Repeated 5-Cycle Trap (Cheap Loop)", makeWeightedRepeated5CycleTrap());

            System.out.println("============================================================================");
            System.out.println(" PART II: VERTEX-TAG NTT-FFT FILTER — POLYNOMIAL L vs. EXACT BINARY 2^v");
            System.out.println("============================================================================\n");
            runTagBench("U1. Planted YES (Hidden Tour + Decoys)", makePlantedYesGraph(10, 42L));
            runTagBench("U2. Petersen Graph NO (3-Regular, Girth 5)", makePetersenGraph());
            runTagBench("U3. Dense 3-Component Cut Trap NO (24 Edges)", make3ComponentCutTrap());
        } catch (Exception e) {
            System.err.println("Benchmark error: " + e.getMessage());
            e.printStackTrace();
        }
    }
}
