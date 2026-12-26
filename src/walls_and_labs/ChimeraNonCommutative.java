import java.util.*;
import java.util.stream.IntStream;

/**
 * Project Chimera — Experiment #5 (Door 1): Breaking Commutativity
 *
 * Tests whether dropping commutativity (AB != BA) allows us to bypass the
 * commutative nilpotent dimension wall (dim >= 2^(n-2)) and the additive FFT wall.
 *
 * Engines tested on n=10 and n=14 (exact Held-Karp as Ground Truth):
 *   - Engine 1:  Small Non-Commutative Nilpotent Matrix Ring M_4(F_p)
 *                (N_v^2 = 0, rank 2, AB != BA)                  [Polynomial]
 *   - Engine 2:  Compressed Clifford/Dirac Algebra Cl_6 (8x8)
 *                (Anti-commuting vectors in 6D < n)             [Polynomial]
 *   - Engine 3A: Exact Clifford Cl_n (2^(n/2) x 2^(n/2) Dirac Matrices)
 *                + Optimal Rank-1 Pauli Probe u^T * M^n * v     [O(n E * 1.414^n)]
 *   - Engine 3B: Exact Clifford Cl_n (2^(n/2) x 2^(n/2) Dirac Matrices)
 *                + Full Rank-2^(n/2) Pseudoscalar Trace         [O(n E * 2^n), O(n * 2^(n/2)) RAM]
 */
public class ChimeraNonCommutative {

    static final long MOD = 998244353L;

    static long addMod(long a, long b) {
        long s = a + b;
        return (s >= MOD) ? s - MOD : s;
    }

    static long subMod(long a, long b) {
        long d = a - b;
        return (d < 0) ? d + MOD : d;
    }

    static long randNonZero(SplittableRandom rng) {
        return 1L + rng.nextLong(MOD - 1L);
    }

    static record EngineResult(boolean detected, long digest, String note, double ms) {}

    // =========================================================================
    // GROUND TRUTH: EXACT HELD-KARP BITMASK DP
    // =========================================================================

    static EngineResult solveHeldKarp(boolean[][] adj) {
        long t0 = System.nanoTime();
        int n = adj.length;
        int[] masks = new int[n];
        for (int u = 0; u < n; u++) {
            for (int v = 0; v < n; v++) {
                if (adj[u][v]) masks[u] |= (1 << v);
            }
        }
        int fullMask = (1 << n) - 1;
        int[] dp = new int[1 << n];
        dp[1] = 1;

        for (int mask = 1; mask < fullMask; mask += 2) {
            int cur = dp[mask];
            if (cur == 0) continue;
            while (cur != 0) {
                int u = Integer.numberOfTrailingZeros(cur);
                cur &= cur - 1;
                int nexts = masks[u] & ~mask;
                while (nexts != 0) {
                    int v = Integer.numberOfTrailingZeros(nexts);
                    nexts &= nexts - 1;
                    dp[mask | (1 << v)] |= (1 << v);
                }
            }
        }
        boolean found = (dp[fullMask] & masks[0]) != 0;
        double ms = (System.nanoTime() - t0) / 1e6;
        return new EngineResult(found, found ? 1L : 0L, "Exact O(n 2^n) DP", ms);
    }

    // =========================================================================
    // SHARED MATRIX HELPERS FOR SMALL NON-COMMUTATIVE RINGS M_k(F_p)
    // =========================================================================

    static long[][] matMul(long[][] A, long[][] B) {
        int k = A.length;
        long[][] C = new long[k][k];
        for (int i = 0; i < k; i++) {
            long[] aRow = A[i];
            long[] cRow = C[i];
            for (int t = 0; t < k; t++) {
                long ait = aRow[t];
                if (ait == 0) continue;
                long[] bRow = B[t];
                for (int j = 0; j < k; j++) {
                    if (bRow[j] != 0) {
                        cRow[j] = (cRow[j] + ait * bRow[j]) % MOD;
                    }
                }
            }
        }
        return C;
    }

    static long[][] randomRank2Nilpotent4x4(SplittableRandom rng) {
        // Build random invertible P and exact P^(-1) via elementary shears,
        // then return N = P * J * P^(-1) where J = [[0, I_2], [0, 0]], so N^2 = 0.
        int k = 4;
        long[][] P = new long[k][k];
        long[][] Pinv = new long[k][k];
        for (int i = 0; i < k; i++) P[i][i] = Pinv[i][i] = 1L;

        for (int step = 0; step < 24; step++) {
            int i = rng.nextInt(k);
            int j = rng.nextInt(k - 1);
            if (j >= i) j++;
            long c = randNonZero(rng);
            long negC = MOD - c;

            // Left-multiply P by E_{i,j}(c): row_i += c * row_j
            for (int col = 0; col < k; col++) {
                P[i][col] = (P[i][col] + c * P[j][col]) % MOD;
            }
            // Right-multiply Pinv by E_{i,j}(-c): col_j += (-c) * col_i
            for (int row = 0; row < k; row++) {
                Pinv[row][j] = (Pinv[row][j] + negC * Pinv[row][i]) % MOD;
            }
        }

        long[][] J = new long[k][k];
        J[0][2] = 1L;
        J[1][3] = 1L;
        return matMul(matMul(P, J), Pinv);
    }

    // =========================================================================
    // ENGINE 1: SMALL NON-COMMUTATIVE NILPOTENT MATRIX RING M_4(F_p)
    // Every vertex gets a rank-2 nilpotent 4x4 matrix (N_v^2 = 0, N_u N_v != N_v N_u).
    // Kills consecutive repeats (v -> v), but non-adjacent repeats N_u N_a N_b N_u
    // cannot commute past N_a, N_b to meet and cancel!
    // =========================================================================

    static EngineResult solveEngine1NilpotentM4(boolean[][] adj, long seed) {
        long t0 = System.nanoTime();
        int n = adj.length;
        int k = 4;
        SplittableRandom rng = new SplittableRandom(seed);

        long[][][] N = new long[n][][];
        for (int v = 0; v < n; v++) N[v] = randomRank2Nilpotent4x4(rng);

        long[][] r = new long[n][n];
        for (int u = 0; u < n; u++)
            for (int v = 0; v < n; v++)
                if (adj[u][v]) r[u][v] = randNonZero(rng);

        // State H[u] is a 4x4 matrix over F_p; start at vertex 0 with I_4
        long[][][] cur = new long[n][k][k];
        for (int i = 0; i < k; i++) cur[0][i][i] = 1L;

        for (int step = 0; step < n; step++) {
            long[][][] nxt = new long[n][k][k];
            for (int v = 0; v < n; v++) {
                long[][] acc = new long[k][k];
                boolean hasIn = false;
                for (int u = 0; u < n; u++) {
                    long w = r[u][v];
                    if (w == 0) continue;
                    hasIn = true;
                    for (int a = 0; a < k; a++) {
                        for (int b = 0; b < k; b++) {
                            if (cur[u][a][b] != 0) {
                                acc[a][b] = (acc[a][b] + w * cur[u][a][b]) % MOD;
                            }
                        }
                    }
                }
                if (hasIn) nxt[v] = matMul(N[v], acc);
            }
            cur = nxt;
        }

        // Read random linear functional Tr(W * cur[0]) to test if cur[0] == 0
        long digest = 0L;
        for (int a = 0; a < k; a++) {
            for (int b = 0; b < k; b++) {
                digest = (digest + randNonZero(rng) * cur[0][a][b]) % MOD;
            }
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        return new EngineResult(digest != 0, digest, "M_4(F_p) N_v^2=0, poly", ms);
    }

    // =========================================================================
    // JORDAN-WIGNER CLIFFORD / DIRAC GAMMA OPERATOR ON 2^m STATE VECTOR
    //
    // For m qubits (2m anti-commuting generators gamma_0 .. gamma_{2m-1}):
    //   gamma_{2j}   = Z^{otimes j} otimes X otimes I^{otimes (m-1-j)}  (sq = +I)
    //   gamma_{2j+1} = Z^{otimes j} otimes W otimes I^{otimes (m-1-j)}  (sq = -I)
    // where W = X*Z = [[0, -1], [1, 0]].
    //
    // Key properties:
    //   1. gamma_a * gamma_b = -gamma_b * gamma_a  for all a != b
    //   2. Top pseudoscalar Gamma = gamma_0 * ... * gamma_{2m-1} = Z^{otimes m}
    //      (diagonal with Gamma_{b,b} = (-1)^popcount(b))
    //   3. Tr(Gamma * gamma_S) = 2^m if S = {0..2m-1}, and EXACTLY 0 otherwise!
    // =========================================================================

    static void applyGamma(int genIdx, long[] src, long[] dst, int dim) {
        int j = genIdx >>> 1;
        boolean isOdd = (genIdx & 1) != 0;
        int flip = 1 << j;
        int lowMask = flip - 1;

        for (int b = 0; b < dim; b++) {
            long val = src[b];
            if (val == 0) {
                dst[b ^ flip] = 0L;
                continue;
            }
            boolean neg = (Integer.bitCount(b & lowMask) & 1) != 0;
            if (isOdd && (b & flip) != 0) neg = !neg;
            dst[b ^ flip] = neg ? (MOD - val) : val;
        }
    }

    // =========================================================================
    // ENGINE 2: COMPRESSED CLIFFORD ALGEBRA Cl_6 (8x8 DIRAC MATRICES) [POLYNOMIAL]
    // Tries squeezing n=10 or n=14 vertices into 6 anti-commuting Clifford dims:
    //   C_v = sum_{g=0}^{5} c_{v,g} * gamma_g   (C_v^2 = scalar * I_8).
    // Fails because n > 6 forces non-Hamiltonian walks to fold into grade 6!
    // =========================================================================

    static EngineResult solveEngine2CompressedCl6(boolean[][] adj, long seed) {
        long t0 = System.nanoTime();
        int n = adj.length;
        int d = 6; // Cl_6 -> 2^3 = 8x8 Dirac matrices
        int dim = 1 << (d / 2);
        SplittableRandom rng = new SplittableRandom(seed);

        // Build explicit 8x8 matrix C_v = sum c_{v,g} gamma_g for each vertex v
        long[][][] C = new long[n][dim][dim];
        long[] basis = new long[dim];
        long[] out = new long[dim];
        for (int v = 0; v < n; v++) {
            for (int g = 0; g < d; g++) {
                long coeff = randNonZero(rng);
                for (int col = 0; col < dim; col++) {
                    Arrays.fill(basis, 0L);
                    basis[col] = 1L;
                    applyGamma(g, basis, out, dim);
                    for (int row = 0; row < dim; row++) {
                        if (out[row] != 0) {
                            C[v][row][col] = (C[v][row][col] + coeff * out[row]) % MOD;
                        }
                    }
                }
            }
        }

        long[][] r = new long[n][n];
        for (int u = 0; u < n; u++)
            for (int v = 0; v < n; v++)
                if (adj[u][v]) r[u][v] = randNonZero(rng);

        long[][][] cur = new long[n][dim][dim];
        for (int i = 0; i < dim; i++) cur[0][i][i] = 1L;

        for (int step = 0; step < n; step++) {
            long[][][] nxt = new long[n][dim][dim];
            for (int v = 0; v < n; v++) {
                long[][] acc = new long[dim][dim];
                boolean hasIn = false;
                for (int u = 0; u < n; u++) {
                    long w = r[u][v];
                    if (w == 0) continue;
                    hasIn = true;
                    for (int a = 0; a < dim; a++) {
                        for (int b = 0; b < dim; b++) {
                            if (cur[u][a][b] != 0) {
                                acc[a][b] = (acc[a][b] + w * cur[u][a][b]) % MOD;
                            }
                        }
                    }
                }
                if (hasIn) nxt[v] = matMul(C[v], acc);
            }
            cur = nxt;
        }

        // Extract top pseudoscalar Tr(Gamma_6 * cur[0])
        long trace = 0L;
        for (int b = 0; b < dim; b++) {
            long val = cur[0][b][b];
            if ((Integer.bitCount(b) & 1) == 0) {
                trace = addMod(trace, val);
            } else {
                trace = subMod(trace, val);
            }
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        return new EngineResult(trace != 0, trace, "Cl_6 (8x8 Dirac), poly", ms);
    }

    // =========================================================================
    // ENGINE 3A & 3B: EXACT CLIFFORD Cl_n (2^(n/2) x 2^(n/2) DIRAC MATRICES)
    //
    // Engine 3A (Rank-1 Pauli Probe — O(n E * 1.414^n)):
    //   Uses optimal probe u = (1, -1)^{otimes m}, v = (1, 1)^{otimes m}.
    //   Kills I and X in every 2x2 slot (eliminating 1 - 2^(-m) of fake walks!),
    //   yet STILL leaks W-only slots because Z is rank-2 and cannot be isolated
    //   from {I, X, W} by any rank-1 outer product v * u^T!
    //
    // Engine 3B (Exact Full-Rank Trace — O(n E * 2^n), O(n * 2^(n/2)) RAM):
    //   Sums <e_b, Gamma * M_n * e_b> across all 2^(n/2) basis states in parallel.
    //   100% EXACT on every graph — zero DP table, zero bitmask subsets, zero branching!
    // =========================================================================

    static int[][] buildInNeighbors(boolean[][] adj) {
        int n = adj.length;
        int[][] inNbrs = new int[n][];
        for (int v = 0; v < n; v++) {
            int cnt = 0;
            for (int u = 0; u < n; u++) if (adj[u][v]) cnt++;
            inNbrs[v] = new int[cnt];
            int idx = 0;
            for (int u = 0; u < n; u++) if (adj[u][v]) inNbrs[v][idx++] = u;
        }
        return inNbrs;
    }

    static long[][] randomEdgeWeights(boolean[][] adj, long seed) {
        int n = adj.length;
        SplittableRandom rng = new SplittableRandom(seed);
        long[][] r = new long[n][n];
        for (int u = 0; u < n; u++)
            for (int v = 0; v < n; v++)
                if (adj[u][v]) r[u][v] = randNonZero(rng);
        return r;
    }

    static long[] propagateCliffordVector(
            int n, int dim, int[][] inNbrs, long[][] r, long[] startVec) {
        long[][] cur = new long[n][dim];
        long[][] nxt = new long[n][dim];
        long[] sum = new long[dim];
        System.arraycopy(startVec, 0, cur[0], 0, dim);

        for (int step = 0; step < n; step++) {
            for (int v = 0; v < n; v++) {
                Arrays.fill(sum, 0L);
                for (int u : inNbrs[v]) {
                    long w = r[u][v];
                    long[] srcU = cur[u];
                    for (int b = 0; b < dim; b++) {
                        if (srcU[b] != 0) {
                            sum[b] = (sum[b] + w * srcU[b]) % MOD;
                        }
                    }
                }
                applyGamma(v, sum, nxt[v], dim);
            }
            long[][] tmp = cur;
            cur = nxt;
            nxt = tmp;
        }
        return cur[0];
    }

    static EngineResult solveEngine3ACliffordRank1Probe(boolean[][] adj, long seed) {
        long t0 = System.nanoTime();
        int n = adj.length;
        int m = n / 2;
        int dim = 1 << m;
        int[][] inNbrs = buildInNeighbors(adj);
        long[][] r = randomEdgeWeights(adj, seed);

        // Right probe v = (1, 1)^{otimes m}
        long[] startVec = new long[dim];
        Arrays.fill(startVec, 1L);

        long[] out0 = propagateCliffordVector(n, dim, inNbrs, r, startVec);

        // Left probe u = (1, -1)^{otimes m} -> kills I and X in every slot, leaks W!
        long inner = 0L;
        for (int b = 0; b < dim; b++) {
            if ((Integer.bitCount(b) & 1) == 0) {
                inner = addMod(inner, out0[b]);
            } else {
                inner = subMod(inner, out0[b]);
            }
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        return new EngineResult(
                inner != 0, inner,
                "Cl_" + n + " Rank-1, O(1.414^n)", ms);
    }

    static EngineResult solveEngine3BCliffordExactTrace(boolean[][] adj, long seed) {
        long t0 = System.nanoTime();
        int n = adj.length;
        int m = n / 2;
        int dim = 1 << m;
        int[][] inNbrs = buildInNeighbors(adj);
        long[][] r = randomEdgeWeights(adj, seed);

        // Full rank-2^m pseudoscalar trace: sum_b (-1)^popcount(b) * <e_b, M_n e_b>
        long trace = IntStream.range(0, dim).parallel().mapToLong(b -> {
            long[] startVec = new long[dim];
            startVec[b] = 1L;
            long[] out0 = propagateCliffordVector(n, dim, inNbrs, r, startVec);
            long diag = out0[b];
            return ((Integer.bitCount(b) & 1) == 0) ? diag : (diag == 0 ? 0L : MOD - diag);
        }).reduce(0L, ChimeraNonCommutative::addMod);

        double ms = (System.nanoTime() - t0) / 1e6;
        return new EngineResult(
                trace != 0, trace,
                "Cl_" + n + " Full Trace (" + dim + "x" + dim + ")", ms);
    }

    // =========================================================================
    // ALGEBRAIC SELF-TESTS (VERIFY NILPOTENCY & ANTI-COMMUTATION BEFORE RUN)
    // =========================================================================

    static void selfTestAlgebras() {
        SplittableRandom rng = new SplittableRandom(777L);

        // 1. Verify M_4 nilpotents satisfy N^2 = 0 and N_0 N_1 != N_1 N_0
        long[][] N0 = randomRank2Nilpotent4x4(rng);
        long[][] N1 = randomRank2Nilpotent4x4(rng);
        long[][] N0sq = matMul(N0, N0);
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
                if (N0sq[i][j] != 0) throw new AssertionError("M_4 nilpotency failed!");
        long[][] AB = matMul(N0, N1);
        long[][] BA = matMul(N1, N0);
        boolean nonComm = false;
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
                if (AB[i][j] != BA[i][j]) nonComm = true;
        if (!nonComm) throw new AssertionError("M_4 matrices unexpectedly commuted!");

        // 2. Verify Cl_10 Jordan-Wigner gamma matrices satisfy:
        //    gamma_a * gamma_b + gamma_b * gamma_a = 0 (a != b)
        //    gamma_0 * gamma_1 * ... * gamma_9 = Z^{otimes 5}
        int n = 10, dim = 32;
        long[] v = new long[dim];
        for (int b = 0; b < dim; b++) v[b] = randNonZero(rng);
        long[] t1 = new long[dim], t2 = new long[dim], t3 = new long[dim], t4 = new long[dim];

        for (int a = 0; a < n; a++) {
            for (int b = a + 1; b < n; b++) {
                applyGamma(b, v, t1, dim);
                applyGamma(a, t1, t2, dim); // gamma_a * gamma_b * v
                applyGamma(a, v, t3, dim);
                applyGamma(b, t3, t4, dim); // gamma_b * gamma_a * v
                for (int i = 0; i < dim; i++) {
                    if (addMod(t2[i], t4[i]) != 0) {
                        throw new AssertionError("Clifford anti-commutation failed for " + a + "," + b);
                    }
                }
            }
        }

        // Verify top pseudoscalar gamma_0 * ... * gamma_9 = Z^{otimes 5}
        long[] cur = v.clone();
        long[] nxt = new long[dim];
        for (int g = n - 1; g >= 0; g--) {
            applyGamma(g, cur, nxt, dim);
            long[] sw = cur; cur = nxt; nxt = sw;
        }
        for (int b = 0; b < dim; b++) {
            long expected = ((Integer.bitCount(b) & 1) == 0) ? v[b] : subMod(0L, v[b]);
            if (cur[b] != expected) {
                throw new AssertionError("Clifford pseudoscalar Gamma check failed!");
            }
        }
    }

    // =========================================================================
    // ADVERSARIAL GRAPH SUITE (n = 10 AND n = 14)
    // =========================================================================

    static boolean[][] makePlantedYes(int n, long seed) {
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
        boolean[][] adj = new boolean[10][10];
        int[][] edges = {
                {0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0},
                {5, 7}, {7, 9}, {9, 6}, {6, 8}, {8, 5},
                {0, 5}, {1, 6}, {2, 7}, {3, 8}, {4, 9}
        };
        for (int[] e : edges) adj[e[0]][e[1]] = adj[e[1]][e[0]] = true;
        return adj;
    }

    static boolean[][] make3ComponentCutTrap10() {
        boolean[][] adj = new boolean[10][10];
        int[][] cliques = {{0, 1, 2, 3, 4}, {0, 1, 5, 6}, {0, 1, 7, 8, 9}};
        for (int[] clq : cliques)
            for (int a : clq)
                for (int b : clq)
                    if (a != b) adj[a][b] = true;
        return adj;
    }

    static boolean[][] makeBridgeK4K6Trap10() {
        // K_4 on {0..3} + K_6 on {4..9} linked by single bridge (0, 4): 22 edges, NO tour.
        boolean[][] adj = new boolean[10][10];
        for (int a = 0; a < 4; a++)
            for (int b = 0; b < 4; b++) if (a != b) adj[a][b] = true;
        for (int a = 4; a < 10; a++)
            for (int b = 4; b < 10; b++) if (a != b) adj[a][b] = true;
        adj[0][4] = adj[4][0] = true;
        return adj;
    }

    static boolean[][] make3ComponentCutTrap14() {
        // n=14, 39 undirected edges, 2-connected, min degree >= 5, NO Hamiltonian cycle.
        boolean[][] adj = new boolean[14][14];
        int[][] cliques = {
                {0, 1, 2, 3, 4, 5},
                {0, 1, 6, 7, 8, 9},
                {0, 1, 10, 11, 12, 13}
        };
        for (int[] clq : cliques)
            for (int a : clq)
                for (int b : clq)
                    if (a != b) adj[a][b] = true;
        return adj;
    }

    static String verdict(boolean got, boolean expected, String failLabel) {
        if (got == expected) return "PASS";
        return got ? failLabel : "DEAD (FALSE NEG)";
    }

    static void runSuite(String title, boolean[][] adj) {
        int n = adj.length;
        int edges = 0;
        for (int u = 0; u < n; u++)
            for (int v = u + 1; v < n; v++) if (adj[u][v]) edges++;

        EngineResult gt  = solveHeldKarp(adj);
        boolean exp = gt.detected();
        EngineResult e1  = solveEngine1NilpotentM4(adj, 1001L + n);
        EngineResult e2  = solveEngine2CompressedCl6(adj, 2002L + n);
        EngineResult e3a = solveEngine3ACliffordRank1Probe(adj, 3003L + n);
        EngineResult e3b = solveEngine3BCliffordExactTrace(adj, 4004L + n);

        System.out.printf("=== %s (n=%d, edges=%d, expected=%s) ===%n", title, n, edges, exp);
        System.out.printf("  [Ground Truth Held-Karp] %-5s | digest=%-10d | %-26s | %6.2f ms | EXACT%n",
                gt.detected(), gt.digest(), gt.note(), gt.ms());
        System.out.printf("  [Engine 1: M_4 Nilpot. ] %-5s | digest=%-10d | %-26s | %6.2f ms | %s%n",
                e1.detected(), e1.digest(), e1.note(), e1.ms(), verdict(e1.detected(), exp, "FOOLED (NO COMMUTE)"));
        System.out.printf("  [Engine 2: Cl_6 (8x8)  ] %-5s | digest=%-10d | %-26s | %6.2f ms | %s%n",
                e2.detected(), e2.digest(), e2.note(), e2.ms(), verdict(e2.detected(), exp, "FOOLED (DIM < n)"));
        System.out.printf("  [Engine 3A: Cl_n Rank-1] %-5s | digest=%-10d | %-26s | %6.2f ms | %s%n",
                e3a.detected(), e3a.digest(), e3a.note(), e3a.ms(), verdict(e3a.detected(), exp, "FOOLED (W-SLOT LEAK)"));
        System.out.printf("  [Engine 3B: Cl_n Trace ] %-5s | digest=%-10d | %-26s | %6.2f ms | %s%n%n",
                e3b.detected(), e3b.digest(), e3b.note(), e3b.ms(), verdict(e3b.detected(), exp, "FAIL"));
    }

    public static void main(String[] args) {
        selfTestAlgebras();
        // JIT warm-up
        solveEngine3BCliffordExactTrace(makePlantedYes(10, 1L), 1L);

        System.out.println("====================================================================================");
        System.out.println(" PROJECT CHIMERA — DOOR 1: NON-COMMUTATIVE MATRIX RINGS & DIRAC CLIFFORD ALGEBRAS");
        System.out.println("====================================================================================\n");

        runSuite("T1. Planted YES (Hidden Tour + Decoys)", makePlantedYes(10, 42L));
        runSuite("T2. Petersen Graph NO (3-Regular, Girth 5)", makePetersenGraph());
        runSuite("T3. Dense 3-Component Cut Trap NO", make3ComponentCutTrap10());
        runSuite("T4. Bridge K_4 + K_6 Trap NO", makeBridgeK4K6Trap10());
        runSuite("T5. Scaling Check: 14-Vertex Cut Trap NO", make3ComponentCutTrap14());
    }
}
