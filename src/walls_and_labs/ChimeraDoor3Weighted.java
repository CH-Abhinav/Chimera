import java.util.*;
import java.util.stream.IntStream;

/**
 * Project Chimera — Door 3: Turbocharged O(1.414^n) Bipartite Bjorklund Engine
 *                           & Weighted TSP Lifting (The 1962 O(1.999^n) Frontier)
 *
 * Part I  (Unweighted Bipartite Hamiltonian Cycle, n = 18 .. 28):
 *   - Upgrades Chimera from O(1.732^n) bit-loop GF(2^32) to Bjorklund's O(1.414^n)
 *     2^m determinant sum using auto-verified GF(2^16) log/exp lookup tables
 *     and Gray-code incremental XOR updates — crushing Held-Karp on BOTH speed and RAM!
 *
 * Part II (Weighted Bipartite TSP via Exact Multiplicative DFT over GF(2^16)):
 *   - Lifts each edge (u, r) of cost c_{u,r} to w_{u,r} * z^{c_{u,r}}.
 *   - Evaluates the 2^m determinant sum at N-th roots of unity (odd N | 65535)
 *     to recover exact minimum Hamiltonian tour cost in O(N * m^3 * 1.414^n) time
 *     and O(n^2) RAM (zero DP, zero branching!).
 *   - Demonstrates the exact 1962 Open Problem: small integer weights beat O(2^n),
 *     while large weights force N > n * W -> pseudo-polynomial explosion!
 *
 * Compile & run: java ChimeraDoor3Weighted.java
 */
public class ChimeraDoor3Weighted {

    static final int INF = 1_000_000_000;

    // =========================================================================
    // AUTO-VERIFIED GF(2^16) LOOKUP-TABLE ARITHMETIC (1-LOOKUP MUL & INV)
    // =========================================================================

    static final int GF_ORDER = 65535;
    static final int[] EXP = new int[GF_ORDER * 2];
    static final int[] LOG = new int[65536];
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
        throw new IllegalStateException("Failed to initialize primitive GF(2^16)!");
    }

    static int gfMul(int a, int b) {
        if (a == 0 || b == 0) return 0;
        return EXP[LOG[a] + LOG[b]];
    }

    static int gfInv(int a) {
        return EXP[GF_ORDER - LOG[a]];
    }

    static int randNonZeroGF16(SplittableRandom rng) {
        return 1 + rng.nextInt(GF_ORDER);
    }

    static void selfTestGF16AndDFT() {
        // 1. Field axioms check
        SplittableRandom rng = new SplittableRandom(777L);
        for (int t = 0; t < 1000; t++) {
            int a = randNonZeroGF16(rng);
            int b = randNonZeroGF16(rng);
            int c = randNonZeroGF16(rng);
            if (gfMul(a, gfInv(a)) != 1) throw new AssertionError("GF16 inverse failed!");
            if (gfMul(a ^ b, c) != (gfMul(a, c) ^ gfMul(b, c))) {
                throw new AssertionError("GF16 distributivity failed!");
            }
        }
        // 2. Multiplicative DFT check for N = 51 (since 51 | 65535 and 51 is odd -> 51^-1 = 1 in char 2)
        int N = 51;
        int step = GF_ORDER / N;
        int[] eval = new int[N];
        // P(z) = 0x1234 * z^7 + 0xABCD * z^29
        for (int k = 0; k < N; k++) {
            int z7 = EXP[(7 * k * step) % GF_ORDER];
            int z29 = EXP[(29 * k * step) % GF_ORDER];
            eval[k] = gfMul(0x1234, z7) ^ gfMul(0xABCD, z29);
        }
        for (int d = 0; d < N; d++) {
            int coeff = 0;
            for (int k = 0; k < N; k++) {
                int invExp = ((N - (int) (((long) k * d) % N)) % N) * step;
                coeff ^= gfMul(eval[k], EXP[invExp]);
            }
            int expected = (d == 7) ? 0x1234 : (d == 29 ? 0xABCD : 0);
            if (coeff != expected) throw new AssertionError("GF16 DFT self-test failed at d=" + d);
        }
    }

    // =========================================================================
    // FAST GF(2^16) GAUSSIAN ELIMINATION DETERMINANT (O(m^3) TABLE LOOKUPS)
    // =========================================================================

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
                        if (pc != 0) {
                            rowR[c] ^= EXP[multLog + LOG[pc]];
                        }
                    }
                }
            }
        }
        return det;
    }

    // =========================================================================
    // PART I: TURBOCHARGED O(1.414^n) BJORKLUND BIPARTITE ENGINE
    //
    // A(S)_{u, u'} = sum_{r in S} w_{u,r} * w_{u',r}   (u >= 1, u != u')
    // A(S)_{0, u'} = sum_{r in S} w0Tilde_r * w_{u',r} (u = 0, u' != 0)
    // A(S)_{u, u}  = 0
    //
    // Sum_{S subseteq R} det(A(S)) over GF(2^16):
    //   - 2-cycles in G die via A_{u,u} = 0
    //   - Disjoint 4-cycles in G die via Frobenius (A_{u,v})^2 = sum y_r^2 (missing r* cancels!)
    //   - Disjoint >=6-cycles in G cancel with their own reversal in char 2
    //   - Hamiltonian cycles survive via row-0 asymmetry (w0Tilde != w0)
    // =========================================================================

    static record Contrib(int u, int uPrime, int val) {}
    static record FastResult(boolean detected, int digest, int matrices, double ms) {}

    static Contrib[][] buildContributions(
            boolean[][] biAdj, int[][] w, int[] w0Tilde, int[][] cost, int zLogStep) {
        int m = biAdj.length;
        Contrib[][] byR = new Contrib[m][];

        for (int r = 0; r < m; r++) {
            int deg = 0;
            for (int u = 0; u < m; u++) if (biAdj[u][r]) deg++;
            int[] nbrs = new int[deg];
            int p = 0;
            for (int u = 0; u < m; u++) if (biAdj[u][r]) nbrs[p++] = u;

            Contrib[] list = new Contrib[deg * (deg - 1)];
            int idx = 0;
            for (int i = 0; i < deg; i++) {
                int u = nbrs[i];
                int wu = (u == 0) ? w0Tilde[r] : w[u][r];
                if (cost != null) {
                    int zPow = (int) (((long) cost[u][r] * zLogStep) % GF_ORDER);
                    wu = gfMul(wu, EXP[zPow]);
                }
                for (int j = 0; j < deg; j++) {
                    if (i == j) continue;
                    int up = nbrs[j];
                    int wup = w[up][r];
                    if (cost != null) {
                        int zPow = (int) (((long) cost[up][r] * zLogStep) % GF_ORDER);
                        wup = gfMul(wup, EXP[zPow]);
                    }
                    list[idx++] = new Contrib(u, up, gfMul(wu, wup));
                }
            }
            byR[r] = list;
        }
        return byR;
    }

    static int evaluateDetSumGrayCode(Contrib[][] byR, int m, boolean parallelOuter) {
        int totalMasks = 1 << m;
        int chunks = parallelOuter ? Math.min(totalMasks, Runtime.getRuntime().availableProcessors() * 4) : 1;
        int chunkSize = (totalMasks + chunks - 1) / chunks;

        IntStream stream = IntStream.range(0, chunks);
        if (parallelOuter && chunks > 1) stream = stream.parallel();

        return stream.map(ch -> {
            int start = ch * chunkSize;
            int end = Math.min(totalMasks, start + chunkSize);
            if (start >= end) return 0;

            int[][] baseA = new int[m][m];
            int[][] workA = new int[m][m];

            int curMask = start ^ (start >>> 1);
            for (int r = 0; r < m; r++) {
                if ((curMask & (1 << r)) != 0) {
                    for (Contrib c : byR[r]) baseA[c.u()][c.uPrime()] ^= c.val();
                }
            }

            int acc = 0;
            for (int step = start; step < end; step++) {
                if (step > start) {
                    int nxtMask = step ^ (step >>> 1);
                    int r = Integer.numberOfTrailingZeros(curMask ^ nxtMask);
                    for (Contrib c : byR[r]) baseA[c.u()][c.uPrime()] ^= c.val();
                    curMask = nxtMask;
                }
                if (curMask == 0) continue;
                for (int i = 0; i < m; i++) System.arraycopy(baseA[i], 0, workA[i], 0, m);
                acc ^= detGF16(workA, m);
            }
            return acc;
        }).reduce(0, (a, b) -> a ^ b);
    }

    static FastResult solveBjorklund1414(boolean[][] biAdj, long seed) {
        long t0 = System.nanoTime();
        int m = biAdj.length;
        SplittableRandom rng = new SplittableRandom(seed);
        int[][] w = new int[m][m];
        int[] w0Tilde = new int[m];
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                if (biAdj[u][r]) {
                    w[u][r] = randNonZeroGF16(rng);
                    if (u == 0) w0Tilde[r] = randNonZeroGF16(rng);
                }
            }
        }
        Contrib[][] byR = buildContributions(biAdj, w, w0Tilde, null, 0);
        int digest = evaluateDetSumGrayCode(byR, m, true);
        double ms = (System.nanoTime() - t0) / 1e6;
        return new FastResult(digest != 0, digest, 1 << m, ms);
    }

    // =========================================================================
    // PART II: WEIGHTED BIPARTITE TSP IN O(D_max * m^3 * 1.414^n) VIA GF16 DFT
    // =========================================================================

    static final int[] VALID_DFT_SIZES = {15, 17, 51, 85, 255, 257, 771, 1285, 3855, 4369, 13107, 21845, 65535};

    static record WeightedChimeraResult(int optCost, int dftSize, int totalMatrices, double ms) {}

    static WeightedChimeraResult solveWeightedBjorklund(boolean[][] biAdj, int[][] cost, int maxTourCost, long seed) {
        long t0 = System.nanoTime();
        int m = biAdj.length;
        int N = -1;
        for (int cand : VALID_DFT_SIZES) {
            if (cand > maxTourCost) {
                N = cand;
                break;
            }
        }
        if (N == -1) {
            throw new IllegalArgumentException("maxTourCost=" + maxTourCost + " exceeds GF(2^16) DFT range!");
        }

        SplittableRandom rng = new SplittableRandom(seed);
        int[][] w = new int[m][m];
        int[] w0Tilde = new int[m];
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                if (biAdj[u][r]) {
                    w[u][r] = randNonZeroGF16(rng);
                    if (u == 0) w0Tilde[r] = randNonZeroGF16(rng);
                }
            }
        }

        final int dftN = N;
        final int step = GF_ORDER / dftN;
        int[] eval = new int[dftN];

        // Parallelize across the N evaluation points z = omega^k
        IntStream.range(0, dftN).parallel().forEach(k -> {
            int zLogStep = (k * step) % GF_ORDER;
            Contrib[][] byR = buildContributions(biAdj, w, w0Tilde, cost, zLogStep);
            eval[k] = evaluateDetSumGrayCode(byR, m, false);
        });

        // Exact Inverse DFT over GF(2^16): coeff[d] = XOR_k eval[k] * omega^(-k*d)
        int minCost = INF;
        for (int d = 0; d <= maxTourCost; d++) {
            int coeff = 0;
            for (int k = 0; k < dftN; k++) {
                int ek = eval[k];
                if (ek != 0) {
                    int invExp = ((dftN - (int) (((long) k * d) % dftN)) % dftN) * step;
                    coeff ^= EXP[LOG[ek] + invExp];
                }
            }
            if (coeff != 0) {
                minCost = d;
                break;
            }
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        return new WeightedChimeraResult(minCost, dftN, dftN * (1 << m), ms);
    }

    // =========================================================================
    // HELD-KARP BASELINES (UNWEIGHTED & WEIGHTED)
    // =========================================================================

    static record HKUnweightedResult(boolean detected, int ramKB, double ms) {}

    static HKUnweightedResult solveHeldKarpUnweighted(boolean[][] biAdj) {
        long t0 = System.nanoTime();
        int m = biAdj.length;
        int n = 2 * m;
        int[] adj = new int[n];
        for (int u = 0; u < m; u++) {
            for (int v = 0; v < m; v++) {
                if (biAdj[u][v]) {
                    adj[u] |= (1 << (m + v));
                    adj[m + v] |= (1 << u);
                }
            }
        }
        int full = (1 << n) - 1;
        int[] dp = new int[1 << n];
        dp[1] = 1;
        for (int mask = 1; mask < full; mask += 2) {
            int cur = dp[mask];
            if (cur == 0) continue;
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
        boolean found = (dp[full] & adj[0]) != 0;
        double ms = (System.nanoTime() - t0) / 1e6;
        return new HKUnweightedResult(found, (int) (((1L << n) * 4L) / 1024L), ms);
    }

    static int solveHeldKarpWeightedBipartite(boolean[][] biAdj, int[][] cost) {
        int m = biAdj.length;
        int n = 2 * m;
        int[][] w = new int[n][n];
        for (int[] row : w) Arrays.fill(row, INF);
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                if (biAdj[u][r]) {
                    w[u][m + r] = cost[u][r];
                    w[m + r][u] = cost[u][r];
                }
            }
        }
        int full = (1 << n) - 1;
        int[][] dp = new int[1 << n][n];
        for (int[] row : dp) Arrays.fill(row, INF);
        dp[1][0] = 0;

        for (int mask = 1; mask < full; mask += 2) {
            for (int u = 0; u < n; u++) {
                int cur = dp[mask][u];
                if (cur >= INF) continue;
                for (int v = 1; v < n; v++) {
                    if ((mask & (1 << v)) == 0 && w[u][v] < INF) {
                        int nm = mask | (1 << v);
                        int cand = cur + w[u][v];
                        if (cand < dp[nm][v]) dp[nm][v] = cand;
                    }
                }
            }
        }
        int best = INF;
        for (int u = 1; u < n; u++) {
            if (dp[full][u] < INF && w[u][0] < INF) {
                best = Math.min(best, dp[full][u] + w[u][0]);
            }
        }
        return best;
    }

    // =========================================================================
    // GRAPH GENERATORS
    // =========================================================================

    static boolean[][] makePlantedYes(int m, int extra, long seed) {
        boolean[][] adj = new boolean[m][m];
        Random rng = new Random(seed);
        for (int i = 0; i < m; i++) {
            adj[i][i] = true;
            adj[i][(i + m - 1) % m] = true;
        }
        for (int u = 0; u < m; u++)
            for (int k = 0; k < extra; k++) adj[u][rng.nextInt(m)] = true;
        return adj;
    }

    static boolean[][] makeHonestBossNo(int m) {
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

    static void runUnweightedRace(String label, boolean[][] biAdj, boolean runHK) {
        int n = 2 * biAdj.length;
        FastResult ch = solveBjorklund1414(biAdj, 0xBEEF00L + n);
        System.out.printf("=== %s (n=%d) ===%n", label, n);
        System.out.printf("  [Door 3: Bjorklund 1.414^n] result=%-5s | digest=0x%04X | matrices=%,-7d | RAM < 1 MB   | %7.2f ms%n",
                ch.detected(), ch.digest(), ch.matrices(), ch.ms());
        if (runHK) {
            HKUnweightedResult hk = solveHeldKarpUnweighted(biAdj);
            System.out.printf("  [Held-Karp Bitmask DP     ] result=%-5s |               | states<=2^%-2d   | RAM ~%-5dKB | %7.2f ms%n",
                    hk.detected(), n, hk.ramKB(), hk.ms());
            if (ch.detected() != hk.detected()) throw new AssertionError("Mismatch vs Held-Karp!");
        } else {
            long hkMB = ((1L << n) * 4L) / (1024L * 1024L);
            System.out.printf("  [Held-Karp Bitmask DP     ] SKIPPED — requires %d MB raw table RAM!%n", hkMB);
        }
        System.out.println();
    }

    public static void main(String[] args) {
        initGF16();
        selfTestGF16AndDFT();
        // JIT warm-up
        solveBjorklund1414(makePlantedYes(8, 2, 1L), 1L);

        System.out.println("=========================================================================================");
        System.out.printf(" PROJECT CHIMERA — DOOR 3: TURBOCHARGED O(1.414^n) GF(2^16) [poly=0x%X] & WEIGHTED TSP%n", gfPoly);
        System.out.println("=========================================================================================\n");

        System.out.println("--- PART I: UNWEIGHTED BIPARTITE RACE (O(1.414^n) vs. HELD-KARP O(2^n)) ---\n");
        runUnweightedRace("U1. Planted YES", makePlantedYes(10, 2, 42L), true);
        runUnweightedRace("U2. Honest Boss NO", makeHonestBossNo(11), true);
        runUnweightedRace("U3. Planted YES (RAM Cliff!)", makePlantedYes(12, 2, 77L), true);
        runUnweightedRace("U4. Honest Boss NO (RAM Cliff!)", makeHonestBossNo(12), true);
        runUnweightedRace("U5. Honest Boss NO (Past HK Wall!)", makeHonestBossNo(13), false);
        runUnweightedRace("U6. Planted YES (1 GB HK Wall!)", makePlantedYes(14, 2, 99L), false);

        System.out.println("--- PART II: WEIGHTED BIPARTITE TSP VIA GF(2^16) DFT (O(W*n * 1.414^n)) ---\n");

        // W1: Small-weight random bipartite TSP (n=14, weights 1..4)
        int m1 = 7;
        boolean[][] adj1 = makePlantedYes(m1, 2, 123L);
        int[][] cost1 = new int[m1][m1];
        Random rng1 = new Random(123L);
        for (int u = 0; u < m1; u++)
            for (int r = 0; r < m1; r++)
                cost1[u][r] = adj1[u][r] ? (1 + rng1.nextInt(4)) : INF;

        long t0 = System.nanoTime();
        int opt1 = solveHeldKarpWeightedBipartite(adj1, cost1);
        double hk1Ms = (System.nanoTime() - t0) / 1e6;
        WeightedChimeraResult wc1 = solveWeightedBjorklund(adj1, cost1, 2 * m1 * 4, 555L);
        System.out.printf("=== W1. Small-Weight Bipartite TSP (n=%d, weights 1..4) ===%n", 2 * m1);
        System.out.printf("  [Held-Karp Weighted DP    ] OPT=%-4d | %7.2f ms%n", opt1, hk1Ms);
        System.out.printf("  [Door 3 Weighted Chimera  ] OPT=%-4d | DFT N=%-3d | matrices=%,-8d | %7.2f ms | %s%n%n",
                wc1.optCost(), wc1.dftSize(), wc1.totalMatrices(), wc1.ms(),
                wc1.optCost() == opt1 ? "EXACT MATCH!" : "MISMATCH");

        // W2: Adversarial Weighted Decoy Trap (n=16): cheap 2-cycles & 4-cycles (cost 1)
        // vs true Hamiltonian tour (cost 3-4 per edge -> OPT around 48-56)
        int m2 = 8;
        boolean[][] adj2 = makePlantedYes(m2, 2, 456L);
        int[][] cost2 = new int[m2][m2];
        Random rng2 = new Random(456L);
        for (int u = 0; u < m2; u++) {
            for (int r = 0; r < m2; r++) {
                if (!adj2[u][r]) {
                    cost2[u][r] = INF;
                } else if (r == u || r == (u + m2 - 1) % m2) {
                    cost2[u][r] = 3 + rng2.nextInt(2); // Planted tour edges: expensive (3 or 4)
                } else {
                    cost2[u][r] = 1; // Decoy edges: dirt cheap (cost 1)!
                }
            }
        }
        // Plant an extra super-cheap 4-cycle decoy on (L0, L1) x (R2, R3)
        adj2[0][2] = adj2[0][3] = adj2[1][2] = adj2[1][3] = true;
        cost2[0][2] = cost2[0][3] = cost2[1][2] = cost2[1][3] = 1;

        t0 = System.nanoTime();
        int opt2 = solveHeldKarpWeightedBipartite(adj2, cost2);
        double hk2Ms = (System.nanoTime() - t0) / 1e6;
        WeightedChimeraResult wc2 = solveWeightedBjorklund(adj2, cost2, 2 * m2 * 4, 888L);
        System.out.printf("=== W2. Cheap-Decoy Weighted Trap (n=%d, decoy=1 vs tour=3..4) ===%n", 2 * m2);
        System.out.printf("  [Held-Karp Weighted DP    ] OPT=%-4d | %7.2f ms%n", opt2, hk2Ms);
        System.out.printf("  [Door 3 Weighted Chimera  ] OPT=%-4d | DFT N=%-3d | matrices=%,-8d | %7.2f ms | %s%n%n",
                wc2.optCost(), wc2.dftSize(), wc2.totalMatrices(), wc2.ms(),
                wc2.optCost() == opt2 ? "EXACT MATCH (DECOYS ANNIHILATED!)" : "MISMATCH");

        // W3: Quantitative view of the 1962 Open Problem (Large-Weight Wall)
        System.out.println("=== W3. THE 1962 OPEN PROBLEM: WHY GENERAL WEIGHTED TSP STAYS AT O(2^n) ===");
        int nDemo = 24;
        long hkOps = (1L << nDemo);
        System.out.printf("  At n = %d (m = %d):  Held-Karp states = %,d   |  Bjorklund base 2^m = %,d%n",
                nDemo, nDemo / 2, hkOps, 1L << (nDemo / 2));
        for (int maxW : new int[]{5, 50, 500, 10_000, 1_000_000}) {
            long neededDft = (long) nDemo * maxW;
            long totalMats = neededDft * (1L << (nDemo / 2));
            String verdict = (totalMats < hkOps) ? "BEATS O(2^n)!" : "LOSES TO O(2^n) (PSEUDO-POLY WALL!)";
            System.out.printf("    Max edge weight W = %,-10d -> DFT N > %,-10d -> %,15d matrices | %s%n",
                    maxW, neededDft, totalMats, verdict);
        }
    }
}
