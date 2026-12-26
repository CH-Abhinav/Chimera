import java.util.*;
import java.util.stream.IntStream;

/**
 * PROJECT CHIMERA — WHITEBOARD SESSION 4 FALSIFIER:
 *   TESTING WHETHER Koana-Kumabe (arXiv:2609.39062) ODD-ISOLATION AT delta = 0
 *   BEATS O*(1.9133^n) DIRECTED HC AND BREAKS O(2^n) FOR DIRECTED (1, 2)-TSP!
 *
 * Uses exact bit-packed 64-tuple-parallel Held-Karp DP over GF(2) to test formal
 * polynomial vanishing g_G(z) == 0 in F_2[z_{v,l}] with ZERO approximation error:
 *
 *   PART I:   Self-Test vs. Brute-Force Hamiltonian Path Enumeration + Exact Exhaustive
 *             Check on the 4-Vertex Diamond (1/27 at d=2, 1/343 at d=3) + Structured Zoo.
 *   PART II:  100% EXHAUSTIVE AUDIT OF ALL 4,096 DIRECTED GRAPHS ON n = 5 (d = 2, delta = 0)
 *             to find the exact global worst-case digraph on 5 vertices!
 *   PART III: MULTICORE ADVERSARIAL HILL-CLIMBER (n = 5, 6, 7, 8, 9 | d = 2, delta = 0)
 *             explicitly mutating arcs to MAXIMIZE Pr[g_G(z) == 0] (hunting for ANY
 *             counterexample breaking delta_eff(2) < 0.03125 or < 0.08533!).
 *   PART IV:  HIGH-PRECISION AUDIT AT d = 3, delta = 0 ON THE WORST EXTREMAL GRAPHS FOUND
 *             (testing against the Directed (1, 2)-TSP threshold delta_eff(3) < 0.0078125!).
 *
 * Compile & run: java ChimeraDirectedIsolationFalsifierLab.java
 */
public class ChimeraDirectedIsolationFalsifierLab {

    public static void main(String[] args) {
        try {
            long t0 = System.nanoTime();
            System.out.println("==============================================================================================");
            System.out.println(" PROJECT CHIMERA — KOANA-KUMABE ODD-ISOLATION FALSIFIER (DIRECTED HC < 1.9133^n & (1,2)-ATSP)");
            System.out.println("==============================================================================================");

            runPart1SelfTestAndStructuredZoo();
            runPart2ExhaustiveN5Audit();
            List<ExtremalGraph> worstFound = runPart3AdversarialHillClimberD2();
            runPart4HighPrecisionD3Audit(worstFound);

            System.out.printf("%nTotal Falsifier Runtime: %.2f seconds.%n", (System.nanoTime() - t0) / 1e9);
        } catch (Exception e) {
            System.err.println("Falsifier lab error: " + e.getMessage());
            e.printStackTrace();
        }
    }

    // ==========================================================================================
    // CORE ENGINE: EXACT BIT-PACKED FORMAL POLYNOMIAL ZERO-TESTER FOR g_G(z) == 0 IN F_2[z]
    //
    // Vertices: s = 0, internal = 1 .. n-2, t = n-1.
    // A digraph G is stored as int[] outMask (length n): bit v of outMask[u] is 1 iff u -> v.
    // Precomputes PRE_MASK[v][S] (64 tuples packed per long) so each random trial needs ZERO
    // mask construction and tests ALL d^(n-1) monomials of g_G(z) simultaneously!
    // ==========================================================================================

    static final class ExactPolyEngine {
        final int n, k, d, totalTuples, words, numNonEmptyS;
        final long[][][] preMask; // preMask[v][S][w] for v in 1..n-1, S in 0..(1<<d)-1

        ExactPolyEngine(int n, int d) {
            this.n = n;
            this.k = n - 2; // internal vertices 1..k
            this.d = d;
            int tot = 1;
            for (int i = 0; i < n - 1; i++) tot *= d;
            this.totalTuples = tot;
            this.words = (tot + 63) >>> 6;
            this.numNonEmptyS = (1 << d) - 1;
            this.preMask = new long[n][1 << d][words];

            int[] powD = new int[n];
            powD[0] = 1;
            for (int i = 1; i < n; i++) powD[i] = powD[i - 1] * d;

            for (int idx = 0; idx < totalTuples; idx++) {
                int wIdx = idx >>> 6;
                long bit = 1L << (idx & 63);
                for (int v = 1; v < n; v++) {
                    int digit = (idx / powD[v - 1]) % d;
                    for (int S = 1; S <= numNonEmptyS; S++) {
                        if (((S >>> digit) & 1) != 0) {
                            preMask[v][S][wIdx] |= bit;
                        }
                    }
                }
            }
        }

        /** Tests whether g_G(z) == 0 identically for a single random assignment (deltaProb in [0,1)). */
        boolean isZeroTrial(int[] outMask, double deltaProb, SplittableRandom rng,
                            long[][][] dpBuf, long[][][] arcMaskBuf, long[] outRes) {
            // 1. Sample S_{uv} for every present arc u -> v
            for (int u = 0; u < n - 1; u++) {
                int om = outMask[u];
                while (om != 0) {
                    int v = Integer.numberOfTrailingZeros(om);
                    om &= om - 1;
                    int S;
                    if (deltaProb > 0.0 && rng.nextDouble() < deltaProb) S = 0;
                    else S = 1 + rng.nextInt(numNonEmptyS);
                    arcMaskBuf[u][v] = preMask[v][S];
                }
            }
            return evalZeroFromArcMasks(outMask, arcMaskBuf, dpBuf, outRes);
        }

        boolean evalZeroFromArcMasks(int[] outMask, long[][][] arcMask, long[][][] dp, long[] res) {
            int full = (1 << k) - 1;
            for (int m = 1; m <= full; m++) {
                for (int u = 0; u < k; u++) {
                    Arrays.fill(dp[m][u], 0L);
                }
            }
            // Base step: s = 0 -> internal vertex (u + 1)
            int sOut = outMask[0];
            for (int u = 0; u < k; u++) {
                if (((sOut >>> (u + 1)) & 1) != 0) {
                    System.arraycopy(arcMask[0][u + 1], 0, dp[1 << u][u], 0, words);
                }
            }
            // Internal DP transitions
            for (int mask = 1; mask < full; mask++) {
                int remAll = full ^ mask;
                for (int ub = mask; ub != 0; ub &= ub - 1) {
                    int u = Integer.numberOfTrailingZeros(ub);
                    long[] cur = dp[mask][u];
                    boolean nz = false;
                    for (int w = 0; w < words; w++) if (cur[w] != 0L) { nz = true; break; }
                    if (!nz) continue;

                    int uGlobal = u + 1;
                    int validNext = (outMask[uGlobal] >>> 1) & remAll;
                    while (validNext != 0) {
                        int v = Integer.numberOfTrailingZeros(validNext);
                        validNext &= validNext - 1;
                        long[] am = arcMask[uGlobal][v + 1];
                        long[] dst = dp[mask | (1 << v)][v];
                        for (int w = 0; w < words; w++) dst[w] ^= (cur[w] & am[w]);
                    }
                }
            }
            // Final step: internal vertex (u + 1) -> t = n - 1
            Arrays.fill(res, 0L);
            int tBit = 1 << (n - 1);
            for (int u = 0; u < k; u++) {
                if ((outMask[u + 1] & tBit) != 0) {
                    long[] cur = dp[full][u];
                    long[] am = arcMask[u + 1][n - 1];
                    for (int w = 0; w < words; w++) res[w] ^= (cur[w] & am[w]);
                }
            }
            for (int w = 0; w < words; w++) if (res[w] != 0L) return false;
            return true;
        }

        /** Parallel Monte Carlo estimate of Pr[g_G(z) == 0] over `trials` independent samples. */
        double estimateZeroProbParallel(int[] outMask, double deltaProb, int trials, long seed) {
            int chunks = Math.min(trials, Math.max(1, Runtime.getRuntime().availableProcessors() * 2));
            int per = trials / chunks;
            int rem = trials % chunks;

            long zeros = IntStream.range(0, chunks).parallel().mapToLong(ch -> {
                int cnt = per + (ch < rem ? 1 : 0);
                SplittableRandom rng = new SplittableRandom(seed + ch * 0x9E3779B97F4A7C15L);
                long[][][] dp = new long[1 << k][k][words];
                long[][][] arcM = new long[n][n][];
                long[] res = new long[words];
                long z = 0;
                for (int t = 0; t < cnt; t++) {
                    if (isZeroTrial(outMask, deltaProb, rng, dp, arcM, res)) z++;
                }
                return z;
            }).sum();
            return (double) zeros / trials;
        }

        /** Single-threaded fast estimate (for parallel outer loops over many graphs!). */
        double estimateZeroProbSeq(int[] outMask, double deltaProb, int trials, SplittableRandom rng,
                                   long[][][] dpBuf, long[][][] arcBuf, long[] resBuf) {
            int z = 0;
            for (int t = 0; t < trials; t++) {
                if (isZeroTrial(outMask, deltaProb, rng, dpBuf, arcBuf, resBuf)) z++;
            }
            return (double) z / trials;
        }
    }

    // ==========================================================================================
    // GRAPH HELPERS: EXACT PATH COUNTER, STRUCTURED GENERATORS & THRESHOLD FORMULAS
    // ==========================================================================================

    static long countHamPathsST(int[] outMask, int n) {
        int k = n - 2;
        int full = (1 << k) - 1;
        long[][] dp = new long[1 << k][k];
        for (int u = 0; u < k; u++) if (((outMask[0] >>> (u + 1)) & 1) != 0) dp[1 << u][u] = 1L;
        for (int mask = 1; mask < full; mask++) {
            int rem = full ^ mask;
            for (int u = 0; u < k; u++) {
                long cur = dp[mask][u];
                if (cur == 0) continue;
                int nxt = (outMask[u + 1] >>> 1) & rem;
                while (nxt != 0) {
                    int v = Integer.numberOfTrailingZeros(nxt);
                    nxt &= nxt - 1;
                    dp[mask | (1 << v)][v] += cur;
                }
            }
        }
        long tot = 0;
        int tBit = 1 << (n - 1);
        for (int u = 0; u < k; u++) if ((outMask[u + 1] & tBit) != 0) tot += dp[full][u];
        return tot;
    }

    static void addArc(int[] outMask, int u, int v) {
        if (u != v && v != 0 && u != outMask.length - 1 && !(u == 0 && v == outMask.length - 1)) {
            outMask[u] |= (1 << v);
        }
    }

    static int countArcs(int[] outMask) {
        int c = 0; for (int m : outMask) c += Integer.bitCount(m); return c;
    }

    static double deltaEff(double zeroProb, int n) {
        if (zeroProb >= 1.0) return 1.0;
        return 1.0 - Math.pow(1.0 - zeroProb, 1.0 / (n - 1));
    }

    static double impliedDirHCBase(double dEff, int d) {
        return (2.0 - Math.pow(2.0, -d)) / (1.0 - dEff);
    }

    static double impliedATSP12Base(double dEff, int d) {
        return (2.0 - Math.pow(2.0, -2 * d)) / (1.0 - dEff);
    }

    static int[] makeCompleteDigraph(int n) {
        int[] om = new int[n];
        for (int u = 0; u < n - 1; u++)
            for (int v = 1; v < n; v++) addArc(om, u, v);
        return om;
    }

    /** Series of m diamonds: s -> {a1,b1} -> c1 -> {a2,b2} -> c2 -> ... -> t (n = 3m + 1). */
    static int[] makeSeriesDiamonds(int m) {
        int n = 3 * m + 1;
        int[] om = new int[n];
        for (int i = 0; i < m; i++) {
            int entry = 3 * i;
            int a = 3 * i + 1, b = 3 * i + 2, exit = 3 * i + 3;
            addArc(om, entry, a); addArc(om, entry, b);
            addArc(om, a, b); addArc(om, b, a);
            addArc(om, a, exit); addArc(om, b, exit);
        }
        return om;
    }

    /** Layered K_{2,2} Ladder: s -> L1 -> L2 -> ... -> Lm -> t where L_i = {a_i, b_i} has a_i <-> b_i (n = 2m + 2). */
    static int[] makeK22Ladder(int m) {
        int n = 2 * m + 2;
        int[] om = new int[n];
        addArc(om, 0, 1); addArc(om, 0, 2);
        for (int i = 0; i < m; i++) {
            int a = 1 + 2 * i, b = 2 + 2 * i;
            addArc(om, a, b); addArc(om, b, a);
            if (i < m - 1) {
                int na = 1 + 2 * (i + 1), nb = 2 + 2 * (i + 1);
                addArc(om, a, na); addArc(om, a, nb);
                addArc(om, b, na); addArc(om, b, nb);
            } else {
                addArc(om, a, n - 1); addArc(om, b, n - 1);
            }
        }
        return om;
    }

    /** Layered K_3-Syzygy Chain: s -> K3_1 -> K3_2 -> ... -> t (n = 3m + 2). */
    static int[] makeK3Chain(int m) {
        int n = 3 * m + 2;
        int[] om = new int[n];
        addArc(om, 0, 1); addArc(om, 0, 2); addArc(om, 0, 3);
        for (int i = 0; i < m; i++) {
            int base = 1 + 3 * i;
            for (int a = 0; a < 3; a++)
                for (int b = 0; b < 3; b++) if (a != b) addArc(om, base + a, base + b);
            if (i < m - 1) {
                int nb = 1 + 3 * (i + 1);
                for (int a = 0; a < 3; a++)
                    for (int b = 0; b < 3; b++) addArc(om, base + a, nb + b);
            } else {
                for (int a = 0; a < 3; a++) addArc(om, base + a, n - 1);
            }
        }
        return om;
    }

    /** Complete Bipartite Digraph (internal vertices split L, R; edges strictly L <-> R; n even). */
    static int[] makeCompleteBipartiteDigraph(int n) {
        int[] om = new int[n];
        // s = 0 in L, t = n-1 in R -> path alternates L -> R -> L -> ... -> R
        // Even indices in L, odd indices in R!
        for (int u = 0; u < n - 1; u++) {
            for (int v = 1; v < n; v++) {
                if ((u & 1) != (v & 1)) addArc(om, u, v);
            }
        }
        return om;
    }

    /** Parallel 2-Way Split-Rejoin: 2 totally disjoint paths s -> P1 -> t and s -> P2 -> t? No, Hamiltonian!
     *  Instead: "2-Twinned Spine": path 0->1->2->...->t with 2-cycles on adjacent pairs! */
    static int[] makeTwinnedSpine(int n) {
        int[] om = new int[n];
        for (int i = 0; i < n - 1; i++) addArc(om, i, i + 1);
        for (int i = 1; i <= n - 3; i++) {
            addArc(om, i - 1, i + 1);
            addArc(om, i + 1, i);
            addArc(om, i, i + 2);
        }
        return om;
    }

    // ==========================================================================================
    // PART I: SELF-TEST VS. BRUTE FORCE & STRUCTURED ADVERSARIAL ZOO
    // ==========================================================================================

    static boolean bruteForceIsZero(int[] outMask, int[][] S, int n, int d) {
        // Explicitly enumerates all Hamiltonian s->t paths and checks all d^(n-1) monomials!
        List<int[]> paths = new ArrayList<>();
        int[] cur = new int[n];
        cur[0] = 0;
        dfsPaths(outMask, n, 1, 1, cur, paths);

        int tot = 1;
        for (int i = 0; i < n - 1; i++) tot *= d;
        int[] l = new int[n];
        for (int idx = 0; idx < tot; idx++) {
            int tmp = idx;
            for (int v = 1; v < n; v++) { l[v] = tmp % d; tmp /= d; }
            int parity = 0;
            for (int[] p : paths) {
                boolean ok = true;
                for (int i = 0; i < n - 1; i++) {
                    if (((S[p[i]][p[i + 1]] >>> l[p[i + 1]]) & 1) == 0) { ok = false; break; }
                }
                if (ok) parity ^= 1;
            }
            if (parity != 0) return false;
        }
        return true;
    }

    static void dfsPaths(int[] outMask, int n, int depth, int visMask, int[] cur, List<int[]> out) {
        if (depth == n - 1) {
            if (((outMask[cur[depth - 1]] >>> (n - 1)) & 1) != 0) {
                cur[n - 1] = n - 1;
                out.add(cur.clone());
            }
            return;
        }
        int u = cur[depth - 1];
        for (int v = 1; v < n - 1; v++) {
            if (((visMask >>> v) & 1) == 0 && ((outMask[u] >>> v) & 1) != 0) {
                cur[depth] = v;
                dfsPaths(outMask, n, depth + 1, visMask | (1 << v), cur, out);
            }
        }
    }

    static void runPart1SelfTestAndStructuredZoo() {
        System.out.println("\n==============================================================================================");
        System.out.println(" PART I: EXACT SELF-TEST & STRUCTURED GRAPH ZOO (d = 2, delta = 0 vs. KOANA-KUMABE delta = 0.1)");
        System.out.println("==============================================================================================\n");

        // 1A. Bit-exact self-test against brute force for (n=5, d=2), (n=6, d=2), (n=5, d=3)!
        SplittableRandom sr = new SplittableRandom(777L);
        for (int[] cfg : new int[][]{{4, 2}, {5, 2}, {6, 2}, {5, 3}}) {
            int n = cfg[0], d = cfg[1];
            ExactPolyEngine eng = new ExactPolyEngine(n, d);
            int[] om = (n == 4) ? makeSeriesDiamonds(1) : makeCompleteDigraph(n);
            long[][][] dp = new long[1 << (n - 2)][n - 2][eng.words];
            long[][][] arcM = new long[n][n][];
            long[] res = new long[eng.words];
            int[][] S = new int[n][n];
            for (int t = 0; t < 40; t++) {
                for (int u = 0; u < n - 1; u++) {
                    for (int v = 1; v < n; v++) {
                        if (((om[u] >>> v) & 1) != 0) {
                            S[u][v] = (t < 20) ? (1 + sr.nextInt((1 << d) - 1)) : sr.nextInt(1 << d);
                            arcM[u][v] = eng.preMask[v][S[u][v]];
                        }
                    }
                }
                boolean fast = eng.evalZeroFromArcMasks(om, arcM, dp, res);
                boolean brute = bruteForceIsZero(om, S, n, d);
                if (fast != brute) throw new AssertionError("Bit-packed engine mismatch at n=" + n + ", d=" + d);
            }
        }

        // 1B. Exact Exhaustive Enumeration of ALL 3^6 = 729 configurations on 4-Vertex Diamond (d=2, delta=0)!
        ExactPolyEngine eng4 = new ExactPolyEngine(4, 2);
        int[] diam4 = makeSeriesDiamonds(1);
        int[][] diamArcs = {{0, 1}, {0, 2}, {1, 2}, {2, 1}, {1, 3}, {2, 3}};
        long[][][] dp4 = new long[4][2][1], am4 = new long[4][4][];
        long[] res4 = new long[1];
        int exactZeros = 0;
        for (int code = 0; code < 729; code++) {
            int tmp = code;
            for (int[] e : diamArcs) {
                int sVal = 1 + (tmp % 3); tmp /= 3;
                am4[e[0]][e[1]] = eng4.preMask[e[1]][sVal];
            }
            if (eng4.evalZeroFromArcMasks(diam4, am4, dp4, res4)) exactZeros++;
        }
        if (exactZeros != 27) throw new AssertionError("Diamond exact count mismatch: " + exactZeros + " vs 27");
        System.out.printf("  [Self-Test] Bit-Packed Exact F_2[z] Engine PASSED 160/160 brute-force checks & 4-Diamond exact = %d/729 (1/27)!%n%n",
                exactZeros);

        // 1C. Structured Zoo Benchmark (d = 2, delta = 0 vs. KK delta = 0.1) — 200,000 trials each!
        System.out.println("  Breakthrough Thresholds at d = 2:  Beat 1.9133^n Dir-HC <=> d_eff < 0.08533  |  Break 2^n (1,2)-ATSP <=> d_eff < 0.03125");
        System.out.println("  Structured Digraph            |  n | #Paths | Pr[g=0] (d=0) | Eff d_eff(2) | Dir-HC Base | (1,2)-ATSP | KK (d=0.1) d_eff");
        System.out.println("  ------------------------------|----|--------|---------------|--------------|-------------|------------|-----------------");

        Object[][] zoo = {
            {"1-Diamond (Extremal Seed)",   4, makeSeriesDiamonds(1)},
            {"2-Series Diamonds",           7, makeSeriesDiamonds(2)},
            {"Complete Digraph K_5",        5, makeCompleteDigraph(5)},
            {"Complete Digraph K_6",        6, makeCompleteDigraph(6)},
            {"Complete Digraph K_7",        7, makeCompleteDigraph(7)},
            {"Complete Digraph K_8",        8, makeCompleteDigraph(8)},
            {"K_{2,2} Ladder (2 layers)",   6, makeK22Ladder(2)},
            {"K_{2,2} Ladder (3 layers)",   8, makeK22Ladder(3)},
            {"K_3-Syzygy Chain (2 layers)", 8, makeK3Chain(2)},
            {"Complete Bipartite (n=8)",    8, makeCompleteBipartiteDigraph(8)},
            {"Twinned Spine (n=7)",         7, makeTwinnedSpine(7)},
            {"Twinned Spine (n=9)",         9, makeTwinnedSpine(9)}
        };

        int trials = 200_000;
        for (int i = 0; i < zoo.length; i++) {
            String name = (String) zoo[i][0];
            int n = (int) zoo[i][1];
            int[] om = (int[]) zoo[i][2];
            long paths = countHamPathsST(om, n);
            ExactPolyEngine eng = new ExactPolyEngine(n, 2);
            double z0 = eng.estimateZeroProbParallel(om, 0.0, trials, 1000L + i * 97L);
            double zKK = eng.estimateZeroProbParallel(om, 0.1, 40_000, 2000L + i * 97L);
            double de0 = deltaEff(z0, n);
            double deKK = deltaEff(zKK, n);
            System.out.printf("  %-29s | %2d | %6d | %13.6f |    %.6f  |   %.4f^n  |  %.4f^n  |     %.5f%n",
                    name, n, paths, z0, de0, impliedDirHCBase(de0, 2), impliedATSP12Base(de0, 2), deKK);
        }
    }

    // ==========================================================================================
    // PART II: 100% EXHAUSTIVE AUDIT OF ALL 4,096 DIRECTED GRAPHS ON n = 5 (d = 2, delta = 0)
    // ==========================================================================================

    static final int[][] N5_ARCS = {
        {0,1},{0,2},{0,3}, {1,2},{1,3},{2,1},{2,3},{3,1},{3,2}, {1,4},{2,4},{3,4}
    };

    static void runPart2ExhaustiveN5Audit() {
        System.out.println("\n==============================================================================================");
        System.out.println(" PART II: 100% EXHAUSTIVE AUDIT OF ALL 4,096 DIRECTED GRAPHS ON n = 5 (d = 2, delta = 0)");
        System.out.println("==============================================================================================\n");

        long st = System.nanoTime();
        ExactPolyEngine eng5 = new ExactPolyEngine(5, 2);

        // Deduplicate all Hamiltonian n=5 digraphs modulo S_3 permutations of {1, 2, 3}!
        int[][] perms3 = {{1,2,3},{1,3,2},{2,1,3},{2,3,1},{3,1,2},{3,2,1}};
        Map<Integer, int[]> orbits = new LinkedHashMap<>();
        int totalHam = 0;

        for (int mask = 0; mask < (1 << 12); mask++) {
            int[] om = new int[5];
            for (int i = 0; i < 12; i++) if (((mask >>> i) & 1) != 0) addArc(om, N5_ARCS[i][0], N5_ARCS[i][1]);
            if (countHamPathsST(om, 5) == 0) continue;
            totalHam++;
            // Canonicalize under S_3
            int canon = Integer.MAX_VALUE;
            for (int[] p : perms3) {
                int img = 0;
                int[] mapV = {0, p[0], p[1], p[2], 4};
                for (int i = 0; i < 12; i++) {
                    if (((mask >>> i) & 1) != 0) {
                        int nu = mapV[N5_ARCS[i][0]], nv = mapV[N5_ARCS[i][1]];
                        for (int j = 0; j < 12; j++) {
                            if (N5_ARCS[j][0] == nu && N5_ARCS[j][1] == nv) { img |= (1 << j); break; }
                        }
                    }
                }
                if (img < canon) canon = img;
            }
            orbits.putIfAbsent(canon, om);
        }

        List<Map.Entry<Integer, int[]>> orbList = new ArrayList<>(orbits.entrySet());
        // Screen ALL canonical orbits in parallel with 12,000 trials each!
        record OrbScore(int canonMask, int[] om, double zeroProb) {}
        List<OrbScore> scored = orbList.parallelStream().map(e -> {
            SplittableRandom rng = new SplittableRandom(0x555000L + e.getKey() * 31L);
            long[][][] dp = new long[8][3][1], arcM = new long[5][5][];
            long[] res = new long[1];
            double zp = eng5.estimateZeroProbSeq(e.getValue(), 0.0, 12_000, rng, dp, arcM, res);
            return new OrbScore(e.getKey(), e.getValue(), zp);
        }).sorted((a, b) -> Double.compare(b.zeroProb(), a.zeroProb())).toList();

        // High-precision re-evaluation (400,000 trials!) on the top 8 worst orbits!
        double ms = (System.nanoTime() - st) / 1e6;
        System.out.printf("  Audited ALL %,d Hamiltonian digraphs on n = 5 (%d unique S_3 orbits) in %.1f ms!%n",
                totalHam, orbList.size(), ms);
        System.out.println("  Top 6 WORST-CASE n = 5 Digraphs (re-verified with 400,000 trials each, d = 2, delta = 0):\n");
        System.out.println("  Rank | Arcs | #Paths | Pr[g_G(z)=0] (400k) | Eff d_eff(2) | Dir-HC Base | (1,2)-ATSP | Arc List");
        System.out.println("  -----|------|--------|---------------------|--------------|-------------|------------|-----------------------------------");

        for (int i = 0; i < Math.min(6, scored.size()); i++) {
            int[] om = scored.get(i).om();
            double zp = eng5.estimateZeroProbParallel(om, 0.0, 400_000, 9999L + i * 71L);
            double de = deltaEff(zp, 5);
            System.out.printf("   #%d  |  %2d  |   %2d   |       %.6f      |    %.6f  |   %.4f^n  |  %.4f^n  | %s%n",
                    i + 1, countArcs(om), countHamPathsST(om, 5), zp, de,
                    impliedDirHCBase(de, 2), impliedATSP12Base(de, 2), formatArcs(om));
        }
    }

    // ==========================================================================================
    // PART III: MULTICORE ADVERSARIAL HILL-CLIMBER HUNTING WORST-CASE DIGRAPHS (n = 5 .. 9)
    // ==========================================================================================

    static record ExtremalGraph(int n, int[] outMask, double zeroProbD2, double dEffD2) {}

    static List<ExtremalGraph> runPart3AdversarialHillClimberD2() {
        System.out.println("\n==============================================================================================");
        System.out.println(" PART III: MULTICORE ADVERSARIAL HILL-CLIMBER (MAXIMIZING Pr[g_G=0] AT d = 2, delta = 0)");
        System.out.println("==============================================================================================\n");
        System.out.println("  Actively mutates digraphs (n = 5..9) to MAXIMIZE Pr[g_G(z) == 0] while keeping #Paths >= 1!");
        System.out.println("  n | Restarts x Steps | Best Pr[g=0] (200k) | Eff d_eff(2) | Dir-HC Base | (1,2)-ATSP | #Paths (Arcs) | Verdict");
        System.out.println("  --|------------------|---------------------|--------------|-------------|------------|---------------|---------------------------");

        List<ExtremalGraph> worstList = new ArrayList<>();
        int[] ns = {5, 6, 7, 8, 9};
        int[] restartsByN = {16, 20, 20, 16, 12};
        int[] stepsByN    = {250, 350, 350, 250, 140};
        int[] evalByN     = {3000, 3000, 2500, 2000, 1500};

        for (int ni = 0; ni < ns.length; ni++) {
            final int n = ns[ni];
            final int restarts = restartsByN[ni];
            final int steps = stepsByN[ni];
            final int fastTrials = evalByN[ni];
            final ExactPolyEngine eng = new ExactPolyEngine(n, 2);

            // List all legal candidate arcs (u -> v with u != n-1, v != 0, u != v, !(u==0 && v==n-1))
            List<int[]> legalArcs = new ArrayList<>();
            for (int u = 0; u < n - 1; u++)
                for (int v = 1; v < n; v++)
                    if (u != v && !(u == 0 && v == n - 1)) legalArcs.add(new int[]{u, v});
            final int numLegal = legalArcs.size();
            final int[][] arcArr = legalArcs.toArray(new int[0][]);

            record HCOut(double score, int[] om) {}

            HCOut best = IntStream.range(0, restarts).parallel().mapToObj(rep -> {
                SplittableRandom rng = new SplittableRandom(0xC11AB00L + n * 1009L + rep * 73L);
                long[][][] dp = new long[1 << (n - 2)][n - 2][eng.words];
                long[][][] arcM = new long[n][n][];
                long[] res = new long[eng.words];

                // Diverse seeding: Diamond chains, K_{2,2} ladders, Twinned Spines, and random Hamiltonian digraphs!
                int[] cur = new int[n];
                if (rep == 0 && n == 7) cur = makeSeriesDiamonds(2);
                else if (rep == 1 && (n % 2 == 0)) cur = makeK22Ladder((n - 2) / 2);
                else if (rep == 2) cur = makeTwinnedSpine(n);
                else {
                    // Plant Hamiltonian path 0 -> 1 -> ... -> n-1 + random density
                    for (int i = 0; i < n - 1; i++) addArc(cur, i, i + 1);
                    double pAdd = 0.15 + 0.55 * rng.nextDouble();
                    for (int[] e : arcArr) if (rng.nextDouble() < pAdd) addArc(cur, e[0], e[1]);
                }

                double curSc = eng.estimateZeroProbSeq(cur, 0.0, fastTrials, rng, dp, arcM, res);
                double bestSc = curSc;
                int[] bestOm = cur.clone();

                for (int st = 0; st < steps; st++) {
                    // Flip 1 or 2 random arcs (2-arc flip lets hill-climber escape into parallel diamond gadgets!)
                    int flips = (rng.nextInt(3) == 0) ? 2 : 1;
                    int[] idxF = new int[flips];
                    for (int f = 0; f < flips; f++) {
                        int idx = rng.nextInt(numLegal);
                        idxF[f] = idx;
                        cur[arcArr[idx][0]] ^= (1 << arcArr[idx][1]);
                    }
                    boolean valid = (countHamPathsST(cur, n) > 0);
                    double nxtSc = valid ? eng.estimateZeroProbSeq(cur, 0.0, fastTrials, rng, dp, arcM, res) : -1.0;

                    if (valid && (nxtSc >= curSc || (nxtSc > 0.0 && rng.nextInt(25) == 0))) {
                        curSc = nxtSc;
                        if (nxtSc > bestSc) { bestSc = nxtSc; bestOm = cur.clone(); }
                    } else {
                        for (int f = flips - 1; f >= 0; f--) {
                            int idx = idxF[f];
                            cur[arcArr[idx][0]] ^= (1 << arcArr[idx][1]);
                        }
                    }
                }
                return new HCOut(bestSc, bestOm);
            }).max(Comparator.comparingDouble(HCOut::score)).orElseThrow();

            // High-precision 200,000-trial certification of the worst discovered graph!
            double exactZp = eng.estimateZeroProbParallel(best.om(), 0.0, 200_000, 0xFACE00L + n * 53L);
            double de = deltaEff(exactZp, n);
            double hcBase = impliedDirHCBase(de, 2);
            double atspBase = impliedATSP12Base(de, 2);
            String verd = (de < 0.03125) ? "BOTH RECORDS ALIVE (<0.031)!"
                        : (de < 0.08533) ? "HC RECORD ALIVE (<0.085)"
                        : "*** FALSIFIED (>0.085)! ***";

            System.out.printf("  %d |    %2d x %-4d     |       %.6f      |    %.6f  |   %.4f^n  |  %.4f^n  | %5d (%2d)    | %s%n",
                    n, restarts, steps, exactZp, de, hcBase, atspBase,
                    countHamPathsST(best.om(), n), countArcs(best.om()), verd);
            System.out.printf("      Worst n=%d Arcs: %s%n", n, formatArcs(best.om()));
            worstList.add(new ExtremalGraph(n, best.om(), exactZp, de));
        }
        return worstList;
    }

    // ==========================================================================================
    // PART IV: HIGH-PRECISION d = 3, delta = 0 AUDIT ON ALL EXTREMAL GRAPHS FOUND!
    // ==========================================================================================

    static void runPart4HighPrecisionD3Audit(List<ExtremalGraph> worstFound) {
        System.out.println("\n==============================================================================================");
        System.out.println(" PART IV: HIGH-PRECISION d = 3, delta = 0 AUDIT ON EXTREMAL GRAPHS (TARGET: (1,2)-ATSP < 2^n!)");
        System.out.println("==============================================================================================\n");
        System.out.println("  Breakthrough Threshold at d = 3:  Break 2^n for Directed (1, 2)-TSP  <==>  d_eff(3) < 0.0078125!");
        System.out.println("  (Compare: Series-Diamond theory at d=3 is 1 - (342/343)^(1/3) = 0.000973 -> 1.9863^n < 2^n!)\n");
        System.out.println("  Extremal Digraph              |  n | Trials  | Pr[g=0] (d=3) | Eff d_eff(3) | Dir-HC (d=3) | (1,2)-ATSP (d=3) | Beats 2^n?");
        System.out.println("  ------------------------------|----|---------|---------------|--------------|--------------|------------------|-----------");

        List<Object[]> d3Tests = new ArrayList<>();
        d3Tests.add(new Object[]{"1-Diamond (exact 1/343)", 4, makeSeriesDiamonds(1)});
        d3Tests.add(new Object[]{"2-Series Diamonds",       7, makeSeriesDiamonds(2)});
        for (ExtremalGraph eg : worstFound) {
            if (eg.n() <= 7) { // d = 3 at n <= 7 has 3^6 = 729 monomials (12 longs) -> blazing fast!
                d3Tests.add(new Object[]{"Hill-Climb Worst n=" + eg.n(), eg.n(), eg.outMask()});
            }
        }

        for (int i = 0; i < d3Tests.size(); i++) {
            String name = (String) d3Tests.get(i)[0];
            int n = (int) d3Tests.get(i)[1];
            int[] om = (int[]) d3Tests.get(i)[2];
            int trials = (n <= 6) ? 200_000 : 80_000;
            ExactPolyEngine eng3 = new ExactPolyEngine(n, 3);
            double zp = eng3.estimateZeroProbParallel(om, 0.0, trials, 0xD30000L + i * 97L);
            double de = deltaEff(zp, n);
            double hcB = impliedDirHCBase(de, 3);
            double atspB = impliedATSP12Base(de, 3);
            System.out.printf("  %-29s | %2d | %,7d |   %.6f    |   %.6f   |   %.5f^n  |    %.5f^n     | %s%n",
                    name, n, trials, zp, de, hcB, atspB,
                    (atspB < 2.0 ? "YES! < 2^n!" : "NO (>2^n)"));
        }
    }

    static String formatArcs(int[] outMask) {
        StringBuilder sb = new StringBuilder();
        for (int u = 0; u < outMask.length; u++) {
            int m = outMask[u];
            while (m != 0) {
                int v = Integer.numberOfTrailingZeros(m);
                m &= m - 1;
                if (sb.length() > 0) sb.append(",");
                sb.append(u).append("->").append(v);
            }
        }
        return sb.toString();
    }
}
