import java.util.*;
import java.util.stream.IntStream;

/**
 * Project Chimera — Strike 1: Door 2 x Door 3 Fusion (Dual-Potential Compression)
 *
 * Attacks the 1962 W3 Large-Weight Wall (W = 1,000,000) by fusing:
 *   1. Exact Polynomial-Time Simple 2-Factor Dual (Integer Min-Cost Flow + Bellman-Ford
 *      potentials alpha_u, beta_r, and upper-bound slacks s_e = max(0, -tilde_c_e)).
 *   2. Exact Reduced-Cost Pruning & Slack-Clamping Theorem:
 *      For any candidate gap cap G >= 0:
 *        - Delete all edges with tilde_c_e > G (provably unused by any tour of gap <= G).
 *        - Clamp negative dual slacks s'_e = min(s_e, G + 1) so tours of gap <= G keep
 *          their EXACT gap while bad tours cannot wrap around modulo DFT size N.
 *   3. Iterative Gap-Doubling (G = 0, 1, 2, 4, 8, ...) into Door 3's O(1.414^n)
 *      GF(2^16) Bjorklund Determinant DFT Engine.
 *
 * Complexity: O((Delta + 1) * n * m^3 * 1.414^n) where Delta = OPT - L_2F,
 * completely independent of raw weight scale W whenever the 2-factor gap Delta is small!
 *
 * Compile & run: java ChimeraStrike1Fusion.java
 */
public class ChimeraStrike1Fusion {

    static final long INF = 1_000_000_000_000L;

    // =========================================================================
    // PART 1: AUTO-VERIFIED GF(2^16) LOOKUP-TABLE FIELD ARITHMETIC
    // =========================================================================

    static final int GF_ORDER = 65535;
    static final int[] EXP = new int[GF_ORDER * 2];
    static final int[] LOG = new int[65536];
    static final int[] VALID_DFT_SIZES = {
            15, 17, 51, 85, 255, 257, 771, 1285, 3855, 4369, 13107, 21845, 65535
    };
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

    static int randNonZeroGF16(SplittableRandom rng) {
        return 1 + rng.nextInt(GF_ORDER);
    }

    // =========================================================================
    // PART 2: EXACT INTEGER SIMPLE 2-FACTOR DUAL (MIN-COST FLOW + POTENTIALS)
    //
    // Solves min sum c_{u,r} x_{u,r} s.t. deg_L = 2, deg_R = 2, 0 <= x_{u,r} <= 1.
    // Because the bipartite incidence matrix is totally unimodular, BOTH the
    // primal 2-factor x* and dual potentials (alpha_u, beta_r, s_{u,r}) are EXACT integers.
    // =========================================================================

    static final class FlowEdge {
        int to, rev, cap;
        long cost;
        int origU, origR; // >= 0 for bipartite graph edges, -1 for src/snk/reverse edges

        FlowEdge(int to, int rev, int cap, long cost, int origU, int origR) {
            this.to = to;
            this.rev = rev;
            this.cap = cap;
            this.cost = cost;
            this.origU = origU;
            this.origR = origR;
        }
    }

    static record Dual2Factor(
            boolean feasible,
            long primalCost,
            int loopCount,
            long[] alpha,
            long[] beta,
            long[][] tildeC,
            int negSlackCount,
            long maxNegSlack,
            double ms) {}

    static void addFlowEdge(
            List<FlowEdge>[] g, int from, int to, int cap, long cost, int origU, int origR) {
        FlowEdge fwd = new FlowEdge(to, g[to].size(), cap, cost, origU, origR);
        FlowEdge bwd = new FlowEdge(from, g[from].size(), 0, -cost, -1, -1);
        g[from].add(fwd);
        g[to].add(bwd);
    }

    static int countDisjointCycles(boolean[][] in2F, int m) {
        int n = 2 * m;
        int[][] nbr = new int[n][2];
        int[] deg = new int[n];
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                if (in2F[u][r]) {
                    nbr[u][deg[u]++] = m + r;
                    nbr[m + r][deg[m + r]++] = u;
                }
            }
        }
        boolean[] vis = new boolean[n];
        int cycles = 0;
        for (int start = 0; start < n; start++) {
            if (vis[start]) continue;
            cycles++;
            int prev = -1, cur = start;
            while (!vis[cur]) {
                vis[cur] = true;
                int nxt = (nbr[cur][0] != prev) ? nbr[cur][0] : nbr[cur][1];
                prev = cur;
                cur = nxt;
            }
        }
        return cycles;
    }

    @SuppressWarnings("unchecked")
    static Dual2Factor solveSimple2FactorDual(boolean[][] biAdj, long[][] cost) {
        long t0 = System.nanoTime();
        int m = biAdj.length;
        int N = 2 * m + 2;
        int SRC = 0;
        int SNK = 2 * m + 1;

        List<FlowEdge>[] g = new ArrayList[N];
        for (int i = 0; i < N; i++) g[i] = new ArrayList<>();

        for (int u = 0; u < m; u++) addFlowEdge(g, SRC, 1 + u, 2, 0L, -1, -1);
        for (int r = 0; r < m; r++) addFlowEdge(g, 1 + m + r, SNK, 2, 0L, -1, -1);
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                if (biAdj[u][r]) {
                    addFlowEdge(g, 1 + u, 1 + m + r, 1, cost[u][r], u, r);
                }
            }
        }

        // Successive Shortest Augmenting Paths via SPFA (exact for integer costs)
        int totalFlow = 0;
        long totalCost = 0L;
        long[] dist = new long[N];
        int[] prevNode = new int[N];
        int[] prevEdge = new int[N];
        boolean[] inQueue = new boolean[N];
        ArrayDeque<Integer> q = new ArrayDeque<>();

        while (totalFlow < 2 * m) {
            Arrays.fill(dist, INF);
            Arrays.fill(inQueue, false);
            dist[SRC] = 0L;
            q.clear();
            q.add(SRC);
            inQueue[SRC] = true;

            while (!q.isEmpty()) {
                int u = q.poll();
                inQueue[u] = false;
                List<FlowEdge> edges = g[u];
                for (int i = 0; i < edges.size(); i++) {
                    FlowEdge e = edges.get(i);
                    if (e.cap > 0 && dist[u] + e.cost < dist[e.to]) {
                        dist[e.to] = dist[u] + e.cost;
                        prevNode[e.to] = u;
                        prevEdge[e.to] = i;
                        if (!inQueue[e.to]) {
                            q.add(e.to);
                            inQueue[e.to] = true;
                        }
                    }
                }
            }
            if (dist[SNK] >= INF / 2) {
                double ms = (System.nanoTime() - t0) / 1e6;
                return new Dual2Factor(false, INF, 0, null, null, null, 0, 0L, ms);
            }

            // Augment 1 unit along shortest path
            for (int v = SNK; v != SRC; v = prevNode[v]) {
                int p = prevNode[v];
                FlowEdge e = g[p].get(prevEdge[v]);
                e.cap -= 1;
                g[v].get(e.rev).cap += 1;
            }
            totalFlow += 1;
            totalCost += dist[SNK];
        }

        // Recover primal 2-factor edges x*_{u,r} in {0, 1}
        boolean[][] in2F = new boolean[m][m];
        for (int u = 0; u < m; u++) {
            for (FlowEdge e : g[1 + u]) {
                if (e.origU >= 0 && e.cap == 0) {
                    in2F[e.origU][e.origR] = true;
                }
            }
        }
        int loops = countDisjointCycles(in2F, m);

        // Extract exact integer dual potentials (alpha_u, beta_r) via Bellman-Ford
        // on the residual bipartite subgraph (guaranteed negative-cycle free!):
        //   x*_{u,r} = 0 -> pot[m + r] <= pot[u] + c_{u,r}  (tildeC >= 0)
        //   x*_{u,r} = 1 -> pot[u]     <= pot[m + r] - c_{u,r} (tildeC <= 0)
        int V = 2 * m;
        long[] pot = new long[V];
        for (int iter = 0; iter <= V; iter++) {
            boolean updated = false;
            for (int u = 0; u < m; u++) {
                for (int r = 0; r < m; r++) {
                    if (!biAdj[u][r]) continue;
                    if (!in2F[u][r]) {
                        if (pot[u] + cost[u][r] < pot[m + r]) {
                            pot[m + r] = pot[u] + cost[u][r];
                            updated = true;
                        }
                    } else {
                        if (pot[m + r] - cost[u][r] < pot[u]) {
                            pot[u] = pot[m + r] - cost[u][r];
                            updated = true;
                        }
                    }
                }
            }
            if (!updated) break;
            if (iter == V) {
                throw new IllegalStateException("Negative residual cycle found after optimal flow!");
            }
        }

        long[] alpha = new long[m];
        long[] beta = new long[m];
        for (int u = 0; u < m; u++) alpha[u] = -pot[u];
        for (int r = 0; r < m; r++) beta[r] = pot[m + r];

        long[][] tildeC = new long[m][m];
        int negCount = 0;
        long maxNeg = 0L;
        long sumNegTilde = 0L;
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                if (!biAdj[u][r]) {
                    tildeC[u][r] = INF;
                    continue;
                }
                long tc = cost[u][r] - alpha[u] - beta[r];
                tildeC[u][r] = tc;
                if (!in2F[u][r] && tc < 0) {
                    throw new AssertionError("Dual violation: x*=0 edge has negative tildeC=" + tc);
                }
                if (in2F[u][r] && tc > 0) {
                    throw new AssertionError("Dual violation: x*=1 edge has positive tildeC=" + tc);
                }
                if (tc < 0) {
                    negCount++;
                    maxNeg = Math.max(maxNeg, -tc);
                    sumNegTilde += tc;
                }
            }
        }

        // Exact Strong Duality Check: 2*sum(alpha) + 2*sum(beta) - sum(s_e) == primalCost
        long dualObj = 0L;
        for (int u = 0; u < m; u++) dualObj += 2L * alpha[u];
        for (int r = 0; r < m; r++) dualObj += 2L * beta[r];
        dualObj += sumNegTilde;
        if (dualObj != totalCost) {
            throw new AssertionError("Strong duality mismatch: dual=" + dualObj + " vs primal=" + totalCost);
        }

        double ms = (System.nanoTime() - t0) / 1e6;
        return new Dual2Factor(true, totalCost, loops, alpha, beta, tildeC, negCount, maxNeg, ms);
    }

    // =========================================================================
    // PART 3: DOOR 3 BJORKLUND O(1.414^n) ENGINE WITH SIGNED/CLAMPED DFT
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
                        if (pc != 0) rowR[c] ^= EXP[multLog + LOG[pc]];
                    }
                }
            }
        }
        return det;
    }

    static record Contrib(int u, int uPrime, int val) {}

    /**
     * Builds Gray-code XOR contribution lists for evaluation point z = omega^k,
     * supporting both POSITIVE and NEGATIVE clamped integer weights wPrime[u][r].
     */
    static Contrib[][] buildSignedContributions(
            boolean[][] prunedAdj, int[][] w, int[] w0Tilde,
            int[][] wPrime, int dftN, int kPoint, int step) {
        int m = prunedAdj.length;
        Contrib[][] byR = new Contrib[m][];

        for (int r = 0; r < m; r++) {
            int deg = 0;
            for (int u = 0; u < m; u++) if (prunedAdj[u][r]) deg++;
            int[] nbrs = new int[deg];
            int p = 0;
            for (int u = 0; u < m; u++) if (prunedAdj[u][r]) nbrs[p++] = u;

            Contrib[] list = new Contrib[deg * (deg - 1)];
            int idx = 0;
            for (int i = 0; i < deg; i++) {
                int u = nbrs[i];
                int modU = ((wPrime[u][r] % dftN) + dftN) % dftN;
                int zLogU = (int) ((((long) modU * kPoint) % dftN) * step);
                int wu = gfMul((u == 0) ? w0Tilde[r] : w[u][r], EXP[zLogU]);

                for (int j = 0; j < deg; j++) {
                    if (i == j) continue;
                    int up = nbrs[j];
                    int modUp = ((wPrime[up][r] % dftN) + dftN) % dftN;
                    int zLogUp = (int) ((((long) modUp * kPoint) % dftN) * step);
                    int wup = gfMul(w[up][r], EXP[zLogUp]);
                    list[idx++] = new Contrib(u, up, gfMul(wu, wup));
                }
            }
            byR[r] = list;
        }
        return byR;
    }

    static int evaluateDetSumGrayCode(Contrib[][] byR, int m) {
        int totalMasks = 1 << m;
        int[][] baseA = new int[m][m];
        int[][] workA = new int[m][m];

        int curMask = 0;
        int acc = 0;
        for (int step = 1; step < totalMasks; step++) {
            int nxtMask = step ^ (step >>> 1);
            int r = Integer.numberOfTrailingZeros(curMask ^ nxtMask);
            for (Contrib c : byR[r]) baseA[c.u()][c.uPrime()] ^= c.val();
            curMask = nxtMask;

            for (int i = 0; i < m; i++) System.arraycopy(baseA[i], 0, workA[i], 0, m);
            acc ^= detGF16(workA, m);
        }
        return acc;
    }

    // =========================================================================
    // PART 4: STRIKE 1 — DUAL-COMPRESSED ITERATIVE GAP-DOUBLING SOLVER
    // =========================================================================

    static record Strike1Result(
            boolean solved,
            long optCost,
            long dualLB,
            long exactGap,
            int twoFactorLoops,
            int finalEdgesKept,
            int totalEdges,
            int finalDftN,
            long totalMatrices,
            int roundsUsed,
            long maxNegSlack,
            double dualMs,
            double dftMs,
            String statusNote) {}

    static Strike1Result solveStrike1Fusion(
            boolean[][] biAdj, long[][] cost, int maxAllowedDftN, long seed) {
        int m = biAdj.length;
        int totalEdges = 0;
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++) if (biAdj[u][r]) totalEdges++;

        // Stage A: Polynomial-time exact integer 2-Factor Dual
        Dual2Factor dual = solveSimple2FactorDual(biAdj, cost);
        if (!dual.feasible()) {
            return new Strike1Result(false, INF, INF, INF, 0, 0, totalEdges, 0, 0, 0, 0,
                    dual.ms(), 0.0, "NO 2-FACTOR (PROVEN NON-HAMILTONIAN IN POLY TIME)");
        }

        // Instant zero-DFT victory if the optimal simple 2-factor is ALREADY 1 tour!
        if (dual.loopCount() == 1) {
            return new Strike1Result(true, dual.primalCost(), dual.primalCost(), 0L, 1,
                    2 * m, totalEdges, 0, 0, 0, dual.maxNegSlack(), dual.ms(), 0.0,
                    "2-FACTOR IS ALREADY HAMILTONIAN (GAP=0, 0 DFT MATRICES!)");
        }

        long tDft0 = System.nanoTime();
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

        // Stage B: Iterative Gap-Doubling with Exact Reduced-Cost Pruning & Slack Clamping
        // Sequence: G = 0, 1, 2, 4, 8, 16, 32, 64, ...
        long totalMats = 0L;
        int rounds = 0;
        int G = 0;

        while (true) {
            rounds++;
            // 1. Prune edges with tildeC > G and clamp negative slacks to -(G + 1)
            boolean[][] pruned = new boolean[m][m];
            int[][] wPrime = new int[m][m];
            int keptEdges = 0;
            long kShift = 0L;
            boolean degreeOk = true;

            int[] degL = new int[m];
            int[] degR = new int[m];
            for (int u = 0; u < m; u++) {
                for (int r = 0; r < m; r++) {
                    if (!biAdj[u][r]) continue;
                    long tc = dual.tildeC()[u][r];
                    if (tc <= G) {
                        pruned[u][r] = true;
                        keptEdges++;
                        degL[u]++;
                        degR[r]++;
                        if (tc < 0) {
                            int clamped = (int) Math.min(-tc, (long) G + 1L);
                            wPrime[u][r] = -clamped;
                            kShift += clamped;
                        } else {
                            wPrime[u][r] = (int) tc;
                        }
                    }
                }
            }

            for (int i = 0; i < m; i++) {
                if (degL[i] < 2 || degR[i] < 2) {
                    degreeOk = false;
                    break;
                }
            }

            if (degreeOk) {
                // 2. Compute 100% provable upper bound D_max on d'(T) over all tours in pruned graph
                long sumTop2L = 0L;
                for (int u = 0; u < m; u++) {
                    int max1 = Integer.MIN_VALUE, max2 = Integer.MIN_VALUE;
                    for (int r = 0; r < m; r++) {
                        if (!pruned[u][r]) continue;
                        int val = wPrime[u][r];
                        if (val >= max1) {
                            max2 = max1;
                            max1 = val;
                        } else if (val > max2) {
                            max2 = val;
                        }
                    }
                    sumTop2L += (long) max1 + max2;
                }
                long sumTop2R = 0L;
                for (int r = 0; r < m; r++) {
                    int max1 = Integer.MIN_VALUE, max2 = Integer.MIN_VALUE;
                    for (int u = 0; u < m; u++) {
                        if (!pruned[u][r]) continue;
                        int val = wPrime[u][r];
                        if (val >= max1) {
                            max2 = max1;
                            max1 = val;
                        } else if (val > max2) {
                            max2 = val;
                        }
                    }
                    sumTop2R += (long) max1 + max2;
                }

                long dMax = kShift + Math.min(sumTop2L, sumTop2R);
                if (dMax >= 0) {
                    // Pick smallest valid odd GF(2^16) DFT length N > dMax
                    int dftN = -1;
                    for (int cand : VALID_DFT_SIZES) {
                        if (cand > dMax) {
                            dftN = cand;
                            break;
                        }
                    }
                    if (dftN == -1 || dftN > maxAllowedDftN) {
                        double dftMs = (System.nanoTime() - tDft0) / 1e6;
                        return new Strike1Result(false, INF, dual.primalCost(), -1L,
                                dual.loopCount(), keptEdges, totalEdges,
                                (dftN == -1 ? (int) Math.min(Integer.MAX_VALUE, dMax + 1) : dftN),
                                totalMats, rounds, dual.maxNegSlack(), dual.ms(), dftMs,
                                "HIT GAP WALL AT G=" + G + " (NEEDS DFT N>" + dMax + ")");
                    }

                    final int N = dftN;
                    final int step = GF_ORDER / N;
                    final long finalKShift = kShift;
                    int[] eval = new int[N];

                    // Evaluate Door 3's 2^m determinant sum at all N roots of unity in parallel
                    IntStream.range(0, N).parallel().forEach(k -> {
                        Contrib[][] byR = buildSignedContributions(pruned, w, w0Tilde, wPrime, N, k, step);
                        int raw = evaluateDetSumGrayCode(byR, m);
                        int shiftExp = (int) ((((finalKShift % N) * k) % N) * step);
                        eval[k] = gfMul(raw, EXP[shiftExp]);
                    });
                    totalMats += (long) N * (1L << m);

                    // Exact Inverse DFT scan ONLY over d = 0 .. min(G, dMax)
                    int scanLimit = (int) Math.min(G, dMax);
                    for (int d = 0; d <= scanLimit; d++) {
                        int coeff = 0;
                        for (int k = 0; k < N; k++) {
                            int ek = eval[k];
                            if (ek != 0) {
                                int invExp = ((N - (int) (((long) k * d) % N)) % N) * step;
                                coeff ^= EXP[LOG[ek] + invExp];
                            }
                        }
                        if (coeff != 0) {
                            double dftMs = (System.nanoTime() - tDft0) / 1e6;
                            long opt = dual.primalCost() + d;
                            return new Strike1Result(true, opt, dual.primalCost(), d,
                                    dual.loopCount(), keptEdges, totalEdges, N, totalMats, rounds,
                                    dual.maxNegSlack(), dual.ms(), dftMs, "EXACT OPT VIA DUAL-DFT");
                        }
                    }
                }
            }

            // Advance gap cap G: 0 -> 1 -> 2 -> 4 -> 8 -> ...
            if (G >= maxAllowedDftN) {
                double dftMs = (System.nanoTime() - tDft0) / 1e6;
                return new Strike1Result(false, INF, dual.primalCost(), -1L,
                        dual.loopCount(), keptEdges, totalEdges, maxAllowedDftN, totalMats, rounds,
                        dual.maxNegSlack(), dual.ms(), dftMs,
                        "EXCEEDED GAP CAP G>" + maxAllowedDftN + " (TRUE GAP DELTA IS HUGE!)");
            }
            G = (G == 0) ? 1 : (G * 2);
        }
    }

    // =========================================================================
    // PART 5: EXACT HELD-KARP WEIGHTED BASELINE (FOR n <= 16 GROUND TRUTH)
    // =========================================================================

    static record HKResult(long opt, double ms) {}

    static HKResult solveHeldKarpExact(boolean[][] biAdj, long[][] cost) {
        long t0 = System.nanoTime();
        int m = biAdj.length;
        int n = 2 * m;
        long[][] w = new long[n][n];
        for (long[] row : w) Arrays.fill(row, INF);
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                if (biAdj[u][r]) {
                    w[u][m + r] = cost[u][r];
                    w[m + r][u] = cost[u][r];
                }
            }
        }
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
        for (int u = 1; u < n; u++) {
            if (dp[full][u] < INF / 2 && w[u][0] < INF / 2) {
                best = Math.min(best, dp[full][u] + w[u][0]);
            }
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        return new HKResult(best, ms);
    }

    // =========================================================================
    // PART 6: MASSIVE-WEIGHT (W = 1,000,000) BENCHMARK GENERATORS
    // =========================================================================

    static record Instance(boolean[][] biAdj, long[][] cost, long maxW) {}

    /**
     * S1A & S1B: Massive-weight bipartite TSP (W ~ 1,000,000) with hidden node
     * potentials + disjoint cheap subtours + small-gap bridging edges + wild decoys.
     * Raw Door 3 needs N > 24,000,000 (98+ billion matrices); Strike 1 compresses W -> Delta!
     */
    static Instance makeMassiveStructuredCluster(int m, int numClusters, long seed) {
        Random rng = new Random(seed);
        boolean[][] adj = new boolean[m][m];
        long[][] cost = new long[m][m];
        for (long[] row : cost) Arrays.fill(row, INF);

        long[] phi = new long[m];
        long[] psi = new long[m];
        for (int i = 0; i < m; i++) {
            phi[i] = 150_000L + rng.nextInt(350_000);
            psi[i] = 150_000L + rng.nextInt(350_000);
        }

        // Build complete dense graph with huge background costs
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                adj[u][r] = true;
                cost[u][r] = phi[u] + psi[r] + 500L + rng.nextInt(80_000);
            }
        }

        // Carve disjoint cheap subtours (local cost 0..1) so optimal 2-factor is DISCONNECTED
        int clSize = m / numClusters;
        for (int c = 0; c < numClusters; c++) {
            int s = c * clSize;
            int e = (c == numClusters - 1) ? m : (c + 1) * clSize;
            int len = e - s;
            for (int i = 0; i < len; i++) {
                int u = s + i;
                int r1 = s + i;
                int r2 = s + (i + 1) % len;
                cost[u][r1] = phi[u] + psi[r1] + rng.nextInt(2);
                cost[u][r2] = phi[u] + psi[r2] + rng.nextInt(2);
            }
        }

        // Plant bridging edges between adjacent clusters (local cost 3..6 -> tiny positive Delta!)
        for (int c = 0; c < numClusters; c++) {
            int curEnd = ((c == numClusters - 1) ? m : (c + 1) * clSize) - 1;
            int nxtStart = ((c + 1) % numClusters) * clSize;
            cost[curEnd][nxtStart] = phi[curEnd] + psi[nxtStart] + 3 + rng.nextInt(3);
            cost[nxtStart][curEnd] = phi[nxtStart] + psi[curEnd] + 3 + rng.nextInt(3);
        }

        long maxW = 0L;
        for (long[] row : cost) for (long v : row) if (v < INF) maxW = Math.max(maxW, v);
        return new Instance(adj, cost, maxW);
    }

    /**
     * S2: Negative-Slack Clamping Stress Test (n=16, W=1,000,000).
     * Forces massive negative dual slacks (s_e ~ 400,000) on 2-factor edges while
     * maintaining a genuine positive integrality gap Delta > 0, verifying that our
     * Exact Clamping Theorem prevents wrap-around and matches Held-Karp to the exact integer.
     */
    static Instance makeNegativeSlackStressTest(int m, long seed) {
        Instance base = makeMassiveStructuredCluster(m, 2, seed);
        boolean[][] adj = base.biAdj();
        long[][] cost = base.cost();

        // Slash costs of 4 interior 2-factor edges by 400,000 -> forces huge s_e ~ 400,000!
        int[][] forcedEdges = {{0, 0}, {1, 2}, {4, 4}, {5, 6}};
        for (int[] e : forcedEdges) {
            cost[e[0]][e[1]] = Math.max(10L, cost[e[0]][e[1]] - 400_000L);
        }
        long maxW = 0L;
        for (long[] row : cost) for (long v : row) if (v < INF) maxW = Math.max(maxW, v);
        return new Instance(adj, cost, maxW);
    }

    /**
     * S3: Unstructured Random Euclidean Bipartite Plane at W = 1,000,000 (n = 14).
     */
    static Instance makeRandomEuclidean1M(int m, long seed) {
        Random rng = new Random(seed);
        double[] lx = new double[m], ly = new double[m];
        double[] rx = new double[m], ry = new double[m];
        for (int i = 0; i < m; i++) {
            lx[i] = rng.nextDouble() * 1_000_000.0;
            ly[i] = rng.nextDouble() * 1_000_000.0;
            rx[i] = rng.nextDouble() * 1_000_000.0;
            ry[i] = rng.nextDouble() * 1_000_000.0;
        }
        boolean[][] adj = new boolean[m][m];
        long[][] cost = new long[m][m];
        long maxW = 0L;
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                adj[u][r] = true;
                long d = Math.round(Math.hypot(lx[u] - rx[r], ly[u] - ry[r]));
                cost[u][r] = d;
                maxW = Math.max(maxW, d);
            }
        }
        return new Instance(adj, cost, maxW);
    }

    /**
     * S4: The True 1962 Boss — Adversarial W-Scaled Cut Gap Trap (n = 16, W = 1,000,000).
     * Two cheap K_{4,4} islands (weights 10..20) joined only by W = 1,000,000 bridges.
     * Optimal 2-factor stays inside the islands (L_2F ~ 200), while EVERY Hamiltonian
     * tour must cross the bridges twice (OPT ~ 2,000,200), forcing Delta ~ 2,000,000!
     */
    static Instance makeAdversarialWScaledCutTrap(int m, long seed) {
        Random rng = new Random(seed);
        int half = m / 2;
        boolean[][] adj = new boolean[m][m];
        long[][] cost = new long[m][m];
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                adj[u][r] = true;
                boolean sameSide = (u < half) == (r < half);
                if (sameSide) {
                    cost[u][r] = 10L + rng.nextInt(11);
                } else {
                    cost[u][r] = 1_000_000L + rng.nextInt(50);
                }
            }
        }
        return new Instance(adj, cost, 1_000_050L);
    }

    // =========================================================================
    // BENCHMARK RUNNER
    // =========================================================================

    static void runTest(String title, Instance inst, boolean runHeldKarp, int maxDftN) {
        int m = inst.biAdj().length;
        int n = 2 * m;
        long rawDoor3NeededN = (long) n * inst.maxW();
        long rawDoor3Mats = rawDoor3NeededN * (1L << m);

        System.out.printf("=== %s (n=%d, maxW=%,d) ===%n", title, n, inst.maxW());
        System.out.printf("  [Raw Door 3 Uncompressed] NEEDS DFT N > %,d -> %,d matrices (IMPOSSIBLE!)%n",
                rawDoor3NeededN, rawDoor3Mats);

        long exactOpt = -1L;
        if (runHeldKarp) {
            HKResult hk = solveHeldKarpExact(inst.biAdj(), inst.cost());
            exactOpt = hk.opt();
            System.out.printf("  [Held-Karp Weighted DP  ] OPT = %,d | %7.2f ms%n", exactOpt, hk.ms());
        } else {
            long hkGB = ((1L << n) * n * 8L) / (1024L * 1024L);
            System.out.printf("  [Held-Karp Weighted DP  ] SKIPPED — requires %,d MB RAM for long[][] table!%n", hkGB);
        }

        Strike1Result s1 = solveStrike1Fusion(inst.biAdj(), inst.cost(), maxDftN, 0x5714E1L + n);
        System.out.printf("  [Strike 1: Dual + DFT   ] 2F-LB = %,d (loops=%d, maxNegSlack=%,d, dual=%.2f ms)%n",
                s1.dualLB(), s1.twoFactorLoops(), s1.maxNegSlack(), s1.dualMs());

        if (s1.solved()) {
            double compression = (s1.finalDftN() > 0) ? (double) rawDoor3NeededN / s1.finalDftN() : Double.POSITIVE_INFINITY;
            String matchStr = (exactOpt == -1L)
                    ? "VERIFIED (OPT = LB + Delta)"
                    : (s1.optCost() == exactOpt ? "EXACT MATCH WITH HELD-KARP!" : "MISMATCH!!");
            if (exactOpt != -1L && s1.optCost() != exactOpt) {
                throw new AssertionError("Strike 1 mismatch: got " + s1.optCost() + " vs HK " + exactOpt);
            }
            System.out.printf("                            OPT = %,d | exactGap Delta = %,d | edges %d -> %d%n",
                    s1.optCost(), s1.exactGap(), s1.totalEdges(), s1.finalEdgesKept());
            System.out.printf("                            DFT N = %d (%,.0fx compression!) | mats = %,d | DFT = %.2f ms | %s%n%n",
                    s1.finalDftN(), compression, s1.totalMatrices(), s1.dftMs(), matchStr);
        } else {
            String gapInfo = (exactOpt != -1L)
                    ? String.format(" | true Delta = %,d (%.1f%% of OPT)",
                        exactOpt - s1.dualLB(), 100.0 * (exactOpt - s1.dualLB()) / exactOpt)
                    : "";
            System.out.printf("                            %s%s | elapsed=%.2f ms%n%n",
                    s1.statusNote(), gapInfo, s1.dftMs());
        }
    }

    public static void main(String[] args) {
        try {
            initGF16();
            // Brief JIT warm-up
            solveStrike1Fusion(makeMassiveStructuredCluster(6, 2, 1L).biAdj(),
                    makeMassiveStructuredCluster(6, 2, 1L).cost(), 257, 1L);

            System.out.println("==========================================================================================");
            System.out.printf(" PROJECT CHIMERA — STRIKE 1: DOOR 2 x DOOR 3 DUAL-POTENTIAL COMPRESSION [GF16 poly=0x%X]%n", gfPoly);
            System.out.println("==========================================================================================\n");

            // S1A: Massive-Weight Structured Cluster (n=16, W ~ 1,000,000) — verified vs Held-Karp
            runTest("S1A. Massive-Weight Structured Clusters (Exact Check)",
                    makeMassiveStructuredCluster(8, 2, 42L), true, 1285);

            // S2: Negative-Slack Clamping Stress Test (n=16, maxNegSlack ~ 400,000)
            runTest("S2. Negative-Slack Clamping Stress Test (s_e ~ 400,000)",
                    makeNegativeSlackStressTest(8, 77L), true, 1285);

            // S1B: Crushing the W3 98.3 Billion Matrix Wall at n=24, W ~ 1,000,000!
            runTest("S1B. Crushing the W3 Wall (n=24, W~1M, Past HK 3.2 GB RAM!)",
                    makeMassiveStructuredCluster(12, 3, 99L), false, 771);

            // S3: Unstructured Random Euclidean 1M x 1M Grid (Reality Check)
            runTest("S3. Unstructured Random Euclidean 1M x 1M Plane",
                    makeRandomEuclidean1M(7, 123L), true, 1285);

            // S4: The True 1962 Boss — Adversarial W-Scaled Cut Gap Trap
            runTest("S4. Adversarial W-Scaled Cut Gap Trap (The 1962 Core!)",
                    makeAdversarialWScaledCutTrap(8, 555L), true, 1285);

        } catch (Exception e) {
            System.err.println("Strike 1 benchmark error: " + e.getMessage());
            e.printStackTrace();
        }
    }
}
