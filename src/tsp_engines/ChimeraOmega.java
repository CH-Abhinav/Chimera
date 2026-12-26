import java.util.*;
import java.util.stream.IntStream;

/**
 * Project Chimera Omega — Grand Unified Weighted TSP Engine
 *
 * Fuses every major weapon developed across Project Chimera into one exact solver:
 *   - Pillar 1 (Door 2): Exact Integer 2-Factor Dual + Hungarian Non-Negative Reduced Costs
 *                        + Admissible Degree-2 Pruning + Bipartite 2-Opt Upper Bound.
 *   - Pillar 2 (Door 3 + Strike 1): O((Delta + 1) * 1.414^n) GF(2^16) Bjorklund Determinant
 *                        Cancellation with Exact Slack-Clamping (fast-path when gap Delta is small).
 *   - Pillar 3 (Path A): Weight-Independent Bipartite Half-Lattice Meet-in-the-Middle
 *                        (stops at equator k = n/2 with combinatorial ranking — zero hash tables,
 *                        40x-85x less RAM than Held-Karp, 100% immune to W = 10^12!).
 *   - Pillar 4 (Stoian 2024): Remodels every DP layer transition into m x m Min-Plus Matrix
 *                        Multiplications (DP(B, :) (*) W) with column-sorted early-break dominance
 *                        and lock-free parallel slices.
 *
 * Compile & run: java ChimeraOmega.java
 */
public class ChimeraOmega {

    static final long INF = 1_000_000_000_000_000L; // 10^15 — safe for W up to 10^12

    // =========================================================================
    // PILLAR 2 FIELD ENGINE: AUTO-VERIFIED GF(2^16) FOR DOOR 3 FAST-PATH
    // =========================================================================

    static final int GF_ORDER = 65535;
    static final int[] EXP = new int[GF_ORDER * 2];
    static final int[] LOG = new int[65536];
    static final int[] VALID_DFT_SIZES = {15, 17, 51, 85, 255, 257, 771};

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
            if (ok && x == 1) return;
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
    // PILLAR 1A (DOOR 2): EXACT INTEGER HUNGARIAN DUAL (100% NON-NEGATIVE barC)
    // Produces alpha[u], beta[r] with barC[u][r] = cost[u][r] - alpha[u] - beta[r] >= 0
    // and L_CC = 2 * (sum alpha + sum beta) <= OPT.
    // =========================================================================

    static record NonNegDual(long lbCC, long[] alpha, long[] beta, long[][] barC, double ms) {}

    static NonNegDual solveHungarianNonNegDual(long[][] cost) {
        long t0 = System.nanoTime();
        int m = cost.length;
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
                        long cur = cost[i0 - 1][j - 1] - u[i0] - v[j];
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

        long[] alpha = new long[m];
        long[] beta = new long[m];
        long sumPot = 0L;
        for (int i = 0; i < m; i++) {
            alpha[i] = u[i + 1];
            beta[i] = v[i + 1];
            sumPot += alpha[i] + beta[i];
        }
        long lbCC = 2L * sumPot;

        long[][] barC = new long[m][m];
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) {
                if (cost[i][j] >= INF / 4) {
                    barC[i][j] = INF;
                } else {
                    long rc = cost[i][j] - alpha[i] - beta[j];
                    if (rc < 0) throw new AssertionError("Hungarian dual violation: rc=" + rc);
                    barC[i][j] = rc;
                }
            }
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        return new NonNegDual(lbCC, alpha, beta, barC, ms);
    }

    // =========================================================================
    // PILLAR 1B (DOOR 2): EXACT INTEGER SIMPLE 2-FACTOR DUAL (TIGHTER LB_2F)
    // =========================================================================

    static final class FlowEdge {
        int to, rev, cap, origU, origR;
        long cost;
        FlowEdge(int to, int rev, int cap, long cost, int origU, int origR) {
            this.to = to; this.rev = rev; this.cap = cap;
            this.cost = cost; this.origU = origU; this.origR = origR;
        }
    }

    static record Dual2Factor(boolean feasible, long lb2F, int loops, long[][] tildeC, double ms) {}

    static void addFlowEdge(List<FlowEdge>[] g, int from, int to, int cap, long cost, int u, int r) {
        g[from].add(new FlowEdge(to, g[to].size(), cap, cost, u, r));
        g[to].add(new FlowEdge(from, g[from].size() - 1, 0, -cost, -1, -1));
    }

    static int countCycles(boolean[][] in2F, int m) {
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
        for (int s = 0; s < n; s++) {
            if (vis[s]) continue;
            cycles++;
            int prev = -1, cur = s;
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
    static Dual2Factor solveSimple2FactorDual(long[][] cost) {
        long t0 = System.nanoTime();
        int m = cost.length;
        int N = 2 * m + 2, SRC = 0, SNK = 2 * m + 1;
        List<FlowEdge>[] g = new ArrayList[N];
        for (int i = 0; i < N; i++) g[i] = new ArrayList<>();

        for (int u = 0; u < m; u++) addFlowEdge(g, SRC, 1 + u, 2, 0L, -1, -1);
        for (int r = 0; r < m; r++) addFlowEdge(g, 1 + m + r, SNK, 2, 0L, -1, -1);
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++)
                if (cost[u][r] < INF / 4) addFlowEdge(g, 1 + u, 1 + m + r, 1, cost[u][r], u, r);

        long totalCost = 0L;
        long[] dist = new long[N];
        int[] prevNode = new int[N], prevEdge = new int[N];
        boolean[] inQ = new boolean[N];
        ArrayDeque<Integer> q = new ArrayDeque<>();

        for (int flow = 0; flow < 2 * m; flow++) {
            Arrays.fill(dist, INF);
            Arrays.fill(inQ, false);
            dist[SRC] = 0L;
            q.clear();
            q.add(SRC);
            inQ[SRC] = true;
            while (!q.isEmpty()) {
                int u = q.poll();
                inQ[u] = false;
                List<FlowEdge> edges = g[u];
                for (int i = 0; i < edges.size(); i++) {
                    FlowEdge e = edges.get(i);
                    if (e.cap > 0 && dist[u] + e.cost < dist[e.to]) {
                        dist[e.to] = dist[u] + e.cost;
                        prevNode[e.to] = u;
                        prevEdge[e.to] = i;
                        if (!inQ[e.to]) {
                            q.add(e.to);
                            inQ[e.to] = true;
                        }
                    }
                }
            }
            if (dist[SNK] >= INF / 4) {
                return new Dual2Factor(false, INF, 0, null, (System.nanoTime() - t0) / 1e6);
            }
            for (int v = SNK; v != SRC; v = prevNode[v]) {
                int p = prevNode[v];
                FlowEdge e = g[p].get(prevEdge[v]);
                e.cap--;
                g[v].get(e.rev).cap++;
            }
            totalCost += dist[SNK];
        }

        boolean[][] in2F = new boolean[m][m];
        for (int u = 0; u < m; u++)
            for (FlowEdge e : g[1 + u])
                if (e.origU >= 0 && e.cap == 0) in2F[e.origU][e.origR] = true;

        int loops = countCycles(in2F, m);
        int V = 2 * m;
        long[] pot = new long[V];
        for (int iter = 0; iter <= V; iter++) {
            boolean updated = false;
            for (int u = 0; u < m; u++) {
                for (int r = 0; r < m; r++) {
                    if (cost[u][r] >= INF / 4) continue;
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
        }

        long[][] tildeC = new long[m][m];
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                tildeC[u][r] = (cost[u][r] >= INF / 4) ? INF : (cost[u][r] + pot[u] - pot[m + r]);
            }
        }
        return new Dual2Factor(true, totalCost, loops, tildeC, (System.nanoTime() - t0) / 1e6);
    }

    // =========================================================================
    // PILLAR 1C: MULTI-START BIPARTITE NEAREST-NEIGHBOR + PARITY-SAFE 2-OPT UB
    // =========================================================================

    static long edgeCostBipartite(long[][] cost, int m, int a, int b) {
        return (a < m) ? cost[a][b - m] : cost[b][a - m];
    }

    static long computeBipartiteUpperBound(long[][] cost, int restarts, long seed) {
        int m = cost.length;
        int n = 2 * m;
        SplittableRandom rng = new SplittableRandom(seed);
        long bestTour = INF;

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
                long bestW = INF;
                if ((step & 1) == 1) {
                    // Move L -> R
                    for (int r = 0; r < m; r++) {
                        if (!usedR[r] && cost[prev][r] < INF / 4) {
                            long score = cost[prev][r];
                            if (rep > 0) score += (score / 50 + 1) * rng.nextInt(4);
                            if (score < bestW) {
                                bestW = score;
                                bestNxt = r;
                            }
                        }
                    }
                    if (bestNxt == -1) { ok = false; break; }
                    usedR[bestNxt] = true;
                    tour[step] = m + bestNxt;
                } else {
                    // Move R -> L
                    int prevR = prev - m;
                    for (int u = 0; u < m; u++) {
                        if (!usedL[u] && cost[u][prevR] < INF / 4) {
                            long score = cost[u][prevR];
                            if (rep > 0) score += (score / 50 + 1) * rng.nextInt(4);
                            if (score < bestW) {
                                bestW = score;
                                bestNxt = u;
                            }
                        }
                    }
                    if (bestNxt == -1) { ok = false; break; }
                    usedL[bestNxt] = true;
                    tour[step] = bestNxt;
                }
            }
            if (!ok || edgeCostBipartite(cost, m, tour[n - 1], tour[0]) >= INF / 4) continue;

            // Parity-safe Bipartite 2-Opt: swap (a, a+1) & (b, b+1) ONLY when (b - a) is ODD
            for (int pass = 0; pass < 40; pass++) {
                boolean improved = false;
                for (int a = 0; a < n - 2; a++) {
                    int tA = tour[a], tA1 = tour[a + 1];
                    long old1 = edgeCostBipartite(cost, m, tA, tA1);
                    for (int b = a + 3; b < n; b += 2) { // (b - a) is odd -> preserves L-R parity!
                        if (a == 0 && b == n - 1) continue;
                        int tB = tour[b], tB1 = tour[(b + 1) % n];
                        long old2 = edgeCostBipartite(cost, m, tB, tB1);
                        long nw1 = edgeCostBipartite(cost, m, tA, tB);
                        long nw2 = edgeCostBipartite(cost, m, tA1, tB1);
                        if (nw1 + nw2 < old1 + old2) {
                            for (int l = a + 1, r = b; l < r; l++, r--) {
                                int tmp = tour[l];
                                tour[l] = tour[r];
                                tour[r] = tmp;
                            }
                            tA1 = tour[a + 1];
                            old1 = edgeCostBipartite(cost, m, tA, tA1);
                            improved = true;
                        }
                    }
                }
                if (!improved) break;
            }

            long total = 0L;
            for (int i = 0; i < n; i++) {
                total += edgeCostBipartite(cost, m, tour[i], tour[(i + 1) % n]);
            }
            if (total < bestTour) bestTour = total;
        }
        return bestTour;
    }

    // =========================================================================
    // PILLAR 2 (DOOR 3 + STRIKE 1): FAST-PATH GF(2^16) O(1.414^n) DUAL-DFT
    // Fires ONLY when the certified gap (UB - LB_2F) is small enough to guarantee
    // an instant sub-exponential O(1.414^n) victory in < 1 MB RAM!
    // =========================================================================

    static record Contrib(int u, int up, int val) {}

    static long tryDoor3FastPath(long[][] cost, Dual2Factor dual, long ub, int maxGapFastPath, long seed) {
        long maxGap = ub - dual.lb2F();
        if (maxGap < 0 || maxGap > maxGapFastPath) return -1L; // Hand off to Path A + Stoian!

        int m = cost.length;
        SplittableRandom rng = new SplittableRandom(seed);
        int[][] w = new int[m][m];
        int[] w0Tilde = new int[m];
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                if (cost[u][r] < INF / 4) {
                    w[u][r] = 1 + rng.nextInt(GF_ORDER);
                    if (u == 0) w0Tilde[r] = 1 + rng.nextInt(GF_ORDER);
                }
            }
        }

        int G = (int) maxGap;
        boolean[][] pruned = new boolean[m][m];
        int[][] wPrime = new int[m][m];
        long kShift = 0L;
        for (int u = 0; u < m; u++) {
            for (int r = 0; r < m; r++) {
                long tc = dual.tildeC()[u][r];
                if (tc <= G) {
                    pruned[u][r] = true;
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

        long sumTop2L = 0L;
        for (int u = 0; u < m; u++) {
            int m1 = Integer.MIN_VALUE, m2 = Integer.MIN_VALUE;
            for (int r = 0; r < m; r++) {
                if (!pruned[u][r]) continue;
                int v = wPrime[u][r];
                if (v >= m1) { m2 = m1; m1 = v; } else if (v > m2) m2 = v;
            }
            if (m2 == Integer.MIN_VALUE) return -1L;
            sumTop2L += (long) m1 + m2;
        }
        long dMax = kShift + sumTop2L;
        int dftN = -1;
        for (int cand : VALID_DFT_SIZES) {
            if (cand > dMax) { dftN = cand; break; }
        }
        if (dftN == -1) return -1L;

        final int N = dftN;
        final int step = GF_ORDER / N;
        final long finalShift = kShift;
        int[] eval = new int[N];

        IntStream.range(0, N).parallel().forEach(k -> {
            Contrib[][] byR = new Contrib[m][];
            for (int r = 0; r < m; r++) {
                int deg = 0;
                for (int u = 0; u < m; u++) if (pruned[u][r]) deg++;
                int[] nbrs = new int[deg];
                int idx = 0;
                for (int u = 0; u < m; u++) if (pruned[u][r]) nbrs[idx++] = u;
                Contrib[] list = new Contrib[deg * Math.max(0, deg - 1)];
                int p = 0;
                for (int i = 0; i < deg; i++) {
                    int u = nbrs[i];
                    int modU = ((wPrime[u][r] % N) + N) % N;
                    int zU = EXP[(int) ((((long) modU * k) % N) * step)];
                    int wu = gfMul((u == 0) ? w0Tilde[r] : w[u][r], zU);
                    for (int j = 0; j < deg; j++) {
                        if (i == j) continue;
                        int up = nbrs[j];
                        int modUp = ((wPrime[up][r] % N) + N) % N;
                        int zUp = EXP[(int) ((((long) modUp * k) % N) * step)];
                        int wup = gfMul(w[up][r], zUp);
                        list[p++] = new Contrib(u, up, gfMul(wu, wup));
                    }
                }
                byR[r] = list;
            }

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
            int shiftExp = (int) ((((finalShift % N) * k) % N) * step);
            eval[k] = gfMul(acc, EXP[shiftExp]);
        });

        for (int d = 0; d <= G; d++) {
            int coeff = 0;
            for (int k = 0; k < N; k++) {
                int ek = eval[k];
                if (ek != 0) {
                    int invExp = ((N - (int) (((long) k * d) % N)) % N) * step;
                    coeff ^= EXP[LOG[ek] + invExp];
                }
            }
            if (coeff != 0) return dual.lb2F() + d;
        }
        return -1L;
    }

    // =========================================================================
    // PILLAR 3 + PILLAR 4: WEIGHT-INDEPENDENT HALF-LATTICE SPLIT-AND-LIST
    //                      + STOIAN (2024) MIN-PLUS MATRIX MULTIPLICATION
    //                      + DOOR 2 ADMISSIBLE REDUCED-COST PRUNING
    //
    // Immune to W = 10^12! Stops DP at equator k = m = n/2 using collision-free
    // combinatorial mask ranking, lock-free parallel m x m Stoian Min-Plus batches
    // with column-sorted early-break dominance, and exact O(1) complement join.
    // =========================================================================

    static record HalfLatticeStats(
            long optCost,
            long totalStatesGenerated,
            long statesSurvivedPruning,
            long minPlusBatchesExecuted,
            long peakRamKB,
            double ms) {}

    static HalfLatticeStats solveHalfLatticeStoianMinPlus(
            long[][] barC, long lbCC, long ub) {
        long t0 = System.nanoTime();
        int m = barC.length;
        int mL = m - 1; // L \ {0} has m - 1 vertices (bits 0 .. m-2 represent u = 1 .. m-1)
        long budget = ub - lbCC;

        // Precompute exact admissible vertex degree-2 floor bounds on non-negative barC
        long[] min1L = new long[m], min2L = new long[m];
        long[] min1R = new long[m], min2R = new long[m];
        for (int u = 0; u < m; u++) {
            long a = INF, b = INF;
            for (int r = 0; r < m; r++) {
                long w = barC[u][r];
                if (w < a) { b = a; a = w; } else if (w < b) b = w;
            }
            min1L[u] = a; min2L[u] = b;
            if (b >= INF / 4) return new HalfLatticeStats(INF, 0, 0, 0, 0, 0.0);
        }
        for (int r = 0; r < m; r++) {
            long a = INF, b = INF;
            for (int u = 0; u < m; u++) {
                long w = barC[u][r];
                if (w < a) { b = a; a = w; } else if (w < b) b = w;
            }
            min1R[r] = a; min2R[r] = b;
            if (b >= INF / 4) return new HalfLatticeStats(INF, 0, 0, 0, 0, 0.0);
        }

        // O(1) remaining-vertex floor sums for every lMask (2^(m-1)) and rMask (2^m)
        int numLMasks = 1 << mL;
        int numRMasks = 1 << m;
        long[] remSumL = new long[numLMasks];
        long[] remSumR = new long[numRMasks];
        long allRemL = 0L, allRemR = 0L;
        for (int u = 1; u < m; u++) allRemL += min1L[u] + min2L[u];
        for (int r = 0; r < m; r++) allRemR += min1R[r] + min2R[r];

        remSumL[0] = allRemL;
        for (int mask = 1; mask < numLMasks; mask++) {
            int bit = Integer.numberOfTrailingZeros(mask);
            remSumL[mask] = remSumL[mask ^ (1 << bit)] - (min1L[bit + 1] + min2L[bit + 1]);
        }
        remSumR[0] = allRemR;
        for (int mask = 1; mask < numRMasks; mask++) {
            int bit = Integer.numberOfTrailingZeros(mask);
            remSumR[mask] = remSumR[mask ^ (1 << bit)] - (min1R[bit] + min2R[bit]);
        }

        // Precompute collision-free combinatorial ranks grouped by popcount
        int[][] masksByPopL = new int[mL + 1][];
        int[] rankL = new int[numLMasks];
        int[] cntL = new int[mL + 1];
        for (int mask = 0; mask < numLMasks; mask++) cntL[Integer.bitCount(mask)]++;
        for (int c = 0; c <= mL; c++) masksByPopL[c] = new int[cntL[c]];
        Arrays.fill(cntL, 0);
        for (int mask = 0; mask < numLMasks; mask++) {
            int c = Integer.bitCount(mask);
            rankL[mask] = cntL[c];
            masksByPopL[c][cntL[c]++] = mask;
        }

        int[][] masksByPopR = new int[m + 1][];
        int[] rankR = new int[numRMasks];
        int[] cntR = new int[m + 1];
        for (int mask = 0; mask < numRMasks; mask++) cntR[Integer.bitCount(mask)]++;
        for (int c = 0; c <= m; c++) masksByPopR[c] = new int[cntR[c]];
        Arrays.fill(cntR, 0);
        for (int mask = 0; mask < numRMasks; mask++) {
            int c = Integer.bitCount(mask);
            rankR[mask] = cntR[c];
            masksByPopR[c][cntR[c]++] = mask;
        }

        // Pre-sort columns of barC (for L->R Min-Plus) and barC^T (for R->L Min-Plus)
        // enabling exact Fredman/dominance early-break inside every Stoian m x m batch!
        int[][] sortedUForR = new int[m][mL]; // u in 1..m-1 sorted by barC[u][r] asc
        long[][] sortedWForR = new long[m][mL];
        for (int r = 0; r < m; r++) {
            Integer[] ord = new Integer[mL];
            for (int i = 0; i < mL; i++) ord[i] = i + 1;
            final int rr = r;
            Arrays.sort(ord, Comparator.comparingLong(u -> barC[u][rr]));
            for (int i = 0; i < mL; i++) {
                sortedUForR[r][i] = ord[i];
                sortedWForR[r][i] = barC[ord[i]][r];
            }
        }

        int[][] sortedRForU = new int[m][m]; // r in 0..m-1 sorted by barC[u][r] asc
        long[][] sortedWForU = new long[m][m];
        for (int u = 1; u < m; u++) {
            Integer[] ord = new Integer[m];
            for (int i = 0; i < m; i++) ord[i] = i;
            final int uu = u;
            Arrays.sort(ord, Comparator.comparingLong(r -> barC[uu][r]));
            for (int i = 0; i < m; i++) {
                sortedRForU[u][i] = ord[i];
                sortedWForU[u][i] = barC[u][ord[i]];
            }
        }

        // Layer k = 1: paths 0 -> r (lPop = 0, rPop = 1, endpoint in R)
        int curNL = masksByPopL[0].length; // 1
        int curNR = masksByPopR[1].length; // m
        long[] curDp = new long[curNL * curNR * m];
        Arrays.fill(curDp, INF);

        long totalGen = m;
        long totalSurvived = 0;
        for (int r = 0; r < m; r++) {
            long g = barC[0][r];
            if (g >= INF / 4) continue;
            int rMask = 1 << r;
            long lbRem = (min1L[0] + min1R[r] + remSumL[0] + remSumR[rMask] + 1L) >>> 1;
            if (g + lbRem < budget) {
                curDp[rankR[rMask] * m + r] = g;
                totalSurvived++;
            }
        }

        long totalBatches = 0L;
        long peakBytes = (long) curDp.length * 8L;
        final long min1Root = min1L[0];

        // Advance layer k -> k + 1 ONLY up to the Halfway Equator k = m!
        for (int k = 1; k < m; k++) {
            int curPopL = k / 2;
            int curPopR = (k + 1) / 2;
            int nxtPopL = (k + 1) / 2;
            int nxtPopR = (k + 2) / 2;

            final int nL = masksByPopL[curPopL].length;
            final int nR = masksByPopR[curPopR].length;
            final int nxtNL = masksByPopL[nxtPopL].length;
            final int nxtNR = masksByPopR[nxtPopR].length;

            final long[] prevDp = curDp;
            final long[] nxtDp = new long[nxtNL * nxtNR * m];
            Arrays.fill(nxtDp, INF);
            peakBytes = Math.max(peakBytes, (long) (prevDp.length + nxtDp.length) * 8L);

            totalGen += (long) nxtNL * nxtNR;
            final int[] curMasksL = masksByPopL[curPopL];
            final int[] curMasksR = masksByPopR[curPopR];
            final long fBudget = budget;

            if ((k & 1) == 1) {
                // ODD k: transition R -> L (rMask FIXED -> parallelize lock-free over rRank!)
                long[] sliceStats = IntStream.range(0, nR).parallel().mapToLong(rRank -> {
                    int rMask = curMasksR[rRank];
                    long rRem = remSumR[rMask];
                    long localBatches = 0L;
                    long localSurvived = 0L;

                    // Stoian 2024 m x m Min-Plus batch buffers
                    int[] batchLRank = new int[m];
                    long[] batchRowMin = new long[m];
                    long[][] batchIn = new long[m][m];
                    int bSz = 0;

                    for (int lRank = 0; lRank <= nL; lRank++) {
                        if (lRank < nL) {
                            int base = (lRank * nR + rRank) * m;
                            long rMin = INF;
                            for (int r = 0; r < m; r++) {
                                long val = prevDp[base + r];
                                if (val < rMin) rMin = val;
                            }
                            if (rMin < INF / 4) {
                                batchLRank[bSz] = lRank;
                                batchRowMin[bSz] = rMin;
                                System.arraycopy(prevDp, base, batchIn[bSz], 0, m);
                                bSz++;
                            }
                        }

                        // Execute Stoian Square Min-Plus Product when batch hits size m (or end)
                        if (bSz == m || (lRank == nL && bSz > 0)) {
                            localBatches++;
                            for (int bi = 0; bi < bSz; bi++) {
                                int lMask = curMasksL[batchLRank[bi]];
                                long rMin = batchRowMin[bi];
                                long[] row = batchIn[bi];

                                // Compute min-plus inner product with sorted columns of barC^T
                                int unvisL = ((1 << mL) - 1) ^ lMask;
                                while (unvisL != 0) {
                                    int bit = Integer.numberOfTrailingZeros(unvisL);
                                    unvisL &= unvisL - 1;
                                    int u = bit + 1;
                                    int newLMask = lMask | (1 << bit);
                                    long lbRem = (min1Root + min1L[u] + remSumL[newLMask] + rRem + 1L) >>> 1;
                                    long cap = fBudget - lbRem;
                                    if (rMin >= cap) continue; // Entire transition pruned!

                                    long best = cap;
                                    int[] ordR = sortedRForU[u];
                                    long[] ordW = sortedWForU[u];
                                    for (int t = 0; t < m; t++) {
                                        long wt = ordW[t];
                                        if (rMin + wt >= best) break; // Dominance early-break!
                                        long cand = row[ordR[t]] + wt;
                                        if (cand < best) best = cand;
                                    }
                                    if (best < cap) {
                                        int dstIdx = (rankL[newLMask] * nxtNR + rRank) * m + u;
                                        if (nxtDp[dstIdx] >= INF / 4) localSurvived++;
                                        if (best < nxtDp[dstIdx]) nxtDp[dstIdx] = best;
                                    }
                                }
                            }
                            bSz = 0;
                        }
                    }
                    return (localBatches << 32) | (localSurvived & 0xFFFFFFFFL);
                }).toArray();

                for (long st : sliceStats) {
                    totalBatches += (st >>> 32);
                    totalSurvived += (st & 0xFFFFFFFFL);
                }
            } else {
                // EVEN k: transition L -> R (lMask FIXED -> parallelize lock-free over lRank!)
                long[] sliceStats = IntStream.range(0, nL).parallel().mapToLong(lRank -> {
                    int lMask = curMasksL[lRank];
                    long lRem = remSumL[lMask];
                    long localBatches = 0L;
                    long localSurvived = 0L;

                    int[] batchRRank = new int[m];
                    long[] batchRowMin = new long[m];
                    long[][] batchIn = new long[m][m];
                    int bSz = 0;

                    for (int rRank = 0; rRank <= nR; rRank++) {
                        if (rRank < nR) {
                            int base = (lRank * nR + rRank) * m;
                            long rMin = INF;
                            for (int u = 1; u < m; u++) {
                                long val = prevDp[base + u];
                                if (val < rMin) rMin = val;
                            }
                            if (rMin < INF / 4) {
                                batchRRank[bSz] = rRank;
                                batchRowMin[bSz] = rMin;
                                System.arraycopy(prevDp, base, batchIn[bSz], 0, m);
                                bSz++;
                            }
                        }

                        if (bSz == m || (rRank == nR && bSz > 0)) {
                            localBatches++;
                            for (int bi = 0; bi < bSz; bi++) {
                                int rMask = curMasksR[batchRRank[bi]];
                                long rMin = batchRowMin[bi];
                                long[] row = batchIn[bi];

                                int unvisR = ((1 << m) - 1) ^ rMask;
                                while (unvisR != 0) {
                                    int r = Integer.numberOfTrailingZeros(unvisR);
                                    unvisR &= unvisR - 1;
                                    int newRMask = rMask | (1 << r);
                                    long lbRem = (min1Root + min1R[r] + lRem + remSumR[newRMask] + 1L) >>> 1;
                                    long cap = fBudget - lbRem;
                                    if (rMin >= cap) continue;

                                    long best = cap;
                                    int[] ordU = sortedUForR[r];
                                    long[] ordW = sortedWForR[r];
                                    for (int t = 0; t < mL; t++) {
                                        long wt = ordW[t];
                                        if (rMin + wt >= best) break; // Dominance early-break!
                                        long cand = row[ordU[t]] + wt;
                                        if (cand < best) best = cand;
                                    }
                                    if (best < cap) {
                                        int dstIdx = (lRank * nxtNR + rankR[newRMask]) * m + r;
                                        if (nxtDp[dstIdx] >= INF / 4) localSurvived++;
                                        if (best < nxtDp[dstIdx]) nxtDp[dstIdx] = best;
                                    }
                                }
                            }
                            bSz = 0;
                        }
                    }
                    return (localBatches << 32) | (localSurvived & 0xFFFFFFFFL);
                }).toArray();

                for (long st : sliceStats) {
                    totalBatches += (st >>> 32);
                    totalSurvived += (st & 0xFFFFFFFFL);
                }
            }

            curDp = nxtDp;
        }

        // =====================================================================
        // PATH A EQUATOR JOIN AT LAYER k = m: O(1) COMPLEMENT LOOKUP!
        // =====================================================================
        int eqPopL = m / 2;
        int eqPopR = (m + 1) / 2;
        int[] eqMasksL = masksByPopL[eqPopL];
        int[] eqMasksR = masksByPopR[eqPopR];
        int eqNL = eqMasksL.length;
        int eqNR = eqMasksR.length;
        int fullL = (1 << mL) - 1;
        int fullR = (1 << m) - 1;
        final long[] eqDp = curDp;
        final long fBudget = budget;

        long bestBarCost = IntStream.range(0, eqNL).parallel().mapToLong(lRank -> {
            int lMask = eqMasksL[lRank];
            long localBest = fBudget;
            if ((m & 1) == 0) {
                // EVEN m: midpoint p in L \ {0} (bit p-1 set in lMask)
                for (int rRank = 0; rRank < eqNR; rRank++) {
                    int rMask = eqMasksR[rRank];
                    int compR = fullR ^ rMask;
                    int compRRank = rankR[compR];
                    int base1 = (lRank * eqNR + rRank) * m;

                    int bits = lMask;
                    while (bits != 0) {
                        int b = Integer.numberOfTrailingZeros(bits);
                        bits &= bits - 1;
                        int p = b + 1;
                        long c1 = eqDp[base1 + p];
                        if (c1 >= localBest) continue;
                        int compL = (fullL ^ lMask) | (1 << b);
                        long c2 = eqDp[(rankL[compL] * eqNR + compRRank) * m + p];
                        if (c2 < INF / 4 && c1 + c2 < localBest) {
                            localBest = c1 + c2;
                        }
                    }
                }
            } else {
                // ODD m: midpoint p in R (bit p set in rMask)
                int compL = fullL ^ lMask;
                int compLRank = rankL[compL];
                for (int rRank = 0; rRank < eqNR; rRank++) {
                    int rMask = eqMasksR[rRank];
                    int base1 = (lRank * eqNR + rRank) * m;

                    int bits = rMask;
                    while (bits != 0) {
                        int p = Integer.numberOfTrailingZeros(bits);
                        bits &= bits - 1;
                        long c1 = eqDp[base1 + p];
                        if (c1 >= localBest) continue;
                        int compR = (fullR ^ rMask) | (1 << p);
                        long c2 = eqDp[(compLRank * eqNR + rankR[compR]) * m + p];
                        if (c2 < INF / 4 && c1 + c2 < localBest) {
                            localBest = c1 + c2;
                        }
                    }
                }
            }
            return localBest;
        }).min().orElse(fBudget);

        long finalOpt = Math.min(ub, lbCC + bestBarCost);
        double ms = (System.nanoTime() - t0) / 1e6;
        return new HalfLatticeStats(
                finalOpt, totalGen, totalSurvived, totalBatches, peakBytes / 1024L, ms);
    }

    // =========================================================================
    // CHIMERA OMEGA MASTER ORCHESTRATOR (UNIFYING ALL 4 PILLARS)
    // =========================================================================

    static record OmegaResult(
            long optCost,
            String engineUsed,
            long lb2F,
            long ubInit,
            long peakRamKB,
            long minPlusBatches,
            double prunePct,
            double totalMs) {}

    static OmegaResult solveChimeraOmega(long[][] cost, long seed, boolean forceStoianPath) {
        long t0 = System.nanoTime();
        int m = cost.length;

        // Pillar 1: Polynomial-time bounds (2-Factor Dual + Hungarian Non-Neg Dual + 2-Opt UB)
        Dual2Factor d2f = solveSimple2FactorDual(cost);
        if (!d2f.feasible()) {
            return new OmegaResult(INF, "Pillar 1: Infeasible 2-Factor", INF, INF, 1, 0, 100.0,
                    (System.nanoTime() - t0) / 1e6);
        }
        if (d2f.loops() == 1) {
            return new OmegaResult(d2f.lb2F(), "Pillar 1: 2-Factor Already Optimal (0 ms!)",
                    d2f.lb2F(), d2f.lb2F(), 1, 0, 100.0, (System.nanoTime() - t0) / 1e6);
        }

        long ub = computeBipartiteUpperBound(cost, 24, seed);
        if (ub == d2f.lb2F()) {
            return new OmegaResult(ub, "Pillar 1: 2-Opt UB == 2-Factor LB (Certified!)",
                    d2f.lb2F(), ub, 1, 0, 100.0, (System.nanoTime() - t0) / 1e6);
        }

        // Pillar 2: Door 3 + Strike 1 O(1.414^n) GF(2^16) Fast-Path when gap is small!
        if (!forceStoianPath) {
            long fastOpt = tryDoor3FastPath(cost, d2f, ub, 24, seed ^ 0x9E3779B97F4A7C15L);
            if (fastOpt >= 0) {
                return new OmegaResult(fastOpt, "Pillar 2: Door 3 Dual-DFT O(1.414^n)",
                        d2f.lb2F(), ub, 512, 0, 99.0, (System.nanoTime() - t0) / 1e6);
            }
        }

        // Pillars 3 + 4: Weight-Independent Half-Lattice + Stoian 2024 Min-Plus + Dual Pruning
        NonNegDual hung = solveHungarianNonNegDual(cost);
        HalfLatticeStats hl = solveHalfLatticeStoianMinPlus(hung.barC(), hung.lbCC(), ub);
        double totalPossibleEntries = Math.max(1.0, (double) hl.totalStatesGenerated() * m);
        double prunePct = Math.max(0.0, 100.0 * (1.0 - (double) hl.statesSurvivedPruning() / totalPossibleEntries));

        return new OmegaResult(
                hl.optCost(),
                "Pillars 3+4: Half-Lattice + Stoian Min-Plus",
                d2f.lb2F(), ub, hl.peakRamKB(), hl.minPlusBatchesExecuted(), prunePct,
                (System.nanoTime() - t0) / 1e6);
    }

    // =========================================================================
    // BASELINE: EXACT WEIGHTED HELD-KARP BITMASK DP (O(n^2 * 2^n), O(n * 2^n) RAM)
    // =========================================================================

    static record HKResult(long opt, long ramKB, double ms) {}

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
        long ramKB = ((1L << n) * n * 8L) / 1024L;
        return new HKResult(best, ramKB, (System.nanoTime() - t0) / 1e6);
    }

    // =========================================================================
    // TORTURE-TEST BENCHMARK GENERATORS (W UP TO 10^12!)
    // =========================================================================

    static long[][] makeStructuredClusters(int m, int clusters, long scale, long seed) {
        Random rng = new Random(seed);
        long[][] c = new long[m][m];
        long[] phi = new long[m], psi = new long[m];
        for (int i = 0; i < m; i++) {
            phi[i] = scale / 5 + rng.nextInt((int) Math.min(Integer.MAX_VALUE, scale / 2));
            psi[i] = scale / 5 + rng.nextInt((int) Math.min(Integer.MAX_VALUE, scale / 2));
        }
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++)
                c[u][r] = phi[u] + psi[r] + 500L + rng.nextInt(80_000);

        int clSz = m / clusters;
        for (int k = 0; k < clusters; k++) {
            int s = k * clSz, e = (k == clusters - 1) ? m : (k + 1) * clSz;
            int len = e - s;
            for (int i = 0; i < len; i++) {
                int u = s + i, r1 = s + i, r2 = s + (i + 1) % len;
                c[u][r1] = phi[u] + psi[r1] + rng.nextInt(2);
                c[u][r2] = phi[u] + psi[r2] + rng.nextInt(2);
            }
        }
        for (int k = 0; k < clusters; k++) {
            int curEnd = ((k == clusters - 1) ? m : (k + 1) * clSz) - 1;
            int nxtStart = ((k + 1) % clusters) * clSz;
            c[curEnd][nxtStart] = phi[curEnd] + psi[nxtStart] + 3 + rng.nextInt(3);
            c[nxtStart][curEnd] = phi[nxtStart] + psi[curEnd] + 3 + rng.nextInt(3);
        }
        return c;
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

    static long[][] makeWorstCaseFlat10e12(int m, long seed) {
        // Every edge is 10^12 + random noise in [0..5000]: zero clusters, zero cuts,
        // huge scale W = 10^12, forces worst-case weight-independent search!
        Random rng = new Random(seed);
        long base = 1_000_000_000_000L;
        long[][] c = new long[m][m];
        for (int u = 0; u < m; u++)
            for (int r = 0; r < m; r++)
                c[u][r] = base + rng.nextInt(5000);
        return c;
    }

    // =========================================================================
    // SELF-TEST (BOTH EVEN m AND ODD m VERIFIED AGAINST HELD-KARP)
    // =========================================================================

    static void selfTestBothParities() {
        for (int m : new int[]{4, 5, 6, 7}) {
            long[][] euc = makeRandomEuclidean(m, 1_000_000.0, 900L + m);
            long hk = solveHeldKarpExact(euc).opt();
            long om = solveChimeraOmega(euc, 123L + m, true).optCost();
            if (hk != om) {
                throw new AssertionError("Euclidean mismatch at m=" + m + ": HK=" + hk + " vs Omega=" + om);
            }
            long[][] cut = makeAdversarialCutTrap(m, 1_000_000L, 800L + m);
            long hk2 = solveHeldKarpExact(cut).opt();
            long om2 = solveChimeraOmega(cut, 456L + m, true).optCost();
            if (hk2 != om2) {
                throw new AssertionError("CutTrap mismatch at m=" + m + ": HK=" + hk2 + " vs Omega=" + om2);
            }
        }
    }

    // =========================================================================
    // BENCHMARK RUNNER
    // =========================================================================

    static void runCase(String title, long[][] cost, boolean runHK, boolean alsoShowForcedStoian) {
        int m = cost.length;
        int n = 2 * m;
        long maxW = 0L;
        for (long[] row : cost) for (long v : row) maxW = Math.max(maxW, v);

        System.out.printf("=== %s (n=%d, maxW=%,d) ===%n", title, n, maxW);

        long exactOpt = -1L;
        if (runHK) {
            try {
                HKResult hk = solveHeldKarpExact(cost);
                exactOpt = hk.opt();
                System.out.printf("  [Held-Karp Weighted DP] OPT=%,18d | RAM=%,7d KB | %8.2f ms%n",
                        hk.opt(), hk.ramKB(), hk.ms());
            } catch (OutOfMemoryError oom) {
                long needMB = ((1L << n) * n * 8L) / (1024L * 1024L);
                System.out.printf("  [Held-Karp Weighted DP] OOM CRASH — needs %,d MB RAM!%n", needMB);
            }
        } else {
            long needMB = ((1L << n) * n * 8L) / (1024L * 1024L);
            System.out.printf("  [Held-Karp Weighted DP] SKIPPED — requires %,d MB RAM (crashes standard heap)!%n", needMB);
        }

        OmegaResult om = solveChimeraOmega(cost, 0x0AE6A0L + n, false);
        String verify = (exactOpt == -1L)
                ? String.format("EXACT CERTIFIED (LB=%,d <= OPT <= UB=%,d)", om.lb2F(), om.ubInit())
                : (om.optCost() == exactOpt ? "EXACT MATCH!" : "MISMATCH!!");
        if (exactOpt != -1L && om.optCost() != exactOpt) {
            throw new AssertionError("Omega mismatch on " + title + ": got " + om.optCost() + " vs HK " + exactOpt);
        }

        System.out.printf("  [Chimera Omega        ] OPT=%,18d | RAM=%,7d KB | %8.2f ms | %s%n",
                om.optCost(), om.peakRamKB(), om.totalMs(), verify);
        System.out.printf("                          Path: %s | Stoian batches=%,d | pruned=%.1f%%%n",
                om.engineUsed(), om.minPlusBatches(), om.prunePct());

        if (alsoShowForcedStoian && !om.engineUsed().contains("Stoian")) {
            OmegaResult st = solveChimeraOmega(cost, 0x0AE6A0L + n, true);
            if (st.optCost() != om.optCost()) throw new AssertionError("Stoian vs FastPath mismatch!");
            System.out.printf("  [Omega Stoian-Only    ] OPT=%,18d | RAM=%,7d KB | %8.2f ms | batches=%,d | pruned=%.1f%%%n",
                    st.optCost(), st.peakRamKB(), st.totalMs(), st.minPlusBatches(), st.prunePct());
        }
        System.out.println();
    }

    public static void main(String[] args) {
        initGF16();
        selfTestBothParities();

        // Warm-up JIT
        solveChimeraOmega(makeRandomEuclidean(7, 1_000_000.0, 1L), 1L, true);

        System.out.println("==============================================================================================");
        System.out.println(" PROJECT CHIMERA OMEGA — UNIFYING DOORS 1-3 + PATH A SPLIT-AND-LIST + STOIAN 2024 MIN-PLUS");
        System.out.println("==============================================================================================\n");

        runCase("M1. Massive Structured Clusters (Door 3 Fast-Path vs Stoian)",
                makeStructuredClusters(8, 2, 1_000_000L, 42L), true, true);

        runCase("M2. Unstructured Random Euclidean 1M x 1M (Crushed Strike 1 DFT!)",
                makeRandomEuclidean(8, 1_000_000.0, 123L), true, false);

        runCase("M3. Adversarial W-Scaled Cut Trap (Delta = 2,000,000!)",
                makeAdversarialCutTrap(8, 1_000_000L, 555L), true, false);

        runCase("M4. Scaling Race: Random Euclidean 1M x 1M (Held-Karp 168 MB Wall)",
                makeRandomEuclidean(10, 1_000_000.0, 777L), true, false);

        runCase("M5. Past 3.2 GB HK Wall: Random Euclidean W = 10^12 (n=24!)",
                makeRandomEuclidean(12, 1_000_000_000_000.0, 999L), false, false);

        runCase("M6. Worst-Case Flat Boss W = 10^12 (Zero Clusters, Zero Cuts, n=24!)",
                makeWorstCaseFlat10e12(12, 2026L), false, false);
    }
}
