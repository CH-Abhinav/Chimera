import java.util.*;

/**
 * Project Chimera — Door 2: Continuous Birkhoff Geometry, Subtour LP & the Petersen Ghost
 *
 * Tests whether leaving discrete algebra for continuous R^(n x n) optimization
 * (Birkhoff polytope alignment + linear programming cutting planes) can break TSP:
 *
 *   - Ground Truth: Exact Held-Karp Weighted TSP DP
 *   - Engine 1:     Continuous Birkhoff Spectral/Sinkhorn Alignment: min Tr(P D P^T C_n)
 *   - Engine 2:     Exact Held-Karp Subtour Elimination LP (SELP) over ALL 2^n - 2 cuts
 *   - Engine 3:     SELP + Exact 2-Matching (Blossom) Cutting-Plane Separation
 *   - Engine 4:     SELP + Blossom + Explicit Petersen Hypohamiltonian Facet (x(E(P)) <= 9)
 *
 * Compile & run: java ChimeraDoor2Geometry.java
 */
public class ChimeraDoor2Geometry {

    static final double EPS = 1e-8;
    static final double INF = 1e15;

    // =========================================================================
    // GROUND TRUTH: EXACT HELD-KARP WEIGHTED TSP DP
    // =========================================================================

    static double solveHeldKarpExact(double[][] dist) {
        int n = dist.length;
        int full = (1 << n) - 1;
        double[][] dp = new double[1 << n][n];
        for (double[] row : dp) Arrays.fill(row, INF);
        dp[1][0] = 0.0;

        for (int mask = 1; mask < full; mask += 2) {
            for (int u = 0; u < n; u++) {
                double cur = dp[mask][u];
                if (cur >= INF * 0.5) continue;
                for (int v = 1; v < n; v++) {
                    if ((mask & (1 << v)) == 0) {
                        int nxtMask = mask | (1 << v);
                        double cand = cur + dist[u][v];
                        if (cand < dp[nxtMask][v]) dp[nxtMask][v] = cand;
                    }
                }
            }
        }
        double best = INF;
        for (int u = 1; u < n; u++) {
            best = Math.min(best, dp[full][u] + dist[u][0]);
        }
        return best;
    }

    static double tourCost(double[][] dist, int[] tour) {
        int n = tour.length;
        double s = 0.0;
        for (int i = 0; i < n; i++) s += dist[tour[i]][tour[(i + 1) % n]];
        return s;
    }

    // =========================================================================
    // ENGINE 1: CONTINUOUS BIRKHOFF POLYTOPE ALIGNMENT (ENTROPIC SINKHORN-KNOPP)
    // Minimizes f(P) = Tr(P D P^T C_n) over doubly-stochastic matrices P in B_n.
    // Gradient: grad f(P) = (C_n + C_n^T) P D.
    // =========================================================================

    static record BirkhoffResult(double softCost, double roundedTourCost, double ms) {}

    static void sinkhornNormalize(double[][] P, int iters) {
        int n = P.length;
        for (int it = 0; it < iters; it++) {
            for (int i = 0; i < n; i++) {
                double s = 0.0;
                for (int j = 0; j < n; j++) s += P[i][j];
                if (s > 1e-30) {
                    double inv = 1.0 / s;
                    for (int j = 0; j < n; j++) P[i][j] *= inv;
                }
            }
            for (int j = 0; j < n; j++) {
                double s = 0.0;
                for (int i = 0; i < n; i++) s += P[i][j];
                if (s > 1e-30) {
                    double inv = 1.0 / s;
                    for (int i = 0; i < n; i++) P[i][j] *= inv;
                }
            }
        }
    }

    static double birkhoffObjective(double[][] P, double[][] D) {
        int n = P.length;
        double[][] PD = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < n; k++) {
                double pik = P[i][k];
                for (int j = 0; j < n; j++) PD[i][j] += pik * D[k][j];
            }
        }
        double tr = 0.0;
        for (int i = 0; i < n; i++) {
            int nxt = (i + 1) % n;
            for (int j = 0; j < n; j++) tr += PD[i][j] * P[nxt][j];
        }
        return tr;
    }

    static int[] roundBirkhoffToTour(double[][] P) {
        int n = P.length;
        int[] tour = new int[n];
        boolean[] usedCity = new boolean[n];
        for (int pos = 0; pos < n; pos++) {
            int bestCity = -1;
            double bestVal = -1.0;
            for (int c = 0; c < n; c++) {
                if (!usedCity[c] && P[pos][c] > bestVal) {
                    bestVal = P[pos][c];
                    bestCity = c;
                }
            }
            tour[pos] = bestCity;
            usedCity[bestCity] = true;
        }
        return tour;
    }

    static BirkhoffResult solveBirkhoffSinkhorn(double[][] D, int restarts, long seed) {
        long t0 = System.nanoTime();
        int n = D.length;
        SplittableRandom rng = new SplittableRandom(seed);

        double maxD = 1.0;
        for (double[] row : D) for (double v : row) maxD = Math.max(maxD, v);

        double bestSoft = INF;
        double bestRounded = INF;

        double[][] P = new double[n][n];
        double[][] PD = new double[n][n];
        double[][] G = new double[n][n];

        for (int r = 0; r < restarts; r++) {
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    P[i][j] = 1.0 / n + 0.05 * rng.nextDouble();
                }
            }
            sinkhornNormalize(P, 20);

            for (int step = 0; step < 120; step++) {
                // PD = P * D
                for (int i = 0; i < n; i++) {
                    Arrays.fill(PD[i], 0.0);
                    for (int k = 0; k < n; k++) {
                        double pik = P[i][k];
                        for (int j = 0; j < n; j++) PD[i][j] += pik * D[k][j];
                    }
                }
                // Gradient G[i][j] = PD[(i+1)%n][j] + PD[(i-1+n)%n][j]
                double maxG = 1e-9;
                for (int i = 0; i < n; i++) {
                    int up = (i + 1) % n;
                    int dn = (i - 1 + n) % n;
                    for (int j = 0; j < n; j++) {
                        G[i][j] = PD[up][j] + PD[dn][j];
                        maxG = Math.max(maxG, Math.abs(G[i][j]));
                    }
                }
                // Entropic mirror descent with annealing step size
                double eta = (0.35 + 1.5 * step / 120.0) / Math.max(maxG, maxD);
                for (int i = 0; i < n; i++) {
                    double rowMin = INF;
                    for (int j = 0; j < n; j++) rowMin = Math.min(rowMin, G[i][j]);
                    for (int j = 0; j < n; j++) {
                        P[i][j] *= Math.exp(-eta * (G[i][j] - rowMin));
                    }
                }
                sinkhornNormalize(P, 15);
            }

            double soft = birkhoffObjective(P, D);
            double rounded = tourCost(D, roundBirkhoffToTour(P));
            bestSoft = Math.min(bestSoft, soft);
            bestRounded = Math.min(bestRounded, rounded);
        }

        double ms = (System.nanoTime() - t0) / 1e6;
        return new BirkhoffResult(bestSoft, bestRounded, ms);
    }

    // =========================================================================
    // EXACT TWO-PHASE SIMPLEX LP SOLVER (BLAND ANTI-CYCLING FALLBACK)
    // Minimizes c^T x subject to x >= 0 and linear constraints (=, <=, >=)
    // with all RHS >= 0.
    // =========================================================================

    static record Constraint(double[] coeffs, char sense, double rhs) {}
    static record LPResult(double objVal, double[] x) {}

    static void pivot(double[][] tab, int[] basis, int pivRow, int pivCol, int totalCols) {
        double pivVal = tab[pivRow][pivCol];
        double inv = 1.0 / pivVal;
        double[] rowP = tab[pivRow];
        for (int c = 0; c <= totalCols; c++) rowP[c] *= inv;
        rowP[pivCol] = 1.0;

        for (int r = 0; r < tab.length; r++) {
            if (r == pivRow) continue;
            double factor = tab[r][pivCol];
            if (Math.abs(factor) > 1e-14) {
                double[] rowR = tab[r];
                for (int c = 0; c <= totalCols; c++) {
                    rowR[c] -= factor * rowP[c];
                }
                rowR[pivCol] = 0.0;
            }
        }
        basis[pivRow] = pivCol;
    }

    static void simplexOptimize(
            double[][] tab, int[] basis, int numRows, int activeCols, int rhsCol) {
        double[] obj = tab[numRows];
        for (int iter = 0; iter < 15_000; iter++) {
            boolean useBland = (iter >= 300);
            int enter = -1;
            double bestRc = -EPS;
            for (int c = 0; c < activeCols; c++) {
                if (obj[c] < bestRc) {
                    enter = c;
                    if (useBland) break;
                    bestRc = obj[c];
                }
            }
            if (enter == -1) return; // Optimal!

            int leave = -1;
            double bestRatio = Double.POSITIVE_INFINITY;
            for (int r = 0; r < numRows; r++) {
                double a = tab[r][enter];
                if (a > EPS) {
                    double ratio = Math.max(0.0, tab[r][rhsCol]) / a;
                    if (ratio < bestRatio - 1e-11
                            || (Math.abs(ratio - bestRatio) <= 1e-11
                                && (leave == -1 || basis[r] < basis[leave]))) {
                        bestRatio = ratio;
                        leave = r;
                    }
                }
            }
            if (leave == -1) throw new IllegalStateException("Unbounded LP!");
            pivot(tab, basis, leave, enter, rhsCol);
        }
        throw new IllegalStateException("Simplex iteration cap reached!");
    }

    static LPResult solveTwoPhaseSimplex(double[] cost, List<Constraint> cons) {
        int m = cost.length;
        int numRows = cons.size();
        int numSlack = 0;
        int numArt = 0;
        for (Constraint con : cons) {
            if (con.sense() == '<' || con.sense() == '>') numSlack++;
            if (con.sense() == '=' || con.sense() == '>') numArt++;
        }

        int artStart = m + numSlack;
        int totalVars = artStart + numArt;
        int rhsCol = totalVars;

        double[][] tab = new double[numRows + 1][totalVars + 1];
        int[] basis = new int[numRows];

        int sCol = m;
        int aCol = artStart;
        for (int r = 0; r < numRows; r++) {
            Constraint con = cons.get(r);
            System.arraycopy(con.coeffs(), 0, tab[r], 0, m);
            tab[r][rhsCol] = con.rhs();
            if (con.sense() == '<') {
                tab[r][sCol] = 1.0;
                basis[r] = sCol++;
            } else if (con.sense() == '>') {
                tab[r][sCol++] = -1.0;
                tab[r][aCol] = 1.0;
                basis[r] = aCol++;
            } else {
                tab[r][aCol] = 1.0;
                basis[r] = aCol++;
            }
        }

        // Phase 1: Minimize sum of artificial variables
        double[] obj = tab[numRows];
        for (int c = artStart; c < totalVars; c++) obj[c] = 1.0;
        for (int r = 0; r < numRows; r++) {
            if (basis[r] >= artStart) {
                for (int c = 0; c <= rhsCol; c++) obj[c] -= tab[r][c];
            }
        }
        simplexOptimize(tab, basis, numRows, totalVars, rhsCol);

        double phase1Val = -obj[rhsCol];
        if (phase1Val > 1e-4) {
            throw new IllegalStateException("Infeasible LP (Phase 1 = " + phase1Val + ")");
        }

        // Drive degenerate artificial variables out of basis before Phase 2
        for (int r = 0; r < numRows; r++) {
            if (basis[r] >= artStart) {
                int bestCol = -1;
                double bestAbs = 1e-7;
                for (int c = 0; c < artStart; c++) {
                    double v = Math.abs(tab[r][c]);
                    if (v > bestAbs) {
                        bestAbs = v;
                        bestCol = c;
                    }
                }
                if (bestCol != -1) {
                    pivot(tab, basis, r, bestCol, rhsCol);
                }
            }
        }

        // Phase 2: Minimize original objective c^T x over non-artificial columns
        Arrays.fill(obj, 0.0);
        System.arraycopy(cost, 0, obj, 0, m);
        for (int r = 0; r < numRows; r++) {
            int bCol = basis[r];
            if (bCol < artStart && Math.abs(obj[bCol]) > 1e-12) {
                double f = obj[bCol];
                for (int c = 0; c <= rhsCol; c++) obj[c] -= f * tab[r][c];
            }
        }
        simplexOptimize(tab, basis, numRows, artStart, rhsCol);

        double[] x = new double[m];
        for (int r = 0; r < numRows; r++) {
            if (basis[r] < m) x[basis[r]] = Math.max(0.0, tab[r][rhsCol]);
        }
        return new LPResult(-obj[rhsCol], x);
    }

    // =========================================================================
    // ENGINES 2, 3, 4: EXACT CUTTING-PLANE TSP LP (SELP / BLOSSOM / FACET)
    // =========================================================================

    static record CuttingPlaneResult(
            double lpVal, double[] x, int subtourCuts, int blossomCuts,
            int fractionalVars, double ms) {}

    static CuttingPlaneResult solveCuttingPlaneLP(
            double[][] dist, boolean enableBlossom, boolean[][] extraFacetEdges, double extraFacetRhs) {
        long t0 = System.nanoTime();
        int n = dist.length;
        int m = n * (n - 1) / 2;

        int[][] edgeIdx = new int[n][n];
        int[] edgeU = new int[m];
        int[] edgeV = new int[m];
        double[] cost = new double[m];
        int idx = 0;
        for (int u = 0; u < n; u++) {
            for (int v = u + 1; v < n; v++) {
                edgeIdx[u][v] = edgeIdx[v][u] = idx;
                edgeU[idx] = u;
                edgeV[idx] = v;
                cost[idx] = dist[u][v];
                idx++;
            }
        }

        List<Constraint> cons = new ArrayList<>();
        // Degree equalities: sum_{e in delta(v)} x_e = 2
        for (int v = 0; v < n; v++) {
            double[] a = new double[m];
            for (int u = 0; u < n; u++) {
                if (u != v) a[edgeIdx[v][u]] = 1.0;
            }
            cons.add(new Constraint(a, '=', 2.0));
        }
        // Upper bounds: x_e <= 1
        for (int e = 0; e < m; e++) {
            double[] a = new double[m];
            a[e] = 1.0;
            cons.add(new Constraint(a, '<', 1.0));
        }
        // Optional explicit facet (e.g., Petersen hypohamiltonian inequality)
        if (extraFacetEdges != null) {
            double[] a = new double[m];
            for (int e = 0; e < m; e++) {
                if (extraFacetEdges[edgeU[e]][edgeV[e]]) a[e] = 1.0;
            }
            cons.add(new Constraint(a, '<', extraFacetRhs));
        }

        int subtourAdded = 0;
        int blossomAdded = 0;
        LPResult lp = null;

        for (int round = 0; round < 80; round++) {
            lp = solveTwoPhaseSimplex(cost, cons);
            double[] x = lp.x();

            // 1. Exact separation over ALL 2^(n-1) - n nontrivial subtour cuts
            int bestSubMask = -1;
            double minCutVal = 2.0 - 1e-5;
            int fullMask = (1 << n) - 1;

            for (int mask = 1; mask < fullMask; mask += 2) { // vertex 0 in S
                int sz = Integer.bitCount(mask);
                if (sz < 2 || sz > n - 2) continue;
                double cutSum = 0.0;
                for (int e = 0; e < m; e++) {
                    boolean inU = (mask & (1 << edgeU[e])) != 0;
                    boolean inV = (mask & (1 << edgeV[e])) != 0;
                    if (inU != inV) cutSum += x[e];
                }
                if (cutSum < minCutVal) {
                    minCutVal = cutSum;
                    bestSubMask = mask;
                }
            }

            if (bestSubMask != -1) {
                double[] a = new double[m];
                for (int e = 0; e < m; e++) {
                    boolean inU = (bestSubMask & (1 << edgeU[e])) != 0;
                    boolean inV = (bestSubMask & (1 << edgeV[e])) != 0;
                    if (inU != inV) a[e] = 1.0;
                }
                cons.add(new Constraint(a, '>', 2.0));
                subtourAdded++;
                continue;
            }

            // 2. Exact separation over ALL 2-Matching (Blossom) inequalities
            if (enableBlossom) {
                int bestHandle = -1;
                List<Integer> bestTeeth = null;
                double minBlossomLhs = 1.0 - 1e-5;

                for (int hMask = 1; hMask < fullMask; hMask++) {
                    int hSz = Integer.bitCount(hMask);
                    if (hSz < 2 || hSz > n - 2) continue;

                    List<Integer> teeth = new ArrayList<>();
                    double lhs = 0.0;
                    int flipEdge = -1;
                    double minFlipPen = Double.POSITIVE_INFINITY;
                    boolean flipWasInT = false;

                    for (int e = 0; e < m; e++) {
                        boolean inU = (hMask & (1 << edgeU[e])) != 0;
                        boolean inV = (hMask & (1 << edgeV[e])) != 0;
                        if (inU == inV) continue; // not in delta(H)
                        double xe = x[e];
                        if (xe > 0.5) {
                            teeth.add(e);
                            lhs += (1.0 - xe);
                            double pen = 2.0 * xe - 1.0;
                            if (pen < minFlipPen) {
                                minFlipPen = pen;
                                flipEdge = e;
                                flipWasInT = true;
                            }
                        } else {
                            lhs += xe;
                            double pen = 1.0 - 2.0 * xe;
                            if (pen < minFlipPen) {
                                minFlipPen = pen;
                                flipEdge = e;
                                flipWasInT = false;
                            }
                        }
                    }

                    if ((teeth.size() & 1) == 0) {
                        lhs += minFlipPen;
                        if (flipWasInT) teeth.remove(Integer.valueOf(flipEdge));
                        else teeth.add(flipEdge);
                    }

                    if (lhs < minBlossomLhs) {
                        minBlossomLhs = lhs;
                        bestHandle = hMask;
                        bestTeeth = teeth;
                    }
                }

                if (bestHandle != -1) {
                    // Add x(E(H)) + x(T) <= |H| + (|T| - 1)/2
                    double[] a = new double[m];
                    for (int e = 0; e < m; e++) {
                        boolean inU = (bestHandle & (1 << edgeU[e])) != 0;
                        boolean inV = (bestHandle & (1 << edgeV[e])) != 0;
                        if (inU && inV) a[e] = 1.0;
                    }
                    for (int e : bestTeeth) a[e] = 1.0;
                    double rhs = Integer.bitCount(bestHandle) + (bestTeeth.size() - 1) / 2.0;
                    cons.add(new Constraint(a, '<', rhs));
                    blossomAdded++;
                    continue;
                }
            }
            break; // All active cut families satisfied!
        }

        int fracCount = 0;
        for (double v : lp.x()) {
            if (v > 1e-4 && v < 1.0 - 1e-4) fracCount++;
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        return new CuttingPlaneResult(lp.objVal(), lp.x(), subtourAdded, blossomAdded, fracCount, ms);
    }

    // =========================================================================
    // GRAPH GENERATORS (4-RUNG POLYHEDRAL LADDER)
    // =========================================================================

    static double[][] makeEuclidean10(long seed) {
        int n = 10;
        Random rng = new Random(seed);
        double[] px = new double[n], py = new double[n];
        for (int i = 0; i < n; i++) {
            px[i] = rng.nextDouble() * 100.0;
            py[i] = rng.nextDouble() * 100.0;
        }
        double[][] d = new double[n][n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                d[i][j] = (i == j) ? 0.0 : Math.rint(Math.hypot(px[i] - px[j], py[i] - py[j]));
        return d;
    }

    static double[][] makePrismBlossomTrap6() {
        // Two triangles {0,1,2} & {3,4,5} (weight 2) + 3 rungs (weight 1); non-edges = 10.
        // Fractional ghost (rungs=1, triangles=0.5) satisfies ALL 62 subtour cuts at cost 9.0,
        // while true OPT = 10.0! Blossom cut immediately lifts 9.0 -> 10.0.
        int n = 6;
        double[][] d = new double[n][n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) d[i][j] = (i == j) ? 0.0 : 10.0;
        int[][] tri = {{0, 1}, {1, 2}, {2, 0}, {3, 4}, {4, 5}, {5, 3}};
        int[][] rungs = {{0, 3}, {1, 4}, {2, 5}};
        for (int[] e : tri) d[e[0]][e[1]] = d[e[1]][e[0]] = 2.0;
        for (int[] e : rungs) d[e[0]][e[1]] = d[e[1]][e[0]] = 1.0;
        return d;
    }

    static boolean[][] makePetersenAdj() {
        boolean[][] adj = new boolean[10][10];
        int[][] edges = {
                {0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0},
                {5, 7}, {7, 9}, {9, 6}, {6, 8}, {8, 5},
                {0, 5}, {1, 6}, {2, 7}, {3, 8}, {4, 9}
        };
        for (int[] e : edges) adj[e[0]][e[1]] = adj[e[1]][e[0]] = true;
        return adj;
    }

    static double[][] toMetric12TSP(boolean[][] adj) {
        int n = adj.length;
        double[][] d = new double[n][n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                d[i][j] = (i == j) ? 0.0 : (adj[i][j] ? 1.0 : 2.0);
        return d;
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

    static void runCase(
            String title, double[][] dist, boolean[][] facetEdges, double facetRhs) {
        int n = dist.length;
        double opt = solveHeldKarpExact(dist);
        BirkhoffResult bk = solveBirkhoffSinkhorn(dist, 24, 42L + n);
        CuttingPlaneResult selp = solveCuttingPlaneLP(dist, false, null, 0.0);
        CuttingPlaneResult blos = solveCuttingPlaneLP(dist, true, null, 0.0);

        String selpTag = Math.abs(selp.lpVal() - opt) < 1e-4 ? "EXACT OPT" : "FOOLED (INTEGRALITY GAP)";
        String blosTag = Math.abs(blos.lpVal() - opt) < 1e-4 ? "EXACT OPT" : "FOOLED (EVEN BLOSSOM BLIND!)";

        System.out.printf("=== %s (n=%d) ===%n", title, n);
        System.out.printf("  [Ground Truth Held-Karp] OPT =%6.2f | Exact discrete tour%n", opt);
        System.out.printf("  [Engine 1: Birkhoff+SK ] soft=%6.2f | rounded=%6.2f | no lower-bound cert  | %6.2f ms%n",
                bk.softCost(), bk.roundedTourCost(), bk.ms());
        System.out.printf("  [Engine 2: Full SELP   ] LP  =%6.2f | subCuts=%-2d     | fracVars=%-2d          | %6.2f ms | %s%n",
                selp.lpVal(), selp.subtourCuts(), selp.fractionalVars(), selp.ms(), selpTag);
        System.out.printf("  [Engine 3: SELP+Blossom] LP  =%6.2f | sub=%-2d blos=%-2d | fracVars=%-2d          | %6.2f ms | %s%n",
                blos.lpVal(), blos.subtourCuts(), blos.blossomCuts(), blos.fractionalVars(), blos.ms(), blosTag);

        if (facetEdges != null) {
            CuttingPlaneResult fac = solveCuttingPlaneLP(dist, true, facetEdges, facetRhs);
            System.out.printf("  [Engine 4: +Hypo Facet ] LP  =%6.2f | sub=%-2d blos=%-2d | facet: x(E(P)) <= %.0f  | %6.2f ms | %s%n",
                    fac.lpVal(), fac.subtourCuts(), fac.blossomCuts(), facetRhs, fac.ms(),
                    Math.abs(fac.lpVal() - opt) < 1e-4 ? "EXACT OPT (NON-POLY FACET!)" : "GAP");
        }
        System.out.println();
    }

    public static void main(String[] args) {
        System.out.println("=======================================================================================");
        System.out.println(" PROJECT CHIMERA — DOOR 2: BIRKHOFF GEOMETRY, SUBTOUR LP & THE PETERSEN 2/3 GHOST");
        System.out.println("=======================================================================================\n");

        runCase("G1. Structured Euclidean Metric (n=10)", makeEuclidean10(42L), null, 0.0);
        runCase("G2. 3-Component Cut Trap (1,2)-TSP (SELP Crushes Cut Traps!)",
                toMetric12TSP(make3ComponentCutTrap10()), null, 0.0);
        runCase("G3. Triangular Prism Blossom Trap (SELP Fooled -> Blossom Fixes!)",
                makePrismBlossomTrap6(), null, 0.0);
        boolean[][] petersen = makePetersenAdj();
        runCase("G4. Petersen Graph (1,2)-TSP (The 2/3 Ghost Fools SELP AND Blossom!)",
                toMetric12TSP(petersen), petersen, 9.0);
    }
}
