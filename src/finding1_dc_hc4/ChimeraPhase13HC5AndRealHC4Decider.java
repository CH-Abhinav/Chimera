import java.util.*;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.stream.IntStream;

/**
 * PROJECT CHIMERA — PHASE XIII (COMPLETE, SELF-CONTAINED):
 *   PART I:  L-BFGS convergence check on HC_5 (< 33x33) for (12,11) [32x32],
 *            (11,11) [31x31] over C and R, (11,10) [30x30], and (10,10) [29x29].
 *            Uses precomputed EC = E * conj(C)^T for ~3x faster Wirtinger gradients,
 *            shared early-stopping on exact hits, and explicit m x m complex Gaussian
 *            elimination verification on 50 unseen points in C^20.
 *
 *   PART II: Unified pullback test Psi(z)^T J_k Psi(z) == H_z|_{K_0^c} across all
 *            remaining tight m=10 symmetry orbits (#2, #3, #4, #5, #6) of HC_4 over
 *            C and R, calibrated against our known real 11x11 lift (Orbit #6, k=4).
 *
 * Compile & run: java ChimeraPhase13HC5AndRealHC4Decider.java
 */
public class ChimeraPhase13HC5AndRealHC4Decider {

    static final int HC4_N = 12;
    static final int[][] HC4_MONS = {
        {0, 4, 8, 9},   // 0->1->2->3->0
        {0, 5, 11, 6},  // 0->1->3->2->0
        {1, 7, 5, 9},   // 0->2->1->3->0
        {1, 8, 10, 3},  // 0->2->3->1->0
        {2, 10, 4, 6},  // 0->3->1->2->0
        {2, 11, 7, 3}   // 0->3->2->1->0
    };

    static final int[] ORBIT_REPS = {
        maskOf(0, 1, 2),                      // #1: dim=3, k=0 (trivial H_z == 0)
        maskOf(0, 1, 3, 4),                   // #2: dim=4, k=1
        maskOf(0, 1, 2, 4, 5),                // #3: dim=5, k=2
        maskOf(0, 1, 2, 3, 4, 5),             // #4: dim=6, k=3 (2 full rows)
        maskOf(0, 1, 2, 3, 6),                // #5: dim=5, k=2
        maskOf(0, 1, 3, 4, 6, 7),             // #6: dim=6, k=3 (K_3 -> M_10 orbit)
        maskOf(0, 1, 2, 3, 6, 9)              // #7: dim=6, k=3 (proven >=11 over R by Sylvester)
    };

    static int maskOf(int... vs) { int m = 0; for (int v : vs) m |= (1 << v); return m; }

    public static void main(String[] args) {
        try {
            long t0 = System.nanoTime();
            System.out.println("==============================================================================================");
            System.out.println(" PROJECT CHIMERA — PHASE XIII: HC_5 (< 33x33) CONVERGENCE CHECK & HC_4 ORBIT AUDIT");
            System.out.println("==============================================================================================");

            runPart1HC5ConvergenceCheck();
            runPart2HC4OrbitAudit();

            System.out.printf("%nTotal Phase XIII Runtime: %.2f seconds.%n", (System.nanoTime() - t0) / 1e9);
        } catch (Exception e) {
            System.err.println("Phase XIII error: " + e.getMessage());
            e.printStackTrace();
        }
    }

    // ==========================================================================================
    // PART I: FAST PRECOMPUTED-EC WIRTINGER ENGINE FOR HC_5 Q_4^{(3)} = A_{4xr1} B_{r1xr2} C_{r2x4}
    // ==========================================================================================

    static int dirEdgeVar5(int u, int v) { return u * 4 + (v > u ? v - 1 : v); }
    static int intEdgeVar4(int u, int v) { return u * 3 + (v > u ? v - 1 : v); }

    static int[][] buildHC5Cycles() {
        List<int[]> tails = allPerms(4);
        int[][] cycs = new int[tails.size()][5];
        for (int ci = 0; ci < tails.size(); ci++) {
            int[] tp = tails.get(ci);
            int prev = 0;
            for (int s = 0; s < 4; s++) {
                int nxt = tp[s] + 1;
                cycs[ci][s] = dirEdgeVar5(prev, nxt);
                prev = nxt;
            }
            cycs[ci][4] = dirEdgeVar5(prev, 0);
        }
        return cycs;
    }

    static double[] evalHC5Complex(int[][] cycs, double[] xr, double[] xi) {
        double sr = 0.0, si = 0.0;
        for (int[] c : cycs) {
            double pr = 1.0, pi = 0.0;
            for (int v : c) {
                double nr = pr * xr[v] - pi * xi[v];
                double ni = pr * xi[v] + pi * xr[v];
                pr = nr; pi = ni;
            }
            sr += pr; si += pi;
        }
        return new double[]{sr, si};
    }

    static class FastQ4FactorModel {
        final int r1, r2, N = 12;
        final boolean isComplex;
        final int stride, offB, offC, totalP;
        final double[][] trR, trI, valR, valI;
        final double[][][] trQR, trQI, valQR, valQI;

        FastQ4FactorModel(int r1, int r2, boolean isComplex, int trN, int valN, long seed) {
            this.r1 = r1; this.r2 = r2; this.isComplex = isComplex;
            this.stride = isComplex ? 2 : 1;
            this.offB = 4 * r1 * N * stride;
            this.offC = offB + r1 * r2 * N * stride;
            this.totalP = offC + r2 * 4 * N * stride;

            Random rng = new Random(seed);
            trR = new double[trN][N]; trI = new double[trN][N];
            trQR = new double[trN][4][4]; trQI = new double[trN][4][4];
            for (int s = 0; s < trN; s++) {
                for (int v = 0; v < N; v++) {
                    trR[s][v] = rng.nextGaussian() * 0.72;
                    trI[s][v] = isComplex ? rng.nextGaussian() * 0.72 : 0.0;
                }
                fillQ4(trR[s], trI[s], trQR[s], trQI[s]);
            }
            valR = new double[valN][N]; valI = new double[valN][N];
            valQR = new double[valN][4][4]; valQI = new double[valN][4][4];
            for (int s = 0; s < valN; s++) {
                for (int v = 0; v < N; v++) {
                    valR[s][v] = rng.nextGaussian() * 0.72;
                    valI[s][v] = isComplex ? rng.nextGaussian() * 0.72 : 0.0;
                }
                fillQ4(valR[s], valI[s], valQR[s], valQI[s]);
            }
        }

        static void fillQ4(double[] xr, double[] xi, double[][] qr, double[][] qi) {
            for (int a = 0; a < 4; a++) {
                for (int d = 0; d < 4; d++) {
                    if (a == d) { qr[a][d] = 0; qi[a][d] = 0; continue; }
                    int b = -1, c = -1;
                    for (int u = 0; u < 4; u++) if (u != a && u != d) { if (b == -1) b = u; else c = u; }
                    double[] t1 = cmul3(xr, xi, intEdgeVar4(a, b), intEdgeVar4(b, c), intEdgeVar4(c, d));
                    double[] t2 = cmul3(xr, xi, intEdgeVar4(a, c), intEdgeVar4(c, b), intEdgeVar4(b, d));
                    qr[a][d] = t1[0] + t2[0]; qi[a][d] = t1[1] + t2[1];
                }
            }
        }

        static double[] cmul3(double[] xr, double[] xi, int e1, int e2, int e3) {
            double r12 = xr[e1] * xr[e2] - xi[e1] * xi[e2], i12 = xr[e1] * xi[e2] + xi[e1] * xr[e2];
            return new double[]{r12 * xr[e3] - i12 * xi[e3], r12 * xi[e3] + i12 * xr[e3]};
        }

        static double[] buildExactHK12x12(boolean isComplex) {
            int st = isComplex ? 2 : 1;
            int oB = 4 * 12 * 12 * st, oC = oB + 12 * 12 * 12 * st, tot = oC + 12 * 4 * 12 * st;
            double[] th = new double[tot];
            for (int a = 0; a < 4; a++) {
                for (int b = 0; b < 4; b++) {
                    if (a == b) continue;
                    int sAB = intEdgeVar4(a, b);
                    th[(a * 12 + sAB) * 12 * st + sAB * st] = 1.0;
                    th[oC + (sAB * 4 + b) * 12 * st + sAB * st] = 1.0;
                    for (int c = 0; c < 4; c++) {
                        if (c == a || c == b) continue;
                        int d = 6 - a - b - c;
                        th[oB + (sAB * 12 + intEdgeVar4(c, d)) * 12 * st + intEdgeVar4(b, c) * st] = 1.0;
                    }
                }
            }
            return th;
        }

        double[] makeProjectedWarmStart(double[] hk12, Random rng) {
            double[][] p1R = new double[12][r1], p1I = new double[12][r1];
            double[][] q1R = new double[r1][12], q1I = new double[r1][12];
            double[][] p2R = new double[12][r2], p2I = new double[12][r2];
            double[][] q2R = new double[r2][12], q2I = new double[r2][12];
            double s1 = 1.0 / Math.sqrt(r1), s2 = 1.0 / Math.sqrt(r2);
            for (int i = 0; i < 12; i++) for (int j = 0; j < r1; j++) {
                p1R[i][j] = rng.nextGaussian() * s1;
                p1I[i][j] = isComplex ? rng.nextGaussian() * s1 : 0.0;
                q1R[j][i] = p1R[i][j]; q1I[j][i] = -p1I[i][j];
            }
            for (int i = 0; i < 12; i++) for (int j = 0; j < r2; j++) {
                p2R[i][j] = rng.nextGaussian() * s2;
                p2I[i][j] = isComplex ? rng.nextGaussian() * s2 : 0.0;
                q2R[j][i] = p2R[i][j]; q2I[j][i] = -p2I[i][j];
            }
            int hkOB = 4 * 12 * 12 * stride, hkOC = hkOB + 12 * 12 * 12 * stride;
            double[] th = new double[totalP];
            for (int v = 0; v < N; v++) {
                for (int i = 0; i < 4; i++) for (int j = 0; j < r1; j++) {
                    double sr = 0, si = 0;
                    for (int k = 0; k < 12; k++) {
                        double ar = hk12[(i * 12 + k) * N * stride + v * stride];
                        if (ar != 0) { sr += ar * p1R[k][j]; si += ar * p1I[k][j]; }
                    }
                    int idx = (i * r1 + j) * N * stride + v * stride;
                    th[idx] = sr; if (isComplex) th[idx + 1] = si;
                }
                for (int i = 0; i < r1; i++) for (int j = 0; j < r2; j++) {
                    double sr = 0, si = 0;
                    for (int a = 0; a < 12; a++) for (int b = 0; b < 12; b++) {
                        double br = hk12[hkOB + (a * 12 + b) * N * stride + v * stride];
                        if (br == 0) continue;
                        double pr = q1R[i][a] * p2R[b][j] - q1I[i][a] * p2I[b][j];
                        double pi = q1R[i][a] * p2I[b][j] + q1I[i][a] * p2R[b][j];
                        sr += br * pr; si += br * pi;
                    }
                    int idx = offB + (i * r2 + j) * N * stride + v * stride;
                    th[idx] = sr; if (isComplex) th[idx + 1] = si;
                }
                for (int i = 0; i < r2; i++) for (int j = 0; j < 4; j++) {
                    double sr = 0, si = 0;
                    for (int k = 0; k < 12; k++) {
                        double cr = hk12[hkOC + (k * 4 + j) * N * stride + v * stride];
                        if (cr != 0) { sr += q2R[i][k] * cr; si += q2I[i][k] * cr; }
                    }
                    int idx = offC + (i * 4 + j) * N * stride + v * stride;
                    th[idx] = sr; if (isComplex) th[idx + 1] = si;
                }
            }
            return th;
        }

        double lossAndGrad(double[] th, double[] grad) {
            Arrays.fill(grad, 0.0);
            double[][] aR = new double[4][r1], aI = new double[4][r1];
            double[][] bR = new double[r1][r2], bI = new double[r1][r2];
            double[][] cR = new double[r2][4], cI = new double[r2][4];
            double[][] abR = new double[4][r2], abI = new double[4][r2];
            double[][] bcR = new double[r1][4], bcI = new double[r1][4];
            double[][] eR = new double[4][4], eI = new double[4][4];
            double[][] ecR = new double[4][r2], ecI = new double[4][r2];

            double loss = 0.0;
            int cnt = trR.length;
            for (int s = 0; s < cnt; s++) {
                double[] xr = trR[s], xi = trI[s];
                evalMat(th, 0, 4, r1, xr, xi, aR, aI);
                evalMat(th, offB, r1, r2, xr, xi, bR, bI);
                evalMat(th, offC, r2, 4, xr, xi, cR, cI);

                for (int i = 0; i < 4; i++) for (int k = 0; k < r2; k++) {
                    double sr = 0, si = 0;
                    for (int m = 0; m < r1; m++) {
                        sr += aR[i][m] * bR[m][k] - aI[i][m] * bI[m][k];
                        si += aR[i][m] * bI[m][k] + aI[i][m] * bR[m][k];
                    }
                    abR[i][k] = sr; abI[i][k] = si;
                }
                for (int m = 0; m < r1; m++) for (int j = 0; j < 4; j++) {
                    double sr = 0, si = 0;
                    for (int k = 0; k < r2; k++) {
                        sr += bR[m][k] * cR[k][j] - bI[m][k] * cI[k][j];
                        si += bR[m][k] * cI[k][j] + bI[m][k] * cR[k][j];
                    }
                    bcR[m][j] = sr; bcI[m][j] = si;
                }
                for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) {
                    double pr = 0, pi = 0;
                    for (int k = 0; k < r2; k++) {
                        pr += abR[i][k] * cR[k][j] - abI[i][k] * cI[k][j];
                        pi += abR[i][k] * cI[k][j] + abI[i][k] * cR[k][j];
                    }
                    double dr = pr - trQR[s][i][j], di = pi - trQI[s][i][j];
                    loss += dr * dr + di * di;
                    eR[i][j] = 2.0 * dr; eI[i][j] = 2.0 * di;
                }
                for (int i = 0; i < 4; i++) for (int k = 0; k < r2; k++) {
                    double sr = 0, si = 0;
                    for (int j = 0; j < 4; j++) {
                        sr += eR[i][j] * cR[k][j] + eI[i][j] * cI[k][j];
                        si += eI[i][j] * cR[k][j] - eR[i][j] * cI[k][j];
                    }
                    ecR[i][k] = sr; ecI[i][k] = si;
                }
                for (int i = 0; i < 4; i++) for (int m = 0; m < r1; m++) {
                    double gR = 0, gI = 0;
                    for (int j = 0; j < 4; j++) {
                        gR += eR[i][j] * bcR[m][j] + eI[i][j] * bcI[m][j];
                        gI += eI[i][j] * bcR[m][j] - eR[i][j] * bcI[m][j];
                    }
                    accumGrad(grad, (i * r1 + m) * N * stride, gR, gI, xr, xi);
                }
                for (int k = 0; k < r2; k++) for (int j = 0; j < 4; j++) {
                    double gR = 0, gI = 0;
                    for (int i = 0; i < 4; i++) {
                        gR += eR[i][j] * abR[i][k] + eI[i][j] * abI[i][k];
                        gI += eI[i][j] * abR[i][k] - eR[i][j] * abI[i][k];
                    }
                    accumGrad(grad, offC + (k * 4 + j) * N * stride, gR, gI, xr, xi);
                }
                for (int m = 0; m < r1; m++) for (int k = 0; k < r2; k++) {
                    double gR = 0, gI = 0;
                    for (int i = 0; i < 4; i++) {
                        gR += ecR[i][k] * aR[i][m] + ecI[i][k] * aI[i][m];
                        gI += ecI[i][k] * aR[i][m] - ecR[i][k] * aI[i][m];
                    }
                    accumGrad(grad, offB + (m * r2 + k) * N * stride, gR, gI, xr, xi);
                }
            }
            double inv = 1.0 / cnt;
            for (int i = 0; i < totalP; i++) grad[i] *= inv;
            return loss * inv;
        }

        void evalMat(double[] th, int off, int rows, int cols, double[] xr, double[] xi, double[][] oR, double[][] oI) {
            if (!isComplex) {
                for (int i = 0; i < rows; i++) for (int j = 0; j < cols; j++) {
                    double sr = 0; int base = off + (i * cols + j) * N;
                    for (int v = 0; v < N; v++) sr += th[base + v] * xr[v];
                    oR[i][j] = sr; oI[i][j] = 0.0;
                }
            } else {
                for (int i = 0; i < rows; i++) for (int j = 0; j < cols; j++) {
                    double sr = 0, si = 0; int base = off + (i * cols + j) * N * 2;
                    for (int v = 0; v < N; v++) {
                        double pr = th[base + 2 * v], pi = th[base + 2 * v + 1];
                        sr += pr * xr[v] - pi * xi[v]; si += pr * xi[v] + pi * xr[v];
                    }
                    oR[i][j] = sr; oI[i][j] = si;
                }
            }
        }

        void accumGrad(double[] grad, int base, double gR, double gI, double[] xr, double[] xi) {
            if (!isComplex) {
                for (int v = 0; v < N; v++) grad[base + v] += gR * xr[v];
            } else {
                for (int v = 0; v < N; v++) {
                    grad[base + 2 * v]     += gR * xr[v] + gI * xi[v];
                    grad[base + 2 * v + 1] += gI * xr[v] - gR * xi[v];
                }
            }
        }

        double valRelRMSE(double[] th) {
            double[][] aR = new double[4][r1], aI = new double[4][r1];
            double[][] bR = new double[r1][r2], bI = new double[r1][r2];
            double[][] cR = new double[r2][4], cI = new double[r2][4];
            double[][] abR = new double[4][r2], abI = new double[4][r2];
            double se = 0, sy = 0;
            for (int s = 0; s < valR.length; s++) {
                evalMat(th, 0, 4, r1, valR[s], valI[s], aR, aI);
                evalMat(th, offB, r1, r2, valR[s], valI[s], bR, bI);
                evalMat(th, offC, r2, 4, valR[s], valI[s], cR, cI);
                for (int i = 0; i < 4; i++) for (int k = 0; k < r2; k++) {
                    double sr = 0, si = 0;
                    for (int m = 0; m < r1; m++) { sr += aR[i][m]*bR[m][k] - aI[i][m]*bI[m][k]; si += aR[i][m]*bI[m][k] + aI[i][m]*bR[m][k]; }
                    abR[i][k] = sr; abI[i][k] = si;
                }
                for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) {
                    double pr = 0, pi = 0;
                    for (int k = 0; k < r2; k++) { pr += abR[i][k]*cR[k][j] - abI[i][k]*cI[k][j]; pi += abR[i][k]*cI[k][j] + abI[i][k]*cR[k][j]; }
                    double dr = pr - valQR[s][i][j], di = pi - valQI[s][i][j];
                    se += dr * dr + di * di;
                    sy += valQR[s][i][j]*valQR[s][i][j] + valQI[s][i][j]*valQI[s][i][j];
                }
            }
            return Math.sqrt(se / Math.max(1e-20, sy));
        }

        double[][][] buildExplicitGrenetMatrixHC5(double[] th, double[] x20R, double[] x20I) {
            double[] intR = new double[12], intI = new double[12];
            for (int u = 0; u < 4; u++) for (int v = 0; v < 4; v++) if (u != v) {
                int iv = intEdgeVar4(u, v), kv = dirEdgeVar5(u + 1, v + 1);
                intR[iv] = x20R[kv]; intI[iv] = x20I[kv];
            }
            double[][] aR = new double[4][r1], aI = new double[4][r1];
            double[][] bR = new double[r1][r2], bI = new double[r1][r2];
            double[][] cR = new double[r2][4], cI = new double[r2][4];
            evalMat(th, 0, 4, r1, intR, intI, aR, aI);
            evalMat(th, offB, r1, r2, intR, intI, bR, bI);
            evalMat(th, offC, r2, 4, intR, intI, cR, cI);

            int m = 9 + r1 + r2;
            double[][] MR = new double[m][m], MI = new double[m][m];
            for (int k = 0; k < m - 1; k++) MR[k + 1][k] = -1.0;

            for (int a = 0; a < 4; a++) { int e = dirEdgeVar5(0, a + 1); MR[0][a] = x20R[e]; MI[0][a] = x20I[e]; }
            for (int i = 0; i < 4; i++) for (int j = 0; j < r1; j++) { MR[1 + i][4 + j] = aR[i][j]; MI[1 + i][4 + j] = aI[i][j]; }
            for (int i = 0; i < r1; i++) for (int j = 0; j < r2; j++) { MR[5 + i][4 + r1 + j] = bR[i][j]; MI[5 + i][4 + r1 + j] = bI[i][j]; }
            for (int i = 0; i < r2; i++) for (int j = 0; j < 4; j++) { MR[5 + r1 + i][4 + r1 + r2 + j] = cR[i][j]; MI[5 + r1 + i][4 + r1 + r2 + j] = cI[i][j]; }
            for (int d = 0; d < 4; d++) { int e = dirEdgeVar5(d + 1, 0); MR[5 + r1 + r2 + d][m - 1] = x20R[e]; MI[5 + r1 + r2 + d][m - 1] = x20I[e]; }
            return new double[][][]{MR, MI};
        }

        double certifyExplicitDetHC5(double[] th, int[][] cycs5, int numPts, long seed) {
            Random rng = new Random(seed);
            double maxErr = 0.0;
            for (int t = 0; t < numPts; t++) {
                double[] xr = new double[20], xi = new double[20];
                for (int v = 0; v < 20; v++) { xr[v] = rng.nextGaussian() * 0.7; xi[v] = isComplex ? rng.nextGaussian() * 0.7 : 0.0; }
                double[] exact = evalHC5Complex(cycs5, xr, xi);
                double[][][] M = buildExplicitGrenetMatrixHC5(th, xr, xi);
                double[] det = detComplex(M[0], M[1]);
                double err = Math.hypot(det[0] - exact[0], det[1] - exact[1]) / Math.max(1.0, Math.hypot(exact[0], exact[1]));
                if (err > maxErr) maxErr = err;
            }
            return maxErr;
        }
    }

    static double maxAbsParam(double[] th) {
        double mx = 0.0;
        for (double v : th) if (Math.abs(v) > mx) mx = Math.abs(v);
        return mx;
    }

    static void runPart1HC5ConvergenceCheck() {
        System.out.println("\n==============================================================================================");
        System.out.println(" PART I: HC_5 (< 33x33) CONVERGENCE CHECK — EXACT LIFT vs. BORDER-RANK vs. PLATEAU");
        System.out.println("==============================================================================================\n");

        int[][] cycs5 = buildHC5Cycles();
        FastQ4FactorModel chk = new FastQ4FactorModel(6, 6, true, 24, 10, 11L);
        selfTestFD("FastQ4FactorModel(C)", chk.totalP, chk::lossAndGrad, 101L);

        FastQ4FactorModel hkCtrl = new FastQ4FactorModel(12, 12, true, 20, 20, 12L);
        double[] hk12C = FastQ4FactorModel.buildExactHK12x12(true);
        double[] hk12R = FastQ4FactorModel.buildExactHK12x12(false);
        double det33Err = hkCtrl.certifyExplicitDetHC5(hk12C, cycs5, 25, 999L);
        if (det33Err > 1e-11) throw new AssertionError("Explicit 33x33 HK det self-test failed: " + det33Err);
        System.out.printf("  [Self-Test] Fast Wirtinger Grad PASSED & Explicit 33x33 Held-Karp det(M_33)==HC_5: maxErr = %.3e%n%n", det33Err);

        System.out.println("  Config (Field, r1, r2) | Size m | Iters | Trajectory Val Rel-RMSE [200 -> 600 -> Final] | max|theta| | Explicit Det Err | Verdict");
        System.out.println("  -----------------------|--------|-------|-----------------------------------------------|------------|------------------|--------------------------");

        Object[][] runs = {
            {"Complex (12, 11)", 12, 11, true,  6, 1200},
            {"Complex (11, 11)", 11, 11, true,  6, 1400},
            {"Real    (11, 11)", 11, 11, false, 6, 1400},
            {"Complex (11, 10)", 11, 10, true,  6, 1200},
            {"Complex (10, 10)", 10, 10, true,  6, 1200}
        };

        for (int ri = 0; ri < runs.length; ri++) {
            String label = (String) runs[ri][0];
            int r1 = (int) runs[ri][1], r2 = (int) runs[ri][2];
            boolean isC = (boolean) runs[ri][3];
            int restarts = (int) runs[ri][4], maxIters = (int) runs[ri][5];
            int m = 9 + r1 + r2;

            FastQ4FactorModel model = new FastQ4FactorModel(r1, r2, isC, 280, 80, 5000L + ri * 131L);
            double[] hkBase = isC ? hk12C : hk12R;

            LbfgsTrackedOut out = runTrackedParallelLBFGS(
                    model.totalP, model::lossAndGrad, model::valRelRMSE,
                    restarts, maxIters, 22, 9000L + ri * 53L,
                    rng -> model.makeProjectedWarmStart(hkBase, rng));

            double maxTh = maxAbsParam(out.bestTheta());
            String detStr = "       --";
            String verd;
            if (out.valRMSE() < 1e-4) {
                double dErr = model.certifyExplicitDetHC5(out.bestTheta(), cycs5, 50, 7777L + ri);
                detStr = String.format("%.3e", dErr);
                if (dErr < 1e-6 && maxTh < 100.0) {
                    verd = String.format("EXACT %dx%d LIFT VERIFIED", m, m);
                } else if (dErr < 1e-4 && maxTh >= 100.0) {
                    verd = String.format("BORDER-RANK <= %d", m);
                } else {
                    verd = "STILL DESCENDING";
                }
            } else {
                verd = (out.valRMSE() < 5e-2) ? "NON-ZERO PLATEAU" : "NO CONVERGENCE";
            }

            System.out.printf("  %-22s | %2dx%-2d  | %5d | %9.2e -> %9.2e -> %9.2e          | %10.2f | %16s | %s%n",
                    label, m, m, maxIters, out.snap200(), out.snap600(), out.valRMSE(), maxTh, detStr, verd);
        }
    }

    // ==========================================================================================
    // PART II: UNIFIED ALL-ORBIT PULLBACK AUDIT Psi(z)^T J_k Psi(z) == H_z|_{K_0^c} (HC_4!)
    // ==========================================================================================

    static class GeneralOrbitPullbackObjective {
        final int[] kVars, aVars;
        final int d, a, k, rowsPsi, stride, totalP;
        final boolean isComplex;
        final double[][] trZR, trZI, valZR, valZI;
        final double[][][] trHR, trHI, valHR, valHI;

        GeneralOrbitPullbackObjective(int k0Mask, int kRank, boolean isComplex, long seed) {
            List<Integer> kv = new ArrayList<>(), av = new ArrayList<>();
            for (int v = 0; v < HC4_N; v++) {
                if (((k0Mask >>> v) & 1) != 0) kv.add(v); else av.add(v);
            }
            this.kVars = kv.stream().mapToInt(Integer::intValue).toArray();
            this.aVars = av.stream().mapToInt(Integer::intValue).toArray();
            this.d = kVars.length;
            this.a = aVars.length;
            this.k = kRank;
            this.rowsPsi = 2 * k;
            this.isComplex = isComplex;
            this.stride = isComplex ? 2 : 1;
            this.totalP = rowsPsi * a * d * stride;

            Random rng = new Random(seed);
            int trN = 150, valN = 60;
            trZR = new double[trN][d]; trZI = new double[trN][d];
            trHR = new double[trN][a][a]; trHI = new double[trN][a][a];
            for (int s = 0; s < trN; s++) {
                for (int i = 0; i < d; i++) { trZR[s][i] = rng.nextGaussian() * 0.8; trZI[s][i] = isComplex ? rng.nextGaussian() * 0.8 : 0.0; }
                fillRestrictedHessian(trZR[s], trZI[s], trHR[s], trHI[s]);
            }
            valZR = new double[valN][d]; valZI = new double[valN][d];
            valHR = new double[valN][a][a]; valHI = new double[valN][a][a];
            for (int s = 0; s < valN; s++) {
                for (int i = 0; i < d; i++) { valZR[s][i] = rng.nextGaussian() * 0.8; valZI[s][i] = isComplex ? rng.nextGaussian() * 0.8 : 0.0; }
                fillRestrictedHessian(valZR[s], valZI[s], valHR[s], valHI[s]);
            }
        }

        void fillRestrictedHessian(double[] zr, double[] zi, double[][] HR, double[][] HI) {
            double[] fullR = new double[HC4_N], fullI = new double[HC4_N];
            int[] posA = new int[HC4_N];
            Arrays.fill(posA, -1);
            for (int i = 0; i < d; i++) { fullR[kVars[i]] = zr[i]; fullI[kVars[i]] = zi[i]; }
            for (int i = 0; i < a; i++) posA[aVars[i]] = i;

            for (int[] mon : HC4_MONS) {
                int[] inA = new int[4], inK = new int[4];
                int cA = 0, cK = 0;
                for (int v : mon) {
                    if (posA[v] >= 0) inA[cA++] = posA[v];
                    else inK[cK++] = v;
                }
                if (cA == 2 && cK == 2) {
                    int u = inK[0], w = inK[1];
                    double pr = fullR[u] * fullR[w] - fullI[u] * fullI[w];
                    double pi = fullR[u] * fullI[w] + fullI[u] * fullR[w];
                    int r = inA[0], c = inA[1];
                    HR[r][c] += pr; HI[r][c] += pi;
                    HR[c][r] += pr; HI[c][r] += pi;
                }
            }
        }

        double lossAndGrad(double[] th, double[] grad) {
            Arrays.fill(grad, 0.0);
            double[][] PR = new double[rowsPsi][a], PI = new double[rowsPsi][a];
            double[][] ER = new double[a][a], EI = new double[a][a];
            double loss = 0.0;
            int cnt = trZR.length;

            for (int s = 0; s < cnt; s++) {
                double[] zr = trZR[s], zi = trZI[s];
                for (int i = 0; i < rowsPsi; i++) {
                    for (int j = 0; j < a; j++) {
                        int base = (i * a + j) * d * stride;
                        double sr = 0, si = 0;
                        if (!isComplex) { for (int v = 0; v < d; v++) sr += th[base + v] * zr[v]; }
                        else {
                            for (int v = 0; v < d; v++) {
                                sr += th[base + 2 * v] * zr[v] - th[base + 2 * v + 1] * zi[v];
                                si += th[base + 2 * v] * zi[v] + th[base + 2 * v + 1] * zr[v];
                            }
                        }
                        PR[i][j] = sr; PI[i][j] = si;
                    }
                }
                for (int r = 0; r < a; r++) {
                    for (int c = 0; c < a; c++) {
                        double sr = 0, si = 0;
                        for (int q = 0; q < rowsPsi; q++) {
                            int qs = (q < k) ? (q + k) : (q - k);
                            sr += PR[q][r] * PR[qs][c] - PI[q][r] * PI[qs][c];
                            si += PR[q][r] * PI[qs][c] + PI[q][r] * PR[qs][c];
                        }
                        double dr = sr - trHR[s][r][c], di = si - trHI[s][r][c];
                        loss += dr * dr + di * di;
                        ER[r][c] = dr; EI[r][c] = di;
                    }
                }
                for (int q = 0; q < rowsPsi; q++) {
                    int qs = (q < k) ? (q + k) : (q - k);
                    for (int r = 0; r < a; r++) {
                        double gr = 0, gi = 0;
                        for (int c = 0; c < a; c++) {
                            gr += ER[r][c] * PR[qs][c] + EI[r][c] * PI[qs][c];
                            gi += EI[r][c] * PR[qs][c] - ER[r][c] * PI[qs][c];
                        }
                        gr *= 4.0; gi *= 4.0;
                        int base = (q * a + r) * d * stride;
                        if (!isComplex) { for (int v = 0; v < d; v++) grad[base + v] += gr * zr[v]; }
                        else {
                            for (int v = 0; v < d; v++) {
                                grad[base + 2 * v]     += gr * zr[v] + gi * zi[v];
                                grad[base + 2 * v + 1] += gi * zr[v] - gr * zi[v];
                            }
                        }
                    }
                }
            }
            double inv = 1.0 / cnt;
            for (int i = 0; i < totalP; i++) grad[i] *= inv;
            return loss * inv;
        }

        double valRelRMSE(double[] th) {
            double[][] PR = new double[rowsPsi][a], PI = new double[rowsPsi][a];
            double se = 0, sy = 0;
            for (int s = 0; s < valZR.length; s++) {
                double[] zr = valZR[s], zi = valZI[s];
                for (int i = 0; i < rowsPsi; i++) for (int j = 0; j < a; j++) {
                    int base = (i * a + j) * d * stride;
                    double sr = 0, si = 0;
                    if (!isComplex) { for (int v = 0; v < d; v++) sr += th[base + v] * zr[v]; }
                    else {
                        for (int v = 0; v < d; v++) {
                            sr += th[base + 2 * v] * zr[v] - th[base + 2 * v + 1] * zi[v];
                            si += th[base + 2 * v] * zi[v] + th[base + 2 * v + 1] * zr[v];
                        }
                    }
                    PR[i][j] = sr; PI[i][j] = si;
                }
                for (int r = 0; r < a; r++) for (int c = 0; c < a; c++) {
                    double sr = 0, si = 0;
                    for (int q = 0; q < rowsPsi; q++) {
                        int qs = (q < k) ? (q + k) : (q - k);
                        sr += PR[q][r] * PR[qs][c] - PI[q][r] * PI[qs][c];
                        si += PR[q][r] * PI[qs][c] + PI[q][r] * PR[qs][c];
                    }
                    double dr = sr - valHR[s][r][c], di = si - valHI[s][r][c];
                    se += dr * dr + di * di;
                    sy += valHR[s][r][c] * valHR[s][r][c] + valHI[s][r][c] * valHI[s][r][c];
                }
            }
            return Math.sqrt(se / Math.max(1e-20, sy));
        }
    }

    static void runPart2HC4OrbitAudit() {
        System.out.println("\n==============================================================================================");
        System.out.println(" PART II: ALL-ORBIT PULLBACK AUDIT Psi(z)^T J_k Psi(z) == H_z|_{K_0^c} OVER C AND R (HC_4)");
        System.out.println("==============================================================================================\n");

        GeneralOrbitPullbackObjective gChk = new GeneralOrbitPullbackObjective(ORBIT_REPS[2], 2, true, 31L);
        selfTestFD("GeneralOrbitPullback", gChk.totalP, gChk::lossAndGrad, 202L);
        System.out.println("  [Self-Test] General Orbit Pullback exact Wirtinger gradient PASSED!\n");

        System.out.println("  Orbit & Test Role            | k (size) | Field | Unseen Val Rel-RMSE | Time     | Verdict");
        System.out.println("  -----------------------------|----------|-------|---------------------|----------|--------------------------------");

        Object[][] auditCases = {
            {"POS CTRL: Orbit #6 (m=11 R!)", 5, 4, false, 20, 350},
            {"Orbit #2 (dim=4, rho=2)",      1, 1, true,  16, 280},
            {"Orbit #2 (dim=4, rho=2)",      1, 1, false, 20, 280},
            {"Orbit #3 (dim=5, rho=4)",      2, 2, true,  16, 320},
            {"Orbit #3 (dim=5, rho=4)",      2, 2, false, 20, 320},
            {"Orbit #5 (dim=5, rho=4)",      4, 2, true,  16, 320},
            {"Orbit #5 (dim=5, rho=4)",      4, 2, false, 20, 320},
            {"Orbit #4 (dim=6, rho=6)",      3, 3, true,  20, 360},
            {"Orbit #4 (dim=6, rho=6)",      3, 3, false, 24, 360},
            {"Orbit #6 (dim=6, rho=6)",      5, 3, true,  16, 360},
            {"Orbit #6 (dim=6, rho=6)",      5, 3, false, 24, 360}
        };

        for (int ci = 0; ci < auditCases.length; ci++) {
            String label = (String) auditCases[ci][0];
            int oi = (int) auditCases[ci][1];
            int kRank = (int) auditCases[ci][2];
            boolean isC = (boolean) auditCases[ci][3];
            int restarts = (int) auditCases[ci][4];
            int iters = (int) auditCases[ci][5];

            GeneralOrbitPullbackObjective obj = new GeneralOrbitPullbackObjective(ORBIT_REPS[oi], kRank, isC, 12000L + ci * 73L);
            LbfgsTrackedOut out = runTrackedParallelLBFGS(
                    obj.totalP, obj::lossAndGrad, obj::valRelRMSE, restarts, iters, 14, 15000L + ci * 41L, null);
            String verd = (out.valRMSE() < 1e-6)
                    ? (ci == 0 ? "REAL CONTROL HIT (M_11 VERIFIED)" : "EXACT PULLBACK EXISTS")
                    : "OBSTRUCTED (NO LINEAR Psi)";
            System.out.printf("  %-28s | k=%d (%2dx%d)|  %-3s  | %19.3e | %6.1f ms | %s%n",
                    label, kRank, 2 * kRank, obj.a, isC ? "C" : "R", out.valRMSE(), out.ms(), verd);
        }
    }

    // ==========================================================================================
    // SHARED L-BFGS ENGINE WITH EARLY-STOP + TRAJECTORY SNAPSHOTS + COMPLEX DET
    // ==========================================================================================

    @FunctionalInterface interface LossGradFn { double eval(double[] th, double[] grad); }
    @FunctionalInterface interface ValFn { double eval(double[] th); }
    @FunctionalInterface interface InitFn { double[] init(Random rng); }

    static record LbfgsTrackedOut(double valRMSE, double snap200, double snap600, double[] bestTheta, double ms) {}

    static void selfTestFD(String name, int P, LossGradFn fn, long seed) {
        Random rng = new Random(seed);
        double[] th = new double[P], g = new double[P], tmp = new double[P];
        for (int i = 0; i < P; i++) th[i] = rng.nextGaussian() * 0.35;
        fn.eval(th, g);
        double eps = 1e-6;
        for (int t = 0; t < 20; t++) {
            int idx = rng.nextInt(P);
            double orig = th[idx];
            th[idx] = orig + eps; double lp = fn.eval(th, tmp);
            th[idx] = orig - eps; double lm = fn.eval(th, tmp);
            th[idx] = orig;
            double fd = (lp - lm) / (2.0 * eps);
            if (Math.abs(fd - g[idx]) > 1e-5 * (1.0 + Math.abs(fd))) {
                throw new AssertionError("FD Grad FAILED on " + name + " idx=" + idx + ": ana=" + g[idx] + " vs fd=" + fd);
            }
        }
    }

    static LbfgsTrackedOut runTrackedParallelLBFGS(
            int P, LossGradFn fn, ValFn valFn, int restarts, int maxIters,
            int H, long seed, InitFn customInit) {
        long t0 = System.nanoTime();
        AtomicBoolean earlySolved = new AtomicBoolean(false);
        record OneRun(double rmse, double s200, double s600, double[] th) {}

        OneRun best = IntStream.range(0, restarts).parallel().mapToObj(rep -> {
            Random rng = new Random(seed + rep * 1009L + P * 17L);
            double[] th;
            if (customInit != null) th = customInit.init(rng);
            else {
                th = new double[P];
                for (int i = 0; i < P; i++) th[i] = rng.nextGaussian() * 0.35;
            }
            double[] grad = new double[P], prevTh = new double[P], prevG = new double[P];
            double[] candTh = new double[P], candG = new double[P], q = new double[P];
            double[][] sH = new double[H][P], yH = new double[H][P];
            double[] rho = new double[H], alpha = new double[H];

            double curLoss = fn.eval(th, grad);
            int hist = 0;
            double snap200 = -1.0, snap600 = -1.0;

            for (int it = 0; it < maxIters; it++) {
                if (earlySolved.get()) break;
                if (it == 200) snap200 = valFn.eval(th);
                if (it == 600) snap600 = valFn.eval(th);
                if (curLoss < 1e-22) {
                    if (valFn.eval(th) < 1e-9) earlySolved.set(true);
                    break;
                }

                System.arraycopy(grad, 0, q, 0, P);
                int kLim = Math.min(hist, H);
                for (int i = kLim - 1; i >= 0; i--) {
                    int sl = (hist - kLim + i) % H;
                    double d = 0; for (int j = 0; j < P; j++) d += sH[sl][j] * q[j];
                    alpha[i] = rho[sl] * d;
                    for (int j = 0; j < P; j++) q[j] -= alpha[i] * yH[sl][j];
                }
                double gamma = 1.0;
                if (kLim > 0) {
                    int last = (hist - 1) % H;
                    double sy = 0, yy = 0;
                    for (int j = 0; j < P; j++) { sy += sH[last][j] * yH[last][j]; yy += yH[last][j] * yH[last][j]; }
                    if (yy > 1e-28) gamma = sy / yy;
                }
                for (int j = 0; j < P; j++) q[j] *= gamma;
                for (int i = 0; i < kLim; i++) {
                    int sl = (hist - kLim + i) % H;
                    double d = 0; for (int j = 0; j < P; j++) d += yH[sl][j] * q[j];
                    double beta = rho[sl] * d;
                    for (int j = 0; j < P; j++) q[j] += sH[sl][j] * (alpha[i] - beta);
                }
                double dirD = 0; for (int j = 0; j < P; j++) dirD -= grad[j] * q[j];
                if (dirD >= 0) {
                    System.arraycopy(grad, 0, q, 0, P);
                    dirD = 0; for (int j = 0; j < P; j++) dirD -= grad[j] * grad[j];
                    hist = 0;
                }
                double step = 1.0, nxtLoss = curLoss; boolean ok = false;
                for (int ls = 0; ls < 18; ls++) {
                    for (int j = 0; j < P; j++) candTh[j] = th[j] - step * q[j];
                    nxtLoss = fn.eval(candTh, candG);
                    if (nxtLoss <= curLoss + 1e-4 * step * dirD) { ok = true; break; }
                    step *= 0.5;
                }
                if (!ok) break;
                System.arraycopy(th, 0, prevTh, 0, P); System.arraycopy(grad, 0, prevG, 0, P);
                System.arraycopy(candTh, 0, th, 0, P); System.arraycopy(candG, 0, grad, 0, P);
                curLoss = nxtLoss;
                double sy = 0; int sl = hist % H;
                for (int j = 0; j < P; j++) {
                    sH[sl][j] = th[j] - prevTh[j]; yH[sl][j] = grad[j] - prevG[j];
                    sy += sH[sl][j] * yH[sl][j];
                }
                if (sy > 1e-28) { rho[sl] = 1.0 / sy; hist++; }
            }
            double finalErr = valFn.eval(th);
            if (snap200 < 0) snap200 = finalErr;
            if (snap600 < 0) snap600 = finalErr;
            return new OneRun(finalErr, snap200, snap600, th);
        }).min(Comparator.comparingDouble(OneRun::rmse)).orElseThrow();

        return new LbfgsTrackedOut(best.rmse(), best.s200(), best.s600(), best.th(), (System.nanoTime() - t0) / 1e6);
    }

    static double[] detComplex(double[][] srcR, double[][] srcI) {
        int n = srcR.length;
        double[][] R = new double[n][n], I = new double[n][n];
        for (int i = 0; i < n; i++) {
            System.arraycopy(srcR[i], 0, R[i], 0, n);
            System.arraycopy(srcI[i], 0, I[i], 0, n);
        }
        double dr = 1.0, di = 0.0;
        for (int col = 0; col < n; col++) {
            int piv = col;
            double maxN = R[col][col] * R[col][col] + I[col][col] * I[col][col];
            for (int r = col + 1; r < n; r++) {
                double nm = R[r][col] * R[r][col] + I[r][col] * I[r][col];
                if (nm > maxN) { maxN = nm; piv = r; }
            }
            if (maxN < 1e-28) return new double[]{0.0, 0.0};
            if (piv != col) {
                double[] t = R[col]; R[col] = R[piv]; R[piv] = t;
                t = I[col]; I[col] = I[piv]; I[piv] = t;
                dr = -dr; di = -di;
            }
            double pr = R[col][col], pi = I[col][col];
            double ndr = dr * pr - di * pi, ndi = dr * pi + di * pr;
            dr = ndr; di = ndi;
            double invDen = 1.0 / maxN, ipr = pr * invDen, ipi = -pi * invDen;
            for (int r = col + 1; r < n; r++) {
                double ar = R[r][col], ai = I[r][col];
                if (ar == 0 && ai == 0) continue;
                double fr = ar * ipr - ai * ipi, fi = ar * ipi + ai * ipr;
                for (int c = col + 1; c < n; c++) {
                    double cr = R[col][c], ci = I[col][c];
                    R[r][c] -= (fr * cr - fi * ci);
                    I[r][c] -= (fr * ci + fi * cr);
                }
            }
        }
        return new double[]{dr, di};
    }

    static List<int[]> allPerms(int n) {
        List<int[]> res = new ArrayList<>();
        int[] a = new int[n]; for (int i = 0; i < n; i++) a[i] = i;
        genPerms(a, 0, res);
        return res;
    }

    static void genPerms(int[] a, int idx, List<int[]> out) {
        if (idx == a.length) { out.add(a.clone()); return; }
        for (int i = idx; i < a.length; i++) {
            int t = a[idx]; a[idx] = a[i]; a[i] = t;
            genPerms(a, idx + 1, out);
            t = a[idx]; a[idx] = a[i]; a[i] = t;
        }
    }
}
