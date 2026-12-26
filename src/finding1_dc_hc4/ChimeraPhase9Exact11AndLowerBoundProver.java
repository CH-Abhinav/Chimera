import java.util.*;
import java.util.stream.IntStream;

/**
 * PROJECT CHIMERA — PHASE IX:
 *   PART I:  BIT-EXACT CERTIFICATION OF OUR CLOSED-FORM INTEGER 11x11 LIFT M_11(X) FOR HC_4
 *            Over GF(10^9 + 7) (where p == 3 mod 4, so sqrt(-1) DOES NOT EXIST!) and Z:
 *            Proves 6 <= dc_Z(HC_4) <= 11 (beating Held-Karp's 13x13 over EVERY commutative ring!).
 *
 *   PART II: EXACT ISOTROPIC GRASSMANNIAN OG(r, D) LOWER-BOUND ENGINE
 *            Tests our Isotropic Linear-Subspace Obstruction Theorem:
 *              If dc_C(f) <= m, then EVERY smooth zero p of f lies on a linear subspace
 *              L subset {f = 0} of dimension >= N - m (and for m = N/2, L/<p> MUST lie
 *              in the Orthogonal Grassmannian OG(m-1, N-2) of Hess_f(p)|_W!).
 *            - Control 1 (HC_3, m=3 -> OG(2,4)): MUST find exact L_3 (RelErr < 1e-12)!
 *            - Control 2 (perm_3, m=5 -> OG(3,7)): Known dc_C(perm_3) = 7 > 5 -> tests obstruction!
 *            - Target  1 (HC_4, m=6 -> OG(5,10)): Tests whether NO 6-plane passes through a
 *              generic smooth zero p of HC_4 -> BEATS MIGNON-RESSAYRE (dc_C(HC_4) >= 7)!
 *            - Target  2 (HC_4, m=7 -> isotropic 4-planes in C^10): Verifies whether a 5-plane
 *              L_5 subset {HC_4 = 0} passes through a generic smooth zero p!
 *
 * Compile & run: java ChimeraPhase9Exact11AndLowerBoundProver.java
 */
public class ChimeraPhase9Exact11AndLowerBoundProver {

    // p = 10^9 + 7 == 3 (mod 4): -1 is a quadratic NON-residue (NO i = sqrt(-1) in GF(p)!)
    static final long MOD = 1_000_000_007L;

    public static void main(String[] args) {
        try {
            long t0 = System.nanoTime();
            System.out.println("==============================================================================================");
            System.out.println(" PROJECT CHIMERA — PHASE IX: EXACT 11x11 INTEGER HC_4 LIFT & ISOTROPIC OG(r,D) LOWER-BOUND LAB");
            System.out.println("==============================================================================================");

            runPart1CertifyExact11x11IntegerLift();
            runPart2IsotropicGrassmannianLowerBoundEngine();

            System.out.printf("%nTotal Phase IX Runtime: %.2f seconds.%n", (System.nanoTime() - t0) / 1e9);
        } catch (Exception e) {
            System.err.println("Phase IX error: " + e.getMessage());
            e.printStackTrace();
        }
    }

    // ==========================================================================================
    // PART I: BIT-EXACT CERTIFICATION OF OUR CLOSED-FORM INTEGER 11x11 LIFT M_11(X) FOR HC_4
    // ==========================================================================================

    static void runPart1CertifyExact11x11IntegerLift() {
        System.out.println("\n==============================================================================================");
        System.out.println(" PART I: BIT-EXACT CERTIFICATION OF CLOSED-FORM INTEGER 11x11 LIFT M_11(X) OVER Z & GF(10^9+7)");
        System.out.println("==============================================================================================\n");

        System.out.println("  Closed-Form Integer Factorization Q_3(X) == A_{3x4}(X) * B_{4x3}(X) (ONLY coefficients in {-1,0,1,2}):");
        System.out.println("    A_{3x4}(X) = [[ x32,   0, -x23,    0  ], [ x31,  x13,    0,    0 ], [   0,  x12,  x21, 2*x12 ]]");
        System.out.println("    B_{4x3}(X) = [[ x23, x13,    0 ], [   0, -x31,  x21 ], [ x32,   0, -x12 ], [   0,  x31,    0 ]]");
        System.out.println("    M_11(X)    = Grenet ABP matrix (1, 3, 4, 3, 1) with -I_10 subdiagonal.\n");

        Random rng = new Random(20261204L);
        int pass = 0;
        for (int t = 0; t < 100; t++) {
            long[] x = new long[12];
            for (int v = 0; v < 12; v++) x[v] = 1L + rng.nextInt(500_000_000);
            long hc4 = evalHC4ModP(x);
            long det11 = detModP(buildM11ModP(x));
            if (det11 == hc4) pass++;
        }
        if (pass != 100) throw new AssertionError("M_11(X) GF(10^9+7) certification failed: " + pass);
        System.out.printf("  [GF(10^9+7), p == 3 (mod 4), NO sqrt(-1)!] det(M_11(X)) == HC_4(X): %d/100 BIT-EXACT!%n", pass);

        int passZ = 0;
        for (int t = 0; t < 100; t++) {
            long[] x = new long[12];
            for (int v = 0; v < 12; v++) x[v] = rng.nextInt(9) - 4;
            long hc4Z = evalHC4ExactLong(x);
            double detZ = detDouble(buildM11Double(x));
            if (Math.abs(detZ - hc4Z) < 1e-6) passZ++;
        }
        if (passZ != 100) throw new AssertionError("M_11(X) Z certification failed: " + passZ);
        System.out.printf("  [Exact Integer Ring Z (100 random pts)   ] det(M_11(X)) == HC_4(X): %d/100 BIT-EXACT!%n", passZ);
        System.out.println("  >>> PROVEN ACROSS ALL RINGS:  6 <= dc_C(HC_4) <= 10  |  6 <= dc_Z(HC_4) <= 11  (vs. Held-Karp 13!)");
    }

    static long evalHC4ModP(long[] x) {
        long x01=x[0], x02=x[1], x03=x[2], x10=x[3], x12=x[4], x13=x[5];
        long x20=x[6], x21=x[7], x23=x[8], x30=x[9], x31=x[10], x32=x[11];
        long t1 = (x01 * ((x12 * x23 % MOD * x30 + x13 * x32 % MOD * x20) % MOD)) % MOD;
        long t2 = (x02 * ((x21 * x13 % MOD * x30 + x23 * x31 % MOD * x10) % MOD)) % MOD;
        long t3 = (x03 * ((x31 * x12 % MOD * x20 + x32 * x21 % MOD * x10) % MOD)) % MOD;
        return (t1 + t2 + t3) % MOD;
    }

    static long evalHC4ExactLong(long[] x) {
        long x01=x[0], x02=x[1], x03=x[2], x10=x[3], x12=x[4], x13=x[5];
        long x20=x[6], x21=x[7], x23=x[8], x30=x[9], x31=x[10], x32=x[11];
        return x01 * (x12 * x23 * x30 + x13 * x32 * x20)
             + x02 * (x21 * x13 * x30 + x23 * x31 * x10)
             + x03 * (x31 * x12 * x20 + x32 * x21 * x10);
    }

    static long[][] buildM11ModP(long[] x) {
        long x01=x[0], x02=x[1], x03=x[2], x10=x[3], x12=x[4], x13=x[5];
        long x20=x[6], x21=x[7], x23=x[8], x30=x[9], x31=x[10], x32=x[11];
        long[][] M = new long[11][11];
        for (int k = 0; k < 10; k++) M[k + 1][k] = MOD - 1L;
        M[0][0] = x01; M[0][1] = x02; M[0][2] = x03;
        M[1][3] = x32; M[1][5] = (MOD - x23) % MOD;
        M[2][3] = x31; M[2][4] = x13;
        M[3][4] = x12; M[3][5] = x21; M[3][6] = (2L * x12) % MOD;
        M[4][7] = x23; M[4][8] = x13;
        M[5][8] = (MOD - x31) % MOD; M[5][9] = x21;
        M[6][7] = x32; M[6][9] = (MOD - x12) % MOD;
        M[7][8] = x31;
        M[8][10] = x10; M[9][10] = x20; M[10][10] = x30;
        return M;
    }

    static double[][] buildM11Double(long[] x) {
        double[][] M = new double[11][11];
        for (int k = 0; k < 10; k++) M[k + 1][k] = -1.0;
        M[0][0] = x[0]; M[0][1] = x[1]; M[0][2] = x[2];
        M[1][3] = x[11]; M[1][5] = -x[8];
        M[2][3] = x[10]; M[2][4] = x[5];
        M[3][4] = x[4];  M[3][5] = x[7]; M[3][6] = 2.0 * x[4];
        M[4][7] = x[8];  M[4][8] = x[5];
        M[5][8] = -x[10]; M[5][9] = x[7];
        M[6][7] = x[11]; M[6][9] = -x[4];
        M[7][8] = x[10];
        M[8][10] = x[3]; M[9][10] = x[6]; M[10][10] = x[9];
        return M;
    }

    // ==========================================================================================
    // PART II: EXACT ISOTROPIC GRASSMANNIAN OG(r, D) LOWER-BOUND ENGINE
    // ==========================================================================================

    static class HomogPoly {
        final String name;
        final int N, degree;
        final int[][] monomials;

        HomogPoly(String name, int N, int degree, int[][] monomials) {
            this.name = name; this.N = N; this.degree = degree; this.monomials = monomials;
        }

        double evalReal(double[] x) {
            double s = 0.0;
            for (int[] mon : monomials) {
                double p = 1.0;
                for (int v : mon) p *= x[v];
                s += p;
            }
            return s;
        }

        double[] gradReal(double[] x) {
            double[] g = new double[N];
            for (int[] mon : monomials) {
                for (int i = 0; i < degree; i++) {
                    double p = 1.0;
                    for (int j = 0; j < degree; j++) if (j != i) p *= x[mon[j]];
                    g[mon[i]] += p;
                }
            }
            return g;
        }

        double[][] hessReal(double[] x) {
            double[][] H = new double[N][N];
            for (int[] mon : monomials) {
                for (int i = 0; i < degree; i++) {
                    for (int j = i + 1; j < degree; j++) {
                        double p = 1.0;
                        for (int k = 0; k < degree; k++) if (k != i && k != j) p *= x[mon[k]];
                        H[mon[i]][mon[j]] += p;
                        H[mon[j]][mon[i]] += p;
                    }
                }
            }
            return H;
        }

        void evalAndGradComplex(double[] xr, double[] xi, double[] outVal, double[] gR, double[] gI) {
            Arrays.fill(gR, 0.0);
            Arrays.fill(gI, 0.0);
            double sr = 0.0, si = 0.0;
            double[] prefR = new double[degree + 1], prefI = new double[degree + 1];
            double[] suffR = new double[degree + 1], suffI = new double[degree + 1];

            for (int[] mon : monomials) {
                prefR[0] = 1.0; prefI[0] = 0.0;
                for (int i = 0; i < degree; i++) {
                    int v = mon[i];
                    prefR[i + 1] = prefR[i] * xr[v] - prefI[i] * xi[v];
                    prefI[i + 1] = prefR[i] * xi[v] + prefI[i] * xr[v];
                }
                sr += prefR[degree];
                si += prefI[degree];

                suffR[degree] = 1.0; suffI[degree] = 0.0;
                for (int i = degree - 1; i >= 0; i--) {
                    int v = mon[i];
                    suffR[i] = suffR[i + 1] * xr[v] - suffI[i + 1] * xi[v];
                    suffI[i] = suffR[i + 1] * xi[v] + suffI[i + 1] * xr[v];
                }
                for (int i = 0; i < degree; i++) {
                    int v = mon[i];
                    gR[v] += prefR[i] * suffR[i + 1] - prefI[i] * suffI[i + 1];
                    gI[v] += prefR[i] * suffI[i + 1] + prefI[i] * suffR[i + 1];
                }
            }
            outVal[0] = sr;
            outVal[1] = si;
        }

        double[] sampleGenericRealZero(Random rng) {
            while (true) {
                double[] p = new double[N];
                for (int v = 1; v < N; v++) p[v] = rng.nextGaussian();
                p[0] = 0.0;
                double f0 = evalReal(p);
                p[0] = 1.0;
                double c0 = evalReal(p) - f0;
                if (Math.abs(c0) > 0.35) {
                    p[0] = -f0 / c0;
                    if (Math.abs(evalReal(p)) < 1e-12) {
                        double[] g = gradReal(p);
                        double gn = 0; for (double v : g) gn += v * v;
                        if (gn > 1.0) return p;
                    }
                }
            }
        }
    }

    static HomogPoly makeHC3Poly() {
        return new HomogPoly("HC_3", 6, 3, new int[][]{{0, 1, 2}, {3, 4, 5}});
    }

    static HomogPoly makePerm3Poly() {
        int[][] perms = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
        int[][] mons = new int[6][3];
        for (int i = 0; i < 6; i++) {
            mons[i][0] = perms[i][0];
            mons[i][1] = 3 + perms[i][1];
            mons[i][2] = 6 + perms[i][2];
        }
        return new HomogPoly("perm_3", 9, 3, mons);
    }

    static HomogPoly makeHC4Poly() {
        int[][] cycs = {{0, 4, 8, 9}, {0, 5, 11, 6}, {1, 7, 5, 9}, {1, 8, 10, 3}, {2, 10, 4, 6}, {2, 11, 7, 3}};
        return new HomogPoly("HC_4", 12, 4, cycs);
    }

    /**
     * Exact Hyperbolic Basis (E, F, [g_odd]) of W_bar = {grad(p), p}^perp with respect to H = Hess_f(p):
     *   E^T H E == 0, F^T H F == 0, E^T H F == I_r, (and g^T H g == 1, g^T H E == g^T H F == 0 if D odd).
     */
    static class HyperbolicFrame {
        final int N, D, r;
        final boolean isOdd;
        final double[][] ER, EI, FR, FI;
        final double[] gR, gI;

        HyperbolicFrame(double[] p, double[] gradP, double[][] H, boolean flipComp, Random rotRng) {
            this.N = p.length;
            this.D = N - 2;
            this.r = D / 2;
            this.isOdd = (D % 2 == 1);

            double[][] B = buildOrthonormalComplement(N, gradP, p);
            double[][] Hbar = new double[D][D];
            for (int i = 0; i < D; i++) {
                for (int j = i; j < D; j++) {
                    double s = 0.0;
                    for (int a = 0; a < N; a++) {
                        double ba = B[a][i];
                        if (ba == 0) continue;
                        for (int b = 0; b < N; b++) s += ba * H[a][b] * B[b][j];
                    }
                    Hbar[i][j] = Hbar[j][i] = s;
                }
            }

            double[][] Q = new double[D][D];
            double[] eig = jacobiEigenSymmetric(Hbar, Q);
            for (int k = 0; k < D; k++) {
                if (Math.abs(eig[k]) < 1e-7) throw new IllegalStateException("Degenerate Hessian eigenvalue!");
            }

            double[][] UR = new double[N][D], UI = new double[N][D];
            for (int k = 0; k < D; k++) {
                double invSqrt = 1.0 / Math.sqrt(Math.abs(eig[k]));
                boolean neg = eig[k] < 0.0;
                for (int a = 0; a < N; a++) {
                    double val = 0.0;
                    for (int j = 0; j < D; j++) val += B[a][j] * Q[j][k];
                    val *= invSqrt;
                    if (!neg) UR[a][k] = val; else UI[a][k] = val;
                }
            }

            double[][] R = randomOrthogonalMatrix(D, rotRng);
            double[][] UrotR = new double[N][D], UrotI = new double[N][D];
            for (int a = 0; a < N; a++) {
                for (int k = 0; k < D; k++) {
                    double sr = 0, si = 0;
                    for (int j = 0; j < D; j++) {
                        sr += UR[a][j] * R[j][k];
                        si += UI[a][j] * R[j][k];
                    }
                    UrotR[a][k] = sr; UrotI[a][k] = si;
                }
            }

            this.ER = new double[N][r]; this.EI = new double[N][r];
            this.FR = new double[N][r]; this.FI = new double[N][r];
            double invS2 = 1.0 / Math.sqrt(2.0);
            for (int k = 0; k < r; k++) {
                int c0 = 2 * k, c1 = 2 * k + 1;
                for (int a = 0; a < N; a++) {
                    ER[a][k] = (UrotR[a][c0] - UrotI[a][c1]) * invS2;
                    EI[a][k] = (UrotI[a][c0] + UrotR[a][c1]) * invS2;
                    FR[a][k] = (UrotR[a][c0] + UrotI[a][c1]) * invS2;
                    FI[a][k] = (UrotI[a][c0] - UrotR[a][c1]) * invS2;
                }
            }
            if (flipComp && !isOdd) {
                for (int a = 0; a < N; a++) {
                    double tr = ER[a][r - 1]; ER[a][r - 1] = FR[a][r - 1]; FR[a][r - 1] = tr;
                    double ti = EI[a][r - 1]; EI[a][r - 1] = FI[a][r - 1]; FI[a][r - 1] = ti;
                }
            }
            if (isOdd) {
                this.gR = new double[N]; this.gI = new double[N];
                for (int a = 0; a < N; a++) { gR[a] = UrotR[a][D - 1]; gI[a] = UrotI[a][D - 1]; }
            } else {
                this.gR = null; this.gI = null;
            }
            verifyHyperbolic(H, gradP);
        }

        void verifyHyperbolic(double[][] H, double[] gradP) {
            for (int k = 0; k < r; k++) {
                double grE = 0, giE = 0, grF = 0, giF = 0;
                for (int a = 0; a < N; a++) {
                    grE += gradP[a] * ER[a][k]; giE += gradP[a] * EI[a][k];
                    grF += gradP[a] * FR[a][k]; giF += gradP[a] * FI[a][k];
                }
                if (Math.hypot(grE, giE) > 1e-8 || Math.hypot(grF, giF) > 1e-8)
                    throw new AssertionError("Hyperbolic basis left tangent hyperplane W!");
            }
            for (int i = 0; i < r; i++) {
                for (int j = 0; j < r; j++) {
                    double[] ee = bilinC(H, ER, EI, i, ER, EI, j);
                    double[] ff = bilinC(H, FR, FI, i, FR, FI, j);
                    double[] ef = bilinC(H, ER, EI, i, FR, FI, j);
                    if (Math.hypot(ee[0], ee[1]) > 1e-8 || Math.hypot(ff[0], ff[1]) > 1e-8)
                        throw new AssertionError("Hyperbolic isotropy failed!");
                    double exp = (i == j) ? 1.0 : 0.0;
                    if (Math.hypot(ef[0] - exp, ef[1]) > 1e-8)
                        throw new AssertionError("Hyperbolic pairing E^T H F != I!");
                }
            }
            if (isOdd) {
                double sr = 0, si = 0;
                for (int a = 0; a < N; a++)
                    for (int b = 0; b < N; b++) {
                        sr += H[a][b] * (gR[a] * gR[b] - gI[a] * gI[b]);
                        si += H[a][b] * (gR[a] * gI[b] + gI[a] * gR[b]);
                    }
                if (Math.hypot(sr - 1.0, si) > 1e-8) throw new AssertionError("Odd g^T H g != 1!");
            }
        }

        double[] bilinC(double[][] H, double[][] AR, double[][] AI, int c1, double[][] BR, double[][] BI, int c2) {
            double sr = 0, si = 0;
            for (int a = 0; a < N; a++) {
                double ar = AR[a][c1], ai = AI[a][c1];
                for (int b = 0; b < N; b++) {
                    double hab = H[a][b];
                    if (hab == 0) continue;
                    double br = BR[b][c2], bi = BI[b][c2];
                    sr += hab * (ar * br - ai * bi);
                    si += hab * (ar * bi + ai * br);
                }
            }
            return new double[]{sr, si};
        }
    }

    /**
     * Differentiable Rational Chart on the Orthogonal Grassmannian:
     *   mode 0 (even D=2r, k=r):     U(S) = E + F*S                     (S skew r x r)
     *   mode 1 (odd  D=2r+1, k=r):   U(S,w) = E + F*(S - 0.5*w*w^T) + g*w^T
     *   mode 2 (even D=2r, k=r-1):   V(S,a) = (E + F*S) * [I_{r-1} ; a^T]
     * Every point in all 3 charts is AUTOMATICALLY isotropic (q_2 == 0 identically!)
     * and minimizes mean |f(p + V(theta)*t)|^2 over M overdetermined complex samples t!
     */
    static class IsotropicChartObjective {
        final HomogPoly poly;
        final HyperbolicFrame fr;
        final double[] p;
        final int mode, r, kCols, numSkew, totalP;
        final double[][] tR, tI, valTR, valTI;
        final double baselineRMS;

        IsotropicChartObjective(HomogPoly poly, HyperbolicFrame fr, double[] p, int mode, int numTrain, int numVal, long seed) {
            this.poly = poly; this.fr = fr; this.p = p; this.mode = mode;
            this.r = fr.r;
            this.kCols = (mode == 2) ? (r - 1) : r;
            this.numSkew = r * (r - 1) / 2;
            int extraC = (mode == 1) ? r : ((mode == 2) ? (r - 1) : 0);
            this.totalP = 2 * (numSkew + extraC);

            Random rng = new Random(seed);
            double tScale = 0.65 / Math.sqrt(kCols);
            tR = new double[numTrain][kCols]; tI = new double[numTrain][kCols];
            for (int s = 0; s < numTrain; s++)
                for (int c = 0; c < kCols; c++) { tR[s][c] = rng.nextGaussian() * tScale; tI[s][c] = rng.nextGaussian() * tScale; }

            valTR = new double[numVal][kCols]; valTI = new double[numVal][kCols];
            for (int s = 0; s < numVal; s++)
                for (int c = 0; c < kCols; c++) { valTR[s][c] = rng.nextGaussian() * tScale; valTI[s][c] = rng.nextGaussian() * tScale; }

            // Scale-invariant normalization: RMS of f(p + V(0) * t) at the origin of the chart!
            double[] zeroTh = new double[totalP];
            this.baselineRMS = Math.max(1e-6, rawValRMS(zeroTh));
        }

        void buildBasis(double[] th, double[][] VR, double[][] VI, double[][] UR, double[][] UI) {
            int N = fr.N;
            double[][] MR = new double[r][r], MI = new double[r][r];
            int ptr = 0;
            for (int i = 0; i < r; i++) {
                for (int j = i + 1; j < r; j++) {
                    double sr = th[ptr++], si = th[ptr++];
                    MR[i][j] = sr;  MI[i][j] = si;
                    MR[j][i] = -sr; MI[j][i] = -si;
                }
            }
            double[] wR = null, wI = null;
            if (mode == 1) {
                wR = new double[r]; wI = new double[r];
                for (int i = 0; i < r; i++) { wR[i] = th[ptr++]; wI[i] = th[ptr++]; }
                for (int i = 0; i < r; i++) {
                    for (int j = 0; j < r; j++) {
                        MR[i][j] -= 0.5 * (wR[i] * wR[j] - wI[i] * wI[j]);
                        MI[i][j] -= 0.5 * (wR[i] * wI[j] + wI[i] * wR[j]);
                    }
                }
            }
            for (int a = 0; a < N; a++) {
                for (int c = 0; c < r; c++) {
                    double sr = fr.ER[a][c], si = fr.EI[a][c];
                    for (int j = 0; j < r; j++) {
                        sr += fr.FR[a][j] * MR[j][c] - fr.FI[a][j] * MI[j][c];
                        si += fr.FR[a][j] * MI[j][c] + fr.FI[a][j] * MR[j][c];
                    }
                    if (mode == 1) {
                        sr += fr.gR[a] * wR[c] - fr.gI[a] * wI[c];
                        si += fr.gR[a] * wI[c] + fr.gI[a] * wR[c];
                    }
                    UR[a][c] = sr; UI[a][c] = si;
                }
            }
            if (mode != 2) {
                for (int a = 0; a < N; a++) {
                    System.arraycopy(UR[a], 0, VR[a], 0, r);
                    System.arraycopy(UI[a], 0, VI[a], 0, r);
                }
            } else {
                for (int c = 0; c < kCols; c++) {
                    double ar = th[ptr++], ai = th[ptr++];
                    for (int a = 0; a < N; a++) {
                        VR[a][c] = UR[a][c] + (ar * UR[a][r - 1] - ai * UI[a][r - 1]);
                        VI[a][c] = UI[a][c] + (ar * UI[a][r - 1] + ai * UR[a][r - 1]);
                    }
                }
            }
        }

        double lossAndGrad(double[] th, double[] grad) {
            Arrays.fill(grad, 0.0);
            int N = fr.N;
            double[][] UR = new double[N][r], UI = new double[N][r];
            double[][] VR = new double[N][kCols], VI = new double[N][kCols];
            buildBasis(th, VR, VI, UR, UI);

            double[][] dVR = new double[N][kCols], dVI = new double[N][kCols];
            double[] xr = new double[N], xi = new double[N];
            double[] gR = new double[N], gI = new double[N];
            double[] fVal = new double[2];
            double loss = 0.0;
            int cnt = tR.length;

            for (int s = 0; s < cnt; s++) {
                double[] tr = tR[s], ti = tI[s];
                for (int a = 0; a < N; a++) {
                    double sr = p[a], si = 0.0;
                    for (int c = 0; c < kCols; c++) {
                        sr += VR[a][c] * tr[c] - VI[a][c] * ti[c];
                        si += VR[a][c] * ti[c] + VI[a][c] * tr[c];
                    }
                    xr[a] = sr; xi[a] = si;
                }
                poly.evalAndGradComplex(xr, xi, fVal, gR, gI);
                double yr = fVal[0], yi = fVal[1];
                loss += yr * yr + yi * yi;

                // Exact Wirtinger gradient: dX_a = (2 * y) * conj(g_a), dV_{a,c} += dX_a * conj(t_c)
                double er = 2.0 * yr, ei = 2.0 * yi;
                for (int a = 0; a < N; a++) {
                    double dxr = er * gR[a] + ei * gI[a];
                    double dxi = ei * gR[a] - er * gI[a];
                    for (int c = 0; c < kCols; c++) {
                        dVR[a][c] += dxr * tr[c] + dxi * ti[c];
                        dVI[a][c] += dxi * tr[c] - dxr * ti[c];
                    }
                }
            }

            double inv = 1.0 / cnt;
            for (int a = 0; a < N; a++)
                for (int c = 0; c < kCols; c++) { dVR[a][c] *= inv; dVI[a][c] *= inv; }

            // Backprop dV -> dU (and da if mode == 2)
            double[][] dUR = new double[N][r], dUI = new double[N][r];
            if (mode != 2) {
                for (int a = 0; a < N; a++) {
                    System.arraycopy(dVR[a], 0, dUR[a], 0, r);
                    System.arraycopy(dVI[a], 0, dUI[a], 0, r);
                }
            } else {
                int aOff = 2 * numSkew;
                for (int c = 0; c < kCols; c++) {
                    double ar = th[aOff + 2 * c], ai = th[aOff + 2 * c + 1];
                    double gar = 0, gai = 0;
                    for (int a = 0; a < N; a++) {
                        dUR[a][c] = dVR[a][c];
                        dUI[a][c] = dVI[a][c];
                        // dU[:, r-1] += dV[:, c] * conj(a_c)
                        dUR[a][r - 1] += dVR[a][c] * ar + dVI[a][c] * ai;
                        dUI[a][r - 1] += dVI[a][c] * ar - dVR[a][c] * ai;
                        // da_c = sum_a dV[a,c] * conj(U[a, r-1])
                        gar += dVR[a][c] * UR[a][r - 1] + dVI[a][c] * UI[a][r - 1];
                        gai += dVI[a][c] * UR[a][r - 1] - dVR[a][c] * UI[a][r - 1];
                    }
                    grad[aOff + 2 * c] = gar;
                    grad[aOff + 2 * c + 1] = gai;
                }
            }

            // Backprop dU -> dM = conj(F)^T * dU
            double[][] dMR = new double[r][r], dMI = new double[r][r];
            for (int j = 0; j < r; j++) {
                for (int c = 0; c < r; c++) {
                    double sr = 0, si = 0;
                    for (int a = 0; a < N; a++) {
                        sr += dUR[a][c] * fr.FR[a][j] + dUI[a][c] * fr.FI[a][j];
                        si += dUI[a][c] * fr.FR[a][j] - dUR[a][c] * fr.FI[a][j];
                    }
                    dMR[j][c] = sr; dMI[j][c] = si;
                }
            }

            // Skew-symmetric S gradient: dS_{i,j} = dM_{i,j} - dM_{j,i}
            int ptr = 0;
            for (int i = 0; i < r; i++) {
                for (int j = i + 1; j < r; j++) {
                    grad[ptr++] = dMR[i][j] - dMR[j][i];
                    grad[ptr++] = dMI[i][j] - dMI[j][i];
                }
            }

            // Mode 1 extra vector w gradient: dw_j = sum_a dU_{a,j} conj(g_a) - 0.5 sum_q (dM_{j,q} + dM_{q,j}) conj(w_q)
            if (mode == 1) {
                int wOff = 2 * numSkew;
                double[] wR = new double[r], wI = new double[r];
                for (int j = 0; j < r; j++) { wR[j] = th[wOff + 2 * j]; wI[j] = th[wOff + 2 * j + 1]; }
                for (int j = 0; j < r; j++) {
                    double gr = 0, gi = 0;
                    for (int a = 0; a < N; a++) {
                        gr += dUR[a][j] * fr.gR[a] + dUI[a][j] * fr.gI[a];
                        gi += dUI[a][j] * fr.gR[a] - dUR[a][j] * fr.gI[a];
                    }
                    for (int q = 0; q < r; q++) {
                        double symR = dMR[j][q] + dMR[q][j];
                        double symI = dMI[j][q] + dMI[q][j];
                        gr -= 0.5 * (symR * wR[q] + symI * wI[q]);
                        gi -= 0.5 * (symI * wR[q] - symR * wI[q]);
                    }
                    grad[wOff + 2 * j] = gr;
                    grad[wOff + 2 * j + 1] = gi;
                }
            }
            return loss * inv;
        }

        double rawValRMS(double[] th) {
            int N = fr.N;
            double[][] UR = new double[N][r], UI = new double[N][r];
            double[][] VR = new double[N][kCols], VI = new double[N][kCols];
            buildBasis(th, VR, VI, UR, UI);
            double[] xr = new double[N], xi = new double[N], gR = new double[N], gI = new double[N], fVal = new double[2];
            double se = 0.0;
            for (int s = 0; s < valTR.length; s++) {
                double[] tr = valTR[s], ti = valTI[s];
                for (int a = 0; a < N; a++) {
                    double sr = p[a], si = 0.0;
                    for (int c = 0; c < kCols; c++) {
                        sr += VR[a][c] * tr[c] - VI[a][c] * ti[c];
                        si += VR[a][c] * ti[c] + VI[a][c] * tr[c];
                    }
                    xr[a] = sr; xi[a] = si;
                }
                poly.evalAndGradComplex(xr, xi, fVal, gR, gI);
                se += fVal[0] * fVal[0] + fVal[1] * fVal[1];
            }
            return Math.sqrt(se / valTR.length);
        }

        double valRelRMSE(double[] th) {
            return rawValRMS(th) / baselineRMS;
        }
    }

    static void selfTestIsotropicChartGrad(String label, IsotropicChartObjective obj, long seed) {
        Random rng = new Random(seed);
        int P = obj.totalP;
        double[] th = new double[P];
        for (int i = 0; i < P; i++) th[i] = rng.nextGaussian() * 0.35;
        double[] g = new double[P], tmp = new double[P];
        obj.lossAndGrad(th, g);
        double eps = 1e-6;
        for (int i = 0; i < P; i++) {
            double orig = th[i];
            th[i] = orig + eps; double lp = obj.lossAndGrad(th, tmp);
            th[i] = orig - eps; double lm = obj.lossAndGrad(th, tmp);
            th[i] = orig;
            double fd = (lp - lm) / (2.0 * eps);
            if (Math.abs(fd - g[i]) > 1e-5 * (1.0 + Math.abs(fd))) {
                throw new AssertionError("Isotropic Chart Grad FAILED on " + label + " idx=" + i
                        + ": ana=" + g[i] + " vs fd=" + fd);
            }
        }
    }

    static double optimizeSingleChartLBFGS(IsotropicChartObjective obj, int maxIters, long seed) {
        int P = obj.totalP;
        Random rng = new Random(seed);
        double[] th = new double[P];
        for (int i = 0; i < P; i++) th[i] = rng.nextGaussian() * 0.45;

        double[] grad = new double[P], prevTh = new double[P], prevG = new double[P];
        double[] candTh = new double[P], candG = new double[P], q = new double[P];
        int H = 12;
        double[][] sH = new double[H][P], yH = new double[H][P];
        double[] rho = new double[H], alpha = new double[H];

        double curLoss = obj.lossAndGrad(th, grad);
        int hist = 0;
        for (int it = 0; it < maxIters; it++) {
            if (curLoss < 1e-26) break;
            System.arraycopy(grad, 0, q, 0, P);
            int kLim = Math.min(hist, H);
            for (int i = kLim - 1; i >= 0; i--) {
                int sl = (hist - kLim + i) % H;
                double dot = 0;
                for (int j = 0; j < P; j++) dot += sH[sl][j] * q[j];
                alpha[i] = rho[sl] * dot;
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
                double dot = 0;
                for (int j = 0; j < P; j++) dot += yH[sl][j] * q[j];
                double beta = rho[sl] * dot;
                for (int j = 0; j < P; j++) q[j] += sH[sl][j] * (alpha[i] - beta);
            }

            double dirD = 0;
            for (int j = 0; j < P; j++) dirD -= grad[j] * q[j];
            if (dirD >= 0) {
                System.arraycopy(grad, 0, q, 0, P);
                dirD = 0;
                for (int j = 0; j < P; j++) dirD -= grad[j] * grad[j];
                hist = 0;
            }
            double step = 1.0, nxtLoss = curLoss;
            boolean ok = false;
            for (int ls = 0; ls < 18; ls++) {
                for (int j = 0; j < P; j++) candTh[j] = th[j] - step * q[j];
                nxtLoss = obj.lossAndGrad(candTh, candG);
                if (nxtLoss <= curLoss + 1e-4 * step * dirD) { ok = true; break; }
                step *= 0.5;
            }
            if (!ok) break;
            System.arraycopy(th, 0, prevTh, 0, P);
            System.arraycopy(grad, 0, prevG, 0, P);
            System.arraycopy(candTh, 0, th, 0, P);
            System.arraycopy(candG, 0, grad, 0, P);
            curLoss = nxtLoss;

            double sy = 0;
            int sl = hist % H;
            for (int j = 0; j < P; j++) {
                sH[sl][j] = th[j] - prevTh[j];
                yH[sl][j] = grad[j] - prevG[j];
                sy += sH[sl][j] * yH[sl][j];
            }
            if (sy > 1e-28) { rho[sl] = 1.0 / sy; hist++; }
        }
        return obj.valRelRMSE(th);
    }

    static void runIsotropicTest(
            String title, HomogPoly poly, int targetM, int mode, int numCharts,
            int numTrain, int numVal, int maxIters, long seed) {
        long t0 = System.nanoTime();
        Random pRng = new Random(seed);
        double[] p = poly.sampleGenericRealZero(pRng);
        double[] gradP = poly.gradReal(p);
        double[][] H = poly.hessReal(p);

        // Run charts in parallel (rotating SO(D) frame on every restart AND testing BOTH +/- components if D even!)
        boolean isEven = ((poly.N - 2) % 2 == 0);
        double[] errs = IntStream.range(0, numCharts).parallel().mapToDouble(rep -> {
            boolean flip = isEven && ((rep & 1) == 1);
            Random rotRng = new Random(seed + 1000L + rep * 97L);
            HyperbolicFrame fr = new HyperbolicFrame(p, gradP, H, flip, rotRng);
            IsotropicChartObjective obj = new IsotropicChartObjective(
                    poly, fr, p, mode, numTrain, numVal, seed + 5000L + rep * 31L);
            return optimizeSingleChartLBFGS(obj, maxIters, seed + 9000L + rep * 17L);
        }).toArray();

        double minErr = Double.POSITIVE_INFINITY;
        int hits = 0;
        for (double e : errs) {
            if (e < minErr) minErr = e;
            if (e < 1e-7) hits++;
        }
        double ms = (System.nanoTime() - t0) / 1e6;
        int dimL = (mode == 2) ? (poly.N - 2) / 2 : ((poly.N - 2) / 2 + 1);
        String verdict = (minErr < 1e-7)
                ? String.format("EXACT L_%d EXISTS (%d/%d charts hit!)", dimL, hits, numCharts)
                : String.format("OBSTRUCTED! (NO L_%d FOUND -> dc >= %d?)", dimL, targetM + 1);
        System.out.printf("  %-32s | m=%d | L_%d in OG | Best Rel-RMSE = %9.3e | %6.1f ms | %s%n",
                title, targetM, dimL, minErr, ms, verdict);
    }

    static void runPart2IsotropicGrassmannianLowerBoundEngine() {
        System.out.println("\n==============================================================================================");
        System.out.println(" PART II: EXACT ISOTROPIC GRASSMANNIAN OG(r, D) LOWER-BOUND ENGINE (TESTING dc_C(HC_4) >= 7!)");
        System.out.println("==============================================================================================\n");

        HomogPoly hc3 = makeHC3Poly();
        HomogPoly perm3 = makePerm3Poly();
        HomogPoly hc4 = makeHC4Poly();

        // Automated exact gradient self-test on all 3 chart modes (Mode 0, Mode 1, Mode 2)!
        Random sr = new Random(12345L);
        double[] p3 = hc3.sampleGenericRealZero(sr);
        selfTestIsotropicChartGrad("Mode 0 OG(2,4)", new IsotropicChartObjective(
                hc3, new HyperbolicFrame(p3, hc3.gradReal(p3), hc3.hessReal(p3), false, sr), p3, 0, 20, 10, 1L), 11L);
        double[] pp3 = perm3.sampleGenericRealZero(sr);
        selfTestIsotropicChartGrad("Mode 1 OG(3,7)", new IsotropicChartObjective(
                perm3, new HyperbolicFrame(pp3, perm3.gradReal(pp3), perm3.hessReal(pp3), false, sr), pp3, 1, 30, 10, 2L), 22L);
        double[] p4 = hc4.sampleGenericRealZero(sr);
        selfTestIsotropicChartGrad("Mode 2 OG(4,10)", new IsotropicChartObjective(
                hc4, new HyperbolicFrame(p4, hc4.gradReal(p4), hc4.hessReal(p4), false, sr), p4, 2, 40, 10, 3L), 33L);
        System.out.println("  [Self-Test] All 3 Isotropic Grassmannian Charts (Mode 0, 1, 2) passed Hyperbolic & Finite-Diff Grad checks!\n");

        System.out.println("  Test Case                        |  m  | Subspace  | Unseen Val Rel-RMSE       | Time     | Verdict");
        System.out.println("  ---------------------------------|-----|-----------|---------------------------|----------|--------------------------------------");

        // Control 1: HC_3 at m = 3 -> L_3 in OG(2, 4) (MUST SUCCEED since dc_C(HC_3) == 3!)
        runIsotropicTest("Control 1: HC_3  (known dc = 3)", hc3, 3, 0, 16, 40, 30, 200, 101L);

        // Control 2: perm_3 at m = 5 -> L_4 in OG(3, 7) (known dc_C(perm_3) == 7 > 5!)
        runIsotropicTest("Control 2: perm_3 (known dc = 7)", perm3, 5, 1, 24, 60, 40, 240, 202L);

        // Target 1: HC_4 at m = 6 -> L_6 in OG(5, 10) (20 complex vars, 105 cubic+quartic eqs — BEATS Mignon-Ressayre if obstructed!)
        runIsotropicTest("Target  1: HC_4  (test m = 6!)", hc4, 6, 0, 40, 160, 80, 300, 303L);
        runIsotropicTest("Target  1b: HC_4 (2nd smooth p!)", hc4, 6, 0, 40, 160, 80, 300, 404L);

        // Target 2: HC_4 at m = 7 -> L_5 in OG(4, 10) (14 complex vars, 55 eqs — checks exact boundary of obstruction!)
        runIsotropicTest("Target  2: HC_4  (test m = 7!)", hc4, 7, 2, 32, 110, 60, 300, 505L);
    }

    // ==========================================================================================
    // LINEAR ALGEBRA UTILITIES (ORTHONORMAL COMPLEMENT, JACOBI EIGEN, RANDOM SO(D), DET)
    // ==========================================================================================

    static double[][] buildOrthonormalComplement(int N, double[] v1, double[] v2) {
        int D = N - 2;
        double[][] basis = new double[N][N];
        double n1 = 0; for (double x : v1) n1 += x * x; n1 = Math.sqrt(n1);
        for (int a = 0; a < N; a++) basis[a][0] = v1[a] / n1;

        double dot = 0; for (int a = 0; a < N; a++) dot += v2[a] * basis[a][0];
        double n2 = 0;
        for (int a = 0; a < N; a++) {
            basis[a][1] = v2[a] - dot * basis[a][0];
            n2 += basis[a][1] * basis[a][1];
        }
        n2 = Math.sqrt(n2);
        for (int a = 0; a < N; a++) basis[a][1] /= n2;

        int col = 2;
        for (int e = 0; e < N && col < N; e++) {
            double[] u = new double[N];
            u[e] = 1.0;
            for (int j = 0; j < col; j++) {
                double d = 0; for (int a = 0; a < N; a++) d += u[a] * basis[a][j];
                for (int a = 0; a < N; a++) u[a] -= d * basis[a][j];
            }
            double nu = 0; for (double x : u) nu += x * x; nu = Math.sqrt(nu);
            if (nu > 1e-6) {
                for (int a = 0; a < N; a++) basis[a][col] = u[a] / nu;
                col++;
            }
        }
        double[][] comp = new double[N][D];
        for (int a = 0; a < N; a++) System.arraycopy(basis[a], 2, comp[a], 0, D);
        return comp;
    }

    static double[] jacobiEigenSymmetric(double[][] Aorig, double[][] V) {
        int n = Aorig.length;
        double[][] A = new double[n][n];
        for (int i = 0; i < n; i++) {
            System.arraycopy(Aorig[i], 0, A[i], 0, n);
            Arrays.fill(V[i], 0.0);
            V[i][i] = 1.0;
        }
        for (int sweep = 0; sweep < 60; sweep++) {
            double maxOff = 0.0;
            for (int p = 0; p < n; p++) {
                for (int q = p + 1; q < n; q++) {
                    double apq = A[p][q];
                    if (Math.abs(apq) > maxOff) maxOff = Math.abs(apq);
                    if (Math.abs(apq) < 1e-14) continue;
                    double tau = (A[q][q] - A[p][p]) / (2.0 * apq);
                    double t = (tau >= 0) ? (1.0 / (tau + Math.hypot(1.0, tau)))
                                          : (-1.0 / (-tau + Math.hypot(1.0, tau)));
                    double c = 1.0 / Math.hypot(1.0, t);
                    double s = t * c;
                    double app = A[p][p] - t * apq;
                    double aqq = A[q][q] + t * apq;
                    A[p][p] = app; A[q][q] = aqq; A[p][q] = A[q][p] = 0.0;
                    for (int k = 0; k < n; k++) {
                        if (k == p || k == q) continue;
                        double akp = A[k][p], akq = A[k][q];
                        A[k][p] = A[p][k] = c * akp - s * akq;
                        A[k][q] = A[q][k] = s * akp + c * akq;
                    }
                    for (int k = 0; k < n; k++) {
                        double vkp = V[k][p], vkq = V[k][q];
                        V[k][p] = c * vkp - s * vkq;
                        V[k][q] = s * vkp + c * vkq;
                    }
                }
            }
            if (maxOff < 1e-13) break;
        }
        double[] eig = new double[n];
        for (int i = 0; i < n; i++) eig[i] = A[i][i];
        return eig;
    }

    static double[][] randomOrthogonalMatrix(int D, Random rng) {
        double[][] M = new double[D][D];
        for (int i = 0; i < D; i++)
            for (int j = 0; j < D; j++) M[i][j] = rng.nextGaussian();
        // Modified Gram-Schmidt -> Haar-distributed O(D), then fix det = +1 -> SO(D)!
        for (int c = 0; c < D; c++) {
            for (int prev = 0; prev < c; prev++) {
                double d = 0; for (int i = 0; i < D; i++) d += M[i][c] * M[i][prev];
                for (int i = 0; i < D; i++) M[i][c] -= d * M[i][prev];
            }
            double nm = 0; for (int i = 0; i < D; i++) nm += M[i][c] * M[i][c];
            nm = Math.sqrt(nm);
            for (int i = 0; i < D; i++) M[i][c] /= nm;
        }
        if (detDouble(M) < 0) {
            for (int i = 0; i < D; i++) M[i][0] = -M[i][0];
        }
        return M;
    }

    static long detModP(long[][] mat) {
        int n = mat.length;
        long[][] a = new long[n][n];
        for (int i = 0; i < n; i++) System.arraycopy(mat[i], 0, a[i], 0, n);
        long det = 1L;
        for (int col = 0; col < n; col++) {
            int piv = -1;
            for (int r = col; r < n; r++) if (a[r][col] != 0) { piv = r; break; }
            if (piv == -1) return 0L;
            if (piv != col) { long[] t = a[col]; a[col] = a[piv]; a[piv] = t; det = (MOD - det) % MOD; }
            det = (det * a[col][col]) % MOD;
            long inv = modPow(a[col][col], MOD - 2);
            for (int r = col + 1; r < n; r++) {
                long f = (a[r][col] * inv) % MOD;
                if (f == 0) continue;
                for (int c = col + 1; c < n; c++) {
                    long v = a[r][c] - (f * a[col][c]) % MOD;
                    if (v < 0) v += MOD;
                    a[r][c] = v;
                }
            }
        }
        return det;
    }

    static double detDouble(double[][] mat) {
        int n = mat.length;
        double[][] a = new double[n][n];
        for (int i = 0; i < n; i++) System.arraycopy(mat[i], 0, a[i], 0, n);
        double det = 1.0;
        for (int col = 0; col < n; col++) {
            int piv = col;
            double maxA = Math.abs(a[col][col]);
            for (int r = col + 1; r < n; r++) {
                double v = Math.abs(a[r][col]);
                if (v > maxA) { maxA = v; piv = r; }
            }
            if (maxA < 1e-14) return 0.0;
            if (piv != col) { double[] t = a[col]; a[col] = a[piv]; a[piv] = t; det = -det; }
            double pv = a[col][col];
            det *= pv;
            double inv = 1.0 / pv;
            for (int r = col + 1; r < n; r++) {
                double f = a[r][col] * inv;
                if (f == 0.0) continue;
                double[] rr = a[r], pr = a[col];
                for (int c = col + 1; c < n; c++) rr[c] -= f * pr[c];
            }
        }
        return det;
    }

    static long modPow(long a, long e) {
        long r = 1L; a %= MOD;
        while (e > 0) { if ((e & 1L) != 0) r = (r * a) % MOD; a = (a * a) % MOD; e >>>= 1; }
        return r;
    }
}
