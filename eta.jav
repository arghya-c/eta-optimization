public class FindEta {

    static final int MAX_I = 100;
    static final int ALPHA_STEPS = 100000;
    static final double EPS = 1e-10;

    static double[] x = new double[MAX_I + 1];
    static double[] D = new double[MAX_I + 1];

    static void computeD() {

        x[0] = 0.0;

        for (int i = 1; i <= MAX_I; i++) {
            double t = 1.0 - x[i - 1];
            x[i] = 1.0 - ((2.0 / 3.0) * t * t * t
                    + t * t * x[i - 1]);
        }

        for (int i = 1; i <= MAX_I; i++) {
            D[i] = 3.0 * (x[i] - x[i - 1]);
        }
    }

    static boolean simulate(double eta,
                            double alpha1,
                            boolean print) {

        double[] alpha = new double[MAX_I + 1];
        double[] beta = new double[MAX_I + 1];

        alpha[1] = alpha1;
        beta[1] = 1.0 - 3.0 * alpha1;

        if (beta[1] < -EPS || beta[1] > 1.0 + EPS)
            return false;

        if (alpha[1] + beta[1] + EPS < eta)
            return false;

        if (print) {
            System.out.println();
            System.out.printf("%4s %18s %18s %18s%n",
                    "i", "x_i", "alpha_i", "beta_i");
            System.out.println(
                    "--------------------------------------------------------------------------");

            System.out.printf(
                    "%4d %18.15f %18.15f %18.15f%n",
                    1, x[1], alpha[1], beta[1]);
        }

        for (int i = 2; i <= MAX_I; i++) {

            // Largest alpha keeping beta >= 0
            alpha[i] = Math.min(
                    1.0,
                    alpha[i - 1] + D[i] / 3.0);

            beta[i] = D[i]
                    - 3.0 * (alpha[i] - alpha[i - 1]);

            // Numerical correction
            if (beta[i] < 0.0) {
                alpha[i] += beta[i] / 3.0;
                beta[i] = 0.0;
            }

            // Increase alpha + beta if necessary
            double deficit =
                    eta - (alpha[i] + beta[i]);

            if (deficit > EPS) {

                double delta = deficit / 2.0;

                alpha[i] -= delta;
                beta[i] += 3.0 * delta;
            }

            if (alpha[i] < -EPS ||
                    alpha[i] > 1.0 + EPS)
                return false;

            if (beta[i] < -EPS ||
                    beta[i] > 1.0 + EPS)
                return false;

            if (alpha[i] + beta[i] + EPS < eta)
                return false;

            if (print) {
                System.out.printf(
                        "%4d %18.15f %18.15f %18.15f%n",
                        i, x[i], alpha[i], beta[i]);
            }
        }

        return true;
    }

    static boolean feasible(double eta) {

        for (int s = 0; s <= ALPHA_STEPS; s++) {

            double alpha1 =
                    (s / (double) ALPHA_STEPS) / 3.0;

            if (simulate(eta, alpha1, false))
                return true;
        }

        return false;
    }

    public static void main(String[] args) {

        computeD();

        double lo = 0.0;
        double hi = 1.0;

        for (int it = 0; it < 60; it++) {

            double mid = (lo + hi) / 2.0;

            if (feasible(mid))
                lo = mid;
            else
                hi = mid;
        }

        System.out.printf("Maximum eta = %.15f%n", lo);

            for (int s = 0; s <= ALPHA_STEPS; s++) {

                double alpha1 = (s / (double) ALPHA_STEPS) / 3.0;

                if (simulate(lo, alpha1, false)) {

                simulate(lo, alpha1, true);

                break;
            }
        }
    }
}