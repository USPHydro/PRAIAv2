#ifndef MASSLESS_GAS_
#define MASSLESS_GAS_

// Massless quarks and gluons with mu_B, mu_Q and mu_5 (eos = 4), for tests against exact solutions:
//
//   p = g pi^2 T^4/90 + sum_f (mu_f^2 T^2/2 + mu_f^4/(4 pi^2))
//     + (3/2) T^2 mu_5^2 + (3/(2 pi^2)) mu_5^2 sum_f mu_f^2 + (3/(4 pi^2)) mu_5^4,    mu_f = mu_B/3 + q_f mu_Q
//
// for u, d and s (arXiv:1412.0311, Eq. 10). p = e/3, so the densities change T, s and mu, but not p(e).
// Any unit with hbar = c = 1.

#include <cmath>

class MasslessGas {
public:
    static const int N = 4;                       // T, mu_B, mu_Q, mu_5
    enum { iT = 0, iB = 1, iQ = 2, i5 = 3 };
    double g;

    explicit MasslessGas(double g_) : g(g_) {}

    // Pressure, its gradient (s, n_B, n_Q, n_5) and its second derivatives at x = (T, mu_B, mu_Q, mu_5)
    void pressure(const double (&x)[N], double &p, double (&d)[N], double (&H)[N][N]) const {
        static const double PI2 = 9.86960440108935861883, W[3][2] = {{1./3., 2./3.}, {1./3., -1./3.}, {1./3., -1./3.}};
        const double T = x[iT], T2 = T*T, A = x[i5], A2 = A*A, c = g*PI2/90.;
        double m2 = 0.;

        p = c*T2*T2;
        for(int a = 0; a < N; a++){ d[a] = 0.; for(int b = 0; b < N; b++) H[a][b] = 0.; }
        d[iT] = 4.*c*T2*T;
        H[iT][iT] = 12.*c*T2;

        for(int f = 0; f < 3; f++){
            const double m = W[f][0]*x[iB] + W[f][1]*x[iQ];
            m2 += m*m;
            p += m*m*T2/2. + m*m*m*m/(4.*PI2);
            d[iT] += m*m*T;
            H[iT][iT] += m*m;
            const double d1 = m*T2 + m*m*m/PI2 + 3.*A2*m/PI2,
                         d2 = T2 + 3.*m*m/PI2 + 3.*A2/PI2;
            for(int a = 0; a < 2; a++){
                d[iB + a] += d1*W[f][a];
                H[iT][iB + a] += 2.*m*T*W[f][a];
                H[iB + a][i5] += 6.*A*m*W[f][a]/PI2;
                for(int b = 0; b < 2; b++) H[iB + a][iB + b] += d2*W[f][a]*W[f][b];
            }
        }
        p += 1.5*T2*A2 + 1.5*A2*m2/PI2 + 0.75*A2*A2/PI2;
        d[iT] += 3.*T*A2;
        d[i5] = 3.*T2*A + 3.*A*m2/PI2 + 3.*A2*A/PI2;
        H[iT][iT] += 3.*A2;
        H[iT][i5] = 6.*T*A;
        H[i5][i5] = 3.*T2 + 3.*m2/PI2 + 9.*A2/PI2;

        H[iB][iT] = H[iT][iB]; H[iQ][iT] = H[iT][iQ]; H[i5][iT] = H[iT][i5];
        H[i5][iB] = H[iB][i5]; H[i5][iQ] = H[iQ][i5];
    }

    // (T, mu) from e and n = (n_B, n_Q, n_5). p/T is convex in (1/T, mu/T), so Newton's method with a line
    // search, on F = p/T + e/T - sum mu n/T, converges from mu = 0. J_inv is d(T, mu)/d(e, n).
    bool invert(double e, const double (&n)[N-1], double (&x)[N], double (&J_inv)[N][N]) const {
        static const double PI2 = 9.86960440108935861883;
        const double scale = std::pow(e, 0.75);
        double p, d[N], H[N][N];
        x[iT] = std::pow(30.*e/(PI2*g), 0.25);
        for(int a = 1; a < N; a++) x[a] = 0.;
        pressure(x, p, d, H);
        double F = value(e, n, x, p);
        bool done = false;

        for(int it = 0; it < 100 && !done; it++){
            const double T = x[iT];
            double de[N], r[N], M[N][N], step[N];
            for(int b = 0; b < N; b++){ de[b] = T*H[iT][b]; for(int a = 1; a < N; a++) de[b] += x[a]*H[a][b]; }

            r[0] = 3.*p - e;                                  // minus the gradient of F in (ln beta, mu/T)
            double error = std::fabs(r[0])/e;
            for(int a = 1; a < N; a++){
                r[a] = -T*(d[a] - n[a-1]);
                error = std::fmax(error, std::fabs(d[a] - n[a-1])/scale);
            }
            done = error < 1e-13;

            M[0][0] = de[iT]*T;
            for(int a = 1; a < N; a++) M[0][0] += x[a]*de[a];
            for(int a = 1; a < N; a++){
                M[0][a] = M[a][0] = -T*de[a];
                for(int b = 1; b < N; b++) M[a][b] = T*T*H[a][b];
            }
            if(!solve(M, r, step)) return false;

            double slope = 0., l = 1.;
            for(int a = 0; a < N; a++) slope -= r[a]*step[a];
            l = std::fmin(l, 0.4/std::fmax(std::fabs(step[0]), 1e-300));
            for(int a = 1; a < N; a++) l = std::fmin(l, 1.5/std::fmax(std::fabs(step[a]), 1e-300));
            for(int trial = 0; trial < 40; trial++, l *= 0.5){
                double y[N];
                const double beta = (1. + l*step[0])/T;
                y[iT] = 1./beta;
                for(int a = 1; a < N; a++) y[a] = (x[a]/T + l*step[a])/beta;
                double p_, d_[N], H_[N][N];
                pressure(y, p_, d_, H_);
                const double F_ = value(e, n, y, p_);
                if(F_ <= F + 1e-4*l*slope/T + 1e-13*std::fabs(F) || trial == 39){
                    for(int a = 0; a < N; a++){ x[a] = y[a]; d[a] = d_[a]; for(int b = 0; b < N; b++) H[a][b] = H_[a][b]; }
                    p = p_; F = F_;
                    break;
                }
            }
        }

        double J[N][N];                                       // d(e, n)/d(T, mu)
        for(int b = 0; b < N; b++){
            J[0][b] = x[iT]*H[iT][b];
            for(int a = 1; a < N; a++){ J[0][b] += x[a]*H[a][b]; J[a][b] = H[a][b]; }
        }
        for(int b = 0; b < N; b++){
            double unit[N] = {0., 0., 0., 0.}, column[N];
            unit[b] = 1.;
            if(!solve(J, unit, column)) return false;
            for(int a = 0; a < N; a++) J_inv[a][b] = column[a];
        }
        return done;
    }

private:
    static double value(double e, const double (&n)[N-1], const double (&x)[N], double p){
        double F = p + e;
        for(int a = 1; a < N; a++) F -= x[a]*n[a-1];
        return F/x[iT];
    }

    // Gaussian elimination with partial pivoting, on copies
    static bool solve(const double (&M)[N][N], const double (&b)[N], double (&y)[N]){
        double A[N][N+1];
        for(int i = 0; i < N; i++){ for(int j = 0; j < N; j++) A[i][j] = M[i][j]; A[i][N] = b[i]; }
        for(int k = 0; k < N; k++){
            int q = k;
            for(int i = k + 1; i < N; i++) if(std::fabs(A[i][k]) > std::fabs(A[q][k])) q = i;
            if(!(std::fabs(A[q][k]) > 0.)) return false;
            for(int j = 0; j <= N; j++){ const double t = A[k][j]; A[k][j] = A[q][j]; A[q][j] = t; }
            for(int i = k + 1; i < N; i++){
                const double f = A[i][k]/A[k][k];
                for(int j = k; j <= N; j++) A[i][j] -= f*A[k][j];
            }
        }
        for(int i = N - 1; i >= 0; i--){
            double s = A[i][N];
            for(int j = i + 1; j < N; j++) s -= A[i][j]*y[j];
            y[i] = s/A[i][i];
        }
        return true;
    }
};

#endif // MASSLESS_GAS_
