#include "charge_diffusion.h"
#include "globals.h"
#include "kernel.h"

#include <algorithm>
#include <cmath>

double kineticKappa(double coeff, double T, double n, double alpha, double dalpha_dn, double enthalpy){
    const double C_over_T = coeff/(T + 1e-16),
                 abs_n = fabs(n),
                 abs_alpha = fabs(alpha);

    if(abs_alpha < KINETIC_KAPPA_SMALL_ALPHA) return (dalpha_dn > 0.) ? C_over_T/(3.*dalpha_dn) : 0.;

    return C_over_T*abs_n*std::max(0., 1./(3.*tanh(abs_alpha)) - abs_n*T/(enthalpy + 1e-16));
}

void axialChemicalPotentials(double T, double n_q, double n_5, double &mu_q, double &mu_5){
    const double a = pi*pi*T*T;
    mu_5 = solveCubic(a, -3.*pi*pi*n_5/(Nc*Nf));
    mu_q = solveCubic(sum_q2/sum_q4*(a + 3.*mu_5*mu_5), -3.*pi*pi*n_q/(Nc*sum_q4));
}

void anomalousConductivities(double mu_q, double mu_5, double n_q, double n_5, double enthalpy, double &cme, double &cse){
    const double w = enthalpy + 1e-16;
    cme = C_anomaly*mu_5*std::max(0., 1. - mu_q*n_q/w);
    cse = C_anomaly*mu_q*std::max(0., 1. - mu_5*n_5/w);
}

double largestRealEigenvalue(int n, const double (&A)[MAX_CHARGES][MAX_CHARGES]){
    if(n <= 0) return 0.;
    if(n == 1) return A[0][0];
    if(n == 2){
        const double half_trace = 0.5*(A[0][0] + A[1][1]),
                     half_diff = 0.5*(A[0][0] - A[1][1]),
                     disc = half_diff*half_diff + A[0][1]*A[1][0];
        return half_trace + sqrt(std::max(0., disc));
    }

    // Polinômio característico por Faddeev-LeVerrier e Newton a partir de uma cota superior.
    // Com espectro real, a convergência para a maior raiz é monótona.
    double c[MAX_CHARGES + 1] = {}, B[MAX_CHARGES][MAX_CHARGES] = {}, bound = 0.;
    c[n] = 1.;
    for(int a = 0; a < n; a++) B[a][a] = 1.;
    for(int k = 1; k <= n; k++){
        double AB[MAX_CHARGES][MAX_CHARGES] = {}, trace = 0.;
        for(int a = 0; a < n; a++){
            for(int b = 0; b < n; b++)
                for(int m = 0; m < n; m++) AB[a][b] += A[a][m]*B[m][b];
            trace += AB[a][a];
        }
        c[n-k] = -trace/k;
        for(int a = 0; a < n; a++)
            for(int b = 0; b < n; b++) B[a][b] = AB[a][b] + (a == b ? c[n-k] : 0.);
    }
    for(int a = 0; a < n; a++){
        double row = 0.;
        for(int b = 0; b < n; b++) row += fabs(A[a][b]);
        bound = std::max(bound, row);
    }

    double x = bound;
    for(int it = 0; it < 200; it++){
        double f = 1., df = 0.;
        for(int k = n - 1; k >= 0; k--){ df = df*x + f; f = f*x + c[k]; }
        if(df == 0.) break;
        const double step = f/df;
        x -= step;
        if(fabs(step) <= 1e-14*bound) break;
    }
    return x;
}

namespace {
    // Eliminação de Gauss com pivoteamento parcial, com 5 lados direitos. Devolve o determinante.
    double solveLinearSystem(int n, double (&R)[MAX_CHARGES][MAX_CHARGES], double (&b)[MAX_CHARGES][5], bool &singular){
        double det = 1.;
        singular = false;

        for(int col = 0; col < n; col++){
            int pivot = col;
            for(int row = col + 1; row < n; row++)
                if(fabs(R[row][col]) > fabs(R[pivot][col])) pivot = row;

            if(R[pivot][col] == 0. || !std::isfinite(R[pivot][col])){
                singular = true;
                return 0.;
            }
            if(pivot != col){
                std::swap(R[pivot], R[col]);
                std::swap(b[pivot], b[col]);
                det = -det;
            }
            det *= R[col][col];

            for(int row = col + 1; row < n; row++){
                const double f = R[row][col]/R[col][col];
                if(f == 0.) continue;
                for(int k = col; k < n; k++) R[row][k] -= f*R[col][k];
                for(int k = 0; k < 5; k++) b[row][k] -= f*b[col][k];
            }
        }

        for(int row = n - 1; row >= 0; row--)
            for(int k = 0; k < 5; k++){
                for(int col = row + 1; col < n; col++) b[row][k] -= R[row][col]*b[col][k];
                b[row][k] /= R[row][row];
            }

        return det;
    }
}

void solveChargeDiffusion(const ChargeDiffusionInput &in, ChargeDiffusionOutput &out){
    const int N = in.n_charges;
    const double u0 = in.u[0],
                 v2 = 1. - 1./(u0*u0);

    // K_XY = kappa_XY/tau_X. Fica nulo (sem dividir por tau) quando não há difusão. (4.1)
    double K[MAX_CHARGES][MAX_CHARGES] = {}, inv_tau[MAX_CHARGES] = {}, delta_tau[MAX_CHARGES] = {};
    bool has_kappa = false;
    for(int X = 0; X < N; X++){
        if(!in.diffusion_on[X]) continue;
        inv_tau[X] = 1./in.tau[X];
        delta_tau[X] = in.delta[X]/in.tau[X];
        for(int Y = 0; Y < N; Y++){
            if(!in.diffusion_on[Y] || in.kappa[X][Y] == 0.) continue;
            K[X][Y] = in.kappa[X][Y]/in.tau[X];
            has_kappa = true;
        }
    }

    // DENSIDADES: R M_n = rhsM, R F_n = rhsF (4.7)-(4.9)
    double R[MAX_CHARGES][MAX_CHARGES], rhs[MAX_CHARGES][5] = {}, KA[MAX_CHARGES][MAX_CHARGES] = {};
    for(int X = 0; X < N; X++){
        for(int Z = 0; Z < N; Z++) R[X][Z] = (X == Z) ? 1. : 0.;
        if(!in.density_on[X]) continue; // n_X constante: linha identidade com lado direito nulo

        for(int mu = 0; mu <= 3; mu++) rhs[X][mu] = (mu == 0) ? - in.n[X]/u0 : 0.;
        rhs[X][4] = in.DJ0[X]/u0;

        if(!in.diffusion_on[X]) continue;

        for(int mu = 0; mu <= 3; mu++)
            rhs[X][mu] += in.V_cov[X][mu] + delta_tau[X]*in.V[X][0]/u0*in.M_theta[mu];
        rhs[X][4] += in.V[X][0]/u0*(inv_tau[X] + delta_tau[X]*in.F_theta)
                   - in.field[X][0]*inv_tau[X]/u0;

        for(int Y = 0; Y < N; Y++){
            if(K[X][Y] == 0.) continue;

            double u_grad = 0.; // u^i d_i alpha_Y, sem métrica
            for(int ii = 1; ii <= 3; ii++) u_grad += in.u[ii]*in.grad_alpha[Y][ii];

            for(int Z = 0; Z < N; Z++){
                KA[X][Z] += K[X][Y]*in.dalpha_dn[Y][Z];
                R[X][Z] -= v2*K[X][Y]*in.dalpha_dn[Y][Z];
            }
            for(int mu = 0; mu <= 3; mu++) rhs[X][mu] += v2*K[X][Y]*in.dalpha_de[Y]*in.M_e[mu];
            rhs[X][4] += K[X][Y]*u_grad/(u0*u0) + v2*K[X][Y]*in.dalpha_de[Y]*in.F_e;
        }
    }

    out.vd2 = has_kappa ? largestRealEigenvalue(N, KA) : 0.;
    out.det_R = solveLinearSystem(N, R, rhs, out.singular);

    for(int X = 0; X < N; X++){
        for(int mu = 0; mu <= 3; mu++) out.M_n[X][mu] = rhs[X][mu];
        out.F_n[X] = rhs[X][4];
    }

    // D alpha_Y = M_alpha Du + F_alpha (4.10)
    double M_alpha[MAX_CHARGES][4] = {}, F_alpha[MAX_CHARGES] = {};
    if(has_kappa){
        for(int Y = 0; Y < N; Y++){
            for(int mu = 0; mu <= 3; mu++) M_alpha[Y][mu] = in.dalpha_de[Y]*in.M_e[mu];
            F_alpha[Y] = in.dalpha_de[Y]*in.F_e;
            for(int Z = 0; Z < N; Z++){
                for(int mu = 0; mu <= 3; mu++) M_alpha[Y][mu] += in.dalpha_dn[Y][Z]*out.M_n[Z][mu];
                F_alpha[Y] += in.dalpha_dn[Y][Z]*out.F_n[Z];
            }
        }
    }

    // DIFUSÃO (4.11)-(4.13)
    for(int X = 0; X < N; X++){
        for(int nu = 0; nu <= 3; nu++){
            out.F_V[X][nu] = 0.;
            for(int mu = 0; mu <= 3; mu++) out.M_V[X][nu][mu] = 0.;
        }
        if(!in.diffusion_on[X]) continue;

        for(int ii = 1; ii <= 3; ii++){
            for(int mu = 0; mu <= 3; mu++)
                out.M_V[X][ii][mu] = - in.u[ii]*in.V_cov[X][mu] - delta_tau[X]*in.V[X][ii]*in.M_theta[mu];
            out.F_V[X][ii] = - in.V[X][ii]*inv_tau[X] - delta_tau[X]*in.V[X][ii]*in.F_theta
                             + in.field[X][ii]*inv_tau[X];

            for(int Y = 0; Y < N; Y++){
                if(K[X][Y] == 0.) continue;
                for(int mu = 0; mu <= 3; mu++) out.M_V[X][ii][mu] -= K[X][Y]*in.u[ii]*M_alpha[Y][mu];
                // aqui o gradiente é contravariante
                out.F_V[X][ii] += K[X][Y]*(in.g_inv[ii]*in.grad_alpha[Y][ii] - in.u[ii]*F_alpha[Y]);
            }
        }

        // Componente 0 por ortogonalidade, u_mu V^mu = 0
        for(int mu = 0; mu <= 3; mu++){
            double sum = in.V_cov[X][mu];
            for(int ii = 1; ii <= 3; ii++) sum += in.u_cov[ii]*out.M_V[X][ii][mu];
            out.M_V[X][0][mu] = - sum/in.u_cov[0];
        }
        double sum = 0.;
        for(int ii = 1; ii <= 3; ii++) sum += in.u_cov[ii]*out.F_V[X][ii];
        out.F_V[X][0] = - sum/in.u_cov[0];
    }
}
