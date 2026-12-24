// Teste 1: substitui Dn e DV^i, obtidos da eliminação M-F, nas equações de partida (2.4)-(2.6).
#include "charge_diffusion.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>

namespace {
    const double TOLERANCE = 1e-10;

    std::mt19937_64 rng(20260712);
    double uniform(double a, double b){ return std::uniform_real_distribution<double>(a, b)(rng); }

    // Soma que guarda a escala do maior termo, para o resíduo relativo
    struct Residual {
        double sum = 0., scale = 0.;
        void add(double term){ sum += term; scale = std::max(scale, std::fabs(term)); }
        double relative() const { return scale > 0. ? std::fabs(sum)/scale : 0.; }
    };

    void orthogonal(const double *u, const double *g_cov, double *A){
        for(int i = 1; i <= 3; i++) A[i] = uniform(-1., 1.)/std::sqrt(-g_cov[i]);
        A[0] = 0.;
        for(int i = 1; i <= 3; i++) A[0] -= g_cov[i]*u[i]*A[i]/u[0];
    }
}

int main(){
    double worst_24 = 0., worst_25 = 0., worst_26 = 0., worst_eig = 0.;
    int cases = 0, skipped = 0;

    for(int trial = 0; trial < 60000; trial++){
        const int N = 1 + trial % 3;
        const double x0 = uniform(0.3, 10.);
        const double g_cov[4] = {1., -1., -1., -x0*x0};

        ChargeDiffusionInput in;
        in.n_charges = N;
        in.u[1] = uniform(-2., 2.); in.u[2] = uniform(-2., 2.); in.u[3] = uniform(-2., 2.)/x0;
        in.u[0] = std::sqrt(1. + in.u[1]*in.u[1] + in.u[2]*in.u[2] + in.u[3]*in.u[3]*x0*x0);
        for(int mu = 0; mu < 4; mu++){
            in.u_cov[mu] = g_cov[mu]*in.u[mu];
            in.g_inv[mu] = 1./g_cov[mu];
            in.M_theta[mu] = (mu == 0) ? 1./in.u[0] : 0.;
            in.M_e[mu] = uniform(-10., 10.);
        }
        in.F_theta = uniform(-2., 2.);
        in.F_e = uniform(-10., 10.);

        // kappa = L L^T, positiva semidefinida
        double L[3][3] = {};
        for(int X = 0; X < N; X++) for(int Y = 0; Y <= X; Y++) L[X][Y] = uniform(-0.5, 0.5);

        for(int X = 0; X < N; X++){
            in.density_on[X] = true;
            in.diffusion_on[X] = (trial % 7 != 0) || X != 0; // às vezes uma carga sem difusão
            in.n[X] = uniform(-3., 3.);
            in.DJ0[X] = uniform(-3., 3.);
            in.tau[X] = in.diffusion_on[X] ? uniform(0.1, 2.) : 0.;
            in.delta[X] = in.tau[X];
            for(int mu = 0; mu < 4; mu++) in.V[X][mu] = in.field[X][mu] = 0.;
            if(in.diffusion_on[X]){
                orthogonal(in.u, g_cov, in.V[X]);
                orthogonal(in.u, g_cov, in.field[X]);
            }
            in.dalpha_de[X] = uniform(-1., 1.);
            for(int mu = 0; mu < 4; mu++){
                in.V_cov[X][mu] = g_cov[mu]*in.V[X][mu];
                in.grad_alpha[X][mu] = uniform(-2., 2.);
            }
            in.grad_alpha[X][0] = NAN; // a componente 0 não pode ser usada
            for(int Z = 0; Z < N; Z++){
                in.dalpha_dn[X][Z] = (X == Z ? 1. : 0.) + uniform(-0.3, 0.3);
                in.kappa[X][Z] = 0.;
                for(int m = 0; m < N; m++) in.kappa[X][Z] += L[X][m]*L[Z][m];
            }
        }

        ChargeDiffusionOutput out;
        solveChargeDiffusion(in, out);
        // Longe da singularidade, onde o número de condição domina o resíduo
        if(out.singular || std::fabs(out.det_R) < 1e-2){ skipped++; continue; }
        cases++;

        // Du arbitrário com u.Du = 0
        double Du[4];
        orthogonal(in.u, g_cov, Du);

        double theta = in.F_theta, De = in.F_e, Dn[3], DV[3][4];
        for(int mu = 0; mu < 4; mu++){ theta += in.M_theta[mu]*Du[mu]; De += in.M_e[mu]*Du[mu]; }
        for(int X = 0; X < N; X++){
            Dn[X] = out.F_n[X];
            for(int mu = 0; mu < 4; mu++) Dn[X] += out.M_n[X][mu]*Du[mu];
            for(int nu = 0; nu < 4; nu++){
                DV[X][nu] = out.F_V[X][nu];
                for(int mu = 0; mu < 4; mu++) DV[X][nu] += out.M_V[X][nu][mu]*Du[mu];
            }
        }

        for(int X = 0; X < N; X++){
            const double tau = in.tau[X];

            if(in.diffusion_on[X]) for(int i = 1; i <= 3; i++){ // (2.4)
                Residual r;
                r.add(tau*DV[X][i]);
                for(int mu = 0; mu < 4; mu++) r.add(tau*in.u[i]*in.V_cov[X][mu]*Du[mu]);
                r.add(in.V[X][i]);
                r.add(tau*in.V[X][i]*theta);
                r.add(-in.field[X][i]);
                for(int Y = 0; Y < N; Y++){
                    if(!in.diffusion_on[Y]) continue;
                    r.add(-in.kappa[X][Y]*in.g_inv[i]*in.grad_alpha[Y][i]);
                    r.add(in.kappa[X][Y]*in.u[i]*in.dalpha_de[Y]*De);
                    for(int Z = 0; Z < N; Z++) r.add(in.kappa[X][Y]*in.u[i]*in.dalpha_dn[Y][Z]*Dn[Z]);
                }
                worst_24 = std::max(worst_24, r.relative());
            }

            Residual r5; // (2.5): u_mu DV^mu + V_mu Du^mu = 0
            for(int mu = 0; mu < 4; mu++){ r5.add(in.u_cov[mu]*DV[X][mu]); r5.add(in.V_cov[X][mu]*Du[mu]); }
            worst_25 = std::max(worst_25, r5.relative());

            Residual r6; // (2.6)
            r6.add(-Dn[X]);
            r6.add(in.DJ0[X]/in.u[0]);
            r6.add(-in.n[X]*Du[0]/in.u[0]);
            for(int i = 1; i <= 3; i++) r6.add(in.u_cov[i]*DV[X][i]/(in.u[0]*in.u_cov[0]));
            for(int mu = 0; mu < 4; mu++) r6.add(in.V_cov[X][mu]*Du[mu]/(in.u[0]*in.u_cov[0]));
            worst_26 = std::max(worst_26, r6.relative());
        }
    }

    // Maior autovalor: A = S diag(l) S^-1, com S triangular unitária
    for(int trial = 0; trial < 3000; trial++){
        const int n = 1 + trial % 3;
        double l[3], top = -1e300;
        for(int a = 0; a < n; a++){ l[a] = uniform(0., 3.); top = std::max(top, l[a]); }
        const double p = uniform(-1., 1.), q = uniform(-1., 1.), s = uniform(-1., 1.);
        const double S[3][3] = {{1., p, q}, {0., 1., s}, {0., 0., 1.}},
                     Si[3][3] = {{1., -p, p*s - q}, {0., 1., -s}, {0., 0., 1.}};
        double A[MAX_CHARGES][MAX_CHARGES] = {};
        for(int a = 0; a < n; a++) for(int b = 0; b < n; b++)
            for(int m = 0; m < n; m++) A[a][b] += S[a][m]*l[m]*Si[m][b];
        worst_eig = std::max(worst_eig, std::fabs(largestRealEigenvalue(n, A) - top));
    }

    // kappa cinético: com n = chi sinh(alpha), os dois ramos têm de dar o mesmo valor em alpha pequeno
    const double small = KINETIC_KAPPA_SMALL_ALPHA, chi = 0.3, coeff = 0.7, T = 0.9;
    const double lower = kineticKappa(coeff, T, chi*std::sinh(0.999*small), 0.999*small, 1./(chi*std::cosh(0.999*small)), 1e6),
                 upper = kineticKappa(coeff, T, -chi*std::sinh(1.001*small), -1.001*small, 1./(chi*std::cosh(small)), 1e6);
    const double kinetic_jump = std::fabs(lower/upper - 1.);
    const bool kinetic_ok = kinetic_jump < 1e-3 && kineticKappa(coeff, T, 0., 0., 1./chi, 1.) > 0.
                         && kineticKappa(coeff, T, 1., 5., 1., 1.) == 0.; // colchete negativo

    printf("salto do kappa cinetico na transicao = %.3e\n", kinetic_jump);
    printf("casos = %d, perto da singularidade (ignorados) = %d\n", cases, skipped);
    printf("residuo relativo maximo (2.4) = %.3e\n", worst_24);
    printf("residuo relativo maximo (2.5) = %.3e\n", worst_25);
    printf("residuo relativo maximo (2.6) = %.3e\n", worst_26);
    printf("erro maximo do maior autovalor = %.3e\n", worst_eig);

    const bool ok = kinetic_ok && cases > 0 && worst_24 < TOLERANCE && worst_25 < TOLERANCE && worst_26 < TOLERANCE;
    printf("%s\n", ok ? "PASSOU" : "FALHOU");
    return ok ? 0 : 1;
}
