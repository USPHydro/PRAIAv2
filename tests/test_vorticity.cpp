// Vetor de vorticidade com números aleatórios, em Milne: w^mu calculado do tensor contra
// (1/2) eps^{mu nu a b} u_nu d_a u_b, w^mu u_mu = 0 e w^{mu nu} u_nu = 0.
// O tensor é montado como no código: parte espacial por d_i u^j e Du, componentes 0i por ortogonalidade.
#include "vorticity.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>

// Sinal da permutação, independente das tabelas even e odd
static int sign(const int (&p)[4]){
    int s = 1;
    for(int a = 0; a < 4; a++) for(int b = a + 1; b < 4; b++){
        if(p[a] == p[b]) return 0;
        if(p[a] > p[b]) s = -s;
    }
    return s;
}

int main(){
    std::mt19937 rng(12345);
    std::uniform_real_distribution<double> uni(-1., 1.);
    double worst_vector = 0., worst_wu = 0., worst_tensor = 0.;

    for(int trial = 0; trial < 20000; trial++){
        const double x0 = 0.4 + 5.*std::fabs(uni(rng)), g_cov[4] = {1., -1., -1., -x0*x0};
        double u[4], u_cov[4], du[4][4], Du[4] = {}; // du[a][b] = d_a u^b
        for(int i = 1; i <= 3; i++) u[i] = 2.*uni(rng)/(i == 3 ? x0 : 1.);
        u[0] = std::sqrt(1. + u[1]*u[1] + u[2]*u[2] + u[3]*u[3]*x0*x0);
        for(int mu = 0; mu < 4; mu++) u_cov[mu] = g_cov[mu]*u[mu];
        for(int a = 0; a < 4; a++){
            for(int i = 1; i <= 3; i++) du[a][i] = uni(rng);
            du[a][0] = -(u_cov[1]*du[a][1] + u_cov[2]*du[a][2] + u_cov[3]*du[a][3])/u_cov[0]; // u_b d_a u^b = 0
            for(int b = 0; b < 4; b++) Du[b] += u[a]*du[a][b];
        }

        double w[4][4] = {}, w_cov[4][4], w_vector[4], direct[4] = {};
        for(int i = 1; i <= 3; i++) for(int j = 1; j <= 3; j++)
            w[i][j] = (du[i][j]/g_cov[i] - du[j][i]/g_cov[j] - u[i]*Du[j] + u[j]*Du[i])/2.;
        for(int i = 1; i <= 3; i++){
            w[0][i] = -(w[1][i]*u_cov[1] + w[2][i]*u_cov[2] + w[3][i]*u_cov[3])/u_cov[0];
            w[i][0] = -w[0][i];
        }
        lowerVorticity(g_cov, w, w_cov);
        vorticityVector(x0, u_cov, w_cov, w_vector);

        double scale = 0.;
        for(int m = 0; m < 4; m++) for(int n = 0; n < 4; n++) for(int a = 0; a < 4; a++) for(int b = 0; b < 4; b++){
            const int p[4] = {m, n, a, b};
            const double term = -sign(p)/x0*0.5*u_cov[n]*g_cov[b]*du[a][b];
            direct[m] += term;
            scale = std::max(scale, std::fabs(term));
        }
        double wu = 0.;
        for(int m = 0; m < 4; m++){
            worst_vector = std::max(worst_vector, std::fabs(w_vector[m] - direct[m])/scale);
            wu += w_vector[m]*u_cov[m];
            double sum = 0., size = 1e-300;
            for(int n = 0; n < 4; n++){ sum += w[m][n]*u_cov[n]; size = std::max(size, std::fabs(w[m][n]*u_cov[n])); }
            worst_tensor = std::max(worst_tensor, std::fabs(sum)/size);
        }
        worst_wu = std::max(worst_wu, std::fabs(wu)/(scale*u[0]*std::max(1., x0)));
    }

    printf("w^mu do tensor contra a forma direta = %.3e\n", worst_vector);
    printf("w^mu u_mu = %.3e\n", worst_wu);
    printf("w^{mu nu} u_nu = %.3e\n", worst_tensor);
    const bool ok = worst_vector < 1e-10 && worst_wu < 1e-10 && worst_tensor < 1e-10;
    printf("%s\n", ok ? "PASSOU" : "FALHOU");
    return ok ? 0 : 1;
}
