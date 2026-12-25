// Próton gaussiano de include/proton_field.h: continuidade e limites de protonFieldFactor, lei de
// Gauss d_i F^{i0} = mu0 J^0 com Y_B integrado, e projeção da corrente em u^mu.
#include "proton_field.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>

static const double PI = 3.14159265358979323846, ALPHA = 0.0072973525643, MU0 = 4.*PI*ALPHA;
static const double SIGMA = 0.485, TAU = 0.4;

struct Field { double F10, F20, F30, J0; };

// Um próton em x = y = 0, com a mesma quadratura e a mesma distribuição em Y_B de initializeElectromagnetism
static Field field(double X, double Y, double eta){
    const int n = 200;
    const double a = 0.5, energy = 100., m = 0.938;
    const double y0 = std::atanh(std::sqrt(energy*energy - m*m)/energy), dy = 2.*y0/(n - 1);
    Field f = {};
    for(int k = 0; k < n; k++){
        const double y_b = -y0 + dy*k, ETA = eta - y_b, Z = TAU*std::sinh(ETA);
        const double r = std::sqrt(X*X + Y*Y + Z*Z);
        const double w = a*std::exp(a*y_b)/(2.*std::sinh(a*y0))*dy*(k == 0 || k == n - 1 ? 0.5 : 1.);
        const double g = protonFieldFactor(r, SIGMA);
        f.F10 += ALPHA*std::cosh(ETA)*X*g*w;
        f.F20 += ALPHA*std::cosh(ETA)*Y*g*w;
        f.F30 += ALPHA*Z/TAU*g*w;
        f.J0  += protonChargeDensity(r*r, SIGMA)*std::cosh(ETA)*w;
    }
    return f;
}

int main(){
    bool ok = true;
    auto check = [&](const char *name, double error, double limit){
        const bool good = error < limit; // NaN reprova
        printf("%-48s %.3e  (< %.0e) %s\n", name, error, limit, good ? "ok" : "FALHOU");
        ok = ok && good;
    };

    // Troca de expressão em q2 = 2.5e-3. Os dois pontos estão a 1e-12 relativo da troca, onde a
    // variação da própria função é desprezível.
    const double r_switch = SIGMA*std::sqrt(2.*2.5e-3);
    const double below = protonFieldFactor(r_switch*(1. - 1e-12), SIGMA),
                 above = protonFieldFactor(r_switch*(1. + 1e-12), SIGMA);
    check("protonFieldFactor na troca de expressao", std::fabs(below/above - 1.), 1e-8);
    check("protonFieldFactor(4 fm) contra 1/r^3", std::fabs(protonFieldFactor(4., SIGMA)*64. - 1.), 1e-10);
    check("protonFieldFactor(0) contra 2.331275", std::fabs(protonFieldFactor(0., SIGMA) - 2.331275), 1e-6);

    // Lei de Gauss. O erro medido é o da diferença centrada: 3.3e-5, 8.3e-6, 2.1e-6 e 5.2e-7 para h = 2e-3, 1e-3, 5e-4 e 2.5e-4.
    std::mt19937 rng(12345);
    std::uniform_real_distribution<double> uni(-1., 1.);
    const double h = 2.5e-4;
    double worst = 0.;
    for(int trial = 0; trial < 300; trial++){
        const double X = uni(rng), Y = uni(rng), eta = 3.*uni(rng);
        const double div = (field(X + h, Y, eta).F10 - field(X - h, Y, eta).F10
                          + field(X, Y + h, eta).F20 - field(X, Y - h, eta).F20
                          + field(X, Y, eta + h).F30 - field(X, Y, eta - h).F30)/(2.*h);
        const double source = MU0*field(X, Y, eta).J0;
        worst = std::max(worst, std::fabs(div/source - 1.));
    }
    check("d_i F^{i0} contra mu0 J^0", worst, 1e-5);

    double worst_J = 0., worst_uV = 0., worst_n = 0., worst_V = 0.;
    for(int trial = 0; trial < 20000; trial++){
        const double tau = 0.4 + 5.*std::fabs(uni(rng)), J0 = uni(rng), J3 = uni(rng)/tau;
        double u[4] = {0., 2.*uni(rng), 2.*uni(rng), 2.*uni(rng)/tau}, n, V[4];
        u[0] = std::sqrt(1. + u[1]*u[1] + u[2]*u[2] + tau*tau*u[3]*u[3]);
        const double J[4] = {J0, 0., 0., J3}, unit[4] = {1., 1., 1., tau};
        const double scale = (std::fabs(J0) + tau*std::fabs(J3))*u[0]*u[0];

        projectCurrent(J0, J3, u, tau, true, n, V);
        for(int mu = 0; mu < 4; mu++)
            worst_J = std::max(worst_J, std::fabs(n*u[mu] + V[mu] - J[mu])*unit[mu]/scale);
        worst_uV = std::max(worst_uV, std::fabs(u[0]*V[0] - u[1]*V[1] - u[2]*V[2] - tau*tau*u[3]*V[3])/(scale*u[0]));

        projectCurrent(J0, J3, u, tau, false, n, V);
        worst_n = std::max(worst_n, std::fabs(n*u[0] - J0)/std::fabs(J0));
        for(int mu = 0; mu < 4; mu++) worst_V = std::max(worst_V, std::fabs(V[mu]));
    }
    check("com difusao: n u + V contra J", worst_J, 1e-12);
    check("com difusao: u.V", worst_uV, 1e-12);
    check("sem difusao: n u^0 contra J^0", worst_n, 1e-12);
    check("sem difusao: V", worst_V, 1e-300);

    printf("%s\n", ok ? "PASSOU" : "FALHOU");
    return ok ? 0 : 1;
}
