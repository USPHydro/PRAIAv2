#ifndef PROTON_FIELD_
#define PROTON_FIELD_

// Campo e corrente de um próton gaussiano de largura sigma (fm, por eixo), definido no
// referencial de repouso do próton. Métrica (+,-,-,-), coordenadas de Milne.

#include <cmath>

// Substitui 1/r^3 da carga pontual. Para r >> sigma tende a 1/r^3; em r = 0 é finito.
inline double protonFieldFactor(double r, double sigma){
    const double pi_ = 3.14159265358979323846;
    const double q2 = r*r/(2.*sigma*sigma);
    if(q2 < 2.5e-3)
        return sqrt(2./pi_)/(3.*sigma*sigma*sigma)*(1. - 0.6*q2 + 3./14.*q2*q2);
    const double q = sqrt(q2);
    return (erf(q) - 2./sqrt(pi_)*q*exp(-q2))/(r*r*r);
}

// Densidade de carga do próton no seu repouso (fm^-3), integral igual a 1.
inline double protonChargeDensity(double r2, double sigma){
    const double pi_ = 3.14159265358979323846;
    const double a = 2.*pi_*sigma*sigma;
    return exp(-r2/(2.*sigma*sigma))/(a*sqrt(a));
}

// Projeção de J^mu = (J0, 0, 0, J3) em u^mu.
// Sem difusão, só J0 é preservado (a carga anda com o fluido).
inline void projectCurrent(double J0, double J3, const double u[4], double tau, bool diffusion,
                           double &n, double V[4]){
    if(!diffusion){
        n = J0/u[0];
        for(int mu = 0; mu < 4; mu++) V[mu] = 0.;
        return;
    }
    n = J0*u[0] - tau*tau*J3*u[3];
    V[0] = J0 - n*u[0];
    V[1] = -n*u[1];
    V[2] = -n*u[2];
    V[3] = J3 - n*u[3];
}

#endif // PROTON_FIELD_
