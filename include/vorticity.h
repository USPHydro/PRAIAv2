#ifndef VORTICITY_
#define VORTICITY_

// Vorticidade em coordenadas de Milne (tau, x, y, eta), assinatura (+,-,-,-), eps^{0123} = -1/x0.
// Não depende de ParticleSystem, para poder ser testada isoladamente. g_cov é a diagonal de g_{mu nu}.

// w_{mu nu} = g_{mu mu} g_{nu nu} w^{mu nu}
void lowerVorticity(const double (&g_cov)[4], const double (&w)[4][4], double (&w_cov)[4][4]);

// w^mu = (1/2) eps^{mu nu alpha beta} u_nu w_{alpha beta}
void vorticityVector(double x0, const double (&u_cov)[4], const double (&w_cov)[4][4], double (&w_vector)[4]);

// Vorticidade térmica, varpi_{mu nu} = -(1/2)(d_mu beta_nu - d_nu beta_mu), com beta_mu = u_mu/T.
// du_cov[mu][nu] = d_mu u_nu (derivada covariante) e dT[mu] = d_mu T.
void thermalVorticity(double T, const double (&u_cov)[4], const double (&dT)[4], const double (&du_cov)[4][4],
                      double (&varpi)[4][4]);

// Ordem das componentes independentes: 01, 02, 03, 12, 13, 23
const int VORTICITY_PAIRS[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};

#endif // VORTICITY_
