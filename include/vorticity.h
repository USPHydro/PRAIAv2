#ifndef VORTICITY_
#define VORTICITY_

// Vorticidade em coordenadas de Milne (tau, x, y, eta), assinatura (+,-,-,-), eps^{0123} = -1/x0.
// Não depende de ParticleSystem, para poder ser testada isoladamente. g_cov é a diagonal de g_{mu nu}.

// w_{mu nu} = g_{mu mu} g_{nu nu} w^{mu nu}
void lowerVorticity(const double (&g_cov)[4], const double (&w)[4][4], double (&w_cov)[4][4]);

// w^mu = (1/2) eps^{mu nu alpha beta} u_nu w_{alpha beta}
void vorticityVector(double x0, const double (&u_cov)[4], const double (&w_cov)[4][4], double (&w_vector)[4]);

#endif // VORTICITY_
