#ifndef CHARGE_DIFFUSION_
#define CHARGE_DIFFUSION_

// Eliminação local do sistema acoplado {Dn_X, DV_X^mu} para N cargas, na forma
//     Dn_X    = M_n[X][mu] Du^mu + F_n[X]
//     DV_X^nu = M_V[X][nu][mu] Du^mu + F_V[X][nu]
// Não depende de ParticleSystem, para poder ser testada isoladamente.
//
// Convenções: assinatura (+,-,-,-), V e u contravariantes, V_cov e u_cov covariantes.
// tau é o tempo de relaxação da difusão, nunca o tempo de Milne.

const int MAX_CHARGES = 4;

struct ChargeDiffusionInput {
    int n_charges = 0;

    double u[4], u_cov[4];
    double g_inv[4];                 // diagonal da métrica contravariante

    double M_theta[4], F_theta;      // theta = M_theta Du + F_theta
    double M_e[4], F_e;              // De    = M_e Du + F_e

    // Por carga
    bool density_on[MAX_CHARGES],    // n_X é evoluída
         diffusion_on[MAX_CHARGES];  // V_X é evoluída

    double n[MAX_CHARGES],
           DJ0[MAX_CHARGES],         // DJ_X^0, eq. (2.7)
           V[MAX_CHARGES][4],
           V_cov[MAX_CHARGES][4],
           tau[MAX_CHARGES],
           delta[MAX_CHARGES],       // acoplamento com theta (delta_VV = tau)
           field[MAX_CHARGES][4];    // sigma^E E^mu + sigma^B B^mu + CME

    double kappa[MAX_CHARGES][MAX_CHARGES];

    double dalpha_de[MAX_CHARGES],
           dalpha_dn[MAX_CHARGES][MAX_CHARGES], // [Y][Z] = d alpha_Y/d n_Z
           grad_alpha[MAX_CHARGES][4];          // d_i alpha_Y covariante, i = 1,2,3
};

struct ChargeDiffusionOutput {
    double M_n[MAX_CHARGES][4], F_n[MAX_CHARGES];
    double M_V[MAX_CHARGES][4][4], F_V[MAX_CHARGES][4];

    double vd2;                      // maior autovalor de K.dalpha/dn; >= 1: difusão acausal
    double det_R;
    bool singular;                   // R não pôde ser fatorada
};

void solveChargeDiffusion(const ChargeDiffusionInput &in, ChargeDiffusionOutput &out);

// kappa_BB cinético: C/T |n| max(0, coth(|alpha|)/3 - |n| T/(e+P)), com alpha = mu/T.
// Para |alpha| < KINETIC_KAPPA_SMALL_ALPHA usa o limite finito (C/T)/(3 dalpha/dn). Se dalpha/dn <= 0
// nesse intervalo, o limite não existe e devolve 0. Isso só ocorre onde a tabela da EoS é preenchida com
// mu = 0 e n != 0, fora do domínio físico.
const double KINETIC_KAPPA_SMALL_ALPHA = 1e-2;
double kineticKappa(double coeff, double T, double n, double alpha, double dalpha_dn, double enthalpy);

// Potenciais químicos do setor axial, para Nf quarks sem massa com mu_{R,L} = q_f mu_Q +- mu_5:
//     n_5 = Nc Nf (mu_5 T^2/3 + mu_5^3/(3 pi^2))
//     n_Q = Nc [sum q_f^2 (T^2/3 + mu_5^2/pi^2) mu_Q + sum q_f^4 mu_Q^3/(3 pi^2)]
// Em n_5 é desprezado o termo cruzado mu_5 mu_Q^2.
void axialChemicalPotentials(double T, double n_q, double n_5, double &mu_q, double &mu_5);

// Coeficientes do CME (V_Q = cme B) e do CSE (V_5 = cse B) no referencial de Landau, com C = Nc sum q_f^2/(2 pi^2):
//     cme = C mu_5 [1 - mu_Q n_Q/(e+P)],   cse = C mu_Q [1 - mu_5 n_5/(e+P)]
void anomalousConductivities(double mu_q, double mu_5, double n_q, double n_5, double enthalpy, double &cme, double &cse);

// Maior autovalor real de uma matriz n x n com espectro real (n <= MAX_CHARGES).
double largestRealEigenvalue(int n, const double (&A)[MAX_CHARGES][MAX_CHARGES]);

#endif // CHARGE_DIFFUSION_
