#ifndef PARTSYS_
#define PARTSYS_

#include "ic.hpp"
#include "eos2d.hpp"
#include "freezeout.hpp"
#include "particle.hpp"
#include "grid.hpp"
#include "globals.hpp"
#include <vector>


class ParticleSystem{
    public:

    Globals* globals;

    Particle *startParticle;
    Grid* startGrid;

    std::vector<Grid*> vecGrid;
    std::vector<Particle*> vecParticle;
    std::vector<Spectator*> vecSpectator;
    std::vector<Spectator*> vecParticipant;

    int* part_number;
    int protons = 0;
    int ngrid1, ngrid2, ngrid3;
    double gridsizex1, gridsizex2, gridsizex3;

    IC* ic;
    EOS* eos;
    Freezeout* fo;
       
    // metric
    double g[4][4];
    double g_[4][4];



    // derivatives
    double *du[4], *dx[4],
           *de, *dd, 
           *dnb, *dVb[4],
           *dne, *dVe[4],
           *dn5, *dV5[4],
           *dsigma,
           //*dns, *dVs[4],
           *dbulk, *dshear[4][4],
           *dE[4], *dB[4], *ddu[4];
    
    // quantities
    double *x[4], *u[4], *v[4], *u_[4], //DECLARAR E DEFINIR
           *e, *d, *nu,
           *nb, *Vb[4], *Vb_[4], *Jb[4],
           *ne, *Ve[4], *Ve_[4], *Je[4],
           *n5, *V5[4], *V5_[4], *J5[4],
           *sigma,
           //*ns, *Vs[4],
           *bulk, *shear[4][4],
           *stress[4][4], // sigma^{mu nu}
           *vorticity[4][4], // omega^{mu nu}
           *vorticity_vector[4],
           *theta,
           *E[4], *B[4],
           *Es[4], *Bs[4]; 

    double *TT[4][4],
           *TTem[4][4],   
           *FF[4][4],
           *GG[4][4],
           *FFs[4][4],
           *GGs[4][4];
    
    double *p, *cs2, *s, *t, *cne2, *cnb2;
    double *mu_b, *mu_e, *mu_5;
    double *delp_de, *delp_dnb, *delp_dne, *delp_dns;
    double *delt_de, *delt_dnb, *delt_dne, *delt_dns;
    double *delmu_b_de, *delmu_b_dnb, *delmu_b_dne, *delmu_b_dns;

    // transport coefficients
    double *zeta, *tau_bulk; //Bulk
    double *eta_shear, *tau_shear; // Shear
    double *tau_Vb, *delta_VbVb, *sigma_b, *kappa_b; //Baryon Diffusion
    double *tau_Ve, *delta_VeVe, *sigma_e; //Eletric Charge Diffusion
    double *tau_V5, *delta_V5V5; //Anomalous Charge Diffusion
    
    ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    
    // gradients
    double *deltdx[4], *deledx[4], *delpdx[4], *delbulkdx[4], *delmu_b_t_dx[4];
    double *_T_[4], *_F_[4], *_G_[4], *_Nb_, *_Ne_, *_Ns_, *_N5_, *_sigma_;
    double *d_iuj[4][4];


    // HYDRODYNAMICS
    double *F_theta, *M_theta[4];
    double *F_e, *M_e[4];
    double *F_p, *M_p[4];
    double *M[4][4], *F[4];

    double *M_Ve[4][4], *F_Ve[4];
    double *M_ne[4], *F_ne;

    double *M_Vb[4][4], *F_Vb[4];
    double *M_nb[4], *F_nb;

    double *M_V5[4][4], *F_V5[4];
    double *M_n5[4], *F_n5;

    double *M_sigma[4], *F_sigma;

    // VISCOSITY
    double *F_shear[4][4], *M_shear[4][4][4];
    double *F_stress[4][4], *M_stress[4][4][4];
    double *F_vorticity[4][4], *M_vorticity[4][4][4];
    double *F_bulk, *M_bulk[4];
    

    // ELECTROMAGNETIC FIELDS
    double *M_E_F[4][4], *M_B_F[4][4], *M_U_F[4][4];
    double *M_E_G[4][4], *M_B_G[4][4], *M_U_G[4][4];

    // control variables
    //double *T33, *T00, *T10, *T20, *T30, *delTi0dxi; 
    //double *F[4][4], *F_[4][4], g[4][4], g_[4][4], F2;
    double N, N5_charge, V5_charge, Ne_charge, Ve_charge, Nb_charge, Vb_charge, Ns_charge, Vs_charge, E_, S;
    double one, zero;
    double Nspecific;
    double tmax, emax;
    //double **dEa, *dEb;


    // SHOCK WAVES

    //double 


    ParticleSystem(Globals*, EOS*, IC*);
    ParticleSystem(Globals*, EOS*, IC*, Freezeout*);
    void setNu();

    void startDerivativesandGradients();
    void updateQuantites(int, int, double);
    void computeGradients(int, double);
    void cleanCache(int, int);
    void update(double, int);
    void evolve(double);

    void loadShearDynamics(int, double);
    void loadEnergyDensityDynamics(int, double);
    void loadBulkDynamics(int, double);
    void loadElectromagneticDynamics(int, double);
    void loadElectricCharge(int, double);
    void loadBaryonCharge(int, double);
    void loadAnomalousCharge(int, double);
    void loadDynamics(int, double);
    void computeDerivatives(int, double);

    void getBulkTransportCoefficients(int);
    void getShearTransportCoefficients(int);
    void getBaryonDiffusionTransportCoefficients(int);
    void getEletricDiffusionTransportCoefficients(int);
    void computeFields(int, double);
    void computeSpectatorField(int i, double x0);
    void ConservedCharge(double);
    void initializeElectromagnetism();

    void startGrids();
    void setGridsatStart();
    void setGridsatEvolution();
    
    int getGridx1(double);
    int getGridx2(double);
    int getGridx3(double);
    
    double getD(double, double, double);
    
    void getValues(double x1, double x2, double x3, 
                   double* e, double* u_1, double* u_2, double* u_3);
    void getValues2(double x1, double x2, double x3, 
                    double* ee1, double* ee2, double* ee3, 
                    double* bb1, double* bb2, double* bb3);
    void getValues3(double x0,
                     double* f10t, double* f20t, double* f30t, 
                     double* f21t, double* f31t, double* f32t, 
                     double* f10s, double* f20s, double* f30s, 
                     double* f21s, double* f31s, double* f32s);
    void getValues4(double *jx, double *jy, double *jz, double *j_j);
    void getValues5(double *, double *);

    void inversion3x3(double (*M)[3], double (*Minv)[3]);
    void inversion4x4(double (*M)[4], double (*Minv)[4]);
    double delta_ij(int i, int j);
};

#endif // PARTSYS_