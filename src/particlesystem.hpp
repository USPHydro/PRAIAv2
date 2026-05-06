#ifndef PARTSYS_
#define PARTSYS_

#include "ic.hpp"
#include "eos2d.hpp"
#include "freezeout.hpp"
#include "particle.hpp"
#include "grid2.hpp"
#include "globals.hpp"
#include <vector>


class ParticleSystem{
    public:

    Globals* globals;       // global variables
    Particle *startParticle;
    double sph_particle_number;
    std::vector<Particle*> vecParticle;          // particle vector
    std::vector<Spectator*> vecSpectator;        // spectator particle vector
    std::vector<Spectator*> vecParticipant;      // participant particle vector

    int protons = 0;
    Grid* grid;

    IC* ic;
    EOS* eos;
    Freezeout* fo;

    /*  PARTICLE SYSTEM VARIABLES (IN THE FUTURE, ADAPT FOR KOKKOS)*/

    // Metric Tensors
    double g[4][4]; // contravariant metric tensor
    double g_[4][4]; // covariant metric tensor

    // derivatives
    double *du[4],                 // derivative of 4-velocity
           *dx[4],                 // derivative of position
           *de,                    // derivative of energy density
           *dd,                    // derivative of specific volume
           *dnb,                   // derivative of baryon density
           *dVb[4],                // derivative of baryon diffusion current
           *dne,                   // derivative of electric charge density
           *dVe[4],                // derivative of electric charge diffusion current
           *dns,                   // derivative of strangeness density
           *dVs[4],                // derivative of strangeness diffusion current
           *dn5,                   // derivative of axial charge density
           *dV5[4],                // derivative of axial charge diffusion current
           *dsigma,                // derivative of sigma field
           *dbulk,                 // derivative of bulk pressure
           *dshear[4][4],          // derivative of shear stress tensor
           *dE[4],                 // derivative of electric field
           *dB[4],                 // derivative of magnetic field
           *ddu[4];                // covariant acceleration

    // quantities
    double *x[4],                  // 4-position
           *u[4],                  // contravariant 4-velocity
           *u_[4],                 // covariant 4-velocity
           *v[4],                  // 3-velocity
           *e,                     // energy density
           *d,                     // specific volume
           *nu,                    // specific volume charge
           *nb,                    // baryon density
           *Vb[4],                 // baryon diffusion current
           *Vb_[4],                // covariant baryon diffusion current
           *Jb[4],                 // baryon current
           *ne,                    // electric charge density
           *Ve[4],                 // electric charge diffusion current
           *Ve_[4],                // covariant electric charge diffusion current
           *Je[4],                 // electric charge current
           *ns,                    // strangeness density
           *Vs[4],                 // strangeness diffusion current
           *Vs_[4],                // covariant strangeness diffusion current
           *Js[4],                 // strangeness current
           *n5,                    // axial charge density
           *V5[4],                 // axial charge diffusion current
           *V5_[4],                // covariant axial charge diffusion current
           *J5[4],                 // axial charge current
           *bulk,                  // bulk pressure
           *shear[4][4],           // shear stress tensor
           *stress[4][4],          // shear stress tensor in mixed indices
           *vorticity[4][4],       // vorticity tensor
           *vorticity_vector[4],   // vorticity vector
           *theta,                 // expansion scalar
           *E[4],                  // electric field 
           *B[4],                  // magnetic field
           *Es[4],                 // spectator electric field
           *Bs[4];                 // spectator magnetic field


    // Tensors   
    double *TT[4][4],              // fluid energy-momentum tensor
           *TTem[4][4],            // electromagnetic energy-momentum tensor
           *FF[4][4],              // electromagnetic field tensor
           *GG[4][4],              // dual electromagnetic field tensor
           *FFs[4][4],             // spectator electromagnetic field tensor
           *GGs[4][4];             // dual spectator electromagnetic field tensor
    
    // thermodynamic quantities
    double *p,                     // pressure
           *cs2,                   // speed of sound squared
           *s,                     // entropy density
           *t,                     // temperature
           *mu_b,                  // baryon chemical potential 
           *mu_e,                  // electric chemical potential
           *mu_s,                  // strange chemical potential
           *mu_5;                  // axial chemical potential

    // thermodynamic derivatives
    double *delp_de,               // partial derivative of pressure over energy density
           *delp_dnb,              // partial derivative of pressure over baryon density
           *delp_dne,              // partial derivative of pressure over electric charge density
           *delp_dns,              // partial derivative of pressure over strangeness density
           *delt_de,               // partial derivative of temperature over energy density
           *delt_dnb,              // partial derivative of temperature over baryon density
           *delt_dne,              // partial derivative of temperature over electric charge density
           *delt_dns,              // partial derivative of temperature over strangeness density
           *delmu_b_de,            // partial derivative of baryon chemical potential over energy density
           *delmu_b_dnb,           // partial derivative of baryon chemical potential over baryon density     
           *delmu_b_dne,           // partial derivative of baryon chemical potential over electric charge density
           *delmu_b_dns;           // partial derivative of baryon chemical potential over strangeness density

    // transport coefficients
    double *zeta_bulk,             // Bulk
            *tau_bulk;             // Bulk Relaxation Time
            
    double *eta_shear,             // Shear 
           *tau_shear;             // Shear Relaxation Time

    double *tau_Vb,                // Baryon Diffusion relaxation time
           *delta_VbVb,            // Baryon Diffusion coefficient
           *sigma_b,               // Baryon Diffusion conductivity
           *kappa_b;               // Baryon Diffusion coefficient

    double *tau_Ve,                // Electric Charge Diffusion relaxation time
           *delta_VeVe,            // Electric Charge Diffusion coefficient
           *sigma_e;               // Electric Charge Diffusion conductivity

    double *tau_V5,                // Anomalous Charge Diffusion relaxation time
           *delta_V5V5;            // Anomalous Charge Diffusion coefficient
    
    // gradients
    double *deltdx[4],             // gradient of temperature
           *deledx[4],             // gradient of energy density
           *delpdx[4],             // gradient of pressure
           *delmu_b_t_dx[4],       // gradient of (baryon chemical potential / temperature)
           *delmu_e_t_dx[4],       // gradient of (electric chemical potential / temperature)
           *delmu_s_t_dx[4],       // gradient of (strange chemical potential / temperature)
           *delmu_5_t_dx[4],       // gradient of (axial chemical potential / temperature)
           *d_iuj[4][4];           // covariant gradient of 4-velocity

    // sph auxiliary variables
    double *_T_[4],                // auxiliary energy-momentum tensor
           *_F_[4],                // auxiliary electromagnetic tensor              
           *_G_[4],                // auxiliary dual electromagnetic tensor
           *_Nb_,                  // auxiliary baryon number density
           *_Ne_,                  // auxiliary electric charge density
           *_Ns_,                  // auxiliary strangeness density
           *_N5_;                  // auxiliary axial charge density

    // M AND F MATRICES for Matrix Coefficients Method
    double *M[4][4], *F[4];                                    // F and M matrices for 4-velocity
    double *F_theta, *M_theta[4];                              // F and M matrices for expansion scalar
    double *F_e, *M_e[4];                                      // F and M matrices for energy density
    double *F_p, *M_p[4];                                      // F and M matrices for pressure
    double *M_Ve[4][4], *F_Ve[4];                              // M and F matrices for electric charge diffusion
    double *M_ne[4], *F_ne;                                    // M and F matrices for electric charge density
    double *M_Vb[4][4], *F_Vb[4];                              // M and F matrices for baryon diffusion
    double *M_nb[4], *F_nb;                                    // M and F matrices for baryon density
    double *M_Vs[4][4], *F_Vs[4];                              // M and F matrices for strangeness diffusion
    double *M_ns[4], *F_ns;                                    // M and F matrices for strangeness density
    double *M_V5[4][4], *F_V5[4];                              // M and F matrices for axial charge diffusion
    double *M_n5[4], *F_n5;                                    // M and F matrices for axial charge density
    double *F_shear[4][4], *M_shear[4][4][4];                  // F and M matrices for shear stress tensor
    double *F_stress[4][4], *M_stress[4][4][4];                // F and M matrices for shear stress tensor in mixed indices   
    double *F_vorticity[4][4], *M_vorticity[4][4][4];          // F and M matrices for vorticity tensor
    double *F_bulk, *M_bulk[4];                                // F and M matrices for bulk pressure
    

    // ELECTROMAGNETIC FIELDS
    double *M_E_F[4][4], *M_B_F[4][4], *M_U_F[4][4];
    double *M_E_G[4][4], *M_B_G[4][4], *M_U_G[4][4];

    // KNUDSEN AND REYNOLDS NUMBERS
    double *Kn_shear, *Re_1_shear, *Kn_bulk, *Re_1_bulk, *Kn_Vb, *Re_1_Vb, *Kn_Ve, *Re_1_Ve, *Kn_V5, *Re_1_V5;

    // Charges
    double N5_charge,                     // total axial charge
           V5_charge,                     // axial diffusion charge  
           Ne_charge,                     // total electric charge
           Ve_charge,                     // electric diffusion charge
           Nb_charge,                     // total baryon charge
           Vb_charge,                     // baryon diffusion charge
           Ns_charge,                     // total strangeness charge
           Vs_charge,                     // strangeness diffusion charge
           E_,                            // total energy
           S;                             // total entropy
    double Nspecific;                     // specific charge 
    double tmax,     // system maximum temperature 
           emax,     // system maximum energy density
           nbmax,   // system maximum baryon density
           mu_b_max, // system maximum baryon chemical potential 
           Re_1_bulk_min,
           Re_1_shear_min, 
           Re_1_bulk_max,
           Re_1_shear_max,
           Kn_bulk_min,
           Kn_shear_min,
           Kn_bulk_max,
           Kn_shear_max;

    double total_internal_energy,
           transverse_momentum_anisotropy,
           transverse_geometry_anisotropy,
           longitudinal_momentum_anisotropy,
           longitudinal_geometry_anisotropy,
           vortices,
           vb_aligment,
           torque[4],
           power;

    // Constructor   
    ParticleSystem(Globals*, EOS*, IC*);
    ParticleSystem(Globals*, EOS*, IC*, Freezeout*);
    void setNu();

    void startDerivativesandGradients();
    void updateQuantites(int, int, double);
    void loadingDynamics(int, int, double);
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


    void setGrids();
    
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

    void getThermo(double *, double *);

    void inversion3x3(double (*M)[3], double (*Minv)[3]);
    void inversion4x4(double (*M)[4], double (*Minv)[4]);
    double delta_ij(int i, int j);
};

#endif // PARTSYS_