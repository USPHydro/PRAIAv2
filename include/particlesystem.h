#ifndef PARTSYS_
#define PARTSYS_

#include "ic.h"
#include "eos2d.h"
#include "switching.h"
#include "charge_diffusion.h"
#include "particle.h"
#include "grid2.h"
#include "globals.h"
#include "field_sph.h"
#include <fstream>
#include <memory>
#include <vector>


class ParticleSystem{
    public:

    Globals* globals;       // global variables
    Particle *startParticle;
    int sph_particle_number;
    std::vector<Particle*> vecParticle;          // particle vector
    std::vector<Nucleon*> vecSpectatorNucleon;        // spectator particle vector
    std::vector<Nucleon*> vecParticipant;      // participant particle vector

    int protons = 0;
    Grid* grid;

    std::unique_ptr<FieldSPH> field_sph; // field_gradient_mode = 1, also holds the vacuum particles

    IC* ic;
    EOS* eos;
    Switching* sw;

    /*  PARTICLE SYSTEM VARIABLES (IN THE FUTURE, ADAPT FOR KOKKOS)*/

    // Metric Tensors
    double g[4][4]; // contravariant metric tensor
    double g_[4][4]; // covariant metric tensor

    // derivatives
    double *du[4],                 // derivative of 4-velocity
           *dx[4],                 // derivative of position
           *de,                    // derivative of energy density
           *dd,                    // derivative of specific volume
           *dcharge_density[4],            // derivative of charge densities (B, Q, S, 5)
           *dcharge_diffusion[4][4],       // derivative of charge diffusion currents (B, Q, S, 5)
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
           *charge_density[4],             // charge densities (B, Q, S, 5)
           *charge_diffusion[4][4],        // charge diffusion currents (B, Q, S, 5)
           *charge_diffusion_cov[4][4],    // covariant charge diffusion currents (B, Q, S, 5)
           *charge_current[4][4],          // charge currents (B, Q, S, 5)
           *bulk,                  // bulk pressure
           *shear[4][4],           // shear tensor
           *stress[4][4],          // stress tensor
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
           *xi,                    // correlation length
           *s,                     // entropy density
           *t,                     // temperature
           *chemical_potential[4], // chemical potentials (B, Q, S, 5)
           *eos_fit_BQ,            // eos = 3: part of n_B and n_Q that fits in the table,
           *eos_fit_5;             // and part of n_5

    // thermodynamic derivatives
    double *delp_de,               // partial derivative of pressure over energy density
           *delp_dcharge_density[4],       // partial derivative of pressure over charge densities (B, Q, S, 5)
           *delt_de,               // partial derivative of temperature over energy density
           *delt_dcharge_density[4],       // partial derivative of temperature over charge densities (B, Q, S, 5)
           *delchemical_potential_de[4],   // partial derivative of chemical potentials over energy density
           *delchemical_potential_dcharge_density[4][4]; // partial derivatives over charge densities

    // alpha_X = mu_X/T and its thermodynamic derivatives (B, Q, S, 5)
    double *chemical_potential_t[4],
           *delchemical_potential_t_de[4],
           *delchemical_potential_t_dcharge_density[4][4]; // [X][Z] = d alpha_X/d n_Z

    // transport coefficients
    double *zeta_bulk,             // Bulk
            *tau_bulk;             // Bulk Relaxation Time
            
    double *eta_shear,             // Shear 
           *tau_shear;             // Shear Relaxation Time

    double *tau_charge_diffusion[4],       // charge diffusion relaxation times (B, Q, S, 5)
           *delta_charge_diffusion[4];     // charge diffusion coefficients (B, Q, S, 5)

    double *kappa[4][4];           // Charge diffusion transport matrix (B, Q, S, 5)

    double *electric_conductivity[4],   // Electric conductivities for charges (B, Q, S, 5)
           *magnetic_conductivity[4],   // Magnetic conductivities for charges (B, Q, S, 5)
           *vortical_conductivity[4];   // Vortical conductivities for charges (B, Q, S, 5)

    // causality diagnostics of the charge diffusion
    double *diffusion_vd2,             // largest eigenvalue of (kappa/tau_V).dalpha/dn
           *diffusion_vd2_bare,        // the same, before the causal floor of tau_V
           *diffusion_tau_factor;      // factor applied to tau_V by the causal floor
    bool *diffusion_singular,          // R could not be factorized
         *diffusion_kappa_removed;     // kappa set to zero because dalpha/dn <= 0
    bool warned_diffusion_stiff = false,
         warned_diffusion_cold = false,
         warned_diffusion_removed = false;
    std::ofstream diffusion_file;      // <data_path>/diffusion.dat
    std::ofstream eos_domain_file;     // <data_path>/eos_domain.dat
    bool warned_eos_domain = false;
    
    // gradients
    double *deltdx[4],             // gradient of temperature
           *deledx[4],             // gradient of energy density
           *delpdx[4],             // gradient of pressure
           *delchemical_potential_t_dx[4][4], // gradient of (chemical potential / temperature)
           *d_iuj[4][4];           // covariant gradient of 4-velocity

    // sph auxiliary variables
    double *_T_[4],                // auxiliary energy-momentum tensor
           *_F_[4],                // auxiliary electromagnetic tensor              
           *_G_[4],                // auxiliary dual electromagnetic tensor
           *_N_charge[4];          // auxiliary charge densities (B, Q, S, 5)

    // M AND F MATRICES for Matrix Coefficients Method
    double *M[4][4], *F[4];                                    // F and M matrices for 4-velocity
    double *F_theta, *M_theta[4];                              // F and M matrices for expansion scalar
    double *F_e, *M_e[4];                                      // F and M matrices for energy density
    double *F_p, *M_p[4];                                      // F and M matrices for pressure
    double *M_charge_diffusion[4][4][4], *F_charge_diffusion[4][4];  // M and F matrices for charge diffusion
    double *M_charge_density[4][4], *F_charge_density[4];            // M and F matrices for charge densities
    double *F_shear[4][4], *M_shear[4][4][4];                  // F and M matrices for shear stress tensor
    double *F_stress[4][4], *M_stress[4][4][4];                // F and M matrices for shear stress tensor in mixed indices   
    double *F_vorticity[4][4], *M_vorticity[4][4][4];          // F and M matrices for vorticity tensor
    double *F_bulk, *M_bulk[4];                                // F and M matrices for bulk pressure
    

    // ELECTROMAGNETIC FIELDS
    double *M_E_F[4][4], *M_B_F[4][4], *M_U_F[4][4];
    double *M_E_G[4][4], *M_B_G[4][4], *M_U_G[4][4];

    // KNUDSEN AND REYNOLDS NUMBERS
    double *Kn_shear, *Re_1_shear, *Kn_bulk, *Re_1_bulk, *Kn_Vb, *Re_1_Vb, *Kn_Ve, *Re_1_Ve, *Kn_V5, *Re_1_V5;

    // Signed diffusion-current projections on the local total E and B fields.
    double *V_parallel_E[4], *V_parallel_B[4];

    // Charges
    double total_charge[4],               // total charges (B, Q, S, 5)
           total_charge_diffusion[4],     // total charge diffusion currents (B, Q, S, 5)
           E_,                            // total energy
           S;                             // total entropy
    double Nspecific;                     // specific charge 
    double tmax,     // system maximum temperature 
           emax,     // system maximum energy density
           nbmax,   // system maximum baryon density
           chemical_potential_max[4], // system maximum chemical potentials (B, Q, S, 5)
           Re_1_bulk_min,
           Re_1_shear_min, 
           Re_1_bulk_max,
           Re_1_shear_max,
           Kn_bulk_min,
           Kn_shear_min,
           Kn_bulk_max,
           Kn_shear_max,
           Kn_V_min[4],
           Kn_V_max[4],
           Re_1_V_min[4],
           Re_1_V_max[4];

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
    ParticleSystem(Globals*, EOS*, IC*, Switching*);
    void setNu();

    void allocateMemory();
    void updateThermodynamicQuantities(int, int, double);
    void loadRungeKuttaState(int, int, double);
    void computeGradients(int, double);
    void cleanCache(int, int);
    void cleanCacheMatrixMethod1(int);
    void cleanCacheMatrixMethod2(int);
    void update(double, int);
    void evolve(double);

    void loadShearDynamics(int);
    void loadEnergyDensityDynamics(int);
    void loadPressureDynamics(int);
    void loadBulkDynamics(int);
    void loadElectromagneticDynamics(int);
    void loadChargeDynamics(int);
    void checkChargeDiffusion(double, int);
    void checkEosDomain(double);
    void applyCausalFloor(int);
    bool isFrozenOut(int) const;
    int diffusionMatrix(int, double (&)[MAX_CHARGES][MAX_CHARGES]) const;
    void removeAntidiffusion(int);
    void exportDiffusionDiagnostics(double);
    void loadAxialChargeDynamics(int);
    void computeDynamicsDerivatives(int);
    void loadVorticityVector(int);
    void loadSurfaceFields(int);
    void computeDerivatives(int, double);

    void computeFields(int, double);
    void computeSpectatorField(int i);
    void computeConservedCharges(double);
    void initializeElectromagnetism();
    void initializeAxialCharge();
    void initializeCharges();
    void addFieldRates();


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

    void getThermo(double *, double (&)[4]);

    void inversion3x3(double (*M)[3], double (*Minv)[3]);
    void inversion4x4(double (*M)[4], double (*Minv)[4]);
    double delta_ij(int i, int j);

    bool chargeDensityIsOn(int a) const;
    bool chargeDiffusionIsOn(int a) const;
    void loadChemicalPotentialOverT(int);
    void loadChargeTransportCoefficients(int);
};

#endif // PARTSYS_
