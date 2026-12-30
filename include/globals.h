
#ifndef CONST_
#define CONST_

#include <iostream>
#include <cstdlib>

// pi
const double pi = 3.14159265358979323846264338327950288419716939937510;

// hbar*c
const double hbarc = 0.1973269803877310725946111142021; // GeV·fm

// Fine Structure Constant
const double alpha = 0.0072973525643;

// magnetic permeability
const double mu0 = 4.*pi*alpha;

// QGP Degenerecence
const double	g1 = 2.*(3.*3.-1) + 7.*3.*2.5/2.;
//const double g1 = (16. + 10.5 * 5. / 2.);
const double Nf = 3.;
const double Nc = 3.;
const double sum_q2 = 2./3.,   // u, d, s: soma de q_f^2
             sum_q4 = 2./9.;   // u, d, s: soma de q_f^4
const double C_anomaly = Nc*sum_q2/(2.*pi*pi); // d_mu J_5^mu = C E.B



class Globals{
    public:
    int hydrodynamic_mode = 0,
        system_dynamics_mode = 0,
        bulk_viscosity_mode = 0,
        shear_viscosity_mode = 0,
        baryon_density_mode = 0,
        baryon_diffusion_mode = 0,
        electric_density_mode = 0,
        electric_diffusion_mode = 0,
        strangeness_density_mode = 0,
        strangeness_diffusion_mode = 0,
        axial_density_mode = 0,
        axial_diffusion_mode = 0,
        anomalous_current_mode = 0, // CME, CSE e fonte E.B
        electromagnetic_field_mode = 0,
        nucleon_field_mode = 0,
        reset_velocity = 0,
        backreaction = 1,

        eos = 0,
        integrator = 1,
        switching = 1,
        save_evolution = 0,
        save_evolution_step = 20,
        transport_diagnostics_mode = 0;

    double initial_time = 1.,
           final_time = 10.,
           time_step = 0.1,
           x_min = -10,
           y_min = -10,
           eta_min = -6,
           x_max = 10,
           y_max = 10,
           eta_max = 6,
           tsw = 0.140,
           esw = 0.450,
           energy = 200;

    double hx = 0.1,
           hy = 0.1,
           heta = 0.1; 


    // Eletromagntest
    double sigmaT = 0.2,
           tauvT = 0.2; 

    double sigmaB = 0.;            // sigma^B_Q/T

    // Charge diffusion (B, Q). Dimensionless coefficients.
    int conductivity_mode = 0,     // 0: free sigma^E, 1: sigma^E_X = kappa_XQ/T
        charge_eos_mode = 0;       // 0: mu only from the EoS, 1: linear closure

    double kappa_bb = 0.,          // kappa_XY/T^2, symmetric matrix
           kappa_bq = 0.,
           kappa_qq = 0.;

    int kappa_b_mode = 0;          // 0: kappa_BB = kappa_bb T^2, 1: kinetic
    double kappa_b_coeff = 0.2;    // C_B of the kinetic kappa_BB

    int surface_format = 1;        // 0: 54 columns, 1: 75 columns (vorticity, kappa and tau_V)

    double vd2_max = 0.;           // causal floor of tau_V, 0 turns it off

    // Initial field of the participant protons
    int participant_field_mode = 1;   // 0: point proton + smoothing, 1: Gaussian proton
    double proton_sigma = 0.485,      // width per axis in the proton rest frame (fm), 0.84/sqrt(3)
           field_smearing_t = 0.8,    // spline h in x and y (fm), mode 0
           field_smearing_eta = 0.8;  // spline h in eta, mode 0

    // Derivatives of the electromagnetic field and vacuum particles around the fluid
    int field_gradient_mode = 1,       // 0: symmetric form in both equations, 1: energy-conserving form
        vacuum_field_mode = 0;         // 1: field-only particles around the fluid, hydrodynamic_mode = 1
    double vacuum_radius = 0.,         // transverse radius of the vacuum (fm), 0: automatic
           vacuum_absorb_width = 3.,   // width of the outer layer that absorbs the field (fm)
           vacuum_absorb_rate = 4.;    // absorption rate at the outer boundary (1/fm)

    double tauvT_b = 0.2,          // tau_V = tauvT_X/T
           tauvT_q = 0.2,
           tauvT_5 = 0.2,
           n5_over_s = 0.; // densidade axial inicial, n_5 = n5_over_s*s

    // Initial axial charge (hydrodynamic_mode = 1), see axial_tubes.h and axial_glasma.h
    int axial_initial_mode = 0,        // 0: n5_over_s, 1 and 2: flux tubes with random signs, 3: glasma
        axial_seed = 1;
    double axial_tube_radius = 1.,     // fm
           axial_tube_time = 0.6,      // duration of the color fields (fm), mode 2
           axial_qs2 = 0.,             // Q_s^2 (GeV^2), 0: 1.25 (sqrt(s)/200 GeV)^0.3, modes 1 and 2
           axial_alpha_s = 0.3,        // strong coupling, mode 3
           sigma_nn = 0.;              // inelastic nucleon-nucleon cross section (mb), 0: from sqrt(s)

    double sigmaT_b = 0.,          // sigma^E_B/T
           sigmaB_b = 0.;          // sigma^B_B/T

    double chi_b = 1./3.,          // chi_X/T^2 used by the linear closure
           chi_q = 2./3.;

    void validateChargeDiffusion() const;
    void validateAxialCharge() const;

    double bulk_zeta_over_s_amplitude = 8.*pi/15.,
           eta_shear_over_s = 0.08;

    double K = 1.;
    double K_nb = 1.;

    std::string eos_path = "eos.dat", 
                ic_path = "ic.dat", 
                surface_path = "surf.dat",
                spec_path = "spec.dat",
                data_path = "data";

    Globals(int argc, char** argv);

    // Runge-Kutta Vectors
    int rkn;
    double *rk1, *rk2;



};

//const 

const int even[12][4] = {
    {0, 1, 2, 3},
    {0, 2, 3, 1},
    {0, 3, 1, 2},
    {1, 0, 3, 2},
    {1, 2, 0, 3},
    {1, 3, 2, 0},
    {2, 0, 1, 3},
    {2, 3, 0, 1},
    {2, 1, 3, 0},
    {3, 0, 2, 1},
    {3, 1, 0, 2},
    {3, 2, 1, 0}
};

// odd sequences 
const int odd[12][4] = {
    {0, 1, 3, 2},
    {0, 2, 1, 3},
    {0, 3, 2, 1},
    {1, 0, 2, 3},
    {1, 2, 3, 0},
    {1, 3, 0, 2},
    {2, 0, 3, 1},
    {2, 1, 0, 3},
    {2, 3, 1, 0},
    {3, 0, 1, 2},
    {3, 1, 2, 0},
    {3, 2, 0, 1}
};

#endif // CONST_
