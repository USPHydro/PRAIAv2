#ifndef PART_
#define PART_

#include "globals.h"

class Particle{
	public:
    Particle* next = NULL;
	
    double  nu, _nu;

    // Current Step
    double x[4],            // 4-position
           u[4],            // 4-velocity
           deltdx[4],       // 4-gradient of temperature
           deledx[4],       // 4-gradient of energy density
           e,               // energy density
           d,               // specific volume
           charge_density[4],       // charge densities (B, Q, S, 5)
           charge_diffusion[4][4],  // charge diffusion currents (B, Q, S, 5)
           bulk,            // bulk pressure
           shear[4][4],     // shear tensor
           E[4],            // electric field
           B[4],            // magnetic field
           Es[4],           // special electric field
           Bs[4];           // special magnetic field

    // Previous Step
    double _x[4],           // 4-position
           _u[4],           // 4-velocity
           _deltdx[4],      // 4-gradient of temperature
           _deledx[4],      // 4-gradient of energy density
           _e,              // energy density
           _d,              // specific volume
           _charge_density[4],       // charge densities from previous step (B, Q, S, 5)
           _charge_diffusion[4][4],  // charge diffusion currents from previous step (B, Q, S, 5)
           _bulk,           // bulk pressure
           _shear[4][4],    // shear tensor
           _E[4],           // electric field
           _B[4],           // magnetic field
           _Es[4],          // special electric field
           _Bs[4];          // special magnetic field

    // Dynamics (Runge-Kutta Vectors)
    double *dx[4],          // 4-position derivative
           *du[4],          // 4-velocity derivative
           *de,             // energy density derivative
           *dd,             // specific volume derivative
           *dcharge_density[4],       // charge density derivatives (B, Q, S, 5)
           *dcharge_diffusion[4][4],  // charge diffusion current derivatives (B, Q, S, 5)
           *dbulk,          // bulk pressure derivative
           *dshear[4][4],   // shear tensor derivative
           *dE[4],          // electric field derivative
           *dB[4];          // magnetic field derivative

    double Ex = 0, Ey = 0, Eeta = 0, Bx = 0, By = 0, Beta = 0;

    // Fields written only to the freeze-out surface, at the current and at the previous step (_)
    double thermal_vorticity[6] = {},      // covariant, components 01, 02, 03, 12, 13, 23
           kinematic_vorticity[6] = {},    // covariant, same order
           vorticity_vector[4] = {},       // contravariant
           kappa[3] = {},                  // BB, BQ, QQ
           tau_charge_diffusion[2] = {};   // B, Q, with the causal floor
    double _thermal_vorticity[6] = {},
           _kinematic_vorticity[6] = {},
           _vorticity_vector[4] = {},
           _kappa[3] = {},
           _tau_charge_diffusion[2] = {};

    double chemical_potential[4] = {0, 0, 0, 0};
    double _chemical_potential[4] = {0, 0, 0, 0};
    
    int index;
    int sw = 0;
    double sw_aux = 0;      // position of the freeze-out crossing inside the step, from 0 to 1

    Particle(Globals*);
};

#endif // PART_
