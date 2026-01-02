#ifndef PART_
#define PART_

#include "globals.hpp"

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
           nb,              // baryon density
           Vb[4],           // baryon diffusion current
           ne,              // electric charge density
           Ve[4],           // electric diffusion current
           ns,              // strangeness density
           Vs[4],           // strangeness diffusion current
           n5,              // axial charge density
           V5[4],           // axial diffusion current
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
           _nb,             // baryon density
           _Vb[4],          // baryon diffusion current
           _ne,             // electric charge density
           _Ve[4],          // electric diffusion current
           _ns,             // strangeness density
           _Vs[4],          // strangeness diffusion current
           _n5,             // axial charge density
           _V5[4],          // axial diffusion current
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
           *dnb,            // baryon density derivative
           *dVb[4],         // baryon diffusion current derivative
           *dne,            // electric charge density derivative
           *dVe[4],         // electric diffusion current derivative   
           *dns,            // strangeness density derivative
           *dVs[4],         // strangeness diffusion current derivative
           *dn5,            // axial charge density derivative
           *dV5[4],         // axial diffusion current derivative       
           *dbulk,          // bulk pressure derivative
           *dshear[4][4],   // shear tensor derivative
           *dE[4],          // electric field derivative
           *dB[4];          // magnetic field derivative

    double Ex = 0, Ey = 0, Eeta = 0, Bx = 0, By = 0, Beta = 0;
    double mu_e = 0, mu_5 = 0;
    double _mu_e = 0, _mu_5 = 0;
    
    int index;
    int fo = 0;

    Particle(Globals*);
};

#endif // PART_