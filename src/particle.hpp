#ifndef PART_
#define PART_

#include "globals.hpp"

class Particle{
	public:
    Particle* next = NULL;
	
    double  nu, _nu;

    // Current Step
    double x[4], 
           u[4], 
           deltdx[4], 
           deledx[4], 
           e, d, dds, sigma,
           nb, Vb[4],
           ne, Ve[4],
           ns, Vs[4],
           n5, V5[4],
           bulk, shear[4][4],
           E[4], B[4],
           Es[4], Bs[4];

    // Previous Step
    double _x[4], 
           _u[4], 
           _deltdx[4], 
           _deledx[4], 
           _e, _d, _dds, _sigma,
           _nb, _Vb[4],
           _ne, _Ve[4],
           _ns, _Vs[4],
           _n5, _V5[4],
           _bulk, _shear[4][4],
           _E[4], _B[4],
           _Es[4], _Bs[4];

    // Dynamics (Runge-Kutta Vectors)
    double *dx[4], 
           *du[4],
           *de, *dd, *dsigma,
           *dnb, *dVb[4],
           *dne, *dVe[4],
           *dns, *dVs[4],
           *dn5, *dV5[4],
           *dbulk, *dshear[4][4],
            *dE[4], *dB[4];

	// Grid, Index and Freezeout
	int grid1, grid2, grid3;
       int grid = 0;


    double Ex = 0, Ey = 0, Eeta = 0, Bx = 0, By = 0, Beta = 0;
    double dEx = 0, dEy = 0, dEeta = 0;
    double mu_e = 0, mu_5 = 0;
    double _mu_e = 0, _mu_5 = 0;

	int index;
	int fo = 0;

	Particle(Globals*);
};

#endif // PART_