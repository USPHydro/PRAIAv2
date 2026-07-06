#include "particle.h"

Particle::Particle(Globals* globals){

    // Initializing the Dynamics
    
    for(int ii = 0; ii < 4; ii++){
        dx[ii] = new double[globals->rkn + 1];
        du[ii] = new double[globals->rkn + 1];
    }
    
    de   = new double[globals->rkn + 1];
    dd   = new double[globals->rkn + 1];
    dbulk = new double[globals->rkn + 1];

    for(int ii = 0; ii < 4; ii++){
        for(int ij = 0; ij < 4; ij++){
            dshear[ii][ij] = new double[globals->rkn + 1];
        }
    }

    for(int a = 0; a < 4; a++){
        dcharge_density[a] = new double[globals->rkn + 1];
        for(int ii = 0; ii < 4; ii++){
            dcharge_diffusion[a][ii] = new double[globals->rkn + 1];
        }
    }

    for(int ii = 0; ii < 4; ii++){
        dE[ii] = new double[globals->rkn + 1];
        dB[ii] = new double[globals->rkn + 1];
    }



    for(int i = 0; i < globals->rkn+1; i++){
        for(int ii = 0; ii < 4; ii++){
            du[ii][i] = 0.;
            dx[ii][i] = 0.;
        }

        de[i]   = 0.;
        dd[i]   = 0.; 
        dbulk[i] = 0.;

        for(int ii = 0; ii < 4; ii++){
            for(int ij = 0; ij < 4; ij++){
                dshear[ii][ij][i] = 0.;
            }
        }
    
        for(int a = 0; a < 4; a++){
            dcharge_density[a][i] = 0.;
        }
        for(int ii = 0; ii < 4; ii++){
            for(int a = 0; a < 4; a++){
                dcharge_diffusion[a][ii][i] = 0;
            }
            dB[ii][i] = 0;
            dE[ii][i] = 0;
        }
    }

    // Current step
    for(int ii = 0; ii < 4; ii++){
        x[ii] = 0;
        u[ii] = 0;
        deltdx[ii] = 0;
        deledx[ii] = 0;
        for(int a = 0; a < 4; a++){
            charge_diffusion[a][ii] = 0;
            _charge_diffusion[a][ii] = 0;
        }
        E[ii] = 0;
        B[ii] = 0;
        Es[ii] = 0;
        Bs[ii] = 0;

        for(int ij = 0; ij < 4; ij++){
            shear[ii][ij] = 0.;
        }
    }

	e     = 0;
    d     = 0;
    bulk  = 0;
    for(int a = 0; a < 4; a++){
        charge_density[a] = 0;
        _charge_density[a] = 0;
    }
    nu    = 0;

	// Previous Step
    for(int ii = 0; ii < 4; ii++){
        _x[ii] = 0;
        _u[ii] = 0;
        _deltdx[ii] = 0;
        _deledx[ii] = 0;
        for(int a = 0; a < 4; a++){
            _charge_diffusion[a][ii] = 0;
        }
        _E[ii] = 0;
        _B[ii] = 0;
        _Es[ii] = 0;
        _Bs[ii] = 0;
        for(int ij = 0; ij < 4; ij++){
            _shear[ii][ij] = 0.;
        }
    }

    _e     = 0;
    _d     = 0;
    _bulk  = 0;
    for(int a = 0; a < 4; a++){
        _charge_density[a] = 0;
    }
    _nu    = 0;
}; 
