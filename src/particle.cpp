#include "particle.hpp"

Particle::Particle(Globals* globals){

    // Initializing the Dynamics
    
    for(int ii = 0; ii < 4; ii++){
        dx[ii] = new double[globals->rkn + 1];
        du[ii] = new double[globals->rkn + 1];
    }
    
    de   = new double[globals->rkn + 1];
    dnb = new double[globals->rkn + 1];
    dd   = new double[globals->rkn + 1];
    dsigma = new double[globals->rkn + 1];
    dbulk = new double[globals->rkn + 1];

    for(int ii = 0; ii < 4; ii++){
        for(int ij = 0; ij < 4; ij++){
            dshear[ii][ij] = new double[globals->rkn + 1];
        }
    }

    dnb = new double[globals->rkn + 1];
    dne = new double[globals->rkn + 1];
    dns = new double[globals->rkn + 1];
    dn5 = new double[globals->rkn + 1];
    for(int ii = 0; ii < 4; ii++){
        dVb[ii] = new double[globals->rkn + 1];
        dVe[ii] = new double[globals->rkn + 1];
        dVs[ii] = new double[globals->rkn + 1];
        dV5[ii] = new double[globals->rkn + 1];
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
        dsigma[i]   = 0.;   
        dnb[i] = 0.;
        dbulk[i] = 0.;

        for(int ii = 0; ii < 4; ii++){
            for(int ij = 0; ij < 4; ij++){
                dshear[ii][ij][i] = 0.;
            }
        }
    
        dnb[i] = 0.;
        dne[i] = 0.;
        dns[i] = 0.;
        dn5[i] = 0.;
        for(int ii = 0; ii < 4; ii++){
            dVe[ii][i] = 0;
            dV5[ii][i] = 0;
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
        Vb[ii] = 0;
        Ve[ii] = 0;
        Vs[ii] = 0;
        V5[ii] = 0;
        E[ii] = 0;
        B[ii] = 0;
        Es[ii] = 0;
        Bs[ii] = 0;

        for(int ij = 0; ij < 4; ij++){
            shear[ii][ij] = 0.;
        }
    }

	e     = 0;
    dds   = 0;
    d     = 0;
    sigma = 0;
    bulk  = 0;
    nb    = 0;
    ne    = 0;
    ns    = 0;
    n5    = 0;
    nu    = 0;

	// Previous Step
    for(int ii = 0; ii < 4; ii++){
        _x[ii] = 0;
        _u[ii] = 0;
        _deltdx[ii] = 0;
        _deledx[ii] = 0;
        _Vb[ii] = 0;
        _Ve[ii] = 0;
        _Vs[ii] = 0;
        _V5[ii] = 0;
        _E[ii] = 0;
        _B[ii] = 0;
        _Es[ii] = 0;
        _Bs[ii] = 0;
        for(int ij = 0; ij < 4; ij++){
            _shear[ii][ij] = 0.;
        }
    }

	_e     = 0;
    _dds   = 0;
    _d     = 0;
    _sigma = 0;
    _bulk  = 0;
    _nb    = 0;
    _ne    = 0;
    _ns    = 0;
    _n5    = 0;
    _ne    = 0;
    _nu    = 0;
}; 