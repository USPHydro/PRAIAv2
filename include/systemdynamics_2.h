#ifndef SYSTEMDYNAMICS_2_
#define SYSTEMDYNAMICS_2_

#include "particlesystem.h"

struct MatrixIndex2 {
    int size = 0;

    int De = -1;
    int Du[4] = {-1, -1, -1, -1};

    int Dcharge_density[4] = {-1, -1, -1, -1};
    int Dcharge_diffusion[4][4];

    int Dbulk = -1;
    int Dshear[4][4];

    int theta = -1;
    int sigma[4][4];
    int omega[4][4];
    int omega_vec[4] = {-1, -1, -1, -1};

    MatrixIndex2();
};

void buildMatrixIndex2(Globals* globals, MatrixIndex2* idx);

void loadDynamics2(ParticleSystem* ps, int i);

#endif // SYSTEMDYNAMICS_2_
