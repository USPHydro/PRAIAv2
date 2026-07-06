#ifndef SYSTEMDYNAMICS_3_
#define SYSTEMDYNAMICS_3_

#include "particlesystem.h"

struct MatrixIndex3 {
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

    MatrixIndex3();
};

void buildMatrixIndex3(Globals* globals, MatrixIndex3* idx);

void loadDynamics3(ParticleSystem* ps, int i);

#endif // SYSTEMDYNAMICS_3_
