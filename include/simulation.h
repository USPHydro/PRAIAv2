#ifndef SIM_
#define SIM_

#include "particlesystem.h"
#include "eos2d.h"
#include "switching.h"


class Simulation{
    public:
	IC* ic;
    EOS *eos;
	ParticleSystem* partsys;
	Switching* sw;
    Globals* globals;

    Simulation(Globals*, EOS*, Switching*, ParticleSystem*);
    Simulation(Globals*, EOS*, ParticleSystem*);

    void evolve();
    void exportData(int);
    ~Simulation();






};




#endif // SIM_