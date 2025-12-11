#ifndef SIM_
#define SIM_

#include "particlesystem.hpp"
#include "eos2d.hpp"
#include "freezeout.hpp"


class Simulation{
    public:
	IC* ic;
    EOS *eos;
	ParticleSystem* partsys;
	Freezeout* fo;
    Globals* globals;

    Simulation(Globals*, EOS*, Freezeout*, ParticleSystem*);
    Simulation(Globals*, EOS*, ParticleSystem*);

    void evolve();
    void exportData(int);
    ~Simulation();






};




#endif // SIM_