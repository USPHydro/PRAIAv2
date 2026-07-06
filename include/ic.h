#ifndef IC_
#define IC_

#include <string>
#include <vector>
#include "particle.h"
#include "nucleon.h"
#include "eos2d.h"
#include "globals.h"

class IC{
	public:
    std::vector<Particle*> vecParticle;
    std::vector<Nucleon*> vecSpectatorNucleon;
    std::vector<Nucleon*> vecParticipant;
    int protons = 0;
    Globals* globals;
    EOS* eos;
    IC(Globals*, EOS*);
    ~IC();
    void hydrodynamic_mode0();
    void hydrodynamic_mode1();
    //void hydrodynamic_mode2();
    void initializeNucleons();
};

#endif // IC_