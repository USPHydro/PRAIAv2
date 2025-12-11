#ifndef IC_
#define IC_

#include <string>
#include <vector>
#include "particle.hpp"
#include "spectator.hpp"
#include "eos2d.hpp"
#include "globals.hpp"

class IC{
	public:
    std::vector<Particle*> vecParticle;
    std::vector<Spectator*> vecSpectator;
    std::vector<Spectator*> vecParticipant;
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