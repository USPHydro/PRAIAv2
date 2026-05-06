#ifndef FO_
#define FO_


#include <vector>
#include <string>

#include "particle.hpp"
#include "eos2d.hpp"
#include "globals.hpp"


class Freezeout{
    public:
    double tfo; // GeV
    double efo;
    int nf = 0;
    
    EOS* eos;
    Particle* startParticle;
    std::string fo_output;
    std::vector<double> x0, x1, x2, x3, 
                        u0, u1, u2, u3, 
                        dsigma_0, dsigma_1, dsigma_2, dsigma_3, 
                        nu_sigma,
                        t, p, e, s, cs2,
                        nb, ne, ns, mub, mus, mue, 
                        bulk,
                        shear00, shear11, shear21, shear22, shear31, shear32, shear33,
                        V0b, V1b, V2b, V3b,
                        V0e, V1e, V2e, V3e,
                        V0s, V1s, V2s, V3s,
                        E0, E1, E2, E3,
                        B0, B1, B2, B3;
    Globals* globals;
    Freezeout(Globals*, EOS*, std::vector<Particle*>);
    void FreezeoutCheck();
    void getPoint(Particle*);
    int FreezeoutExport();
};





#endif // FO_