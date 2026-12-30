#ifndef SWITCHING_
#define SWITCHING_


#include <vector>
#include <string>

#include "particle.h"
#include "eos2d.h"
#include "globals.h"


class Switching{
    public:
    double tsw; // GeV
    double esw;
    int nf = 0;
    
    EOS* eos;
    Particle* startParticle;
    std::string sw_output;
    std::vector<double> x0, x1, x2, x3, 
                        u0, u1, u2, u3, 
                        dsigma_0, dsigma_1, dsigma_2, dsigma_3, 
                        nu_sigma,
                        t, p, e, s, cs2,
                        bulk,
                        shear00, shear11, shear21, shear22, shear31, shear32, shear33,
                        E0, E1, E2, E3,
                        B0, B1, B2, B3;
    std::vector<double> charge_density[4],
                        charge_diffusion[4][4],
                        chemical_potential[4];
    std::vector<double> thermal_vorticity[6],
                        kinematic_vorticity[6],
                        vorticity_vector[4],
                        kappa[3],
                        tau_charge_diffusion[2];
    Globals* globals;
    Switching(Globals*, EOS*, std::vector<Particle*>);
    void findInitialSwitching(const std::vector<Particle*>&);
    void SwitchingCheck();
    void getPoint(Particle*);
    int SwitchingExport();
};





#endif // SWITCHING_
