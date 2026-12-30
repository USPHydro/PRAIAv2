#ifndef AXIAL_TUBES_
#define AXIAL_TUBES_

// Initial axial charge made by the gluon fields before the hydrodynamics (axial_initial_mode = 1 and 2).
//
// Each collision between two nucleons makes a flux tube of radius rho, with parallel color fields E and B of
// strength Q_s^2/g and a random sign of E.B. The anomaly then makes n_5 at the rate +- Q_s^4/(8 pi^2) for each
// flavor (arXiv:1711.02496, Eq. 22 and 23, with one tube per collision), so that
//     dN_5/deta = +- N_f pi rho^2 Q_s^4/(8 pi^2) int_0^tau0 dtau tau f(tau)        (sum over u, d and s)
//     mode 1: f = exp(-Q_s tau)               the fields last 1/Q_s
//     mode 2: f = 1 up to axial_tube_time     the estimate of arXiv:1711.02496
// The charge has a Gaussian profile in x and y with width rho/2, whose area is that of the tube.
//
// This is a model of the initial condition, not of the fluid. It only reads the file of the nucleons, so that
// it can move to the generator of the initial conditions.

#include "globals.h"
#include <vector>

struct AxialTube{
    double x, y;     // middle point of the two nucleons (fm)
    int sign;
};

class AxialTubes{
    public:
    std::vector<AxialTube> tubes;
    double charge;      // |dN_5/deta| of a tube
    double qs2;         // GeV^2
    double sigma_nn;    // inelastic nucleon-nucleon cross section (mb)
    double eta_beam;    // the tubes go from one beam to the other

    explicit AxialTubes(const Globals &globals);

    // J_5^tau at the initial time (fm^-3)
    double current(double x, double y, double eta) const;

    // x, y and sign of each tube
    void save(const std::string &path) const;

    private:
    double tau0, width;
};

#endif // AXIAL_TUBES_
