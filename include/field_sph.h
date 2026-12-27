#ifndef FIELD_SPH_
#define FIELD_SPH_

// Evolution of the electromagnetic field with field_gradient_mode = 1.
//
// Variables: f^i = x0 F^{0i} and g^i = x0 G^{0i}, in Milne coordinates. For each particle (fluid or vacuum)
//     D/Dx0 (f^i/d_f) = (1/d_f) [ curl(g) + d_j(v^j f^i) ] + x0 mu0 J^i/d_f,
//     D/Dx0 (g^i/d_f) = (1/d_f) [ -curl(f) + d_j(v^j g^i) ],
// where d_f = sum_j nu_j W_ij also includes the vacuum particles. The sums are
//     curl(g): symmetric form (A_i/d_i^2 + A_j/d_j^2),    curl(f): difference form (A_j - A_i)/d_i^2,
//     d_j(v^j Q): 1/2 of the symmetric form + 1/2 v_i.grad(Q) + 1/2 Q div(v), the last two as differences.
// The two curls are adjoint, and the v term neither creates nor destroys field energy in the sum over the particles.
//
// Vacuum particles (vacuum_field_mode = 1) fill the space around the fluid. They carry the field only: no current,
// no energy, no pressure. The hydrodynamic equations do not see them.

#include "globals.h"
#include <functional>
#include <vector>

class ParticleSystem;

class FieldSPH{
    public:

    // Initial field at (x, y, eta): returns F10, F20, F30, F31, F32
    using InitialField = std::function<void(double, double, double, double (&)[5])>;

    FieldSPH(Globals*, int fluid_particle_number);

    // Creates the vacuum particles on the lattice of the fluid particles and sets their initial field
    void buildVacuum(const ParticleSystem*, const InitialField&);

    // Rates of the stage rk. Fills expansion, rate_F and rate_G of the fluid particles
    void computeRates(const ParticleSystem*, double x0, int rk);
    void storeIncrements(int rk);   // stores dx and dq of the vacuum at the stage rk
    void advance();                 // adds the Runge-Kutta stages of the vacuum

    int vacuumParticles() const { return N - Nf; }

    std::vector<double> expansion;            // (1/d_f) D d_f/Dx0, for the fluid particles
    std::vector<double> rate_F[3], rate_G[3]; // d_f D(q)/Dx0, without the current

    private:

    Globals* globals;
    int Nf, N;                    // fluid particles and total (fluid + vacuum)
    double h, R = 0.;             // smoothing length and radius of the vacuum

    std::vector<double> nu;       // SPH mass (1 in the fluid, 8 in the coarse vacuum)

    // vacuum: position, velocity and q = (f/d_f, g/d_f)
    std::vector<double> xv[3], vv[3], qv[6];
    std::vector<double> dxv[3][5], dqv[6][5], rate_v[6];

    // copies sorted by cell, for the neighbor loop
    std::vector<double> sx[3], sv[3], sd, snu, sq[6];
    std::vector<int> order, start;
    int nc[3] = {0, 0, 0};
    double origin[3] = {0., 0., 0.};

    void sortParticles(const std::vector<double> (&)[3]);
    void density();
    void smoothVacuumVelocity(int iterations);
    template <class F> void forCells(int s, F&& visit) const;
};

#endif // FIELD_SPH_
