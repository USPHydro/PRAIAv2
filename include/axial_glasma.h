#ifndef AXIAL_GLASMA_
#define AXIAL_GLASMA_

// Initial axial charge from the fluctuations of the glasma (axial_initial_mode = 3), T. Lappi and S. Schlichting,
// arXiv:1708.08625, Eq. 5.3 to 5.7.
//
// The charge per area and rapidity is a random field with zero mean and
//     <dN_5(x) dN_5(y)> = 3 (alpha_s N_f)^2/[8 pi^2 (N_c^2 - 1)] e_g(x) e_g(y) t^4 F(Q_s |x - y|)
//     F(z) = [(1 - exp(-a z^2))/(a z^2)]^4 ,   a = N_c/(4 C_F)
// so its sign changes over a distance of about 1/Q_s. The saturation scale comes from the energy density of the
// glasma, e_g = N_c^2/(C_F g^2) Q_s^4. Two assumptions connect it to the fluid at tau_0:
//     the charge is made up to t = min(1/Q_s, tau_0)
//     from t to tau_0 the energy per area and rapidity is constant, e_g t = e(tau_0) tau_0
// Then Q_s^3 = C_F g^2/N_c^2 e(tau_0) tau_0 for 1/Q_s < tau_0. Nothing depends on sqrt(s), except through e.
//
// This is a model of the initial condition. It only needs e at each point.

#include <cstdint>
#include <vector>

class AxialGlasma{
    public:
    AxialGlasma(double initial_time, double alpha_s, int seed);

    // Saturation scale (1/fm) for the energy density e (fm^-4) at the initial time, and the time t (fm)
    double saturationScale(double e, double &time) const;

    // Typical size of J_5^tau (fm^-3) at the initial time: square root of the variance
    double amplitude(double e) const;

    // Random field with unit variance and correlation F(Q_s r). The same seed gives the same field
    double field(double x, double y, double qs) const;

    // J_5^tau (fm^-3) at the initial time
    double current(double x, double y, double e) const;

    static double correlation(double z);      // F(z)

    private:
    double tau0, g2, prefactor;
    std::uint64_t seed;

    // The field is white noise on a lattice, smoothed by the kernel w(Q_s r) with w*w = F
    static constexpr double CELL = 0.1;       // fm
    static constexpr double RANGE = 6., STEP = 0.01;   // in units of 1/Q_s
    static const int HALF = 300;              // the noise is stored for |x|, |y| < HALF*CELL
    std::vector<double> kernel, noise;

    void buildKernel();
    double white(long i, long j) const;
    double drawWhite(long i, long j) const;
};

#endif // AXIAL_GLASMA_
