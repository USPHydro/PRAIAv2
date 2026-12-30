#include "axial_glasma.h"

#include <algorithm>
#include <cmath>
#include <math.h>

namespace {
    const double PI = 3.14159265358979323846;
    const double NC = 3., NF = 3., CF = 4./3.;

    std::uint64_t mix(std::uint64_t z){      // splitmix64
        z += 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30))*0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27))*0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
}

AxialGlasma::AxialGlasma(double initial_time, double alpha_s, int seed_)
    : tau0(initial_time), g2(4.*PI*alpha_s),
      prefactor(alpha_s*NF*std::sqrt(3./(8.*PI*PI*(NC*NC - 1.)))), seed(mix(static_cast<std::uint64_t>(seed_))){
    buildKernel();
    noise.resize(4*HALF*HALF);
    #pragma omp parallel for
    for(int i = 0; i < 2*HALF; i++) for(int j = 0; j < 2*HALF; j++)
        noise[2*HALF*i + j] = drawWhite(i - HALF, j - HALF);
}

double AxialGlasma::saturationScale(double e, double &time) const {
    const double c = CF*g2/(NC*NC)*std::max(e, 0.);
    const double qs = std::cbrt(c*tau0);
    if(qs*tau0 > 1.){ time = 1./qs; return qs; }
    time = tau0;
    return std::pow(c, 0.25);
}

double AxialGlasma::amplitude(double e) const {
    double t;
    saturationScale(e, t);
    // dN_5/(d^2x deta) = prefactor*e_g*t^2, with e_g = e tau0/t, divided by tau0
    return prefactor*std::max(e, 0.)*t;
}

double AxialGlasma::correlation(double z){
    const double u = NC/(4.*CF)*z*z;
    return u < 1e-6 ? 1. - 2.*u : std::pow(-std::expm1(-u)/u, 4);
}

// w(z) is the Fourier transform of sqrt(P(k)), and P(k) is that of F. P > 0, since F is a sum of Gaussians
void AxialGlasma::buildKernel(){
    const int nk = 1200, nz = 4000, n = static_cast<int>(RANGE/STEP) + 2;
    const double dk = 0.01, dz = 0.01;       // k up to 12 Q_s, z up to 40/Q_s
    std::vector<double> root(nk);
    #pragma omp parallel for
    for(int i = 0; i < nk; i++){
        const double k = (i + 0.5)*dk;
        double sum = 0.;
        for(int m = 0; m < nz; m++){
            const double z = (m + 0.5)*dz;
            sum += z*correlation(z)*j0(k*z);
        }
        root[i] = std::sqrt(std::max(2.*PI*sum*dz, 0.));
    }
    kernel.assign(n, 0.);
    #pragma omp parallel for
    for(int m = 0; m < n; m++){
        double sum = 0.;
        for(int i = 0; i < nk; i++){
            const double k = (i + 0.5)*dk;
            sum += k*root[i]*j0(k*m*STEP);
        }
        kernel[m] = sum*dk/(2.*PI);
    }
}

// Normal number of the site (i, j). It depends only on the seed and on the site
double AxialGlasma::drawWhite(long i, long j) const {
    const std::uint64_t a = mix(seed ^ mix(mix(static_cast<std::uint64_t>(i)) + static_cast<std::uint64_t>(j))),
                        b = mix(a);
    const double u = ((a >> 11) + 0.5)*0x1p-53, v = (b >> 11)*0x1p-53;
    return std::sqrt(-2.*std::log(u))*std::cos(2.*PI*v);
}

double AxialGlasma::white(long i, long j) const {
    if(i >= -HALF && i < HALF && j >= -HALF && j < HALF) return noise[2*HALF*(i + HALF) + j + HALF];
    return drawWhite(i, j);
}

double AxialGlasma::field(double x, double y, double qs) const {
    const double range = RANGE/qs, scale = qs/STEP;
    const long i0 = std::lround(std::ceil((x - range)/CELL)), i1 = std::lround(std::floor((x + range)/CELL)),
               j0_ = std::lround(std::ceil((y - range)/CELL)), j1 = std::lround(std::floor((y + range)/CELL));
    double sum = 0., norm = 0.;
    for(long i = i0; i <= i1; i++) for(long j = j0_; j <= j1; j++){
        const double dx = x - i*CELL, dy = y - j*CELL, s = std::sqrt(dx*dx + dy*dy)*scale;
        const int m = static_cast<int>(s);
        if(m + 1 >= static_cast<int>(kernel.size())) continue;
        const double w = kernel[m] + (s - m)*(kernel[m+1] - kernel[m]);
        sum += w*white(i, j);
        norm += w*w;
    }
    return norm > 0. ? sum/std::sqrt(norm) : 0.;
}

double AxialGlasma::current(double x, double y, double e) const {
    const double e_min = 1e-3;      // fm^-4. Below it Q_s has no meaning, and the charge is negligible
    if(!(e > e_min)) return 0.;
    double t;
    const double qs = saturationScale(e, t);
    return amplitude(e)*field(x, y, qs);
}
