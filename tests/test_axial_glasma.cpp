// Random field of axial_initial_mode = 3: variance, correlation (arXiv:1708.08625, Eq. 5.3), net charge (Eq. 5.4)
// and saturation scale.
#include "axial_glasma.h"

#include <cmath>
#include <cstdio>

static int failures = 0;

static void check(const char *name, double value, double expected, double tolerance){
    const bool ok = std::fabs(value - expected) <= tolerance;
    std::printf("%-46s %10.5f  expected %10.5f +- %.4f  %s\n", name, value, expected, tolerance, ok ? "OK" : "FAIL");
    if(!ok) failures++;
}

int main(){
    const double hbarc = 0.1973269804, pi = std::acos(-1.);

    // Saturation scale: Q_s^3 = C_F g^2/N_c^2 e tau0 for 1/Q_s < tau0, and e = N_c^2/(C_F g^2) Q_s^4 otherwise
    {
        const AxialGlasma glasma(0.8, 0.3, 1);
        double t;
        const double e = 9.2/hbarc, qs = glasma.saturationScale(e, t);
        check("Q_s (GeV), e = 9.2 GeV/fm^3 at 0.8 fm", qs*hbarc, 0.54295, 1e-4);
        check("time (fm)", t, 1./qs, 1e-12);
        check("e_g t/(e tau0)", 9./(4./3.*4.*pi*0.3)*std::pow(qs, 4)*t/(e*0.8), 1., 1e-10);
        const double e_limit = 9./(4./3.*4.*pi*0.3)*std::pow(0.8, -4);     // 1/Q_s = tau0
        double t1, t2;
        check("Q_s is continuous at 1/Q_s = tau0", glasma.saturationScale(e_limit*(1. + 1e-9), t1)
              - glasma.saturationScale(e_limit*(1. - 1e-9), t2), 0., 1e-6);
    }

    // Statistics over many points and seeds
    for(double qs_gev : {0.35, 0.55, 0.8}){
        const double qs = qs_gev/hbarc, r[4] = {0.5/qs, 1./qs, 2./qs, 3./qs};
        double mean = 0., variance = 0., pair[4] = {0., 0., 0., 0.}, net2 = 0.;
        const int seeds = 40, n = 40;
        const double step = 0.5/qs, area = n*n*step*step;
        for(int seed = 1; seed <= seeds; seed++){
            const AxialGlasma glasma(0.8, 0.3, seed);
            double net = 0.;
            #pragma omp parallel for reduction(+:mean,variance,net) reduction(+:pair[:4])
            for(int i = 0; i < n; i++) for(int j = 0; j < n; j++){
                const double x = (i - 0.5*n)*step, y = (j - 0.5*n)*step, a = glasma.field(x, y, qs);
                mean += a; variance += a*a; net += a*step*step;
                for(int k = 0; k < 4; k++) pair[k] += a*glasma.field(x + 0.6*r[k], y + 0.8*r[k], qs);
            }
            net2 += net*net;
        }
        const double count = double(seeds)*n*n;
        std::printf("Q_s = %.2f GeV\n", qs_gev);
        check("  mean", mean/count, 0., 0.02);
        check("  variance", variance/count, 1., 0.03);
        const char *names[4] = {"  correlation at 0.5/Q_s", "  correlation at 1/Q_s", "  correlation at 2/Q_s",
                                "  correlation at 3/Q_s"};
        for(int k = 0; k < 4; k++) check(names[k], pair[k]/count, AxialGlasma::correlation(r[k]*qs), 0.03);
        // Eq. 5.4: <N^2> Q_s^2/S = kappa/(2 pi^2 N_c^2) * 8 pi^2 (N_c^2 - 1)/3, kappa = pi (44 ln 2 - 27 ln 3)
        const double kappa = pi*(44.*std::log(2.) - 27.*std::log(3.));
        check("  net charge squared, times Q_s^2/area", net2/seeds*qs*qs/area, kappa/18.*8.*8./3., 1.4);
    }

    // The same seed gives the same field, another seed gives another
    const AxialGlasma a(0.8, 0.3, 5), b(0.8, 0.3, 5), c(0.8, 0.3, 6);
    check("same seed", a.field(1.3, -40.2, 2.5) - b.field(1.3, -40.2, 2.5), 0., 0.);
    if(a.field(1.3, 0.2, 2.5) == c.field(1.3, 0.2, 2.5)){ std::printf("seed has no effect  FAIL\n"); failures++; }

    std::printf(failures ? "%d checks FAILED\n" : "All checks OK\n", failures);
    return failures ? 1 : 0;
}
