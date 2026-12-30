// Equations of state with all charges, eos = 4 and, if a table is given, eos = 3:
//   test_eos_charges [table of EoS_Q5]
//
// 1. eos = 4: (T, mu) -> (e, n) -> (T, mu), against the pressure of the massless gas.
// 2. The derivatives against finite differences.
// 3. The Gibbs-Duhem relation, dp = s dT + sum_X n_X dmu_X, for changes of e and of each density.
//    This ties dp/dn_Q and dp/dn_5 to the chemical potentials in the same way as dp/dn_B.

#include "eos2d.h"
#include "globals.h"
#include "massless_gas.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

namespace {
    unsigned long long seed = 88172645463325252ULL;
    double uniform(double a, double b){
        seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17;
        return a + (b - a)*double(seed >> 11)/9007199254740992.;
    }
    const int X[3] = {0, 1, 3};              // B, Q, 5
    int failures = 0;
    void check(const std::string &name, double value, double limit){
        const bool ok = value <= limit;
        if(!ok) failures++;
        std::cout << (ok ? "ok      " : "FAILED  ") << name << ": " << value << " (limit " << limit << ")\n";
    }
    double percentile(std::vector<double> v, double q){
        std::sort(v.begin(), v.end());
        return v.empty() ? NAN : v[std::min(v.size() - 1, size_t(q*double(v.size())))];
    }
}

// Errors of the derivatives at (e, n), in units of the temperature
static void derivatives(EOS &eos, double e, const double (&n)[4], double step, double &finite, double (&gibbs)[4]){
    EosState o, a, b;
    eos.getState(e, n, o);
    const double T = o.T, T3 = T*T*T;
    finite = 0.;

    for(int k = 0; k < 4; k++){              // k = 0: e, k = 1, 2, 3: n_B, n_Q, n_5
        const double h = step*(k == 0 ? e : T3);
        double na[4], nb[4], ea = e, eb = e;
        for(int c = 0; c < 4; c++) na[c] = nb[c] = n[c];
        if(k == 0){ ea += h; eb -= h; } else { na[X[k-1]] += h; nb[X[k-1]] -= h; }
        eos.getState(ea, na, a);
        eos.getState(eb, nb, b);

        const double unit = k == 0 ? T*T3 : T3,      // e or n in units of T
                     dp = k == 0 ? o.dp_de : o.dp_dn[X[k-1]], dT = k == 0 ? o.dT_de : o.dT_dn[X[k-1]];
        double sum = o.s*dT;
        finite = std::max(finite, fabs((a.p - b.p)/(2.*h) - dp)*unit/(T*T3));
        finite = std::max(finite, fabs((a.T - b.T)/(2.*h) - dT)*unit/T);
        for(int c = 0; c < 3; c++){
            const double dmu = k == 0 ? o.dmu_de[X[c]] : o.dmu_dn[X[c]][X[k-1]];
            finite = std::max(finite, fabs((a.mu[X[c]] - b.mu[X[c]])/(2.*h) - dmu)*unit/T);
            sum += n[X[c]]*dmu;
        }
        gibbs[k] = fabs(sum - dp)*unit/(T*T3);
    }
}

int main(int argc, char **argv){
    {
        EOS eos("", 4);
        const MasslessGas gas(g1);
        double worst = 0., finite = 0., gibbs = 0., entropy = 0.;
        for(int k = 0; k < 20000; k++){
            const double T = uniform(0.05, 0.8)/hbarc;
            const double x[4] = {T, uniform(-4., 4.)*T, uniform(-3., 3.)*T, uniform(-3., 3.)*T};
            double p, d[4], H[4][4];
            gas.pressure(x, p, d, H);
            const double n[4] = {d[1], d[2], 0., d[3]}, e = 3.*p;
            EosState o;
            eos.getState(e, n, o);
            worst = std::max(worst, fabs(o.T/T - 1.));
            for(int a = 0; a < 3; a++) worst = std::max(worst, fabs(o.mu[X[a]] - x[a+1])/T);
            entropy = std::max(entropy, fabs(o.s/d[0] - 1.));
            if(k%10 == 0){
                double f, g[4];
                derivatives(eos, e, n, 1e-4, f, g);
                finite = std::max(finite, f);
                for(double gk : g) gibbs = std::max(gibbs, gk);
            }
        }
        std::cout << "eos = 4\n";
        check("T and mu recovered, largest error/T", worst, 1e-9);
        check("entropy density, largest relative error", entropy, 1e-9);
        check("derivatives against finite differences", finite, 1e-4);
        check("Gibbs-Duhem relation", gibbs, 1e-9);
    }

    if(argc > 1){
        EOS eos(argv[1], 3);
        std::vector<double> finite, gibbs[4];
        for(int k = 0; k < 100000; k++){
            // e between 0.3 and 60 GeV/fm^3, densities of the order of those of a collision
            const double e = 0.3*exp(uniform(0., log(200.)))/hbarc, e34 = pow(e, 0.75);
            const double n[4] = {uniform(-0.06, 0.06)*e34, uniform(-0.03, 0.03)*e34, 0., uniform(-0.06, 0.06)*e34};
            EosState o;
            eos.getState(e, n, o);
            if(o.fit_BQ < 1. || o.fit_5 < 1.) continue;
            double f, g[4];
            derivatives(eos, e, n, 1e-7, f, g);
            finite.push_back(f);
            for(int c = 0; c < 4; c++) gibbs[c].push_back(g[c]);
        }
        std::cout << "\neos = 3, " << finite.size() << " points inside of the domain\n";
        check("derivatives against finite differences, median", percentile(finite, 0.5), 1e-5);
        // The slopes of a linear interpolation are those of the middle of the cell, so the error here is about
        // half a cell times the curvature: a few percent, the same for the three charges.
        const char *name[4] = {"dp/de", "dp/dn_B (over T)", "dp/dn_Q (over T)", "dp/dn_5 (over T)"};
        for(int c = 0; c < 4; c++)
            check(std::string("Gibbs-Duhem relation for ") + name[c] + ", 95 %", percentile(gibbs[c], 0.95), 0.1);
    }

    std::cout << (failures ? "\nFAILED\n" : "\nOK\n");
    return failures ? 1 : 0;
}
