// Tabela de v_d^2 = (kappa_BB/tau_V) dalpha_B/dn_B do kappa_BB cinético em (e, n_B), com eos = 2,
// kappa_b_coeff = tauvt_b e sem o piso causal. Neste caso v_d^2 não depende de C_B.
//
// Uso: eos_vd2_table <eos_path>          resumo por faixa de T e varredura da transição em alpha
//      eos_vd2_table <eos_path> <arquivo> grava também e n_B T mu_B/T dalpha/dn kappa/C vd2
#include "charge_diffusion.h"
#include "eos2d.h"
#include "globals.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

struct State { double e, n, T, P, alpha, dalpha_dn, kappa, vd2; };

static State evaluate(EOS &eos, double e, double n){
    double p, s, t, mu, dpde, dpdn, dtde, dtdn, dmude, dmudn, cs2, xi;
    eos.getValues(e, n, &p, &s, &t, &mu, &dpde, &dpdn, &dtde, &dtdn, &dmude, &dmudn, &cs2, &xi);
    State x;
    x.e = e; x.n = n; x.T = t; x.P = p;
    x.alpha = mu/(t + 1e-16);
    x.dalpha_dn = dmudn/(t + 1e-16) - mu/t/t*dtdn;
    x.kappa = kineticKappa(1., t, n, x.alpha, x.dalpha_dn, e + p);
    x.vd2 = x.kappa*t*x.dalpha_dn; // tau_V = 1/T
    return x;
}

int main(int argc, char **argv){
    if(argc < 2){ fprintf(stderr, "uso: %s <eos_path> [arquivo]\n", argv[0]); return 1; }
    EOS eos(argv[1], 2);
    FILE *out = argc > 2 ? fopen(argv[2], "w") : nullptr;
    if(out) fprintf(out, "# e[GeV/fm3] n_B[fm-3] T[GeV] mu_B/T dalpha/dn[fm3] kappa/C[fm-2] vd2\n");

    // Pontos da grade da EoS deslocados de meia célula, onde a interpolação é usada
    const double edges[] = {0., 0.05, 0.08, 0.1, 0.12, 0.14, 0.16, 0.2, 0.3, 1e9};
    const int bins = 9;
    long count[bins] = {}, above[bins] = {}, negative[bins] = {}, clipped[bins] = {};
    double top[bins];
    std::fill(top, top + bins, -1e300);
    State worst[bins] = {};

    for(int k = 0; k < 7; k++)
        for(int a = 0; a + 1 < eos.e_n[k]; a++){
            const double e = eos.e_min[k] + (a + 0.5)*eos.de[k];
            bool finer = false; // já coberto pela tabela seguinte, que getValues prefere
            for(int q = k + 1; q < 7; q++) finer = finer || (e >= eos.e_min[q] && e <= eos.e_max[q]);
            if(finer) continue;
            for(int b = 0; b + 1 < eos.n_n[k]; b++){
                const State x = evaluate(eos, e, eos.n_min[k] + (b + 0.5)*eos.dn[k]);
                int bin = 0;
                while(bin < bins - 1 && x.T*hbarc >= edges[bin+1]) bin++;
                count[bin]++;
                if(!(x.vd2 < 1.)) above[bin]++;
                if(!(x.dalpha_dn > 0.)) negative[bin]++;
                if(x.kappa <= 0.) clipped[bin]++;
                if(x.vd2 > top[bin]){ top[bin] = x.vd2; worst[bin] = x; }
                if(out) fprintf(out, "%g %g %g %g %g %g %g\n", e*hbarc, x.n, x.T*hbarc, x.alpha, x.dalpha_dn, x.kappa, x.vd2);
            }
        }
    if(out) fclose(out);

    printf("%-14s %9s %9s %11s %9s %10s   ponto do maximo (e[GeV/fm3], n_B, mu_B/T)\n",
           "T [GeV]", "pontos", "vd2>=1", "dadn<=0", "kappa=0", "vd2 max");
    for(int b = 0; b < bins; b++)
        if(count[b])
            printf("%.2f - %-7.4g %9ld %9ld %11ld %9ld %10.4g   %.4g, %.4g, %.4g\n", edges[b], std::min(edges[b+1], 9.99),
                   count[b], above[b], negative[b], clipped[b], top[b], worst[b].e*hbarc, worst[b].n, worst[b].alpha);

    // Continuidade em |mu_B|/T = KINETIC_KAPPA_SMALL_ALPHA
    printf("\ntransicao: razao entre o limite de alpha pequeno e a expressao com coth, em alpha = %g\n", KINETIC_KAPPA_SMALL_ALPHA);
    for(double eg : {0.001, 0.005, 0.02, 0.05, 0.1, 0.2, 0.5, 1., 2., 5., 10., 30., 100.}){
        const double e = eg/hbarc;
        double lo = 0., hi = 1e-7;
        while(evaluate(eos, e, hi).alpha < KINETIC_KAPPA_SMALL_ALPHA && hi < 10.) hi *= 2.;
        for(int it = 0; it < 200; it++){
            const double mid = 0.5*(lo + hi);
            (evaluate(eos, e, mid).alpha < KINETIC_KAPPA_SMALL_ALPHA ? lo : hi) = mid;
        }
        const State x = evaluate(eos, e, hi);
        const double below = 1./x.T/(3.*x.dalpha_dn),
                     over = kineticKappa(1., x.T, x.n, std::max(x.alpha, KINETIC_KAPPA_SMALL_ALPHA), x.dalpha_dn, e + x.P);
        printf("e = %7.3f GeV/fm3  T = %.4f GeV  n_B = %.3e  alpha = %.5f  dalpha/dn = %.4g  razao = %.6f\n",
               eg, x.T*hbarc, x.n, x.alpha, x.dalpha_dn, below/over);
    }
    return 0;
}
