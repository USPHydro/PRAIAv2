#include "field_sph.h"
#include "particlesystem.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <omp.h>

FieldSPH::FieldSPH(Globals* globals_, int fluid_particle_number){
    globals = globals_;
    Nf = N = fluid_particle_number;
    h = globals->hx;
    nu.assign(N, 1.);
    expansion.assign(Nf, 0.);
    for(int k = 0; k < 3; k++){
        rate_F[k].assign(Nf, 0.);
        rate_G[k].assign(Nf, 0.);
    }
}

// Contiguous ranges of sorted particles in the cells around the particle s
template <class F> void FieldSPH::forCells(int s, F&& visit) const {
    int c[3];
    for(int k = 0; k < 3; k++) c[k] = int((sx[k][s] - origin[k])/(2.*h));
    for(int l = std::max(c[0] - 1, 0); l <= std::min(c[0] + 1, nc[0] - 1); l++)
    for(int m = std::max(c[1] - 1, 0); m <= std::min(c[1] + 1, nc[1] - 1); m++){
        const int row = (l*nc[1] + m)*nc[2];
        visit(start[row + std::max(c[2] - 1, 0)], start[row + std::min(c[2] + 1, nc[2] - 1) + 1]);
    }
}

void FieldSPH::sortParticles(const std::vector<double> (&pos)[3]){
    for(int k = 0; k < 3; k++){
        const auto range = std::minmax_element(pos[k].begin(), pos[k].end());
        origin[k] = *range.first - 1e-6;
        nc[k] = int((*range.second + 1e-6 - origin[k])/(2.*h)) + 1;
    }

    std::vector<int> cell(N);
    start.assign(size_t(nc[0])*nc[1]*nc[2] + 1, 0);
    #pragma omp parallel for
    for(int i = 0; i < N; i++)
        cell[i] = (int((pos[0][i] - origin[0])/(2.*h))*nc[1] + int((pos[1][i] - origin[1])/(2.*h)))*nc[2]
                 + int((pos[2][i] - origin[2])/(2.*h));
    for(int i = 0; i < N; i++) start[cell[i] + 1]++;
    for(size_t c = 1; c < start.size(); c++) start[c] += start[c - 1];

    std::vector<int> next(start.begin(), start.end() - 1);
    order.resize(N);
    for(int i = 0; i < N; i++) order[next[cell[i]]++] = i;

    for(int k = 0; k < 3; k++){ sx[k].resize(N); sv[k].resize(N); }
    snu.resize(N);
    sd.resize(N);
    #pragma omp parallel for
    for(int s = 0; s < N; s++){
        for(int k = 0; k < 3; k++) sx[k][s] = pos[k][order[s]];
        snu[s] = nu[order[s]];
    }
}

// d_f = sum_j nu_j W_ij, with the same kernel as kernel.cpp
void FieldSPH::density(){
    const double norm = 1./(pi*h*h*h);
    #pragma omp parallel for schedule(dynamic, 256)
    for(int s = 0; s < N; s++){
        const double x = sx[0][s], y = sx[1][s], z = sx[2][s], h1 = 1./h;
        const double *X = sx[0].data(), *Y = sx[1].data(), *Z = sx[2].data(), *M = snu.data();
        double sum = 0.;
        forCells(s, [&](int j0, int j1){
            #pragma omp simd reduction(+:sum)
            for(int j = j0; j < j1; j++){
                const double r1 = x - X[j], r2 = y - Y[j], r3 = z - Z[j],
                             q = sqrt(r1*r1 + r2*r2 + r3*r3)*h1, t = 2. - q;
                sum += M[j]*(q < 1. ? 1. - 1.5*q*q + 0.75*q*q*q : (q < 2. ? 0.25*t*t*t : 0.));
            }
        });
        sd[s] = norm*sum;
    }
}

// Velocity of the vacuum: average over the neighbors. The fluid sets the value at the edge and the outer layer
// stays at rest, so the vacuum is pushed by the fluid and the particles do not cross each other.
void FieldSPH::smoothVacuumVelocity(int iterations){
    const double R_fixed = R - 1.;
    std::vector<double> v_new[3];
    for(int k = 0; k < 3; k++) v_new[k] = sv[k];

    for(int it = 0; it < iterations; it++){
        #pragma omp parallel for schedule(dynamic, 256)
        for(int s = 0; s < N; s++){
            if(order[s] < Nf) continue;
            const double x = sx[0][s], y = sx[1][s], z = sx[2][s], h1 = 1./h;
            if(x*x + y*y > R_fixed*R_fixed){
                for(int k = 0; k < 3; k++) v_new[k][s] = 0.;
                continue;
            }
            const double *X = sx[0].data(), *Y = sx[1].data(), *Z = sx[2].data(), *M = snu.data(),
                         *V1 = sv[0].data(), *V2 = sv[1].data(), *V3 = sv[2].data();
            double sum = 0., v1 = 0., v2 = 0., v3 = 0.;
            forCells(s, [&](int j0, int j1){
                #pragma omp simd reduction(+:sum, v1, v2, v3)
                for(int j = j0; j < j1; j++){
                    const double r1 = x - X[j], r2 = y - Y[j], r3 = z - Z[j],
                                 t = 2. - sqrt(r1*r1 + r2*r2 + r3*r3)*h1, w = t > 0. ? M[j]*t*t*t : 0.;
                    sum += w;
                    v1 += w*V1[j];
                    v2 += w*V2[j];
                    v3 += w*V3[j];
                }
            });
            v_new[0][s] = v1/sum;
            v_new[1][s] = v2/sum;
            v_new[2][s] = v3/sum;
        }
        for(int k = 0; k < 3; k++) sv[k] = v_new[k];
    }

    #pragma omp parallel for
    for(int s = 0; s < N; s++)
        if(order[s] >= Nf) for(int k = 0; k < 3; k++) vv[k][order[s] - Nf] = sv[k][s];
}

// Step and origin of the regular lattice of the fluid particles in one direction
static void latticeOf(std::vector<double> c, double &origin, double &step){
    std::sort(c.begin(), c.end());
    std::vector<double> gaps;
    double last = c.front();
    for(double value : c) if(value - last > 1e-2){ gaps.push_back(value - last); last = value; }
    if(gaps.empty()){ std::cerr << "Error: vacuum_field_mode needs a three-dimensional lattice." << std::endl; exit(1); }
    std::nth_element(gaps.begin(), gaps.begin() + gaps.size()/2, gaps.end());
    origin = c.front();
    step = gaps[gaps.size()/2];
    // refines the step with the integer number of cells between the ends
    step = (c.back() - c.front())/std::round((c.back() - c.front())/step);
}

void FieldSPH::buildVacuum(const ParticleSystem* ps, const InitialField& field){
    const double x0 = globals->initial_time;

    double org[3], dL[3], r_max = 0.;
    for(int k = 0; k < 3; k++)
        latticeOf(std::vector<double>(ps->x[k + 1], ps->x[k + 1] + Nf), org[k], dL[k]);

    std::vector<int> cell[3];
    for(int k = 0; k < 3; k++) cell[k].resize(Nf);
    double off_lattice = 0.;
    for(int i = 0; i < Nf; i++){
        r_max = std::max(r_max, std::hypot(ps->x[1][i], ps->x[2][i]));
        for(int k = 0; k < 3; k++){
            cell[k][i] = int(std::lround((ps->x[k + 1][i] - org[k])/dL[k]));
            off_lattice = std::max(off_lattice, fabs(ps->x[k + 1][i] - org[k] - cell[k][i]*dL[k])/dL[k]);
        }
    }
    if(off_lattice > 0.2){
        std::cerr << "Error: vacuum_field_mode = 1 needs the initial particles on a regular lattice (deviation of "
                  << off_lattice << " cells)." << std::endl;
        exit(1);
    }

    // The radius covers the fluid up to final_time, with room for the layer that absorbs the field
    R = globals->vacuum_radius > 0. ? globals->vacuum_radius
                                    : r_max + (globals->final_time - x0) + 1.;

    // Occupation of the lattice. lo is even in x and y to keep the 2x2x2 blocks aligned
    int lo[3], n[3];
    for(int k = 0; k < 2; k++){
        lo[k] = -int(std::ceil((R + org[k])/dL[k]));
        lo[k] -= (lo[k] % 2 != 0);
        n[k] = int((R - org[k])/dL[k]) + 2 - lo[k];
    }
    lo[2] = 0;
    n[2] = *std::max_element(cell[2].begin(), cell[2].end()) + 1;
    for(int k = 0; k < 3; k++) n[k] += n[k] % 2;

    auto id = [&](int a, int b, int c){ return (size_t(a)*n[1] + b)*n[2] + c; };
    std::vector<char> state(size_t(n[0])*n[1]*n[2], 0);   // 1: fluid, 2: closer than 2h to the fluid
    for(int i = 0; i < Nf; i++) state[id(cell[0][i] - lo[0], cell[1][i] - lo[1], cell[2][i] - lo[2])] = 1;

    int reach[3];
    for(int k = 0; k < 3; k++) reach[k] = int(2.*h/dL[k]);
    for(int i = 0; i < Nf; i++){
        const int a = cell[0][i] - lo[0], b = cell[1][i] - lo[1], c = cell[2][i] - lo[2];
        bool border = false;
        const int step[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
        for(const auto &s : step){
            const int l = a + s[0], m = b + s[1], o = c + s[2];
            if(l < 0 || m < 0 || o < 0 || l >= n[0] || m >= n[1] || o >= n[2]) continue;
            if(state[id(l, m, o)] != 1) border = true;
        }
        if(!border) continue;
        for(int l = std::max(a - reach[0], 0); l <= std::min(a + reach[0], n[0] - 1); l++)
        for(int m = std::max(b - reach[1], 0); m <= std::min(b + reach[1], n[1] - 1); m++)
        for(int o = std::max(c - reach[2], 0); o <= std::min(c + reach[2], n[2] - 1); o++){
            const double d1 = (l - a)*dL[0], d2 = (m - b)*dL[1], d3 = (o - c)*dL[2];
            char &site = state[id(l, m, o)];
            if(site == 0 && d1*d1 + d2*d2 + d3*d3 <= 4.*h*h) site = 2;
        }
    }

    // Near the fluid: one particle per cell. Far from it: one per 2x2x2 cells, with nu = 8
    auto add = [&](double a, double b, double c, double mass){
        const double p[3] = {org[0] + (a + lo[0])*dL[0], org[1] + (b + lo[1])*dL[1], org[2] + (c + lo[2])*dL[2]};
        if(p[0]*p[0] + p[1]*p[1] >= R*R) return;
        for(int k = 0; k < 3; k++) xv[k].push_back(p[k]);
        nu.push_back(mass);
    };
    int fine = 0;
    for(int a = 0; a < n[0]; a += 2) for(int b = 0; b < n[1]; b += 2) for(int c = 0; c < n[2]; c += 2){
        bool near = false;
        for(int s = 0; s < 8; s++) near = near || state[id(a + (s & 1), b + ((s >> 1) & 1), c + (s >> 2))] != 0;
        if(!near){ add(a + 0.5, b + 0.5, c + 0.5, 8.); continue; }
        for(int s = 0; s < 8; s++){
            const int l = a + (s & 1), m = b + ((s >> 1) & 1), o = c + (s >> 2);
            if(state[id(l, m, o)] == 1) continue;
            const size_t before = nu.size();
            add(l, m, o, 1.);
            fine += int(nu.size() - before);
        }
    }

    N = int(nu.size());
    const int Nv = N - Nf;
    for(int k = 0; k < 3; k++) vv[k].assign(Nv, 0.);
    for(int m = 0; m < 6; m++){ qv[m].assign(Nv, 0.); rate_v[m].assign(Nv, 0.); }
    for(int rk = 0; rk < 5; rk++){
        for(int k = 0; k < 3; k++) dxv[k][rk].assign(Nv, 0.);
        for(int m = 0; m < 6; m++) dqv[m][rk].assign(Nv, 0.);
    }

    // Initial d_f and velocity of the vacuum
    std::vector<double> pos[3];
    for(int k = 0; k < 3; k++){
        pos[k].assign(ps->x[k + 1], ps->x[k + 1] + Nf);
        pos[k].insert(pos[k].end(), xv[k].begin(), xv[k].end());
    }
    sortParticles(pos);
    density();
    for(int s = 0; s < N; s++)
        for(int k = 0; k < 3; k++) sv[k][s] = order[s] < Nf ? ps->v[k + 1][order[s]] : 0.;
    smoothVacuumVelocity(150);

    // Initial field: f^i = x0 F^{0i} and g^i = x0 G^{0i}
    #pragma omp parallel for schedule(dynamic, 256)
    for(int s = 0; s < N; s++){
        const int i = order[s] - Nf;
        if(i < 0) continue;
        double F[5];   // F10, F20, F30, F31, F32
        field(xv[0][i], xv[1][i], xv[2][i], F);
        qv[0][i] = -x0*F[0]/sd[s];
        qv[1][i] = -x0*F[1]/sd[s];
        qv[2][i] = -x0*F[2]/sd[s];
        qv[3][i] = x0*x0*F[4]/sd[s];    // G01 = x0 F32, G02 = -x0 F31, G03 = F21/x0 = 0
        qv[4][i] = -x0*x0*F[3]/sd[s];
        qv[5][i] = 0.;
    }

    std::cout << "Vacuum particles (field only) = " << Nv << " (" << fine << " fine, " << Nv - fine
              << " coarse) | radius = " << R << " fm | fluid radius = " << r_max << " fm" << std::endl;
}

void FieldSPH::computeRates(const ParticleSystem* ps, double x0, int rk){
    const int Nv = N - Nf;
    const double a_rk = globals->rk1[rk];

    std::vector<double> pos[3];
    for(int k = 0; k < 3; k++){
        pos[k].resize(N);
        #pragma omp parallel for
        for(int i = 0; i < Nf; i++) pos[k][i] = ps->x[k + 1][i];
        #pragma omp parallel for
        for(int i = 0; i < Nv; i++) pos[k][Nf + i] = xv[k][i] + a_rk*dxv[k][rk][i];
    }
    sortParticles(pos);
    density();

    #pragma omp parallel for
    for(int s = 0; s < N; s++)
        for(int k = 0; k < 3; k++) sv[k][s] = order[s] < Nf ? ps->v[k + 1][order[s]] : vv[k][order[s] - Nf];
    if(Nv > 0) smoothVacuumVelocity(1);

    for(int m = 0; m < 6; m++) sq[m].resize(N);
    std::vector<double> sf(N);   // 1/d_f^2
    #pragma omp parallel for
    for(int s = 0; s < N; s++){
        const int i = order[s];
        sf[s] = 1./(sd[s]*sd[s]);
        for(int k = 0; k < 3; k++){
            sq[k][s]     = i < Nf ? x0*ps->FF[0][k + 1][i] : sd[s]*(qv[k][i - Nf] + a_rk*dqv[k][rk][i - Nf]);
            sq[k + 3][s] = i < Nf ? x0*ps->GG[0][k + 1][i] : sd[s]*(qv[k + 3][i - Nf] + a_rk*dqv[k + 3][rk][i - Nf]);
        }
    }

    // Spatial components, from the duality in Milne coordinates:
    // x0 F^{12} = -x0^2 G^{03}, F^{31} = -G^{02}/x0, F^{23} = -G^{01}/x0 and, for F <-> G, the opposite sign
    const double norm = 1./(pi*h*h*h*h), ix0 = 1./x0;
    #pragma omp parallel for schedule(dynamic, 256)
    for(int s = 0; s < N; s++){
        const double x = sx[0][s], y = sx[1][s], z = sx[2][s], h1 = 1./h, fi = sf[s],
                     v1 = sv[0][s], v2 = sv[1][s], v3 = sv[2][s],
                     f1 = sq[0][s], f2 = sq[1][s], f3 = sq[2][s], g1 = sq[3][s], g2 = sq[4][s], g3 = sq[5][s];
        const double *X = sx[0].data(), *Y = sx[1].data(), *Z = sx[2].data(), *M = snu.data(), *D = sf.data(),
                     *V1 = sv[0].data(), *V2 = sv[1].data(), *V3 = sv[2].data(),
                     *F1 = sq[0].data(), *F2 = sq[1].data(), *F3 = sq[2].data(),
                     *G1 = sq[3].data(), *G2 = sq[4].data(), *G3 = sq[5].data();
        double a1 = 0., a2 = 0., a3 = 0., b1 = 0., b2 = 0., b3 = 0., dv = 0.;

        forCells(s, [&](int j0, int j1){
            #pragma omp simd reduction(+:a1, a2, a3, b1, b2, b3, dv)
            for(int j = j0; j < j1; j++){
                const double r1 = x - X[j], r2 = y - Y[j], r3 = z - Z[j],
                             r = sqrt(r1*r1 + r2*r2 + r3*r3) + 1e-14, q = r*h1, t = 2. - q,
                             w = M[j]*(q < 1. ? -3.*q + 2.25*q*q : (q < 2. ? -0.75*t*t : 0.))/r,
                             w1 = w*r1, w2 = w*r2, w3 = w*r3, dj = D[j];

                // curl(g), symmetric
                const double s1 = (G1[j]*dj + g1*fi)*ix0, s2 = (G2[j]*dj + g2*fi)*ix0, s3 = (G3[j]*dj + g3*fi)*x0;
                // curl(f), difference
                const double c1 = (F1[j] - f1)*fi*ix0, c2 = (F2[j] - f2)*fi*ix0, c3 = (F3[j] - f3)*fi*x0;
                // velocity term
                const double vj = V1[j]*w1 + V2[j]*w2 + V3[j]*w3, vi = v1*w1 + v2*w2 + v3*w3,
                             k = 0.5*(vj*dj + vi*fi);
                dv += vj - vi;

                a1 += -s3*w2 + s2*w3 + k*F1[j];
                a2 +=  s3*w1 - s1*w3 + k*F2[j];
                a3 += -s2*w1 + s1*w2 + k*F3[j];
                b1 +=  c3*w2 - c2*w3 + k*G1[j];
                b2 += -c3*w1 + c1*w3 + k*G2[j];
                b3 +=  c2*w1 - c1*w2 + k*G3[j];
            }
        });

        const double div = norm*dv*fi, half = 0.5*div;   // div = (div v)/d_f
        const double rate[6] = {norm*a1 + half*f1, norm*a2 + half*f2, norm*a3 + half*f3,
                                norm*b1 + half*g1, norm*b2 + half*g2, norm*b3 + half*g3};
        const int i = order[s];
        if(i < Nf){
            expansion[i] = -div*sd[s];
            for(int k = 0; k < 3; k++){ rate_F[k][i] = sd[s]*rate[k]; rate_G[k][i] = sd[s]*rate[k + 3]; }
            continue;
        }

        // Vacuum: near the outer boundary the field is absorbed, so that it does not come back
        const double l = globals->vacuum_absorb_width,
                     p = l > 0. ? std::min(std::max((std::hypot(x, y) - (R - l))/l, 0.), 1.) : 0.,
                     absorb = globals->vacuum_absorb_rate*p*p/sd[s];
        for(int m = 0; m < 6; m++) rate_v[m][i - Nf] = rate[m] - absorb*sq[m][s];
    }
}

void FieldSPH::storeIncrements(int rk){
    const double dt = globals->time_step;
    #pragma omp parallel for
    for(int i = 0; i < N - Nf; i++){
        for(int k = 0; k < 3; k++) dxv[k][rk + 1][i] = vv[k][i]*dt;
        for(int m = 0; m < 6; m++) dqv[m][rk + 1][i] = rate_v[m][i]*dt;
    }
}

void FieldSPH::advance(){
    #pragma omp parallel for
    for(int i = 0; i < N - Nf; i++)
        for(int rk = 1; rk <= globals->rkn; rk++){
            for(int k = 0; k < 3; k++) xv[k][i] += dxv[k][rk][i]*globals->rk2[rk - 1];
            for(int m = 0; m < 6; m++) qv[m][i] += dqv[m][rk][i]*globals->rk2[rk - 1];
        }
}
