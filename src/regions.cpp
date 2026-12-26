#include "regions.h"

#include <cmath>
#include <complex>
#include <iomanip>
#include <limits>

RegionIntegrals::RegionIntegrals(Globals* globals_, ParticleSystem* ps_):
    globals(globals_), ps(ps_), file(globals_->data_path+"/evolution_regions.dat"),
    current(ps_->sph_particle_number){

    regions.push_back({"all", REGION_ALL, -1., true});
    regions.push_back({"all_mid", REGION_ALL, 0.5, true});
    if(globals->switching >= 1){
        regions.push_back({"active", REGION_ACTIVE, -1., true});
        regions.push_back({"active_mid", REGION_ACTIVE, 0.5, true});
        regions.push_back({"emitted", REGION_EMITTED, -1., false});
        regions.push_back({"emitted_mid", REGION_EMITTED, 0.5, false});
    }

    file << "# Integrated quantities by region; _mid is |eta| < 0.5; nan is an empty region\n"
         << "# Kn and Re_inv averages leave out the particles where they are undefined\n"
         << "# column name unit\n"
         << "# 0 tau fm\n";
    int column = 1;
    for(const Region& region : regions)
        for(const Quantity& q : quantityList(region))
            file << "# " << column++ << " " << region.name << "." << q.name << " " << q.unit << "\n";
    file << std::setprecision(10);
}

std::vector<RegionIntegrals::Quantity> RegionIntegrals::quantityList(const Region& region){
    std::vector<Quantity> list = {
        {"n_particles", "1"}, {"e_dV", "GeV"},
        {"eps2_re", "1"}, {"eps2_im", "1"}, {"eps3_re", "1"}, {"eps3_im", "1"},
        {"eps_p_re", "1"}, {"eps_p_im", "1"},
        {"u_T", "1"},
        {"vorticity_rms", "1/fm"}, {"vorticity_B_alignment", "1"},
        {"Kn_bulk", "1"}, {"Re_inv_bulk", "1"}, {"Kn_shear", "1"}, {"Re_inv_shear", "1"}
    };
    if(region.field_work){
        const std::vector<Quantity> field = {
            {"torque_x", "GeV"}, {"torque_y", "GeV"}, {"torque_z", "GeV"},
            {"field_power", "GeV/fm"}, {"joule_heating", "GeV/fm"}
        };
        list.insert(list.end(), field.begin(), field.end());
    }
    return list;
}

void RegionIntegrals::loadState(int i, double x0){
    RegionState& q = current[i];
    const double dV = x0*ps->nu[i]/ps->d[i],
                 metric[4] = {1., -1., -1., -x0*x0},
                 x = ps->x[1][i], y = ps->x[2][i], eta = ps->x[3][i];

    double w2 = 0., b2 = 0., bw = 0., EV = 0., f[4] = {0., 0., 0., 0.};
    for(int mu = 0; mu <= 3; mu++){
        const double w = ps->vorticity_vector[mu][i],
                     b = ps->B[mu][i] + ps->Bs[mu][i];
        w2 += metric[mu]*w*w;
        b2 += metric[mu]*b*b;
        bw += metric[mu]*b*w;
        EV += (ps->E[mu][i] + ps->Es[mu][i])*ps->charge_diffusion_cov[1][mu][i];

        // f^mu = (F + F_s)^{mu alpha} J_alpha
        for(int alpha = 0; alpha <= 3; alpha++)
            f[mu] += (ps->FF[mu][alpha][i] + ps->FFs[mu][alpha][i])
                   * (ps->charge_density[1][i]*ps->u_[alpha][i] + ps->charge_diffusion_cov[1][alpha][i]);
    }

    q[R_X] = x;
    q[R_Y] = y;
    q[R_ETA] = eta;
    q[R_EDV] = ps->e[i]*dV;
    q[R_TXX] = ps->TT[1][1][i]*dV;
    q[R_TXY] = ps->TT[1][2][i]*dV;
    q[R_TYY] = ps->TT[2][2][i]*dV;
    q[R_UT] = std::hypot(ps->u[1][i], ps->u[2][i]);
    q[R_W2] = std::abs(w2);
    q[R_B2] = std::abs(b2);
    q[R_BW] = -bw;
    q[R_KN_BULK] = ps->Kn_bulk[i];
    q[R_RE_BULK] = ps->Re_1_bulk[i];
    q[R_KN_SHEAR] = ps->Kn_shear[i];
    q[R_RE_SHEAR] = ps->Re_1_shear[i];

    // Cartesian z and f^z, f^t from the Milne components
    const double z = x0*std::sinh(eta),
                 fz = std::sinh(eta)*f[0] + x0*std::cosh(eta)*f[3],
                 ft = std::cosh(eta)*f[0] + x0*std::sinh(eta)*f[3];
    q[R_TORQUE_X] = (y*fz - z*f[2])*dV;
    q[R_TORQUE_Y] = (z*f[1] - x*fz)*dV;
    q[R_TORQUE_Z] = (x*f[2] - y*f[1])*dV;
    q[R_POWER] = ft*dV;
    q[R_JOULE] = -EV*dV;
}

void RegionIntegrals::updateStates(double x0){
    const int n = ps->sph_particle_number;

    #pragma omp parallel for
    for(int i = 0; i < n; i++) loadState(i, x0);

    if(globals->switching < 1) return;

    if(!started){
        kept = current;
        active_at_start.resize(n);
        frozen.resize(n);
        for(int i = 0; i < n; i++){
            active_at_start[i] = ps->vecParticle[i]->sw == 0;
            frozen[i] = !active_at_start[i];
        }
        started = true;
        return;
    }

    #pragma omp parallel for
    for(int i = 0; i < n; i++){
        if(frozen[i]) continue;
        if(ps->vecParticle[i]->sw == 0){
            kept[i] = current[i];
            continue;
        }
        // Crossed the freeze-out condition in this step: same factor as the surface
        const double aux = ps->vecParticle[i]->sw_aux;
        for(int k = 0; k < R_NFIELDS; k++) kept[i][k] += aux*(current[i][k] - kept[i][k]);
        frozen[i] = 1;
    }
}

std::vector<double> RegionIntegrals::integrate(const Region& region) const{
    std::vector<const RegionState*> particles;
    for(int i = 0; i < ps->sph_particle_number; i++){
        if(region.selection == REGION_ACTIVE && ps->vecParticle[i]->sw != 0) continue;
        if(region.selection == REGION_EMITTED && !active_at_start[i]) continue;
        const RegionState& q = (region.selection == REGION_EMITTED) ? kept[i] : current[i];
        if(region.eta_max >= 0. && std::abs(q[R_ETA]) >= region.eta_max) continue;
        particles.push_back(&q);
    }

    if(particles.empty())
        return std::vector<double>(quantityList(region).size(), std::numeric_limits<double>::quiet_NaN());

    // sum[k]: plain sum; mean[k]: average weighted by e*dV
    // Kn and Re^-1 of a few very dilute particles are nan, when the shear (or stress) tensor has a
    // negative square; they are left out of their own average only.
    RegionState sum = {}, mean = {}, weight = {};
    for(const RegionState* q : particles){
        for(int k = 0; k < R_NFIELDS; k++){
            const bool transport = k >= R_KN_BULK && k <= R_RE_SHEAR;
            if(transport && !std::isfinite((*q)[k])) continue;
            sum[k] += (*q)[k];
            mean[k] += (*q)[k]*(*q)[R_EDV];
            weight[k] += (*q)[R_EDV];
        }
    }
    for(int k = 0; k < R_NFIELDS; k++) mean[k] /= weight[k];

    // Eccentricities around the center of the region
    std::complex<double> z2 = 0., z3 = 0.;
    double r2 = 0., r3 = 0.;
    for(const RegionState* q : particles){
        const std::complex<double> z((*q)[R_X] - mean[R_X], (*q)[R_Y] - mean[R_Y]);
        const double w = (*q)[R_EDV], r = std::abs(z);
        z2 += w*z*z;
        z3 += w*z*z*z;
        r2 += w*r*r;
        r3 += w*r*r*r;
    }
    const std::complex<double> eps2 = -z2/r2, eps3 = -z3/r3;

    const double T_sum = sum[R_TXX] + sum[R_TYY],
                 alignment = (mean[R_B2] > 0. && mean[R_W2] > 0.)
                           ? mean[R_BW]/(std::sqrt(mean[R_B2])*std::sqrt(mean[R_W2])) : 0.;

    // Same order as quantityList
    std::vector<double> values = {
        double(particles.size()), sum[R_EDV]*hbarc,
        eps2.real(), eps2.imag(), eps3.real(), eps3.imag(),
        (sum[R_TXX] - sum[R_TYY])/T_sum, 2.*sum[R_TXY]/T_sum,
        mean[R_UT],
        std::sqrt(mean[R_W2]), alignment,
        mean[R_KN_BULK], mean[R_RE_BULK], mean[R_KN_SHEAR], mean[R_RE_SHEAR]
    };
    if(region.field_work)
        for(int k : {R_TORQUE_X, R_TORQUE_Y, R_TORQUE_Z, R_POWER, R_JOULE}) values.push_back(sum[k]*hbarc);
    return values;
}

void RegionIntegrals::write(double x0){
    updateStates(x0);
    file << x0;
    for(const Region& region : regions)
        for(double value : integrate(region)) file << " " << value;
    file << std::endl;
}
