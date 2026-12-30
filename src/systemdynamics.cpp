#include "particlesystem.h"
#include "kernel.h"
#include "charge_diffusion.h"
#include "vorticity.h"
#include "proton_field.h"
#include <iostream>
#include <algorithm> 

bool ParticleSystem::chargeDensityIsOn(int a) const {
    return (a == 0 && globals->baryon_density_mode >= 1) ||
           (a == 1 && globals->electric_density_mode >= 1) ||
           (a == 2 && globals->strangeness_density_mode >= 1) ||
           (a == 3 && globals->axial_density_mode >= 1);
}

bool ParticleSystem::chargeDiffusionIsOn(int a) const {
    return (a == 0 && globals->baryon_diffusion_mode >= 1) ||
           (a == 1 && globals->electric_diffusion_mode >= 1) ||
           (a == 2 && globals->strangeness_diffusion_mode >= 1) ||
           (a == 3 && globals->axial_diffusion_mode >= 1);
}

// alpha_X = mu_X/T e suas derivadas em relação a e e às densidades de carga.
// Precisa de t, delt_* e dos mu da EoS já carregados.
void ParticleSystem::loadChemicalPotentialOverT(int i){
    const double T = t[i] + 1e-16;

    // eos = 2 only gives mu_B, eos >= 3 gives mu_B, mu_Q and mu_5. mu = 0 for eos = 0 and 1
    const int n_mu = eos->hasAllCharges() ? 4 : 1;
    for(int a = 0; a < n_mu; a++){
        chemical_potential_t[a][i] = chemical_potential[a][i]/T;
        delchemical_potential_t_de[a][i] = delchemical_potential_de[a][i]/T
                                         - chemical_potential[a][i]/T/T*delt_de[i];
        for(int b = 0; b < 4; b++)
            delchemical_potential_t_dcharge_density[a][b][i] = delchemical_potential_dcharge_density[a][b][i]/T
                                         - chemical_potential[a][i]/T/T*delt_dcharge_density[b][i];
    }

    if(globals->charge_eos_mode != 1) return;

    // Fechamento linear, alpha_X = n_X/(chi_X T^3), para as cargas sem mu na EoS.
    // Com o setor axial ligado, mu_Q vem da equação cúbica e não do fechamento.
    const double chi[2] = {globals->chi_b, globals->chi_q};
    const bool closure[2] = {
        chargeDensityIsOn(0) && globals->eos != 2,
        chargeDensityIsOn(1) && globals->axial_density_mode < 1
    };

    for(int a = 0; a < 2; a++){
        if(!closure[a]) continue;

        const double dalpha_dn = 1./(chi[a]*T*T*T),
                     alpha_a = charge_density[a][i]*dalpha_dn;

        chemical_potential_t[a][i] = alpha_a;
        chemical_potential[a][i] = alpha_a*t[i];
        delchemical_potential_t_de[a][i] = - 3.*alpha_a/T*delt_de[i];
        for(int b = 0; b < 4; b++)
            delchemical_potential_t_dcharge_density[a][b][i] = delta_ij(a,b)*dalpha_dn
                                     - 3.*alpha_a/T*delt_dcharge_density[b][i];
    }
}

// Coeficientes da difusão de cargas. tau é o tempo de relaxação (não o tempo de Milne), delta é o
// acoplamento com theta, e as condutividades multiplicam os campos elétrico e magnético.
void ParticleSystem::loadChargeTransportCoefficients(int i){
    const double T = t[i];
    const double tauvT[4] = {globals->tauvT_b, globals->tauvT_q, globals->tauvT, globals->tauvT_5},
                 sigmaE[2] = {globals->sigmaT_b, globals->sigmaT},
                 sigmaB[2] = {globals->sigmaB_b, globals->sigmaB},
                 kappa_hat[2][2] = {{globals->kappa_bb, globals->kappa_bq},
                                    {globals->kappa_bq, globals->kappa_qq}};

    for(int a = 0; a < 4; a++){
        if(!chargeDiffusionIsOn(a)) continue;

        tau_charge_diffusion[a][i] = tauvT[a]/(T + 1e-16);
        delta_charge_diffusion[a][i] = tau_charge_diffusion[a][i];

        // kappa e as condutividades só existem para B e Q; no setor axial ficam em zero.
        if(a > 1) continue;

        for(int b = 0; b < 2; b++) kappa[a][b][i] = kappa_hat[a][b]*T*T;
        if(a == 0 && globals->kappa_b_mode == 1)
            kappa[0][0][i] = kineticKappa(globals->kappa_b_coeff, T, charge_density[0][i], chemical_potential_t[0][i],
                                          delchemical_potential_t_dcharge_density[0][0][i], e[i] + p[i]);
    }

    removeAntidiffusion(i);

    for(int a = 0; a < 2; a++){
        if(!chargeDiffusionIsOn(a)) continue;
        electric_conductivity[a][i] = (globals->conductivity_mode == 1) ? kappa[a][1][i]/(T + 1e-16)
                                                                        : sigmaE[a]*T;
        magnetic_conductivity[a][i] = sigmaB[a]*T;
    }

    applyCausalFloor(i);
}

// K.dalpha/dn, com K_XY = kappa_XY/tau_X, para as cargas B e Q com densidade e difusão. Devolve a dimensão.
int ParticleSystem::diffusionMatrix(int i, double (&KA)[MAX_CHARGES][MAX_CHARGES]) const {
    int index[MAX_CHARGES], n = 0;

    for(int a = 0; a < 2; a++)
        if(chargeDensityIsOn(a) && chargeDiffusionIsOn(a)) index[n++] = a;

    for(int X = 0; X < n; X++)
        for(int Z = 0; Z < n; Z++){
            KA[X][Z] = 0.;
            for(int Y = 0; Y < n; Y++)
                KA[X][Z] += kappa[index[X]][index[Y]][i]/tau_charge_diffusion[index[X]][i]
                           *delchemical_potential_t_dcharge_density[index[Y]][index[Z]][i];
        }

    return n;
}

// Sem suscetibilidade positiva a difusão seria uma antidifusão. Isso ocorre nas regiões da tabela da EoS
// preenchidas fora do domínio físico. Zera a linha e a coluna de kappa das cargas com dalpha_a/dn_a <= 0
// e, se ainda sobrar um autovalor negativo de K.dalpha/dn, toda a matriz.
void ParticleSystem::removeAntidiffusion(int i){
    const bool kappa_on[2] = {
        globals->kappa_bb != 0. || globals->kappa_bq != 0. || globals->kappa_b_mode == 1,
        globals->kappa_qq != 0. || globals->kappa_bq != 0.
    };

    for(int a = 0; a < 2; a++){
        if(!kappa_on[a] || !chargeDiffusionIsOn(a)) continue;
        if(!(delchemical_potential_t_dcharge_density[a][a][i] <= 0.)) continue;
        for(int b = 0; b < 2; b++) kappa[a][b][i] = kappa[b][a][i] = 0.;
        diffusion_kappa_removed[i] = true;
    }

    double KA[MAX_CHARGES][MAX_CHARGES] = {}, scale = 0.;
    const int n = diffusionMatrix(i, KA);
    for(int X = 0; X < n; X++)
        for(int Z = 0; Z < n; Z++){
            scale = std::max(scale, fabs(KA[X][Z]));
            KA[X][Z] = -KA[X][Z];
        }

    // menor autovalor = -(maior autovalor de -K.dalpha/dn); a folga só absorve o arredondamento
    if(largestRealEigenvalue(n, KA) > 1e-12*scale){
        for(int a = 0; a < 2; a++) for(int b = 0; b < 2; b++) kappa[a][b][i] = 0.;
        diffusion_kappa_removed[i] = true;
    }
}

// Piso causal: aumenta tau_V de todas as cargas com difusão pelo mesmo fator, de modo que o maior
// autovalor de (kappa/tau_V).dalpha/dn não passe de vd2_max. kappa não muda.
void ParticleSystem::applyCausalFloor(int i){
    double KA[MAX_CHARGES][MAX_CHARGES] = {};
    const int n = diffusionMatrix(i, KA);

    diffusion_vd2_bare[i] = largestRealEigenvalue(n, KA);
    if(globals->vd2_max <= 0. || !(diffusion_vd2_bare[i] > globals->vd2_max)) return;

    diffusion_tau_factor[i] = diffusion_vd2_bare[i]/globals->vd2_max;
    for(int a = 0; a < 4; a++){
        if(!chargeDiffusionIsOn(a)) continue;
        tau_charge_diffusion[a][i] *= diffusion_tau_factor[i];
        delta_charge_diffusion[a][i] = tau_charge_diffusion[a][i];
    }
}

void ParticleSystem::loadRungeKuttaState(int i, int rk, double x0){
    x[0][i] = x0;

    for(int nu = 1; nu <= 3; nu++){ 
        u[nu][i] = vecParticle[i]->u[nu] + globals->rk1[rk]*vecParticle[i]->du[nu][rk];
        u_[nu][i] = g_[nu][nu]*u[nu][i];
        x[nu][i] = vecParticle[i]->x[nu] + globals->rk1[rk]*vecParticle[i]->dx[nu][rk];
    }

    u[0][i] = sqrt(1. + u[1][i]*u[1][i] + u[2][i]*u[2][i] + u[3][i]*u[3][i]*x[0][i]*x[0][i]);
    u_[0][i] = u[0][i];

    for(int nu = 0; nu <= 3; nu++){
        v[nu][i] = u[nu][i]/u[0][i];
    }

    d[i] = vecParticle[i]->d + globals->rk1[rk]*vecParticle[i]->dd[rk];
    nu[i] = vecParticle[i]->nu;
    e[i] = vecParticle[i]->e + globals->rk1[rk]*vecParticle[i]->de[rk];

    if (e[i] <= 0.0 || !std::isfinite(e[i])) {
        #pragma omp critical
        {
            std::cout
                << "\n[WARNING]"
                << " i=" << i
                << "\t rk=" << rk
                << "\t e_old=" << vecParticle[i]->e
                << "\t de=" << globals->rk1[rk] * vecParticle[i]->de[rk]
                << "\t e_new=" << e[i]
                << "\t bulk_old=" << vecParticle[i]->bulk
                << "\t dbulk=" << globals->rk1[rk] * vecParticle[i]->dbulk[rk]
                << "\t bulk_new=" << bulk[i]
                << "\t u=("
                << u[1][i] << ", "
                << u[2][i] << ", "
                << u[3][i] << ")"
                << "\t x=("
                << x[1][i] << ", "
                << x[2][i] << ", "
                << x[3][i] << ")"
                << std::endl;
        }
        //e[i] = 1e-2;//vecParticle[i]->e; // Revert to old energy if new energy is non-physical
    }

    

    if(globals->bulk_viscosity_mode > 0)
        bulk[i] = vecParticle[i]->bulk + globals->rk1[rk]*vecParticle[i]->dbulk[rk];

    
    if(globals->shear_viscosity_mode > 0){
        for (int ij = 1; ij <= 3; ++ij) {  
            for (int ii = ij ; ii <= 3; ++ii) {  
                shear[ii][ij][i] = vecParticle[i]->shear[ii][ij] + globals->rk1[rk]*vecParticle[i]->dshear[ii][ij][rk];
                if (ii != ij) 
                    shear[ij][ii][i] = shear[ii][ij][i]; 
            }
        }

        for (int ii = 1; ii <= 3; ++ii) {
            shear[0][ii][i] = (shear[1][ii][i]*u[1][i] + shear[2][ii][i]*u[2][i] + shear[3][ii][i]*u[3][i]*x[0][i]*x[0][i])/u[0][i];
            shear[ii][0][i] = shear[0][ii][i];
        }

        shear[0][0][i] = shear[1][1][i] + shear[2][2][i] + shear[3][3][i]*x[0][i]*x[0][i];        
    }

    if(globals->baryon_density_mode >= 1)
        charge_density[0][i] = vecParticle[i]->charge_density[0] + globals->rk1[rk]*vecParticle[i]->dcharge_density[0][rk];

    if(globals->electric_density_mode >= 1)
        charge_density[1][i] = vecParticle[i]->charge_density[1] + globals->rk1[rk]*vecParticle[i]->dcharge_density[1][rk];

    if(globals->axial_density_mode >= 1){
        charge_density[3][i] = vecParticle[i]->charge_density[3] + globals->rk1[rk]*vecParticle[i]->dcharge_density[3][rk];
    }
    

    if(globals->baryon_diffusion_mode > 0){
        for(int nu = 1; nu <= 3; nu++){ 
            charge_diffusion[0][nu][i] = vecParticle[i]->charge_diffusion[0][nu] + globals->rk1[rk]*vecParticle[i]->dcharge_diffusion[0][nu][rk];
            charge_diffusion_cov[0][nu][i] = g_[nu][nu]*charge_diffusion[0][nu][i];
        }
        charge_diffusion[0][0][i] = (charge_diffusion[0][1][i]*u[1][i] + charge_diffusion[0][2][i]*u[2][i] + charge_diffusion[0][3][i]*u[3][i]*x[0][i]*x[0][i])/u[0][i];
        charge_diffusion_cov[0][0][i] = charge_diffusion[0][0][i];
        
    }

    if(globals->electric_diffusion_mode > 0){
        for(int nu = 1; nu <= 3; nu++){ 
            charge_diffusion[1][nu][i] = vecParticle[i]->charge_diffusion[1][nu] + globals->rk1[rk]*vecParticle[i]->dcharge_diffusion[1][nu][rk];
            charge_diffusion_cov[1][nu][i] = g_[nu][nu]*charge_diffusion[1][nu][i];
        }
        charge_diffusion[1][0][i] = (charge_diffusion[1][1][i]*u[1][i] + charge_diffusion[1][2][i]*u[2][i] + charge_diffusion[1][3][i]*u[3][i]*x[0][i]*x[0][i])/u[0][i];
        charge_diffusion_cov[1][0][i] = charge_diffusion[1][0][i];
        
    }

    if(globals->axial_diffusion_mode > 0){
        for(int nu = 1; nu <= 3; nu++){
            charge_diffusion[3][nu][i] = vecParticle[i]->charge_diffusion[3][nu] + globals->rk1[rk]*vecParticle[i]->dcharge_diffusion[3][nu][rk];
            charge_diffusion_cov[3][nu][i] = g_[nu][nu]*charge_diffusion[3][nu][i];
        }
        charge_diffusion[3][0][i] = (charge_diffusion[3][1][i]*u[1][i] + charge_diffusion[3][2][i]*u[2][i] + charge_diffusion[3][3][i]*u[3][i]*x[0][i]*x[0][i])/u[0][i];
        charge_diffusion_cov[3][0][i] = charge_diffusion[3][0][i];
        
    }

    for (int mu = 0; mu <= 3; ++mu) charge_current[0][mu][i] = charge_density[0][i]*u[mu][i] + charge_diffusion[0][mu][i];
    for (int mu = 0; mu <= 3; ++mu) charge_current[1][mu][i] = charge_density[1][i]*u[mu][i] + charge_diffusion[1][mu][i];
    for (int mu = 0; mu <= 3; ++mu) charge_current[3][mu][i] = charge_density[3][i]*u[mu][i] + charge_diffusion[3][mu][i];

    if(globals->electromagnetic_field_mode > 0){
        for(int nu = 1; nu <= 3; nu++){ //3D
            E[nu][i] = vecParticle[i]->E[nu] + globals->rk1[rk]*vecParticle[i]->dE[nu][rk];
            B[nu][i] = vecParticle[i]->B[nu] + globals->rk1[rk]*vecParticle[i]->dB[nu][rk];
        }
        E[0][i] = -(E[1][i]*u_[1][i] + E[2][i]*u_[2][i] + E[3][i]*u_[3][i])/u_[0][i];
        B[0][i] = -(B[1][i]*u_[1][i] + B[2][i]*u_[2][i] + B[3][i]*u_[3][i])/u_[0][i];


        for (int mu = 0; mu <= 3; ++mu) {
        for (int nu = 0; nu <= 3; ++nu) {
            FF[mu][nu][i] = E[mu][i]*u[nu][i] - E[nu][i]*u[mu][i];
            GG[mu][nu][i] = B[mu][i]*u[nu][i] - B[nu][i]*u[mu][i];
        }
        }

        // Levi-Civita Terms
        for(int ii = 0; ii < 12; ii++){
            int mu = even[ii][0];
            int nu = even[ii][1];
            int alpha = even[ii][2];
            int beta = even[ii][3];

            FF[mu][nu][i] -= u_[alpha][i]*g_[beta][beta]*B[beta][i]/x[0][i];
            GG[mu][nu][i] += u_[alpha][i]*g_[beta][beta]*E[beta][i]/x[0][i];


            mu = odd[ii][0];
            nu = odd[ii][1];
            alpha = odd[ii][2];
            beta = odd[ii][3];

            FF[mu][nu][i] += u_[alpha][i]*g_[beta][beta]*B[beta][i]/x[0][i];
            GG[mu][nu][i] -= u_[alpha][i]*g_[beta][beta]*E[beta][i]/x[0][i];
        }
    }

    // Thermodynamics. The derivatives with respect to each charge density go into the pressure gradient
    // (loadPressureDynamics) and into the diffusion in the same way for B, Q and 5.
    const double densities[4] = {charge_density[0][i], charge_density[1][i], charge_density[2][i], charge_density[3][i]};
    EosState state;
    eos->getState(e[i], densities, state);

    p[i] = state.p;
    t[i] = state.T;
    s[i] = state.s;
    cs2[i] = state.cs2;
    xi[i] = state.xi;
    eos_fit_BQ[i] = state.fit_BQ;
    eos_fit_5[i] = state.fit_5;
    delp_de[i] = state.dp_de;
    delt_de[i] = state.dT_de;
    for(int a = 0; a < 4; a++){
        chemical_potential[a][i] = state.mu[a];
        delp_dcharge_density[a][i] = state.dp_dn[a];
        delt_dcharge_density[a][i] = state.dT_dn[a];
        delchemical_potential_de[a][i] = state.dmu_de[a];
        for(int b = 0; b < 4; b++) delchemical_potential_dcharge_density[a][b][i] = state.dmu_dn[a][b];
    }

    loadChemicalPotentialOverT(i);

    // eos <= 2: mu_Q e mu_5 do gás ideal de quarks, com o T da EoS. Não entram na pressão.
    if(globals->axial_density_mode >= 1 && !eos->hasAllCharges()){
        axialChemicalPotentials(t[i], charge_density[1][i], charge_density[3][i],
                                chemical_potential[1][i], chemical_potential[3][i]);
    }

    for (int nu = 0; nu <= 3; ++nu) {
        for (int mu = 0; mu <= 3; ++mu) {
            TT[mu][nu][i] = 
                e[i]*u[mu][i]*u[nu][i] - (p[i] + bulk[i])*(g[mu][nu] - u[mu][i]*u[nu][i]) + shear[mu][nu][i]
            ;
        }
    }    

    // Coeficientes de transporte locais: dependem só das grandezas termodinâmicas.
    if(globals->shear_viscosity_mode > 0){
        if(globals->hydrodynamic_mode == 0){
            eta_shear[i] = 0.2*s[i];
            tau_shear[i] = std::max(5.*eta_shear[i]/(e[i]+p[i] + 1e-16), 0.005);
        }

        if(globals->hydrodynamic_mode == 1){
            eta_shear[i] = globals->eta_shear_over_s*(e[i]+p[i])/(t[i] + 1e-16);
            tau_shear[i] = std::max(5.*eta_shear[i]/(e[i]+p[i] + 1e-16), 0.005);
        }
    }

    if(globals->bulk_viscosity_mode >= 1){
        if(globals->hydrodynamic_mode == 0){
            zeta_bulk[i] = 0.2*s[i];
            tau_bulk[i] = std::max(5.*zeta_bulk[i]/(e[i]+p[i] + 1e-16), 0.005);
        }

        if(globals->hydrodynamic_mode == 1){
            double pp = 2.,
                   ff = 1.,
                   causal_cs2 = cs2[i] > 1. ? 1. : cs2[i],
                   critical_scaling = (1 + xi[i]*xi[i]*xi[i]),
                   zeta_over_s = globals->bulk_zeta_over_s_amplitude*ff*pow(1./3. - causal_cs2, pp)*critical_scaling;

            zeta_bulk[i] = zeta_over_s*(e[i] + p[i])/(t[i] + 1e-16);
            tau_bulk[i] = std::max(5*globals->bulk_zeta_over_s_amplitude*ff*critical_scaling/((t[i] + 1e-16)), globals->time_step);
        }
    }

    loadChargeTransportCoefficients(i);
}

void ParticleSystem::computeSpectatorField(int i){

    double Ex = 0, Ey = 0, Eeta = 0, Bx = 0, By = 0; 
    double x0 = x[0][i];
    const bool gaussian_proton = globals->participant_field_mode == 1;

    for(int j = 0; j < vecSpectatorNucleon.size(); j++){
        double X    = x[1][i] - vecSpectatorNucleon[j]->x,
               Y    = x[2][i] - vecSpectatorNucleon[j]->y,
               ETA  = x[3][i] - vecSpectatorNucleon[j]->y_b,
               Z    = x0*sinh(ETA),
               r    = sqrt(X*X + Y*Y + Z*Z), // in the proton rest frame
               g_r  = gaussian_proton ? protonFieldFactor(r, globals->proton_sigma) : 1./(r * r * r);

        Ex   += alpha*cosh(ETA)*X*g_r;
        Ey   += alpha*cosh(ETA)*Y*g_r;
        Eeta += alpha*Z/x0*g_r;
        Bx   += alpha*sinh(ETA)*Y*g_r/x0;
        By   += -alpha*sinh(ETA)*X*g_r/x0;
    }

    FFs[1][0][i] = Ex;
    FFs[2][0][i] = Ey;
    FFs[3][0][i] = Eeta;
    FFs[3][1][i] = -By;
    FFs[3][2][i] = Bx;

    FFs[0][1][i] = -Ex;
    FFs[0][2][i] = -Ey;
    FFs[0][3][i] = -Eeta;
    FFs[1][3][i] = By;
    FFs[2][3][i] = -Bx;

    // Levi-Civita Terms
    for(int ii = 0; ii < 12; ii++){
        int mu = even[ii][0];
        int nu = even[ii][1];
        int alpha = even[ii][2];
        int beta = even[ii][3];

        GGs[mu][nu][i] -= (1./2.)*FFs[alpha][beta][i]*g_[alpha][alpha]*g_[beta][beta]/x0;

        mu = odd[ii][0];
        nu = odd[ii][1];
        alpha = odd[ii][2];
        beta = odd[ii][3];

        GGs[mu][nu][i] += (1./2.)*FFs[alpha][beta][i]*g_[alpha][alpha]*g_[beta][beta]/x0;
    }

    for(int mu = 0; mu <=3; mu++){            
    for(int nu = 0; nu <=3; nu++){
        Es[mu][i] += FFs[mu][nu][i]*u_[nu][i];
        Bs[mu][i] += GGs[mu][nu][i]*u_[nu][i];
    }
    }

}

void ParticleSystem::loadBulkDynamics(int i){
    F_bulk[i] = -(bulk[i] + zeta_bulk[i]/tau_bulk[i])*F_theta[i]  - bulk[i]/tau_bulk[i];

    for(int mu = 0; mu <= 3; mu++){
        M_bulk[mu][i] = -(bulk[i] + zeta_bulk[i]/tau_bulk[i])*M_theta[mu][i];
    }
}

void ParticleSystem::loadShearDynamics(int i){
    double x0 = x[0][i];
    for(int ij = 1; ij <= 3; ij++){
        for(int ii = ij; ii <= 3; ii++){
            for(int alpha = 0; alpha <=3; alpha++){
                M_shear[ii][ij][alpha][i] =  -(
                    u[ii][i]*shear[alpha][ij][i]*g_[alpha][alpha] + u[ij][i]*shear[alpha][ii][i]*g_[alpha][alpha]
                    + (4./3.)*shear[ii][ij][i]*M_theta[alpha][i]
                    - 2.*eta_shear[i]/tau_shear[i]*M_stress[ii][ij][alpha][i]
               );
               
                M_shear[ij][ii][alpha][i] = M_shear[ii][ij][alpha][i];
            }

            F_shear[ii][ij][i] = -(
                (4./3.)*shear[ii][ij][i]*F_theta[i] 
                + shear[ii][ij][i]/tau_shear[i] 
                - 2.*eta_shear[i]/tau_shear[i]*F_stress[ii][ij][i]
            );
            
            F_shear[ij][ii][i] = F_shear[ii][ij][i];

        }
    }

    // i0 components
    for(int ii = 1; ii <= 3; ii ++){
        for(int alpha = 0; alpha <= 3; alpha++){
            M_shear[ii][0][alpha][i] -= shear[ii][alpha][i]*g_[alpha][alpha]/u_[0][i]; 
            for(int ij = 1; ij <= 3; ij ++){
                M_shear[ii][0][alpha][i] += -(
                    u_[ij][i]*M_shear[ii][ij][alpha][i] 
                )/u_[0][i];
            }
            M_shear[0][ii][alpha][i] = M_shear[ii][0][alpha][i];
        }

        for(int ij = 1; ij <= 3; ij ++) F_shear[ii][0][i] += - F_shear[ii][ij][i]*u_[ij][i]/u_[0][i];
        F_shear[0][ii][i] = F_shear[ii][0][i];
    }

    // 0 component
    for(int mu = 0; mu <= 3; mu ++) M_shear[0][0][mu][i] = M_shear[1][1][mu][i] + M_shear[2][2][mu][i] + M_shear[3][3][mu][i]*x0*x0;
    F_shear[0][0][i] = F_shear[1][1][i] + F_shear[2][2][i] + F_shear[3][3][i]*x0*x0;
};

void ParticleSystem::loadEnergyDensityDynamics(int i){
    for(int alpha = 0; alpha <= 3; alpha ++){
        M_e[alpha][i] = -(e[i] + p[i] + bulk[i])*M_theta[alpha][i] 
                        + g_[alpha][alpha]*shear[0][alpha][i]/u[0][i]
        ;
    }

    F_e[i] = - (e[i] + p[i] + bulk[i])*F_theta[i];  

    for(int ii = 1; ii <= 3; ii ++){
        for(int nu = 0; nu <= 3; nu ++){
            F_e[i] -= g_[nu][nu]*(shear[0][nu][i]*u[ii][i]/u[0][i] - shear[ii][nu][i]) *d_iuj[ii][nu][i] ;
        }
    }

    // Aquecimento Joule, com as mesmas condições da força de Lorentz em computeGradients
    if((globals->electromagnetic_field_mode >= 1 || globals->nucleon_field_mode >= 1) && globals->electric_diffusion_mode >= 1){
        for(int mu = 0; mu <= 3; mu ++) F_e[i] += - (E[mu][i] + Es[mu][i])*charge_diffusion_cov[1][mu][i]*double(globals->backreaction);
    }
}

// Precisa de M_e, F_e, M_charge_density e F_charge_density já calculados.
void ParticleSystem::loadPressureDynamics(int i){
    F_p[i] = delp_de[i]*F_e[i];
    for(int mu = 0; mu <= 3; mu ++) M_p[mu][i] = delp_de[i]*M_e[mu][i];

    for(int a = 0; a < 4; a++){
        if(!chargeDensityIsOn(a)) continue;
        F_p[i] += delp_dcharge_density[a][i]*F_charge_density[a][i];
        for(int mu = 0; mu <= 3; mu ++) M_p[mu][i] += delp_dcharge_density[a][i]*M_charge_density[a][mu][i];
    }
}

// Densidade e difusão das cargas {B, Q}, acopladas pelo termo kappa_XY d^mu(mu_Y/T).
// With eos >= 3 mu_B/T and mu_Q/T also change with n_5, so the axial charge enters the same system.
// Precisa de M_theta, F_theta, M_e e F_e já calculados.
void ParticleSystem::loadChargeDynamics(int i){
    const double x0 = x[0][i]; // tempo de Milne, não confundir com tau_charge_diffusion
    const int charges[] = {0, 1, 3},
              n_charges = eos->hasAllCharges() ? 3 : 2;

    ChargeDiffusionInput in;
    int index[MAX_CHARGES];

    for(int k = 0; k < n_charges; k++){
        const int a = charges[k];
        if(chargeDensityIsOn(a) || chargeDiffusionIsOn(a)) index[in.n_charges++] = a;
    }
    if(in.n_charges == 0) return;

    for(int mu = 0; mu <= 3; mu++){
        in.u[mu] = u[mu][i];
        in.u_cov[mu] = u_[mu][i];
        in.g_inv[mu] = g[mu][mu];
        in.M_theta[mu] = M_theta[mu][i];
        in.M_e[mu] = M_e[mu][i];
    }
    in.F_theta = F_theta[i];
    in.F_e = F_e[i];

    for(int X = 0; X < in.n_charges; X++){
        const int a = index[X];
        in.density_on[X] = chargeDensityIsOn(a);
        in.diffusion_on[X] = chargeDiffusionIsOn(a);
        in.n[X] = charge_density[a][i];
        in.tau[X] = tau_charge_diffusion[a][i];
        in.delta[X] = delta_charge_diffusion[a][i];

        in.DJ0[X] = u[0][i]*(dd[i]/d[i] - 1./x0)*charge_current[a][0][i]
                  + u[0][i]*(d[i]/x0)*_N_charge[a][i]
                  + u[3][i]*(x0)*charge_current[a][3][i];

        // Efeito magnético quiral na corrente elétrica e efeito de separação quiral na corrente axial
        double anomalous = 0.;
        if(a != 0 && globals->anomalous_current_mode >= 1){
            double cme = 0., cse = 0.;
            anomalousConductivities(chemical_potential[1][i], chemical_potential[3][i], charge_density[1][i],
                                    charge_density[3][i], e[i] + p[i], cme, cse);
            anomalous = (a == 1) ? cme : cse;
        }
        for(int mu = 0; mu <= 3; mu++){
            in.V[X][mu] = charge_diffusion[a][mu][i];
            in.V_cov[X][mu] = charge_diffusion_cov[a][mu][i];
            in.field[X][mu] = electric_conductivity[a][i]*(E[mu][i] + Es[mu][i])
                            + magnetic_conductivity[a][i]*(B[mu][i] + Bs[mu][i]);
            // Corrente anômala, separada do termo sigma_B B. O sinal é porque B[mu] = - B físico
            if(globals->anomalous_current_mode >= 1) in.field[X][mu] -= anomalous*(B[mu][i] + Bs[mu][i]);
            in.grad_alpha[X][mu] = delchemical_potential_t_dx[a][mu][i]; // só i = 1,2,3 são usados
        }

        in.dalpha_de[X] = delchemical_potential_t_de[a][i];
        for(int Y = 0; Y < in.n_charges; Y++){
            in.kappa[X][Y] = kappa[a][index[Y]][i];
            in.dalpha_dn[X][Y] = delchemical_potential_t_dcharge_density[a][index[Y]][i];
        }
    }

    ChargeDiffusionOutput out;
    solveChargeDiffusion(in, out);

    diffusion_vd2[i] = out.vd2;
    diffusion_singular[i] = out.singular;

    for(int X = 0; X < in.n_charges; X++){
        const int a = index[X];
        F_charge_density[a][i] = out.F_n[X];
        for(int mu = 0; mu <= 3; mu++){
            M_charge_density[a][mu][i] = out.M_n[X][mu];
            F_charge_diffusion[a][mu][i] = out.F_V[X][mu];
            for(int alpha = 0; alpha <= 3; alpha++)
                M_charge_diffusion[a][mu][alpha][i] = out.M_V[X][mu][alpha];
        }
    }
}

// sw só é atualizado depois da evolução do passo, por isso o estado atual também conta
bool ParticleSystem::isFrozenOut(int i) const {
    return (globals->switching >= 1 && vecParticle[i]->sw != 0) ||
           (globals->switching == 1 && t[i] <= globals->tsw) ||
           (globals->switching == 2 && e[i] <= globals->esw);
}

// Grava, por passo, a atuação do piso causal, v_d^2 e a razão |V_X|/|n_X|.
void ParticleSystem::exportDiffusionDiagnostics(double x0){
    long n[2] = {}, n_floor[2] = {}, n_removed[2] = {};
    double factor[2] = {1., 1.}, vd2_bare[2] = {}, vd2[2] = {}, ratio_b = 0., ratio_q = 0.;

    #pragma omp parallel for reduction(+:n,n_floor,n_removed) reduction(max:factor,vd2_bare,vd2,ratio_b,ratio_q)
    for(int i = 0; i < sph_particle_number; i++){
        const int c = isFrozenOut(i) ? 1 : 0;
        n[c]++;
        if(diffusion_tau_factor[i] > 1.) n_floor[c]++;
        if(diffusion_kappa_removed[i]) n_removed[c]++;
        factor[c] = std::max(factor[c], diffusion_tau_factor[i]);
        vd2_bare[c] = std::max(vd2_bare[c], diffusion_vd2_bare[i]);
        vd2[c] = std::max(vd2[c], diffusion_vd2[i]);

        if(c == 1) continue;
        for(int a = 0; a < 2; a++){
            if(!chargeDiffusionIsOn(a) || charge_density[a][i] == 0.) continue;
            double V2 = 0.;
            for(int mu = 0; mu <= 3; mu++) V2 += charge_diffusion[a][mu][i]*charge_diffusion_cov[a][mu][i];
            double &ratio = (a == 0) ? ratio_b : ratio_q;
            ratio = std::max(ratio, sqrt(std::max(0., -V2))/fabs(charge_density[a][i]));
        }
    }

    if(!diffusion_file.is_open()){
        diffusion_file.open(globals->data_path + "/diffusion.dat");
        diffusion_file << "# above freeze-out: 1 particles, 2 fraction with the tau_V floor active, 3 largest tau_V factor, "
                          "4 max v_d^2 before the floor, 5 max v_d^2 used, 6 particles with kappa set to 0 (dalpha/dn <= 0) | "
                          "below freeze-out: 7-12 the same | above: 13 max |V_B|/|n_B|, 14 max |V_Q|/|n_Q|. Column 0 is x0 [fm]\n";
    }
    diffusion_file << x0;
    for(int c = 0; c < 2; c++)
        diffusion_file << " " << n[c] << " " << (n[c] > 0 ? double(n_floor[c])/double(n[c]) : 0.) << " " << factor[c]
                       << " " << vd2_bare[c] << " " << vd2[c] << " " << n_removed[c];
    diffusion_file << " " << ratio_b << " " << ratio_q << std::endl;
}

// Avisa sobre difusão acausal ou passo de tempo grande demais. O critério é v_d^2 >= 1 no referencial do
// fluido, qualquer que seja a velocidade, ou matriz R singular. Aborta se isso ocorrer acima do freeze-out.
void ParticleSystem::checkChargeDiffusion(double x0, int rk){
    if(!chargeDiffusionIsOn(0) && !chargeDiffusionIsOn(1) && !chargeDiffusionIsOn(3)) return;

    if(rk == 0 && (globals->kappa_bb != 0. || globals->kappa_qq != 0. || globals->kappa_b_mode == 1))
        exportDiffusionDiagnostics(x0);

    int n_hot = 0, n_cold = 0, n_stiff = 0, n_removed = 0;
    double vd2_hot = 0., vd2_cold = 0., tau_min = 1e300;

    #pragma omp parallel for reduction(+:n_hot,n_cold,n_stiff,n_removed) \
                             reduction(max:vd2_hot,vd2_cold) reduction(min:tau_min)
    for(int i = 0; i < sph_particle_number; i++){
        const bool cold = isFrozenOut(i);

        if(diffusion_singular[i] || !(diffusion_vd2[i] < 1.)){
            if(cold){ n_cold++; vd2_cold = std::max(vd2_cold, diffusion_vd2[i]); }
            else    { n_hot++;  vd2_hot  = std::max(vd2_hot,  diffusion_vd2[i]); }
        }
        if(!cold && diffusion_kappa_removed[i]) n_removed++;

        for(int a : {0, 1, 3}){
            if(cold || !chargeDiffusionIsOn(a)) continue;
            tau_min = std::min(tau_min, tau_charge_diffusion[a][i]);
            if(tau_charge_diffusion[a][i] < 2.*globals->time_step){ n_stiff++; break; }
        }
    }

    if(n_stiff > 0 && !warned_diffusion_stiff){
        warned_diffusion_stiff = true;
        std::cout << "[DIFFUSION WARNING] relaxation time below 2*time_step in " << n_stiff
                  << " particles at x0 = " << x0 << " fm (minimum = " << tau_min
                  << " fm). Reduce time_step. Reported once." << std::endl;
    }
    if(n_removed > 0 && !warned_diffusion_removed){
        warned_diffusion_removed = true;
        std::cout << "[DIFFUSION WARNING] kappa set to 0 in " << n_removed << " particles above freeze-out at x0 = "
                  << x0 << " fm, where d(mu/T)/dn <= 0. Reported once, see diffusion.dat." << std::endl;
    }
    if(n_cold > 0 && !warned_diffusion_cold){
        warned_diffusion_cold = true;
        std::cout << "[DIFFUSION WARNING] acausal diffusion, v_d^2 >= 1, in " << n_cold << " frozen-out particles at x0 = " << x0
                  << " fm (maximum v_d^2 = " << vd2_cold << "). Reported once." << std::endl;
    }
    if(n_hot > 0){
        std::cout << "[DIFFUSION ERROR] acausal diffusion, v_d^2 >= 1 or singular R, in " << n_hot
                  << " particles above freeze-out at x0 = " << x0 << " fm (maximum v_d^2 = " << vd2_hot
                  << "). Reduce kappa, increase tauvt or set vd2_max." << std::endl;
        exit(1);
    }
}

// eos = 3: writes how much of the fluid above freeze-out has densities that do not fit in the table. There
// the thermodynamic state is that of the reduced densities, eos_fit_BQ n_B, eos_fit_BQ n_Q and eos_fit_5 n_5.
void ParticleSystem::checkEosDomain(double x0){
    if(globals->eos != 3) return;

    const double full = 1. - 1e-3;
    long n = 0, n_BQ = 0, n_5 = 0;
    double energy = 0., energy_BQ = 0., energy_5 = 0., axial = 0., axial_out = 0., smallest = 1.;

    #pragma omp parallel for reduction(+:n,n_BQ,n_5,energy,energy_BQ,energy_5,axial,axial_out) reduction(min:smallest)
    for(int i = 0; i < sph_particle_number; i++){
        if(isFrozenOut(i)) continue;
        const double volume = nu[i]/d[i]*x0*u[0][i], e_i = volume*e[i], n5_i = volume*fabs(charge_density[3][i]);
        n++;
        energy += e_i;
        axial += n5_i;
        if(eos_fit_BQ[i] < full){
            n_BQ++;
            energy_BQ += e_i;
            smallest = std::min(smallest, eos_fit_BQ[i]);
        }
        if(eos_fit_5[i] < full && n5_i > 0.){
            n_5++;
            energy_5 += e_i;
            axial_out += n5_i*(1. - eos_fit_5[i]);
        }
    }
    auto part = [](double a, double b){ return b > 0. ? a/b : 0.; };

    if(!eos_domain_file.is_open()){
        eos_domain_file.open(globals->data_path + "/eos_domain.dat");
        eos_domain_file << "# 0 x0 [fm]. Above freeze-out: 1 particles, 2 particles whose n_B or n_Q does not fit in the EoS table, "
                           "3 their fraction of the energy, 4 smallest fraction of n_B and n_Q that fits, 5 particles whose n_5 does "
                           "not fit, 6 their fraction of the energy, 7 fraction of the sum of |n_5| that does not fit\n";
    }
    eos_domain_file << x0 << " " << n << " " << n_BQ << " " << part(energy_BQ, energy) << " " << smallest << " "
                    << n_5 << " " << part(energy_5, energy) << " " << part(axial_out, axial) << std::endl;

    if(n_BQ + n_5 > 0 && !warned_eos_domain){
        warned_eos_domain = true;
        std::cout << "[EOS WARNING] densities that do not fit in the EoS table at x0 = " << x0 << " fm, above freeze-out: n_B or n_Q in "
                  << 100.*part(energy_BQ, energy) << " % of the energy, n_5 in " << 100.*part(energy_5, energy)
                  << " %. Reported once, see eos_domain.dat." << std::endl;
    }
}

void ParticleSystem::loadElectromagneticDynamics(int i){
    double x0 = x[0][i];
    //std::cout<<" loadeletro 1 "<<std::endl;
    for(int alpha = 0; alpha <= 3; alpha++){
        M_E_F[0][alpha][i] = -u_[alpha][i];
        M_B_F[0][alpha][i] = 0.;
        M_U_F[0][alpha][i] = -g_[alpha][alpha]*E[alpha][i];//u_[alpha][i];*/

        M_E_G[0][alpha][i] = 0.0;
        M_B_G[0][alpha][i] = -u_[alpha][i];
        M_U_G[0][alpha][i] = -g_[alpha][alpha]*B[alpha][i];//u_[nu][i];
    }

    for(int ii = 1; ii <= 3; ii++){
        for(int alpha = 0; alpha <= 3; alpha++){
            M_E_F[ii][alpha][i] = u[ii][i]*delta_ij(0,alpha) - u[0][i]*delta_ij(ii,alpha);
            M_U_F[ii][alpha][i] = E[0][i]*delta_ij(ii,alpha) - E[ii][i]*delta_ij(0,alpha);
            M_B_G[ii][alpha][i] = u[ii][i]*delta_ij(0,alpha) - u[0][i]*delta_ij(ii,alpha);
            M_U_G[ii][alpha][i] = B[0][i]*delta_ij(ii,alpha) - B[ii][i]*delta_ij(0,alpha);
        }    
    }

    for(int ij = 0; ij < 12; ij++){

        int ii;
        int jj;// = even[ij][2];
        int kk;// = even[ij][3];

        if(even[ij][0] == 0){
            ii = even[ij][1];
            jj = even[ij][2];
            kk = even[ij][3];

            for(int alpha = 0; alpha <= 3; alpha++){
                M_B_F[ii][alpha][i] -= g_[kk][alpha]*u_[jj][i]/x0; 
                M_U_F[ii][alpha][i] -= g_[jj][alpha]*g_[kk][kk]*B[kk][i]/x0; 
                M_E_G[ii][alpha][i] += g_[kk][alpha]*u_[jj][i]/x0; 
                M_U_G[ii][alpha][i] += g_[jj][alpha]*g_[kk][kk]*E[kk][i]/x0;   
            }
        }

        if(odd[ij][0] == 0){
            ii = odd[ij][1];
            jj = odd[ij][2];
            kk = odd[ij][3];

            for(int alpha = 0; alpha <= 3; alpha++){
                M_B_F[ii][alpha][i] += g_[kk][alpha]*u_[jj][i]/x0;
                M_U_F[ii][alpha][i] += g_[jj][alpha]*g_[kk][kk]*B[kk][i]/x0;   
                M_E_G[ii][alpha][i] -= g_[kk][alpha]*u_[jj][i]/x0; 
                M_U_G[ii][alpha][i] -= g_[jj][alpha]*g_[kk][kk]*E[kk][i]/x0;   
            }
        }
    }


    double _M_E_F[4][4], _M_E_F_inv[4][4];

    for (int mu = 0; mu <= 3; mu++) {
        for (int nu = 0; nu <= 3; nu++) {
            _M_E_F[mu][nu] = M_E_F[mu][nu][i];
        }
    }

    inversion4x4(_M_E_F, _M_E_F_inv);

    double M_B[4][4], M_B_inv[4][4];

    for (int mu = 0; mu <= 3; mu++) {
        for (int nu = 0; nu <= 3; nu++) {
            M_B[mu][nu] =  M_B_G[mu][nu][i];
            
            for (int alpha = 0; alpha <= 3; alpha++) {
                for (int beta = 0; beta <= 3; beta++) {
                    M_B[mu][nu] += - M_E_G[mu][alpha][i]*_M_E_F_inv[alpha][beta]*M_B_F[beta][nu][i];
                }
            }
        }
    }

    inversion4x4(M_B, M_B_inv);

    // (1/d) dd/dx0 of the density used in the field sums
    const double dlnd = field_sph ? field_sph->expansion[i] : dd[i]/d[i];

    double aG[4] = {0,0,0,0}, aF[4] = {0,0,0,0}, ddE[4] = {0,0,0,0}, ddB[4] = {0,0,0,0};

    for(int ii = 1; ii <= 3; ii++){

        aG[ii] =   u[0][i]*(dlnd - 1./x0)*GG[0][ii][i] 
                 + u[0][i]*d[i]/x0*_G_[ii][i]
                 + u[3][i]*(x0)*GG[3][ii][i];

        aF[ii] =   u[0][i]*(dlnd - 1./x0)*FF[0][ii][i] 
                 + u[0][i]*d[i]/x0*_F_[ii][i]
                 + u[3][i]*(x0)*FF[3][ii][i];

    }

    aG[3] += u[3][i]*(1./x0)*GG[0][0][i] + u[0][i]*(1./x0)*GG[0][3][i];
    aF[3] += u[3][i]*(1./x0)*FF[0][0][i] + u[0][i]*(1./x0)*FF[0][3][i];

    for(int mu = 0; mu <= 3; mu++){
        for(int nu = 0; nu <= 3; nu++){
            aG[mu] -= M_U_G[mu][nu][i]*ddu[nu][i];
            aF[mu] -= M_U_F[mu][nu][i]*ddu[nu][i];
        }    
    }

    for (int mu = 0; mu <= 3; mu++) {
        for (int nu = 0; nu <= 3; nu++) {
            ddB[mu] +=  M_B_inv[mu][nu]*aG[nu];
       
            for (int alpha = 0; alpha <= 3; alpha++) {
                for (int beta = 0; beta <= 3; beta++) {
                    ddB[mu] -= M_B_inv[mu][nu]*M_E_G[nu][alpha][i]*_M_E_F_inv[alpha][beta]*aF[beta];    
                }
            }
        }
    }
    
    for (int mu = 0; mu <= 3; mu++) {
        for (int nu = 0; nu <= 3; nu++) {
            ddE[mu] += _M_E_F_inv[mu][nu]*aF[nu];

            for (int alpha = 0; alpha <= 3; alpha++) {
                ddE[mu] -= _M_E_F_inv[mu][nu]*M_B_F[nu][alpha][i]*ddB[alpha];
            }
        }
    }

    //std::cout<<" loadeletro 6 "<<std::endl;

    dE[0][i] = (ddE[0] - 1.*u[3][i]*(   x0)*E[3][i])/u[0][i];
    dE[1][i] = ddE[1]/u[0][i]; 
    dE[2][i] = ddE[2]/u[0][i]; 
    dE[3][i] = (ddE[3] - u[0][i]*(1./x0)*E[3][i] - u[3][i]*(1./x0)*E[0][i])/u[0][i]; 

    dB[0][i] = (ddB[0] - 1.*u[3][i]*(   x0)*B[3][i])/u[0][i];
    dB[1][i] = ddB[1]/u[0][i]; 
    dB[2][i] = ddB[2]/u[0][i]; 
    dB[3][i] = (ddB[3] - u[0][i]*(1./x0)*B[3][i] - u[3][i]*(1./x0)*B[0][i])/u[0][i]; 

    //std::cout<<" loadeletro 7 "<<std::endl;
}

// eos <= 2. With eos >= 3 the axial charge is in loadChargeDynamics.
void ParticleSystem::loadAxialChargeDynamics(int i){
    double x0 = x[0][i];

    if(globals->axial_diffusion_mode >= 1){


        // Efeito de separação quiral. O B[mu] do código é - B físico, daí o sinal de menos em F.
        double cme = 0., cse = 0.;
        if(globals->anomalous_current_mode >= 1) anomalousConductivities(chemical_potential[1][i], chemical_potential[3][i], charge_density[1][i],
                                charge_density[3][i], e[i] + p[i], cme, cse);

        for (int mu = 1; mu <= 3; mu++){
            for (int nu = 0; nu <= 3; nu++){
                M_charge_diffusion[3][mu][nu][i] = -(u[mu][i]*charge_diffusion_cov[3][nu][i] + delta_charge_diffusion[3][i]/tau_charge_diffusion[3][i]*charge_diffusion[3][mu][i]*M_theta[nu][i]);
            }

            F_charge_diffusion[3][mu][i] = - charge_diffusion[3][mu][i]/tau_charge_diffusion[3][i]
                          - delta_charge_diffusion[3][i]/tau_charge_diffusion[3][i]*charge_diffusion[3][mu][i]*F_theta[i] 
                          - cse*(B[mu][i] + Bs[mu][i])/tau_charge_diffusion[3][i];
        }

        for (int alpha = 0; alpha <= 3; alpha++){
            M_charge_diffusion[3][0][alpha][i] = - charge_diffusion_cov[3][alpha][i]/u_[0][i]; 
            for(int ii = 1; ii <= 3; ii++){
                M_charge_diffusion[3][0][alpha][i] += - u_[ii][i]*M_charge_diffusion[3][ii][alpha][i]/u_[0][i];
            }
        }

        for(int ii = 1; ii <= 3; ii++){
            F_charge_diffusion[3][0][i] += - u_[ii][i]*F_charge_diffusion[3][ii][i]/u_[0][i];

        }

    }

    if(globals->axial_density_mode >= 1){

        for (int mu = 0; mu <= 3; mu++){
            M_charge_density[3][mu][i] = - (charge_density[3][i]*delta_ij(0,mu) + M_charge_diffusion[3][0][mu][i])/u[0][i];
        }

        F_charge_density[3][i] = ( u[0][i]*(dd[i]/d[i] - 1./x0)*charge_current[3][0][i] + 
                    u[0][i]*(d[i]/x0)*_N_charge[3][i] +
                    u[3][i]*(x0)*charge_current[3][3][i] 
                )/u[0][i] 
                    - F_charge_diffusion[3][0][i]/u[0][i]
                ;
    }
}

void ParticleSystem::computeDynamicsDerivatives(int i){
    double x0 = x[0][i];

    //std::cout<<" load a "<<std::endl;
    F_theta[i] = - dd[i]/d[i]*u[0][i] + u[0][i]/x0 - u[3][i]*x0*u[3][i]/u[0][i];
    for(int mu = 0; mu <= 3; mu ++) M_theta[mu][i] = delta_ij(0, mu)/u[0][i]; 

    for(int nu = 1; nu <= 3; nu++){
        for(int mu = nu; mu <= 3; mu++){
            for(int alpha = 0; alpha <= 3; alpha++){
                M_stress[mu][nu][alpha][i] =                 
                    - (u[mu][i]*delta_ij(nu, alpha) + u[nu][i]*delta_ij(mu, alpha))/2.
                    - (g[mu][nu] - u[mu][i]*u[nu][i])*M_theta[alpha][i]/3.;

                M_vorticity[mu][nu][alpha][i] = 
                    - (u[mu][i]*delta_ij(nu, alpha) - u[nu][i]*delta_ij(mu, alpha))/2.;
            }

            F_stress[mu][nu][i] = 
                  (d_iuj[mu][nu][i]*g[mu][mu] + d_iuj[nu][mu][i]*g[nu][nu])/2.
                - (g[mu][nu] - u[mu][i]*u[nu][i])*F_theta[i]/3.;

            F_vorticity[mu][nu][i] = 
                (d_iuj[mu][nu][i]*g[mu][mu] - d_iuj[nu][mu][i]*g[nu][nu])/2.;
        }
    }

    // Bulk Matrices
    if(globals->bulk_viscosity_mode >= 1) 
        loadBulkDynamics(i);
    
    // Shear Matrices
    if(globals->shear_viscosity_mode >= 1) 
        loadShearDynamics(i);

    //std::cout<<" load d "<<std::endl;

    // A difusão usa M_e e F_e, e a pressão usa M e F das densidades de carga.
    loadEnergyDensityDynamics(i);

    loadChargeDynamics(i);

    if(!eos->hasAllCharges()) loadAxialChargeDynamics(i);

    loadPressureDynamics(i);
    
    //std::cout<<" load f "<<std::endl;

    F[0][i] = 0;
    for(int alpha = 0; alpha <= 3; alpha++){
        M[0][alpha][i] = u_[alpha][i];
    }

    for(int ii = 1; ii <= 3; ii++){
        F[ii][i] =   u[0][i]*(dd[i]/d[i] - 1./x0)*TT[0][ii][i]
                   + u[0][i]*(d[i]/x0)*_T_[ii][i]
                   + u[3][i]*(x0)*TT[3][ii][i]
                   - (F_e[i])*u[0][i]*u[ii][i] + (F_p[i] + F_bulk[i])*(g[0][ii] - u[0][i]*u[ii][i])
                   - F_shear[0][ii][i]  
        ;

        for(int alpha = 0; alpha <= 3; alpha++){
            M[ii][alpha][i] = (M_e[alpha][i])*u[0][i]*u[ii][i] - (M_p[alpha][i] + M_bulk[alpha][i])*(g[0][ii] - u[0][i]*u[ii][i])
                            + (e[i]+p[i]+bulk[i])*(u[ii][i]*delta_ij(0,alpha) + u[0][i]*delta_ij(ii,alpha)) 
                            + M_shear[0][ii][alpha][i]
            ;
        }
    }

    F[3][i] += u[0][i]*(1./x0)*TT[0][3][i] + u[3][i]*(1./x0)*TT[0][0][i];

    
    // MATRIX INVERSION TO GET Du

    double MM[4][4],  Minv[4][4];  

    for (int mu = 0; mu < 4; mu++) {
        for (int nu = 0; nu < 4; nu++) {
            MM[mu][nu] = M[mu][nu][i];
        }
    }

    inversion4x4(MM, Minv);

    for(int mu = 0; mu < 4; mu++){
        for(int nu = 0; nu < 4; nu++) {
            ddu[mu][i] += Minv[mu][nu]*F[nu][i];
        }
    }

    du[0][i] = (ddu[0][i] - 1.*u[3][i]*(   x0)*u[3][i])/u[0][i];
    du[1][i] = ddu[1][i]/u[0][i]; 
    du[2][i] = ddu[2][i]/u[0][i]; 
    du[3][i] = (ddu[3][i] - 2.*u[0][i]*(1./x0)*u[3][i])/u[0][i]; 

    theta[i] = F_theta[i];
    for(int alpha = 0; alpha <= 3; alpha ++){
        theta[i] += M_theta[alpha][i]*ddu[alpha][i]; 
    }
       
    
    de[i] = F_e[i];
    for(int alpha = 0; alpha <= 3; alpha ++){
        de[i] += M_e[alpha][i]*ddu[alpha][i]; 
    }
    de[i] /= u[0][i];

    // Bulk Derivative
    if(globals->bulk_viscosity_mode >= 1){
        dbulk[i] = F_bulk[i];
        for(int alpha= 0; alpha<= 3; alpha++){
            dbulk[i] += M_bulk[alpha][i]*ddu[alpha][i]; 
        }
        dbulk[i] /= u[0][i];
    }

    // Shear Derivative
    if(globals->shear_viscosity_mode >= 1){
        for(int jj = 1; jj <= 3; jj++){
            for(int ii = jj; ii <= 3; ii++){ 
                dshear[ii][jj][i] = F_shear[ii][jj][i];
                for(int alpha = 0; alpha <= 3; alpha++)
                    dshear[ii][jj][i] += M_shear[ii][jj][alpha][i]*ddu[alpha][i];
            }
        }

        dshear[3][1][i] -= u[0][i]*( 1./x0 )*shear[3][1][i] + u[3][i]*( 1./x0  )*shear[0][1][i];
        dshear[3][2][i] -= u[0][i]*( 1./x0 )*shear[3][2][i] + u[3][i]*( 1./x0  )*shear[0][2][i];
        dshear[3][3][i] -= 2.*(u[0][i]*( 1./x0 )*shear[3][3][i] + u[3][i]*( 1./x0  )*shear[0][3][i]);

        for(int jj = 1; jj < 4; jj++){
            for(int ii = jj; ii < 4; ii++){ 
                dshear[ii][jj][i] /= u[0][i];
            }
        }
    }

    if(globals->baryon_density_mode >= 1){
        dcharge_density[0][i] = F_charge_density[0][i];
        for(int alpha = 0; alpha <= 3; alpha ++){
            dcharge_density[0][i] += M_charge_density[0][alpha][i]*ddu[alpha][i]; 
        }
        dcharge_density[0][i] /= u[0][i];
    }

    if(globals->baryon_diffusion_mode >= 1){
        for(int ii  = 0; ii <=3; ii++){
            dcharge_diffusion[0][ii][i] = F_charge_diffusion[0][ii][i];
            for(int alpha = 0; alpha <= 3; alpha ++){
                dcharge_diffusion[0][ii][i] += M_charge_diffusion[0][ii][alpha][i]*ddu[alpha][i]; 
            }
        }

        dcharge_diffusion[0][0][i] = (dcharge_diffusion[0][0][i]  - 1.*u[3][i]*(   x0)*charge_diffusion[0][3][i])/u[0][i];
        dcharge_diffusion[0][1][i] = dcharge_diffusion[0][1][i] /u[0][i]; 
        dcharge_diffusion[0][2][i] = dcharge_diffusion[0][2][i] /u[0][i]; 
        dcharge_diffusion[0][3][i] = (dcharge_diffusion[0][3][i]  - u[0][i]*(1./x0)*charge_diffusion[0][3][i] - u[3][i]*(1./x0)*charge_diffusion[0][0][i])/u[0][i]; 
    }

    if(globals->electric_density_mode >= 1){
        dcharge_density[1][i] = F_charge_density[1][i];
        for(int alpha = 0; alpha <= 3; alpha ++){
            dcharge_density[1][i] += M_charge_density[1][alpha][i]*ddu[alpha][i]; 
        }
        dcharge_density[1][i] /= u[0][i];
    }

    if(globals->electric_diffusion_mode >= 1){
        for(int ii  = 0; ii <=3; ii++){
            dcharge_diffusion[1][ii][i] = F_charge_diffusion[1][ii][i];
            for(int alpha = 0; alpha <= 3; alpha ++){
                dcharge_diffusion[1][ii][i] += M_charge_diffusion[1][ii][alpha][i]*ddu[alpha][i]; 
            }
        }

        dcharge_diffusion[1][0][i] = (dcharge_diffusion[1][0][i]  - 1.*u[3][i]*(   x0)*charge_diffusion[1][3][i])/u[0][i];
        dcharge_diffusion[1][1][i] = dcharge_diffusion[1][1][i] /u[0][i]; 
        dcharge_diffusion[1][2][i] = dcharge_diffusion[1][2][i] /u[0][i]; 
        dcharge_diffusion[1][3][i] = (dcharge_diffusion[1][3][i]  - u[0][i]*(1./x0)*charge_diffusion[1][3][i] - u[3][i]*(1./x0)*charge_diffusion[1][0][i])/u[0][i]; 
    }


    if(globals->axial_density_mode >= 1){
        dcharge_density[3][i] = F_charge_density[3][i];
        for(int alpha = 0; alpha <= 3; alpha ++){
            dcharge_density[3][i] += M_charge_density[3][alpha][i]*ddu[alpha][i]; 
        }
        dcharge_density[3][i] /= u[0][i];  
    }

    if(globals->axial_diffusion_mode >= 1){
        for(int ii  = 0; ii <=3; ii++){
            dcharge_diffusion[3][ii][i] = F_charge_diffusion[3][ii][i];
            for(int alpha = 0; alpha <= 3; alpha ++){
                dcharge_diffusion[3][ii][i] += M_charge_diffusion[3][ii][alpha][i]*ddu[alpha][i]; 
            }
        }
        
        dcharge_diffusion[3][0][i] = (dcharge_diffusion[3][0][i]  - 1.*u[3][i]*(   x0)*charge_diffusion[3][3][i])/u[0][i];
        dcharge_diffusion[3][1][i] = dcharge_diffusion[3][1][i] /u[0][i]; 
        dcharge_diffusion[3][2][i] = dcharge_diffusion[3][2][i] /u[0][i]; 
        dcharge_diffusion[3][3][i] = (dcharge_diffusion[3][3][i]  - u[0][i]*(1./x0)*charge_diffusion[3][3][i] - u[3][i]*(1./x0)*charge_diffusion[3][0][i])/u[0][i]; 
    }

    for(int jj = 1; jj <= 3; jj++){
        for(int ii = jj; ii <= 3; ii++){ 
            stress[ii][jj][i] = F_stress[ii][jj][i];
            vorticity[ii][jj][i] = F_vorticity[ii][jj][i];
            for(int alpha = 0; alpha <= 3; alpha++){
                stress[ii][jj][i] += M_stress[ii][jj][alpha][i]*ddu[alpha][i];
                vorticity[ii][jj][i] += M_vorticity[ii][jj][alpha][i]*ddu[alpha][i];
            }
            if (ii != jj){ 
                stress[jj][ii][i] = stress[ii][jj][i];
                vorticity[jj][ii][i] = -vorticity[ii][jj][i];
            }
        }
    }

    for (int ii = 1; ii <= 3; ++ii) {
        stress[0][ii][i] = (stress[1][ii][i]*u[1][i] + stress[2][ii][i]*u[2][i] + stress[3][ii][i]*u[3][i]*x0*x0)/u[0][i];
        stress[ii][0][i] = stress[0][ii][i];

        vorticity[0][ii][i] = (vorticity[1][ii][i]*u[1][i] + vorticity[2][ii][i]*u[2][i] + vorticity[3][ii][i]*u[3][i]*x0*x0)/u[0][i];
        vorticity[ii][0][i] = -vorticity[0][ii][i];
    }

    stress[0][0][i] = stress[1][1][i] + stress[2][2][i] + stress[3][3][i]*x0*x0;
    double dT = delt_de[i]*de[i];
    for(int a = 0; a < 4; a++) dT += delt_dcharge_density[a][i]*dcharge_density[a][i];
    deltdx[0][i] = dT - v[1][i]*deltdx[1][i] - v[2][i]*deltdx[2][i] - v[3][i]*deltdx[3][i];
    deledx[0][i] = de[i] - v[1][i]*deledx[1][i] - v[2][i]*deledx[2][i] - v[3][i]*deledx[3][i];

    loadVorticityVector(i);
}

// Vetor de vorticidade, a partir de vorticity[mu][nu] (contravariante) já completo.
void ParticleSystem::loadVorticityVector(int i){
    const double g_cov[4] = {g_[0][0], g_[1][1], g_[2][2], g_[3][3]},
                 u_cov[4] = {u_[0][i], u_[1][i], u_[2][i], u_[3][i]};
    double w[4][4], w_cov[4][4], w_vector[4];

    for(int mu = 0; mu <= 3; mu++)
        for(int nu = 0; nu <= 3; nu++) w[mu][nu] = vorticity[mu][nu][i];

    lowerVorticity(g_cov, w, w_cov);
    vorticityVector(x[0][i], u_cov, w_cov, w_vector);

    for(int mu = 0; mu <= 3; mu++) vorticity_vector[mu][i] = w_vector[mu];
}

// Campos que só vão para a superfície de freeze-out. Precisa de Du e de deltdx[0] já calculados.
void ParticleSystem::loadSurfaceFields(int i){
    Particle *part = vecParticle[i];

    // Os modos 2 e 3 não calculam a vorticidade: a mesma expressão do modo 1, com d_iuj e Du.
    if(globals->system_dynamics_mode == 2 || globals->system_dynamics_mode == 3){
        for(int ii = 1; ii <= 3; ii++)
            for(int jj = 1; jj <= 3; jj++)
                vorticity[ii][jj][i] = (d_iuj[ii][jj][i]*g[ii][ii] - d_iuj[jj][ii][i]*g[jj][jj]
                                      - u[ii][i]*ddu[jj][i] + u[jj][i]*ddu[ii][i])/2.;
        for(int ii = 1; ii <= 3; ii++){
            vorticity[0][ii][i] = - (vorticity[1][ii][i]*u_[1][i] + vorticity[2][ii][i]*u_[2][i] + vorticity[3][ii][i]*u_[3][i])/u_[0][i];
            vorticity[ii][0][i] = -vorticity[0][ii][i];
        }
        loadVorticityVector(i);
    }

    const double u_cov[4] = {u_[0][i], u_[1][i], u_[2][i], u_[3][i]},
                 dT[4] = {deltdx[0][i], deltdx[1][i], deltdx[2][i], deltdx[3][i]};
    double du_cov[4][4], varpi[4][4]; // du_cov[mu][nu] = d_mu u_nu

    for(int nu = 0; nu <= 3; nu++){
        double d0u = ddu[nu][i]; // d_0 u^nu = (Du^nu - u^i d_i u^nu)/u^0
        for(int ii = 1; ii <= 3; ii++){
            d0u -= u[ii][i]*d_iuj[ii][nu][i];
            du_cov[ii][nu] = g_[nu][nu]*d_iuj[ii][nu][i];
        }
        du_cov[0][nu] = g_[nu][nu]*d0u/u[0][i];
    }
    thermalVorticity(t[i] + 1e-16, u_cov, dT, du_cov, varpi);

    for(int k = 0; k < 6; k++){
        const int mu = VORTICITY_PAIRS[k][0], nu = VORTICITY_PAIRS[k][1];
        part->thermal_vorticity[k] = varpi[mu][nu];
        part->kinematic_vorticity[k] = g_[mu][mu]*g_[nu][nu]*vorticity[mu][nu][i];
    }
    for(int mu = 0; mu <= 3; mu++) part->vorticity_vector[mu] = vorticity_vector[mu][i];

    part->kappa[0] = kappa[0][0][i];
    part->kappa[1] = kappa[0][1][i];
    part->kappa[2] = kappa[1][1][i];
    for(int a = 0; a < 2; a++) part->tau_charge_diffusion[a] = tau_charge_diffusion[a][i];
}
