#include "particlesystem.hpp"
#include "kernel.hpp"
#include <iostream>
#include <algorithm> 

void ParticleSystem::loadingDynamics(int i, int rk, double x0){
    for(int nu = 1; nu <= 3; nu++){ 
        u[nu][i] = vecParticle[i]->u[nu] + globals->rk1[rk]*vecParticle[i]->du[nu][rk];
        u_[nu][i] = g_[nu][nu]*u[nu][i];
        x[nu][i] = vecParticle[i]->x[nu] + globals->rk1[rk]*vecParticle[i]->dx[nu][rk];
    }

    u[0][i] = sqrt(1. + u[1][i]*u[1][i] + u[2][i]*u[2][i] + u[3][i]*u[3][i]*x0*x0);
    u_[0][i] = u[0][i];
    x[0][i] = x0;

    for(int nu = 0; nu <= 3; nu++){
        v[nu][i] = u[nu][i]/u[0][i];
    }

    //d[i] = vecParticle[i]->d + globals->rk1[rk]*vecParticle[i]->dd[rk];
    nu[i] = vecParticle[i]->nu;

    e[i] = vecParticle[i]->e + globals->rk1[rk]*vecParticle[i]->de[rk];

    /*if(vecParticle[i]->e <= 0 || e[i] <= 0) {
        std::cout<<vecParticle[i]->e<<" "<<e[i]<<" "<<rk<<std::endl;
    }*/

    //if(e[i] <= 0) e[i] = vecParticle[i]->e;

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
        e[i] = vecParticle[i]->e; // Revert to old energy if new energy is non-physical
    }

    

    if(globals->bulk_viscosity_mode >= 1)
        bulk[i] = vecParticle[i]->bulk + globals->rk1[rk]*vecParticle[i]->dbulk[rk];

    
    if(globals->shear_viscosity_mode >= 1){
        for (int ij = 1; ij <= 3; ++ij) {  
            for (int ii = ij ; ii <= 3; ++ii) {  
                shear[ii][ij][i] = vecParticle[i]->shear[ii][ij] + globals->rk1[rk]*vecParticle[i]->dshear[ii][ij][rk];
                if (ii != ij) 
                    shear[ij][ii][i] = shear[ii][ij][i]; 
            }
        }

        for (int ii = 1; ii <= 3; ++ii) {
            shear[0][ii][i] = (shear[1][ii][i]*u[1][i] + shear[2][ii][i]*u[2][i] + shear[3][ii][i]*u[3][i]*x0*x0)/u[0][i];
            shear[ii][0][i] = shear[0][ii][i];
        }

        shear[0][0][i] = shear[1][1][i] + shear[2][2][i] + shear[3][3][i]*x0*x0;        
    }

    if(globals->baryon_density_mode >= 1)
        nb[i] = vecParticle[i]->nb + globals->rk1[rk]*vecParticle[i]->dnb[rk];

    if(globals->electric_density_mode >= 1)
        ne[i] = vecParticle[i]->ne + globals->rk1[rk]*vecParticle[i]->dne[rk];

    if(globals->axial_density_mode >= 1){
        n5[i] = vecParticle[i]->n5 + globals->rk1[rk]*vecParticle[i]->dn5[rk];
        double a = pi*pi*t[i]*t[i],
               b = 3.*pi*pi*n5[i]/Nc/Nf,
               c = 3.*pi*pi*ne[i]/Nc/Nf,
               p_u = a,
               q_u = -(b + c),
               uu = solveCubic(p_u, q_u),
               p_v = a,
               q_v = -(b - c),
               vv = solveCubic(p_v, q_v);

        mu_5[i] = (uu + vv) / 2.0;
        mu_e[i] = (uu - vv) / 2.0;
    }
    

    if(globals->baryon_diffusion_mode >= 1){
        for(int nu = 1; nu <= 3; nu++){ 
            Vb[nu][i] = vecParticle[i]->Vb[nu] + globals->rk1[rk]*vecParticle[i]->dVb[nu][rk];
            Vb_[nu][i] = g_[nu][nu]*Vb[nu][i];
        }
        Vb[0][i] = (Vb[1][i]*u[1][i] + Vb[2][i]*u[2][i] + Vb[3][i]*u[3][i]*x0*x0)/u[0][i];
        Vb_[0][i] = Vb[0][i];
        
    }

    if(globals->electric_diffusion_mode >= 1){
        for(int nu = 1; nu <= 3; nu++){ 
            Ve[nu][i] = vecParticle[i]->Ve[nu] + globals->rk1[rk]*vecParticle[i]->dVe[nu][rk];
            Ve_[nu][i] = g_[nu][nu]*Ve[nu][i];
        }
        Ve[0][i] = (Ve[1][i]*u[1][i] + Ve[2][i]*u[2][i] + Ve[3][i]*u[3][i]*x0*x0)/u[0][i];
        Ve_[0][i] = Ve[0][i];
        
    }

    if(globals->axial_diffusion_mode >= 1){
        for(int nu = 1; nu <= 3; nu++){
            V5[nu][i] = vecParticle[i]->V5[nu] + globals->rk1[rk]*vecParticle[i]->dV5[nu][rk];
            V5_[nu][i] = g_[nu][nu]*V5[nu][i];
        }
        V5[0][i] = (V5[1][i]*u[1][i] + V5[2][i]*u[2][i] + V5[3][i]*u[3][i]*x0*x0)/u[0][i];
        V5_[0][i] = V5[0][i];
        
    }

    for (int mu = 0; mu <= 3; ++mu) Jb[mu][i] = nb[i]*u[mu][i] + Vb[mu][i];
    for (int mu = 0; mu <= 3; ++mu) Je[mu][i] = ne[i]*u[mu][i] + Ve[mu][i];
    for (int mu = 0; mu <= 3; ++mu) J5[mu][i] = n5[i]*u[mu][i] + V5[mu][i];

    if(globals->electromagnetic_field_mode >= 1){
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

            FF[mu][nu][i] -= u_[alpha][i]*g_[beta][beta]*B[beta][i]/x0;
            GG[mu][nu][i] += u_[alpha][i]*g_[beta][beta]*E[beta][i]/x0;


            mu = odd[ii][0];
            nu = odd[ii][1];
            alpha = odd[ii][2];
            beta = odd[ii][3];

            FF[mu][nu][i] += u_[alpha][i]*g_[beta][beta]*B[beta][i]/x0;
            GG[mu][nu][i] -= u_[alpha][i]*g_[beta][beta]*E[beta][i]/x0;
        }
    }

    // Termodynamics

    double e_aux = e[i],
           nb_aux = nb[i],
           p_aux = 0,
           t_aux = 0,
           s_aux = 0,
           mu_b_aux = 0,
           delp_de_aux = 0.,
           delp_dnb_aux = 0.,
           delt_de_aux = 0.,
           delt_dnb_aux = 0.,
           delmu_b_de_aux = 0.,
           delmu_b_dnb_aux = 0.,
           cs2_aux = 0;

    eos->getValues(e_aux, nb_aux, 
                   &p_aux, &s_aux, &t_aux, &mu_b_aux,
                   &delp_de_aux, &delp_dnb_aux, 
                   &delt_de_aux, &delt_dnb_aux,
                   &delmu_b_de_aux, &delmu_b_dnb_aux,
                   &cs2_aux);

    p[i] = p_aux;
    t[i] = t_aux;
    s[i] = s_aux;
    mu_b[i] = mu_b_aux;
    delp_de[i] = delp_de_aux;
    delp_dnb[i] = delp_dnb_aux;
    delt_de[i] = delt_de_aux;
    delt_dnb[i] = delt_dnb_aux;
    delmu_b_de[i] = delmu_b_de_aux;
    delmu_b_dnb[i] = delmu_b_dnb_aux;
    cs2[i] = cs2_aux;

    for (int nu = 0; nu <= 3; ++nu) {
        for (int mu = 0; mu <= 3; ++mu) {
            TT[mu][nu][i] = 
                e[i]*u[mu][i]*u[nu][i] - (p[i] + bulk[i])*(g[mu][nu] - u[mu][i]*u[nu][i]) + shear[mu][nu][i]
            ;
        }
    }    

    getBulkTransportCoefficients(i);
    getShearTransportCoefficients(i);

}

void ParticleSystem::updateQuantites(int i, int rk, double x0){
    /*for(int l = grid->grid[i][0] - 1; l <= grid->grid[i][0] + 1; l++){
    for(int m = grid->grid[i][1] - 1; m <= grid->grid[i][1] + 1; m++){
    for(int n = grid->grid[i][2] - 1; n <= grid->grid[i][2] + 1; n++){

        int i_grid = l + m*grid->ngrid[0] + n*grid->ngrid[0]*grid->ngrid[1];
        
        if(grid->grid_start_at_particle[i_grid] == -1) continue;

        for(int jj = grid->grid_start_at_particle[i_grid]; 
                jj <= grid->grid_end_at_particle[i_grid]; 
                jj++){

            int j = grid->particle_position_at_grid[jj];

            double r1 = x[1][i] - x[1][j],
                   r2 = x[2][i] - x[2][j],
                   r3 = x[3][i] - x[3][j],
                   k = kernel(r1, r2, r3, globals->hx);

            e[i] += (vecParticle[j]->e + globals->rk1[rk]*vecParticle[j]->de[rk])*nu[j]*k/d[j];

            if(globals->baryon_density_mode >= 1)
            nb[i] += (vecParticle[j]->nb + globals->rk1[rk]*vecParticle[j]->dnb[rk])*nu[j]*k/d[j];

            if(globals->electric_density_mode >= 1)
            ne[i] += (vecParticle[j]->ne + globals->rk1[rk]*vecParticle[j]->dne[rk])*nu[j]*k/d[j];
        
            if(globals->axial_density_mode >= 1)
            n5[i] += (vecParticle[j]->n5 + globals->rk1[rk]*vecParticle[j]->dn5[rk])*nu[j]*k/d[j];

            if(globals->baryon_diffusion_mode >= 1){
            for(int mu = 1; mu <= 3; mu++){ 
            Vb[mu][i] += (vecParticle[j]->Vb[mu] + globals->rk1[rk]*vecParticle[j]->dVb[mu][rk])*nu[j]*k/d[j];
            }
            }

            if(globals->electric_diffusion_mode >= 1){
            for(int mu = 1; mu <= 3; mu++){ 
            Ve[mu][i] += (vecParticle[j]->Ve[mu] + globals->rk1[rk]*vecParticle[j]->dVe[mu][rk])*nu[j]*k/d[j];
            }
            }

            if(globals->axial_diffusion_mode >= 1){
            for(int mu = 1; mu <= 3; mu++){
            V5[mu][i] += (vecParticle[j]->V5[mu] + globals->rk1[rk]*vecParticle[j]->dV5[mu][rk])*nu[j]*k/d[j];
            }
            }

            if(globals->electromagnetic_field_mode >= 1){
            for(int mu = 1; mu <= 3; mu++){ //3D
            E[mu][i] += (vecParticle[j]->E[mu] + globals->rk1[rk]*vecParticle[j]->dE[mu][rk])*nu[j]*k/d[j];
            B[mu][i] += (vecParticle[j]->B[mu] + globals->rk1[rk]*vecParticle[j]->dB[mu][rk])*nu[j]*k/d[j];
            }
            }


            if(globals->bulk_viscosity_mode >= 1)
            bulk[i] += (vecParticle[j]->bulk + globals->rk1[rk]*vecParticle[j]->dbulk[rk])*nu[j]*k/d[j];         
        
            if(globals->shear_viscosity_mode >= 1){
            for (int ij = 1; ij <= 3; ++ij) {  
            for (int ii = ij ; ii <= 3; ++ii) {  
            shear[ii][ij][i] += (vecParticle[j]->shear[ii][ij] + globals->rk1[rk]*vecParticle[j]->dshear[ii][ij][rk])*nu[j]*k/d[j];
            }
            }      
            }        
        }
    }
    }
    }


    if(vecParticle[i]->e <= 0 || e[i] <= 0) {
        std::cout<<vecParticle[i]->e<<" "<<e[i]<<" "<<rk<<std::endl;
    }
    
    if(globals->shear_viscosity_mode >= 1){
        for (int ij = 1; ij <= 3; ++ij) {  
            for (int ii = ij ; ii <= 3; ++ii) {
                if (ii != ij) 
                    shear[ij][ii][i] = shear[ii][ij][i]; 
            }
        }

        for (int ii = 1; ii <= 3; ++ii) {
            shear[0][ii][i] = (shear[1][ii][i]*u[1][i] + shear[2][ii][i]*u[2][i] + shear[3][ii][i]*u[3][i]*x0*x0)/u[0][i];
            shear[ii][0][i] = shear[0][ii][i];
        }

        shear[0][0][i] = shear[1][1][i] + shear[2][2][i] + shear[3][3][i]*x0*x0;        
    }

    if(globals->axial_density_mode >= 1){
        double a = pi*pi*t[i]*t[i],
               b = 3.*pi*pi*n5[i]/Nc/Nf,
               c = 3.*pi*pi*ne[i]/Nc/Nf,
               p_u = a,
               q_u = -(b + c),
               uu = solveCubic(p_u, q_u),
               p_v = a,
               q_v = -(b - c),
               vv = solveCubic(p_v, q_v);

        mu_5[i] = (uu + vv) / 2.0;
        mu_e[i] = (uu - vv) / 2.0;
    }
    

    if(globals->baryon_diffusion_mode >= 1){
        for(int nu = 1; nu <= 3; nu++){ 
            Vb_[nu][i] = g_[nu][nu]*Vb[nu][i];
        }
        Vb[0][i] = (Vb[1][i]*u[1][i] + Vb[2][i]*u[2][i] + Vb[3][i]*u[3][i]*x0*x0)/u[0][i];
        Vb_[0][i] = Vb[0][i];
        
    }

    if(globals->electric_diffusion_mode >= 1){
        for(int nu = 1; nu <= 3; nu++){ 
            Ve_[nu][i] = g_[nu][nu]*Ve[nu][i];
        }
        Ve[0][i] = (Ve[1][i]*u[1][i] + Ve[2][i]*u[2][i] + Ve[3][i]*u[3][i]*x0*x0)/u[0][i];
        Ve_[0][i] = Ve[0][i];
        
    }

    if(globals->axial_diffusion_mode >= 1){
        for(int nu = 1; nu <= 3; nu++){
            V5_[nu][i] = g_[nu][nu]*V5[nu][i];
        }
        V5[0][i] = (V5[1][i]*u[1][i] + V5[2][i]*u[2][i] + V5[3][i]*u[3][i]*x0*x0)/u[0][i];
        V5_[0][i] = V5[0][i];
        
    }

    for (int mu = 0; mu <= 3; ++mu) Jb[mu][i] = nb[i]*u[mu][i] + Vb[mu][i];
    for (int mu = 0; mu <= 3; ++mu) Je[mu][i] = ne[i]*u[mu][i] + Ve[mu][i];
    for (int mu = 0; mu <= 3; ++mu) J5[mu][i] = n5[i]*u[mu][i] + V5[mu][i];

    if(globals->electromagnetic_field_mode >= 1){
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

            FF[mu][nu][i] -= u_[alpha][i]*g_[beta][beta]*B[beta][i]/x0;
            GG[mu][nu][i] += u_[alpha][i]*g_[beta][beta]*E[beta][i]/x0;


            mu = odd[ii][0];
            nu = odd[ii][1];
            alpha = odd[ii][2];
            beta = odd[ii][3];

            FF[mu][nu][i] += u_[alpha][i]*g_[beta][beta]*B[beta][i]/x0;
            GG[mu][nu][i] -= u_[alpha][i]*g_[beta][beta]*E[beta][i]/x0;
        }
    }

    // Termodynamics

    double e_aux = e[i],
           nb_aux = nb[i],
           p_aux = 0,
           t_aux = 0,
           s_aux = 0,
           mu_b_aux = 0,
           delp_de_aux = 0.,
           delp_dnb_aux = 0.,
           delt_de_aux = 0.,
           delt_dnb_aux = 0.,
           delmu_b_de_aux = 0.,
           delmu_b_dnb_aux = 0.,
           cs2_aux = 0;

    eos->getValues(e_aux, nb_aux, 
                   &p_aux, &s_aux, &t_aux, &mu_b_aux,
                   &delp_de_aux, &delp_dnb_aux, 
                   &delt_de_aux, &delt_dnb_aux,
                   &delmu_b_de_aux, &delmu_b_dnb_aux,
                   &cs2_aux);

    p[i] = p_aux;
    t[i] = t_aux;
    s[i] = s_aux;
    mu_b[i] = mu_b_aux;
    delp_de[i] = delp_de_aux;
    delp_dnb[i] = delp_dnb_aux;
    delt_de[i] = delt_de_aux;
    delt_dnb[i] = delt_dnb_aux;
    delmu_b_de[i] = delmu_b_de_aux;
    delmu_b_dnb[i] = delmu_b_dnb_aux;
    cs2[i] = cs2_aux;

    for (int nu = 0; nu <= 3; ++nu) {
        for (int mu = 0; mu <= 3; ++mu) {
            TT[mu][nu][i] = 
                e[i]*u[mu][i]*u[nu][i] - (p[i] + bulk[i])*(g[mu][nu] - u[mu][i]*u[nu][i]) + shear[mu][nu][i]
            ;
        }
    }    

    getBulkTransportCoefficients(i);
    getShearTransportCoefficients(i);*/
}

void ParticleSystem::computeSpectatorField(int i, double x0){

    double Ex = 0, Ey = 0, Eeta = 0, Bx = 0, By = 0; 

    for(int j = 0; j < vecSpectator.size(); j++){
        double X    = x[1][i] - vecSpectator[j]->x,
               Y    = x[2][i] - vecSpectator[j]->y,
               ETA  = x[3][i] - vecSpectator[j]->y_b,
               Z    = x0*sinh(ETA),
               r    = sqrt(X*X + Y*Y + Z*Z);

        Ex   += alpha*cosh(ETA)*X/(r * r * r);
        Ey   += alpha*cosh(ETA)*Y/(r * r * r);
        Eeta += alpha*Z/x0/(r * r * r);
        Bx   += alpha*sinh(ETA)*Y/(r * r * r)/x0;
        By   += -alpha*sinh(ETA)*X/(r * r * r)/x0;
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

void ParticleSystem::getShearTransportCoefficients(int i){    

    if(globals->hydrodynamic_mode == 0){
        eta_shear[i] = 0.2*s[i];
        tau_shear[i] = 5.*eta_shear[i]/(e[i]+p[i]);
    }

    if(globals->hydrodynamic_mode == 1){
        eta_shear[i] = 0.08*(e[i]+p[i])/t[i];//s[i];//
        tau_shear[i] = std::max(5.*eta_shear[i]/(e[i]+p[i]),0.005);
    
        /*double t_eta = 0.223/hbarc,
            eta_s_kink  = 0.096,
            a_low = - 0.776*hbarc,
            a_high =  0.37*hbarc,
            b_shear = 4.65;
            eta_shear[i] = eta_s_kink;

        eta_shear[i] += a_low*(t[i] - t_eta)*theta_(t_eta-t[i]);
        eta_shear[i] += a_high*(t[i] - t_eta)*theta_(t[i]-t_eta);
        //eta_shear[i] *= 0.1;
        tau_shear[i] = std::max(b_shear*eta_shear[i]/t[i],0.005);
        eta_shear[i] *= s[i];//(e[i]+p[i])/t[i];//s[i];//*/
    }
};

void ParticleSystem::getBulkTransportCoefficients(int i){

    if(globals->hydrodynamic_mode == 0){
        zeta_bulk[i] = 0.2*s[i];
        tau_bulk[i] = 5.*zeta_bulk[i]/(e[i]+p[i]);
    }

    //// JETSCAPE PARAMETERIZATION
    if(globals->hydrodynamic_mode == 1){

        double t_trans = 0.15/hbarc,
               t_scale = 0.01/hbarc,
               x = t[i]/t_trans,
               y = t_trans/t_scale,
               pp = 2.,
               A = 8.*pi/15.,
               ff = 5.,
               /*ff = 1./2.*(
                (1. + pow(x,pp)) +
                (1. - pow(x,pp))*tanh(y*(x-1))
               ),*/
               causal_cs2 = cs2[i] > 1. ? 1. : cs2[i],
               zeta_over_s = A*ff*pow(1./3. - causal_cs2 , pp);

        zeta_bulk[i] = zeta_over_s*(e[i]+p[i])/t[i];//*s[i];//
        tau_bulk[i] = std::max(zeta_bulk[i]/(e[i] + p[i])/pow(1./3. - causal_cs2 ,pp)/15.,globals->time_step);
    }
};

void ParticleSystem::getBaryonDiffusionTransportCoefficients(int i){
    tau_Vb[i]    = globals->tauvT/t[i];//1.5/hbarc;
    delta_VbVb[i] = tau_Vb[i];
    sigma_b[i]  = globals->sigmaT*t[i];//2.;
};

void ParticleSystem::getEletricDiffusionTransportCoefficients(int i){
    sigma_e[i]  = globals->sigmaT*t[i];
    tau_Ve[i]    = globals->tauvT/t[i];
    delta_VeVe[i] = tau_Ve[i];
}

void ParticleSystem::loadBulkDynamics(int i, double x0){
    F_bulk[i] = -(bulk[i] + zeta_bulk[i]/tau_bulk[i])*F_theta[i]  - bulk[i]/tau_bulk[i];

    for(int mu = 0; mu <= 3; mu++){
        M_bulk[mu][i] = -(bulk[i] + zeta_bulk[i]/tau_bulk[i])*M_theta[mu][i];
    }
}

void ParticleSystem::loadShearDynamics(int i, double x0){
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

void ParticleSystem::loadEnergyDensityDynamics(int i, double x0){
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

    if(globals->electromagnetic_field_mode >= 1 && globals->electric_diffusion_mode >= 1){
        for(int mu = 0; mu <= 3; mu ++) F_e[i] += - (E[mu][i] + Es[mu][i])*Ve_[mu][i];
    }
    
    // PRESSURE //////////////////////////////////////////////////////////////////////
    F_p[i] = delp_de[i]*F_e[i] + delp_dne[i]*F_ne[i] + delp_dnb[i]*F_nb[i];
    for(int mu = 0; mu <= 3; mu ++) M_p[mu][i] = delp_de[i]*M_e[mu][i] + delp_dne[i]*M_ne[mu][i] + delp_dnb[i]*M_nb[mu][i] ; 
}

void ParticleSystem::loadBaryonCharge(int i, double x0){
    if(globals->baryon_diffusion_mode >= 1){

        getBaryonDiffusionTransportCoefficients(i);

        for (int mu = 1; mu <= 3; mu++){
            for (int alpha = 0; alpha <= 3; alpha++){
                M_Vb[mu][alpha][i] = -(u[mu][i]*Vb_[alpha][i] + delta_VbVb[i]/tau_Vb[i]*Vb[mu][i]*M_theta[alpha][i]);
            }

            F_Vb[mu][i] = - Vb[mu][i]/tau_Vb[i]
                          - delta_VbVb[i]/tau_Vb[i]*Vb[mu][i]*F_theta[i]
            ;
        }

        for (int alpha = 0; alpha <= 3; alpha++){
            M_Vb[0][alpha][i] = - Vb_[alpha][i]/u_[0][i]; 
            for(int ii = 1; ii <= 3; ii++){
                M_Vb[0][alpha][i] += - u_[ii][i]*M_Vb[ii][alpha][i]/u_[0][i];
            }
        }

        for(int ii = 1; ii <= 3; ii++){
            F_Vb[0][i] += - u_[ii][i]*F_Vb[ii][i]/u_[0][i];

        }
    }

    if(globals->baryon_density_mode >= 1){
        for (int mu = 0; mu <= 3; mu++){
            M_nb[mu][i] = - (nb[i]*delta_ij(0,mu) + M_Vb[0][mu][i])/u[0][i];
        }

        F_nb[i] = ( u[0][i]*(dd[i]/d[i] - 1./x0)*Jb[0][i] + 
                    u[0][i]*(d[i]/x0)*_Nb_[i] +
                    u[3][i]*(x0)*Jb[3][i] 
                )/u[0][i] 
                    - F_Vb[0][i]/u[0][i]
              ;
    }
}

void ParticleSystem::loadElectricCharge(int i, double x0){

    if(globals->electric_diffusion_mode >= 1){
        getEletricDiffusionTransportCoefficients(i);

        for (int mu = 1; mu <= 3; mu++){
            for (int alpha = 0; alpha <= 3; alpha++){
                M_Ve[mu][alpha][i] = -(u[mu][i]*Ve_[alpha][i] + delta_VeVe[i]/tau_Ve[i]*Ve[mu][i]*M_theta[alpha][i]);
            }

            double sigmab = globals->sigmaB*t[i];
            double ecdotb = (E[0][i]+Es[0][i])*(B[0][i]+Bs[0][i]) - (E[1][i]+Es[1][i])*(B[1][i]+Bs[1][i]) - (E[2][i]+Es[2][i])*(B[2][i]+Bs[2][i]) - x[0][i]*x[0][i]*(E[3][i]+Es[3][i])*(B[3][i]+Bs[3][i]);
            if(ecdotb != 0) ecdotb /= fabs(ecdotb);

            F_Ve[mu][i] =  - Ve[mu][i]/tau_Ve[i]
                           - delta_VeVe[i]/tau_Ve[i]*Ve[mu][i]*F_theta[i]
                           + sigma_e[i]/tau_Ve[i]*(E[mu][i]+Es[mu][i])
                           + sigmab/tau_Ve[i]*(B[mu][i]+Bs[mu][i])*ecdotb
                           //+ mu_5[i]*(B[mu][i] + Bs[mu][i])/2./pi/pi/tau_Ve[i]
                           //+ Nc*vecParticipant.size()/(2.*pi*pi)*mu_5[i]*(1. - mu_5[i]*n5[i]/(e[i]+p[i]))*(B[mu][i] + Bs[mu][i])/tau_Ve[i]
            ;
        }

        for (int alpha = 0; alpha <= 3; alpha++){
            M_Ve[0][alpha][i] = - Ve_[alpha][i]/u_[0][i]; 
            for(int ii = 1; ii <= 3; ii++){
                M_Ve[0][alpha][i] += - u_[ii][i]*M_Ve[ii][alpha][i]/u_[0][i];
            }
        }

        for(int ii = 1; ii <= 3; ii++){
            F_Ve[0][i] += - u_[ii][i]*F_Ve[ii][i]/u_[0][i];

        }

    }

    if(globals->electric_density_mode >= 1){
        for (int mu = 0; mu <= 3; mu++){
            M_ne[mu][i] = - (ne[i]*delta_ij(0,mu) + M_Ve[0][mu][i])/u[0][i];
        }

        F_ne[i] = ( u[0][i]*(dd[i]/d[i] - 1./x0)*Je[0][i] + 
                    u[0][i]*(d[i]/x0)*_Ne_[i] +
                    u[3][i]*(x0)*Je[3][i] 
                )/u[0][i] 
                    - F_Ve[0][i]/u[0][i]
                ;
    }
}

void ParticleSystem::loadElectromagneticDynamics(int i, double x0){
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

    //std::cout<<" loadeletro 4 "<<std::endl;

    inversion4x4(M_B, M_B_inv);

    //std::cout<<" loadeletro 5 "<<std::endl;

    double aG[4] = {0,0,0,0}, aF[4] = {0,0,0,0}, ddE[4] = {0,0,0,0}, ddB[4] = {0,0,0,0};

    for(int ii = 1; ii <= 3; ii++){

        aG[ii] =   u[0][i]*(dd[i]/d[i] - 1./x0)*GG[0][ii][i] 
                 + u[0][i]*d[i]/x0*_G_[ii][i]
                 + u[3][i]*(x0)*GG[3][ii][i];

        aF[ii] =   u[0][i]*(dd[i]/d[i] - 1./x0)*FF[0][ii][i] 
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

void ParticleSystem::loadAnomalousCharge(int i, double x0){

    if(globals->axial_diffusion_mode >= 1){

        sigma_e[i]  = globals->sigmaT*t[i];//2.;
        tau_V5[i]    = globals->tauvT/t[i];//1.5/hbarc;
        delta_V5V5[i] = tau_V5[i];

        for (int mu = 1; mu <= 3; mu++){
            for (int nu = 0; nu <= 3; nu++){
                M_V5[mu][nu][i] = -(u[mu][i]*V5_[nu][i] + delta_V5V5[i]/tau_V5[i]*V5[mu][i]*M_theta[nu][i]);
            }

            F_V5[mu][i] = - V5[mu][i]/tau_V5[i]
                          - delta_V5V5[i]/tau_V5[i]*V5[mu][i]*F_theta[i] 
                          + mu_e[i]*(B[mu][i] + Bs[mu][i])/2./pi/pi/tau_V5[i]
                          //+ Nc*vecParticipant.size()/(2.*pi*pi)*mu_e[i]*(1. - mu_e[i]*ne[i]/(e[i]+p[i]))*(B[mu][i] + Bs[mu][i])/tau_V5[i]
                          ;
        }

        for (int alpha = 0; alpha <= 3; alpha++){
            M_V5[0][alpha][i] = - V5_[alpha][i]/u_[0][i]; 
            for(int ii = 1; ii <= 3; ii++){
                M_V5[0][alpha][i] += - u_[ii][i]*M_V5[ii][alpha][i]/u_[0][i];
            }
        }

        for(int ii = 1; ii <= 3; ii++){
            F_V5[0][i] += - u_[ii][i]*F_V5[ii][i]/u_[0][i];

        }

    }

    if(globals->axial_density_mode >= 1){

        for (int mu = 0; mu <= 3; mu++){
            M_n5[mu][i] = - (n5[i]*delta_ij(0,mu) + M_V5[0][mu][i])/u[0][i];
        }

        F_n5[i] = ( u[0][i]*(dd[i]/d[i] - 1./x0)*J5[0][i] + 
                    u[0][i]*(d[i]/x0)*_N5_[i] +
                    u[3][i]*(x0)*J5[3][i] 
                )/u[0][i] 
                    - F_V5[0][i]/u[0][i]
                ;
    }
}

void ParticleSystem::loadDynamics(int i, double x0){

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
        loadBulkDynamics(i, x0);
    
    // Shear Matrices
    if(globals->shear_viscosity_mode >= 1) 
        loadShearDynamics(i, x0);

    //std::cout<<" load d "<<std::endl;

    loadBaryonCharge(i, x0);

    loadElectricCharge(i, x0);

    loadAnomalousCharge(i, x0);

    loadEnergyDensityDynamics(i, x0);
    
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

    if(globals->electromagnetic_field_mode >= 1) 
        loadElectromagneticDynamics(i, x0);

    du[0][i] = (ddu[0][i] - 1.*u[3][i]*(   x0)*u[3][i])/u[0][i];
    du[1][i] = ddu[1][i]/u[0][i]; 
    du[2][i] = ddu[2][i]/u[0][i]; 
    du[3][i] = (ddu[3][i] - 2.*u[0][i]*(1./x0)*u[3][i])/u[0][i]; 

    theta[i] = F_theta[i];
    for(int alpha = 0; alpha <= 3; alpha ++){
        theta[i] += M_theta[alpha][i]*ddu[alpha][i]; 
    }
    theta[i] /= u[0][i];
       
    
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
        dnb[i] = F_nb[i];
        for(int alpha = 0; alpha <= 3; alpha ++){
            dnb[i] += M_nb[alpha][i]*ddu[alpha][i]; 
        }
        dnb[i] /= u[0][i];
    }

    if(globals->baryon_diffusion_mode >= 1){
        for(int ii  = 0; ii <=3; ii++){
            dVb[ii][i] = F_Vb[ii][i];
            for(int alpha = 0; alpha <= 3; alpha ++){
                dVb[ii][i] += M_Vb[ii][alpha][i]*ddu[alpha][i]; 
            }
        }

        dVb[0][i] = (dVb[0][i]  - 1.*u[3][i]*(   x0)*Vb[3][i])/u[0][i];
        dVb[1][i] = dVb[1][i] /u[0][i]; 
        dVb[2][i] = dVb[2][i] /u[0][i]; 
        dVb[3][i] = (dVb[3][i]  - u[0][i]*(1./x0)*Vb[3][i] - u[3][i]*(1./x0)*Vb[0][i])/u[0][i]; 
    }

    if(globals->electric_density_mode >= 1){
        dne[i] = F_ne[i];
        for(int alpha = 0; alpha <= 3; alpha ++){
            dne[i] += M_ne[alpha][i]*ddu[alpha][i]; 
        }
        dne[i] /= u[0][i];
    }

    if(globals->electric_diffusion_mode >= 1){
        for(int ii  = 0; ii <=3; ii++){
            dVe[ii][i] = F_Ve[ii][i];
            for(int alpha = 0; alpha <= 3; alpha ++){
                dVe[ii][i] += M_Ve[ii][alpha][i]*ddu[alpha][i]; 
            }
        }

        dVe[0][i] = (dVe[0][i]  - 1.*u[3][i]*(   x0)*Ve[3][i])/u[0][i];
        dVe[1][i] = dVe[1][i] /u[0][i]; 
        dVe[2][i] = dVe[2][i] /u[0][i]; 
        dVe[3][i] = (dVe[3][i]  - u[0][i]*(1./x0)*Ve[3][i] - u[3][i]*(1./x0)*Ve[0][i])/u[0][i]; 
    }


    if(globals->axial_density_mode >= 1){
        dn5[i] = F_n5[i];
        for(int alpha = 0; alpha <= 3; alpha ++){
            dn5[i] += M_n5[alpha][i]*ddu[alpha][i]; 
        }
        dn5[i] /= u[0][i];  
    }

    if(globals->axial_diffusion_mode >= 1){
        for(int ii  = 0; ii <=3; ii++){
            dV5[ii][i] = F_V5[ii][i];
            for(int alpha = 0; alpha <= 3; alpha ++){
                dV5[ii][i] += M_V5[ii][alpha][i]*ddu[alpha][i]; 
            }
        }
        
        dV5[0][i] = (dV5[0][i]  - 1.*u[3][i]*(   x0)*V5[3][i])/u[0][i];
        dV5[1][i] = dV5[1][i] /u[0][i]; 
        dV5[2][i] = dV5[2][i] /u[0][i]; 
        dV5[3][i] = (dV5[3][i]  - u[0][i]*(1./x0)*V5[3][i] - u[3][i]*(1./x0)*V5[0][i])/u[0][i]; 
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

    deltdx[0][i] = delt_de[i]*de[i] + delt_dnb[i]*dnb[i] - v[1][i]*deltdx[1][i] - v[2][i]*deltdx[2][i] - v[3][i]*deltdx[3][i];
    deledx[0][i] = de[i] - v[1][i]*deledx[1][i] - v[2][i]*deledx[2][i] - v[3][i]*deledx[3][i];

    for(int ii = 0; ii < 12; ii++){
        int mu = even[ii][0];
        int nu = even[ii][1];
        int alpha = even[ii][2];
        int beta = even[ii][3];

        vorticity_vector[mu][i] -= (1./2.)*u_[nu][i]*g[alpha][alpha]*d_iuj[alpha][beta][i]/x0;

        mu = odd[ii][0];
        nu = odd[ii][1];
        alpha = odd[ii][2];
        beta = odd[ii][3];

        vorticity_vector[mu][i] += (1./2.)*u_[nu][i]*g[alpha][alpha]*d_iuj[alpha][beta][i]/x0;
    }

    vorticity_vector[0][i] = -(vorticity_vector[1][i]*u_[1][i] + vorticity_vector[2][i]*u_[2][i] + vorticity_vector[3][i]*u_[3][i])/u_[0][i];
}