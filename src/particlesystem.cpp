#include "particlesystem.hpp"
#include "kernel.hpp"
#include <iostream>
#include <string>
#include <fstream>
#include <omp.h>
#include <algorithm>
#include <chrono>

ParticleSystem::ParticleSystem(
    Globals* globals_, EOS *eos_, IC* ic
    ){

    globals = globals_;
    vecParticle = ic->vecParticle;
    startParticle = ic->vecParticle[0];
    vecSpectator = ic->vecSpectator;
    vecParticipant = ic->vecParticipant;
    eos = eos_;
    gridsizex1 = 2.*globals->hx; // implementar novos kerneis
    gridsizex2 = 2.*globals->hy; // implementar novos kerneis
    gridsizex3 = 2.*globals->heta; // implementar novos kerneis
    protons = ic->protons;
    startGrids();
    setGridsatStart();
    startDerivativesandGradients();
    setNu();

    if(globals->hydrodynamic_mode == 1 && globals->electromagnetic_field_mode >= 1 )
        initializeElectromagnetism();

    update(globals->initial_time, 0);
};

ParticleSystem::ParticleSystem( 
    Globals* globals_, EOS *eos_, IC* ic, Freezeout *fo_
    ){

    globals = globals_;
    fo = fo_;
    vecParticle = ic->vecParticle;
    startParticle = ic->vecParticle[0];
    vecSpectator = ic->vecSpectator;
    vecParticipant = ic->vecParticipant; 
    eos = eos_;
    gridsizex1 = 2.*globals->hx; // implementar novos kerneis
    gridsizex2 = 2.*globals->hy; // implementar novos kerneis
    gridsizex3 = 2.*globals->heta; // implementar novos kerneis
    protons = ic->protons;
    
    //std::cout<<"1"<<std::endl;
    startGrids(); // Creates grid
    //std::cout<<"2"<<std::endl;
    setGridsatStart(); // Configurates grif
    //std::cout<<"3"<<std::endl;
    startDerivativesandGradients(); // Creates Arrays 
    //std::cout<<"4"<<std::endl;
    setNu(); // Compute SPH mass
    //std::cout<<"5"<<std::endl;

    if(globals->hydrodynamic_mode == 1 && globals->electromagnetic_field_mode >= 1)
        initializeElectromagnetism(); // Initialize the Electromagnetic Field
    
    //std::cout<<"6"<<std::endl;
    update(globals->initial_time, 0); // Atualize the System and compute the first k from runge-kutta
    //std::cout<<"7"<<std::endl;
};

void ParticleSystem::startGrids(){
    double l1 = fabs(globals->x_max - globals->x_min);
    double l2 = fabs(globals->y_max - globals->y_min);
    double l3 = fabs(globals->eta_max - globals->eta_min);

    ngrid1 = int(l1/gridsizex1);
    if(!(ngrid1 & 1)) ngrid1 ++;

    ngrid2 = int(l2/gridsizex2);
    if(!(ngrid2 & 1)) ngrid2 ++;

    ngrid3 = int(l3/gridsizex3);
    if(!(ngrid3 & 1)) ngrid3 ++;

    int l = 0;

    startGrid = new Grid();
    Grid* grid = startGrid;


    for(int k = 0; k < ngrid3; k++){
    for(int j = 0; j < ngrid2; j++){
    for(int i = 0; i < ngrid1; i++){
    
        grid->index1 = i;
        grid->index2 = j;
        grid->index3 = k;
        grid->index = i + ngrid1*j + ngrid1*ngrid2*k;
        
    
    
        vecGrid.push_back(grid);
        grid->next = new Grid();
        grid = grid->next ;
    }
    }
    }

    vecGrid[vecGrid.size()-1]->next = NULL;

};

void ParticleSystem::setGridsatStart(){
    part_number = new int[vecParticle.size()];

    #pragma omp parallel for
    for(int i = 0; i < vecParticle.size(); i++) {

        int g1 = getGridx1(vecParticle[i]->x[1]);
        int g2 = getGridx2(vecParticle[i]->x[2]);
        int g3 = getGridx3(vecParticle[i]->x[3]);

        // Atualiza índices da partícula
        vecParticle[i]->grid1 = g1;
        vecParticle[i]->grid2 = g2;
        vecParticle[i]->grid3 = g3;
        
        vecParticle[i]->grid = g1 + g2*ngrid1 + g3*ngrid1*ngrid2;

        part_number[i] = i;
    }

    std::sort(part_number, part_number + vecParticle.size(),
          [&](int a, int b) {
              return vecParticle[a]->grid < vecParticle[b]->grid;
          });


    vecGrid[vecParticle[part_number[0]]->grid]->start_part = 0;
    vecGrid[vecParticle[part_number[vecParticle.size()-1]]->grid]->final_part = vecParticle.size()-1;

    #pragma omp parallel for
    for (int i = 1; i < vecParticle.size(); i++) {
        if(vecParticle[part_number[i]]->grid != vecParticle[part_number[i-1]]->grid){
                vecGrid[vecParticle[part_number[i]]->grid]->start_part = i;
                vecGrid[vecParticle[part_number[i-1]]->grid]->final_part = i-1;
        }
    }
}

void ParticleSystem::setGridsatEvolution(){
    #pragma omp parallel for
    for(int i = 0; i < vecParticle.size(); i++) {

        vecGrid[vecParticle[i]->grid]->start_part = -1;
        vecGrid[vecParticle[i]->grid]->final_part = -1;

        int g1 = getGridx1(vecParticle[i]->x[1]);
        int g2 = getGridx2(vecParticle[i]->x[2]);
        int g3 = getGridx3(vecParticle[i]->x[3]);

        // Atualiza índices da partícula
        vecParticle[i]->grid1 = g1;
        vecParticle[i]->grid2 = g2;
        vecParticle[i]->grid3 = g3;
        
        vecParticle[i]->grid = g1 + g2*ngrid1 + g3*ngrid1*ngrid2;
    }

    std::sort(part_number, part_number + vecParticle.size(),
          [&](int a, int b) {
              return vecParticle[a]->grid < vecParticle[b]->grid;
          });

    vecGrid[vecParticle[part_number[0]]->grid]->start_part = 0;
    vecGrid[vecParticle[part_number[vecParticle.size()-1]]->grid]->final_part = vecParticle.size()-1;

    #pragma omp parallel for
    for (int i = 1; i < vecParticle.size(); i++) {
        if(vecParticle[part_number[i]]->grid != vecParticle[part_number[i-1]]->grid){
            vecGrid[vecParticle[part_number[i]]->grid]->start_part = i;
            vecGrid[vecParticle[part_number[i-1]]->grid]->final_part = i-1;    
        }
    }
}

void ParticleSystem::startDerivativesandGradients(){
    for(int mu = 0; mu < 4; mu++){
        for(int nu = 0; nu < 4; nu++){
            g[mu][nu] = 0.0;
            g_[mu][nu] = 0.0;
        }
    }

    g[0][0] = 1.;
    g[1][1] = -1;
    g[2][2] = -1.; 

    g_[0][0] = 1.;
    g_[1][1] = -1;
    g_[2][2] = -1.;

    for(int mu = 0; mu <= 3; mu++){
        du[mu] = new double[vecParticle.size()];
        ddu[mu] = new double[vecParticle.size()];
        u[mu] = new double[vecParticle.size()];
        u_[mu] = new double[vecParticle.size()];

        dx[mu] = new double[vecParticle.size()];
        x[mu] = new double[vecParticle.size()];

        v[mu] = new double[vecParticle.size()];

        delpdx[mu] = new double[vecParticle.size()];
        deltdx[mu] = new double[vecParticle.size()];
        delmu_b_t_dx[mu] = new double[vecParticle.size()];
    }

    dd = new double[vecParticle.size()];
    d = new double[vecParticle.size()];
    nu = new double[vecParticle.size()]; 
    
    de = new double[vecParticle.size()];
    e = new double[vecParticle.size()];

    bulk = new double[vecParticle.size()];        
    theta = new double[vecParticle.size()];
    dbulk      = new double[vecParticle.size()];
    zeta       = new double[vecParticle.size()];
    tau_bulk   = new double[vecParticle.size()];


    for(int mu = 0; mu < 4; mu++){
        vorticity_vector[mu] = new double[vecParticle.size()];
        for(int nu = 0; nu < 4; nu++){
            shear[mu][nu] = new double[vecParticle.size()];
            dshear[mu][nu] = new double[vecParticle.size()];
            stress[mu][nu] = new double[vecParticle.size()];
            vorticity[mu][nu] = new double[vecParticle.size()];
        }
    }

    eta_shear = new double[vecParticle.size()];
    tau_shear = new double[vecParticle.size()];

    nb  = new double[vecParticle.size()];
    ne  = new double[vecParticle.size()];
    n5  = new double[vecParticle.size()];
    dnb = new double[vecParticle.size()];
    dne = new double[vecParticle.size()];
    dn5 = new double[vecParticle.size()]; 

    for(int mu = 0; mu <= 3; mu++){
        E[mu] = new double[vecParticle.size()];
        dE[mu] = new double[vecParticle.size()];
        Es[mu] = new double[vecParticle.size()];

        B[mu] = new double[vecParticle.size()];
        dB[mu] = new double[vecParticle.size()];
        Bs[mu] = new double[vecParticle.size()];

        dVb[mu] = new double[vecParticle.size()];
        Vb[mu] = new double[vecParticle.size()];
        Vb_[mu] = new double[vecParticle.size()];
        Jb[mu] = new double[vecParticle.size()];

        dVe[mu] = new double[vecParticle.size()];
        Ve[mu] = new double[vecParticle.size()];
        Ve_[mu] = new double[vecParticle.size()];
        Je[mu] = new double[vecParticle.size()];

        dV5[mu] = new double[vecParticle.size()];
        V5[mu] = new double[vecParticle.size()];
        V5_[mu] = new double[vecParticle.size()];
        J5[mu] = new double[vecParticle.size()];
    }

    tau_Vb     = new double[vecParticle.size()];
    delta_VbVb = new double[vecParticle.size()];
    kappa_b = new double[vecParticle.size()];
    sigma_b =  new double[vecParticle.size()];

    tau_Ve    = new double[vecParticle.size()];
    delta_VeVe = new double[vecParticle.size()];
    sigma_e  = new double[vecParticle.size()];

    tau_V5    = new double[vecParticle.size()];
    delta_V5V5 = new double[vecParticle.size()];

    p   = new double[vecParticle.size()];
    cs2 = new double[vecParticle.size()];
    cne2 = new double[vecParticle.size()];
    cnb2 = new double[vecParticle.size()];
    t   = new double[vecParticle.size()];
    s   = new double[vecParticle.size()];
    mu_b  = new double[vecParticle.size()];
    mu_e  = new double[vecParticle.size()];
    mu_5  = new double[vecParticle.size()];
    delp_de = new double[vecParticle.size()]; 
    delp_dnb = new double[vecParticle.size()];
    delp_dne = new double[vecParticle.size()];
    delp_dns = new double[vecParticle.size()];
    delt_de = new double[vecParticle.size()]; 
    delt_dnb = new double[vecParticle.size()];
    delt_dne = new double[vecParticle.size()];
    delt_dns = new double[vecParticle.size()];
    delmu_b_de = new double[vecParticle.size()]; 
    delmu_b_dnb = new double[vecParticle.size()];
    delmu_b_dne = new double[vecParticle.size()];
    delmu_b_dns = new double[vecParticle.size()];


    for(int mu = 0; mu <= 3; mu++){
        for(int nu = 0; nu <= 3; nu++){
            TT[mu][nu] = new double[vecParticle.size()];
            TTem[mu][nu] = new double[vecParticle.size()];
            FF[mu][nu] = new double[vecParticle.size()];
            GG[mu][nu] = new double[vecParticle.size()];
            FFs[mu][nu] = new double[vecParticle.size()];
            GGs[mu][nu] = new double[vecParticle.size()];
            d_iuj[mu][nu] = new double[vecParticle.size()];
        }

        _T_[mu] = new double[vecParticle.size()];
        _F_[mu] = new double[vecParticle.size()];
        _G_[mu] = new double[vecParticle.size()];
    }

    _Nb_ = new double[vecParticle.size()];
    _Ne_ = new double[vecParticle.size()];
    _N5_ = new double[vecParticle.size()];

    // M AND F

    F_theta = new double[vecParticle.size()];
    F_bulk = new double[vecParticle.size()];
    F_e = new double[vecParticle.size()];
    F_p = new double[vecParticle.size()];
    F_nb = new double[vecParticle.size()];
    F_ne = new double[vecParticle.size()];
    F_n5 = new double[vecParticle.size()];

    for(int mu = 0; mu <= 3; mu++){
        F[mu] = new double[vecParticle.size()];

        M_theta[mu] = new double[vecParticle.size()];
        M_bulk[mu] = new double[vecParticle.size()];
        M_e[mu] = new double[vecParticle.size()];
        M_p[mu] = new double[vecParticle.size()];

        M_nb[mu] = new double[vecParticle.size()];
        F_Vb[mu] = new double[vecParticle.size()];
        
        M_ne[mu] = new double[vecParticle.size()];
        F_Ve[mu] = new double[vecParticle.size()];

        M_n5[mu] = new double[vecParticle.size()];
        F_V5[mu] = new double[vecParticle.size()];
        
        for(int nu = 0; nu <= 3; nu++){
            M[mu][nu] = new double[vecParticle.size()];

            F_shear[mu][nu] = new double[vecParticle.size()];
            F_stress[mu][nu] = new double[vecParticle.size()];
            F_vorticity[mu][nu] = new double[vecParticle.size()];
            for(int alpha = 0; alpha <= 3; alpha++) {
                M_shear[mu][nu][alpha] = new double[vecParticle.size()];
                M_stress[mu][nu][alpha] = new double[vecParticle.size()];
                M_vorticity[mu][nu][alpha] = new double[vecParticle.size()];
            }

            M_Vb[mu][nu] = new double[vecParticle.size()];
            M_Ve[mu][nu] = new double[vecParticle.size()];
            M_V5[mu][nu] = new double[vecParticle.size()];
        }
    }


    for(int mu = 0; mu <= 3; mu++){
    for(int nu = 0; nu <= 3; nu++){

        M_E_F[mu][nu] = new double[vecParticle.size()];
        M_B_F[mu][nu] = new double[vecParticle.size()];
        M_U_F[mu][nu] = new double[vecParticle.size()];
        M_E_G[mu][nu] = new double[vecParticle.size()];
        M_B_G[mu][nu] = new double[vecParticle.size()];
        M_U_G[mu][nu] = new double[vecParticle.size()];


    }
    }

};

void ParticleSystem::cleanCache(int i, int rk){

    for(int mu = 0; mu <= 3; mu++){
        du[mu][i] = 0.0;
        ddu[mu][i] = 0.0;
        u[mu][i] = 0.0;
        u_[mu][i] = 0.0;

        dx[mu][i] = 0.0;
        x[mu][i] = 0.0;

        v[mu][i] = 0.0;

        delpdx[mu][i] = 0.0;
        deltdx[mu][i] = 0.0;
        delmu_b_t_dx[mu][i] = 0.0;
    }

    dd[i] = 0.0;
    d[i] = 0.0;
    nu[i] = 0.0;
    
    de[i] = 0.0;
    e[i] = 0.0;

    dbulk[i] = 0.0;
    bulk[i] = 0.0;
    theta[i] = 0.0;
    zeta[i] = 0.0;
    tau_bulk[i] = 0.0;

    for(int mu = 0; mu <= 3; mu++){
        vorticity_vector[mu][i] = 0.;
        for(int nu = 0; nu <= 3; nu++){
            shear[mu][nu][i] = 0.0;
            dshear[mu][nu][i] = 0.0;
            stress[mu][nu][i] = 0.0;
            vorticity[mu][nu][i] = 0.0;
        }
    }

    eta_shear[i] = 0.0;
    tau_shear[i] = 0.0;

    nb[i] = 0.0;
    dnb[i] = 0.0;

    ne[i] = 0.0;
    dne[i] = 0.0;

    n5[i] = 0.0;
    dn5[i] = 0.0;

    de[i] = 0.0;
    for(int mu = 0; mu < 4; mu++){
        E[mu][i] = 0.0;
        dE[mu][i] = 0.0;
        Es[mu][i] = 0.0;
        
        B[mu][i] = 0.0;
        dB[mu][i] = 0.0;
        Bs[mu][i] = 0.0;

        dVb[mu][i] = 0.0;
        Vb[mu][i] = 0.0;
        Vb_[mu][i] = 0.0;
        Jb[mu][i] = 0.0;
        
        dVe[mu][i] = 0.0;
        Ve[mu][i] = 0.0;
        Ve_[mu][i] = 0.0;
        Je[mu][i] = 0.0;

        dV5[mu][i] = 0.0;
        V5[mu][i] = 0.0;
        V5_[mu][i] = 0.0;
        J5[mu][i] = 0.0;
    }

    tau_Vb[i] = 0.0;
    delta_VbVb[i] = 0.0;
    sigma_b[i] = 0.0;
    kappa_b[i] = 0.0;

    tau_Ve[i] = 0.0;
    delta_VeVe[i] = 0.0;
    sigma_e[i] = 0.0;

    tau_V5[i] = 0.0;
    delta_V5V5[i] = 0.0;

    p[i] = 0.0;
    cs2[i] = 0.0;
    cne2[i] = 0.0;
    cnb2[i] = 0.0;
    t[i] = 0.0;
    s[i] = 0.0;
    mu_b[i] = 0.0;
    mu_e[i] = 0.0;
    mu_5[i] = 0.0;
    delp_de[i] = 0.0;
    delp_dnb[i] = 0.0;
    delp_dne[i] = 0.0;
    delp_dns[i] = 0.0;
    delt_de[i] = 0.0;
    delt_dnb[i] = 0.0;
    delt_dne[i] = 0.0;
    delt_dns[i] = 0.0;
    delmu_b_de[i] = 0.0;
    delmu_b_dnb[i] = 0.0;
    delmu_b_dne[i] = 0.0;
    delmu_b_dns[i] = 0.0;

    for(int mu = 0; mu < 4; mu++){
        for(int nu = 0; nu < 4; nu++){
            TT[mu][nu][i] = 0.0;
            TTem[mu][nu][i] = 0.0;
            FF[mu][nu][i] = 0.0;
            GG[mu][nu][i] = 0.0;
            FFs[mu][nu][i] = 0.0;
            GGs[mu][nu][i] = 0.0;
            d_iuj[mu][nu][i] = 0.0;      
        }

        _T_[mu][i] = 0.0;
        _F_[mu][i] = 0.0;
        _G_[mu][i] = 0.0;
    }
    _Nb_[i] = 0.0;
    _Ne_[i] = 0.0;
    _N5_[i] = 0.0;
    // M AND F

    F_theta[i] = 0.0;
    F_bulk[i] = 0.0;
    F_e[i] = 0.0;
    F_p[i] = 0.0;
    F_nb[i] = 0.0;
    F_ne[i] = 0.0;
    F_n5[i] = 0.0;

    for(int mu = 0; mu <= 3; mu++){
        F[mu][i] = 0.0;

        M_theta[mu][i] = 0.0;
        M_bulk[mu][i] = 0.0;
        M_e[mu][i] = 0.0;
        M_p[mu][i] = 0.0;

        M_nb[mu][i] = 0.0;
        F_Vb[mu][i] = 0.0;
        
        M_ne[mu][i] = 0.0;
        F_Ve[mu][i] = 0.0;

        M_n5[mu][i] = 0.0;
        F_V5[mu][i] = 0.0;

        for(int nu = 0; nu <= 3; nu++){
            M[mu][nu][i] = 0.0;

            F_shear[mu][nu][i] = 0.0;
            F_stress[mu][nu][i] = 0.0;
            F_vorticity[mu][nu][i] = 0.0;      
            for(int alpha = 0; alpha <= 3; alpha++) {
                M_shear[mu][nu][alpha][i] = 0.0;
                M_stress[mu][nu][alpha][i] = 0.0;
                M_vorticity[mu][nu][alpha][i] = 0.0;
            }
            M_Vb[mu][nu][i] = 0.0;
            M_Ve[mu][nu][i] = 0.0;
            M_V5[mu][nu][i] = 0.0;
        }
    }

    for(int mu = 0; mu <= 3; mu++){
    for(int nu = 0; nu <= 3; nu++){
        M_E_F[mu][nu][i] = 0.0;
        M_B_F[mu][nu][i] = 0.0;
        M_U_F[mu][nu][i] = 0.0;
        M_E_G[mu][nu][i] = 0.0; 
        M_B_G[mu][nu][i] = 0.0;
        M_U_G[mu][nu][i] = 0.0;
    }
    }
};

void ParticleSystem::computeGradients(int i, double x0){           

    for(int l = vecParticle[i]->grid1 - 1; l <= vecParticle[i]->grid1 + 1; l++){
    for(int m = vecParticle[i]->grid2 - 1; m <= vecParticle[i]->grid2 + 1; m++){
    for(int n = vecParticle[i]->grid3 - 1; n <= vecParticle[i]->grid3 + 1; n++){

        if(vecGrid[l + m*ngrid1 + n*ngrid1*ngrid2]->start_part == -1) continue;

        for(int jj = vecGrid[l + m*ngrid1 + n*ngrid1*ngrid2]->start_part;
                jj <= vecGrid[l + m*ngrid1 + n*ngrid1*ngrid2]->final_part; 
                jj++){

            int j = part_number[jj];

            Particle* part_j = vecParticle[j];

            double r1 = x[1][i] - x[1][j],
                   r2 = x[2][i] - x[2][j],
                   r3 = x[3][i] - x[3][j],
                   gk[4] = {0.,
                            grad_kernel1(r1, r2, r3, globals->hx, globals->hy, globals->heta),
                            grad_kernel2(r1, r2, r3, globals->hx, globals->hy, globals->heta),
                            grad_kernel3(r1, r2, r3, globals->hx, globals->hy, globals->heta)};

            for(int ij = 1; ij <= 3; ij++){
                for(int mu = 0; mu <= 3; mu++){
                    d_iuj[ij][mu][i] += part_j->nu*(u[mu][j] - u[mu][i])*gk[ij];
                }
            }

            for(int ii = 1; ii <= 3; ii++){
                for(int ij = 1; ij <= 3; ij++){
                    _T_[ii][i] += part_j->nu*x0*(
                        (TT[0][ii][i]*v[ij][i] - TT[ij][ii][i])/d[i]/d[i] +
                        (TT[0][ii][j]*v[ij][j] - TT[ij][ii][j])/d[j]/d[j] 
                    )*gk[ij];
                }
            }

            for(int ii = 1; ii <= 3; ii++) dd[i] += part_j->nu*(v[ii][i]-v[ii][j])*gk[ii];

            if(globals->baryon_density_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    _Nb_[i] += part_j->nu*x0*(
                        (Jb[0][i]*v[ii][i] - Jb[ii][i])/d[i]/d[i] + 
                        (Jb[0][j]*v[ii][j] - Jb[ii][j])/d[j]/d[j] 
                    )*gk[ii];
                }
            }

            if(globals->electric_density_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    _Ne_[i] += part_j->nu*x0*(
                        (Je[0][i]*v[ii][i] - Je[ii][i])/d[i]/d[i] + 
                        (Je[0][j]*v[ii][j] - Je[ii][j])/d[j]/d[j] 
                    )*gk[ii];
                }
            }


            if(globals->axial_density_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    _N5_[i] += part_j->nu*x0*(
                        (J5[0][i]*v[ii][i] - J5[ii][i])/d[i]/d[i] + 
                        (J5[0][j]*v[ii][j] - J5[ii][j])/d[j]/d[j] 
                    )*gk[ii];
                }
            }

            if(globals->electromagnetic_field_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    for(int ij = 1; ij <= 3; ij++){
                        _F_[ii][i] += part_j->nu*x0*(
                            (FF[0][ii][i]*v[ij][i] - FF[ij][ii][i])/d[i]/d[i] +
                            (FF[0][ii][j]*v[ij][j] - FF[ij][ii][j])/d[j]/d[j] 
                        )*gk[ij];

                        _G_[ii][i] += part_j->nu*x0*(
                            (GG[0][ii][i]*v[ij][i] - GG[ij][ii][i])/d[i]/d[i] +
                            (GG[0][ii][j]*v[ij][j] - GG[ij][ii][j])/d[j]/d[j] 
                        )*gk[ij];
                    }
                }
            }

            for(int ii = 1; ii <= 3; ii++){
                deltdx[ii][i] += part_j->nu*(
                    (t[i]/d[i]/d[i] + t[j]/d[j]/d[j])*gk[ii]
                );
            }


            if(globals->eos >= 2){
                for(int ii = 1; ii <= 3; ii++){
                    delmu_b_t_dx[ii][i] += part_j->nu*(
                        ((mu_b[i]/t[i])/d[i]/d[i] + (mu_b[j]/t[j])/d[j]/d[j])*gk[ii]
                    );
                }
            }

        }
    }
    }
    }

    _T_[3][i] += -2.*TT[3][0][i]*(1./x0)*x0/d[i];

    for(int ij = 1; ij <= 3; ij++){
        for(int nu = 0; nu <= 3; nu++){ 
            d_iuj[ij][nu][i] /= d[i];
        }
        deltdx[ij][i] *= d[i];
        delmu_b_t_dx[ij][i] *= d[i];
    }
    
    d_iuj[3][3][i] += (1./x0)*u[0][i];
    d_iuj[3][0][i] += x0*u[3][i];

    double eee = 1.; // backgound field

    if(globals->hydrodynamic_mode == 0) eee = 0.; 
    
    
    if(globals->electromagnetic_field_mode >= 1 || globals->spectator_field_mode == 1){
        for(int ii = 1; ii <= 3; ii++){
            _T_[ii][i] += (E[ii][i] + Es[ii][i])*ne[i]*(x0/d[i])*eee;
            _F_[ii][i] += Je[ii][i]*(x0/d[i])*mu0;
            for(int nu = 0; nu <= 3; nu++){
                _T_[ii][i] += (FF[ii][nu][i] + FFs[ii][nu][i])*(Ve_[nu][i])*(x0/d[i])*eee;
            }
        }
    }



    if(globals->axial_density_mode >= 1){
        _N5_[i] += -3.*Nc/(2.*pi*pi)*(
            (E[0][i] + Es[0][i])*(B[0][i] + Bs[0][i]) -
            (E[1][i] + Es[1][i])*(B[1][i] + Bs[1][i]) - 
            (E[2][i] + Es[2][i])*(B[2][i] + Bs[2][i]) - 
            (E[3][i] + Es[3][i])*(B[3][i] + Bs[3][i])*x0*x0 
        )*x0/d[i];
    }
};

// Compute Gradients and Derivatives
void ParticleSystem::update(double x0, int rk){
    g[3][3] = -1./(x0 + globals->rk1[rk]*globals->time_step)/(x0 + globals->rk1[rk]*globals->time_step);
    g_[3][3] = -(x0 + globals->rk1[rk]*globals->time_step)*(x0 + globals->rk1[rk]*globals->time_step);

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        cleanCache(i,rk);
    }

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        updateQuantites(i, rk, x0 + globals->rk1[rk]*globals->time_step);
    }
    
    if(globals->spectator_field_mode == 1){
        #pragma omp parallel for 
        for(int i = 0; i < vecParticle.size(); i++){
            computeSpectatorField(i, x0 + globals->rk1[rk]*globals->time_step);
        }
    }
    
    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        computeGradients(i, x0 + globals->rk1[rk]*globals->time_step);
    }

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        loadDynamics(i,  x0 + globals->rk1[rk]*globals->time_step); 
    }

    if(rk == 0){
        if(globals->freezeout >= 1)
            fo->FreezeoutCheck();

        #pragma omp parallel for 
        for(int i = 0; i < vecParticle.size(); i++){
            //vecParticle[i]->nu = nu[i];
            for(int nu = 0; nu <= 3; nu++){
                vecParticle[i]->Es[nu] = Es[nu][i];
                vecParticle[i]->Bs[nu] = Bs[nu][i];
                vecParticle[i]->deltdx[nu] = deltdx[nu][i];
            }
        }
    }
};

void ParticleSystem::evolve(double x0){

    //COMPUTE QUANTITIES IN RUNGE KUTTA STEPS
    for(int rk = 0; rk < globals->rkn ; rk++){
        if(rk != 0) update(x0, rk);

        #pragma omp parallel for 
        for(int i = 0; i < vecParticle.size(); i++){
            for(int ii = 1; ii <= 3; ii++){ 
                vecParticle[i]->du[ii][rk + 1] = du[ii][i]*globals->time_step;
                vecParticle[i]->dx[ii][rk + 1] = v[ii][i]*globals->time_step;
            }

            vecParticle[i]->dd[rk + 1]  = dd[i]*globals->time_step;
            vecParticle[i]->de[rk + 1]  = de[i]*globals->time_step;

            if(globals->bulk_viscosity_mode >= 1)
                vecParticle[i]->dbulk[rk + 1]  = dbulk[i]*globals->time_step;

            if(globals->shear_viscosity_mode >= 1){
                for(int nu = 1; nu < 4; nu++){
                    for(int mu = nu; mu < 4; mu++){ 
                        vecParticle[i]->dshear[mu][nu][rk + 1] = dshear[mu][nu][i]*globals->time_step;
                    }
                }
            }

            if(globals->baryon_density_mode >= 1)
                vecParticle[i]->dnb[rk + 1]  = dnb[i]*globals->time_step;

            if(globals->electric_density_mode >= 1)
                vecParticle[i]->dne[rk + 1]  = dne[i]*globals->time_step;

            if(globals->axial_density_mode >= 1)
                vecParticle[i]->dn5[rk + 1]  = dn5[i]*globals->time_step;

            if(globals->baryon_diffusion_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->dVb[ii][rk + 1] = dVb[ii][i]*globals->time_step;
                }
            }

            if(globals->electric_diffusion_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->dVe[ii][rk + 1] = dVe[ii][i]*globals->time_step;
                }
            }

            if(globals->axial_diffusion_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->dV5[ii][rk + 1] = dV5[ii][i]*globals->time_step;
                }
            }

            if(globals->electromagnetic_field_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->dE[ii][rk + 1] = dE[ii][i]*globals->time_step;
                    vecParticle[i]->dB[ii][rk + 1] = dB[ii][i]*globals->time_step;
                }
            }
        }
    }

    // SAVE PREVIOUS STEP
    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        for(int nu = 0; nu <= 3; nu++){
            vecParticle[i]->_u[nu] = vecParticle[i]->u[nu];
            vecParticle[i]->_x[nu] = vecParticle[i]->x[nu];
            vecParticle[i]->_deltdx[nu] = vecParticle[i]->deltdx[nu];
        }

        vecParticle[i]->_d = vecParticle[i]->d;
        vecParticle[i]->_e = vecParticle[i]->e;
        vecParticle[i]->_nu = vecParticle[i]->nu;

        if(globals->bulk_viscosity_mode >= 1)
            vecParticle[i]->_bulk = vecParticle[i]->bulk;
    
        if(globals->shear_viscosity_mode >= 1){
            for(int nu = 1; nu < 4; nu++){
                for(int mu = nu; mu < 4; mu++){ 
                    vecParticle[i]->_shear[mu][nu] = vecParticle[i]->shear[mu][nu];
                }
            }
        }

        if(globals->baryon_density_mode >= 1)
            vecParticle[i]->_nb  = vecParticle[i]->nb;

        if(globals->electric_density_mode >= 1)
            vecParticle[i]->_ne  = vecParticle[i]->ne;

        if(globals->axial_density_mode >= 1)
            vecParticle[i]->_n5  = vecParticle[i]->n5;


        if(globals->baryon_diffusion_mode >= 1){
            for(int nu = 0; nu <= 3; nu++) {
                vecParticle[i]->_Vb[nu] = vecParticle[i]->Vb[nu];
            }
        }

        if(globals->electric_diffusion_mode >= 1){
            for(int nu = 0; nu <= 3; nu++) {
                vecParticle[i]->_Ve[nu] = vecParticle[i]->Ve[nu];
            }
        }
        if(globals->axial_diffusion_mode >= 1){
            for(int nu = 0; nu <= 3; nu++) {
                vecParticle[i]->_V5[nu] = vecParticle[i]->V5[nu];
            }
        }

        if(globals->electromagnetic_field_mode >= 1){
            for(int nu = 0; nu <= 3; nu++) {
                vecParticle[i]->_E[nu] = vecParticle[i]->E[nu];
                vecParticle[i]->_B[nu] = vecParticle[i]->B[nu];
            }
        }
    }

    // ATUALIZE THE NEXT STEP
    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        for(int rk = 1; rk < globals->rkn+1; rk++){
            for(int j = 1; j <= 3; j++){ 
                vecParticle[i]->u[j] += vecParticle[i]->du[j][rk]*globals->rk2[rk-1];
                vecParticle[i]->x[j] += vecParticle[i]->dx[j][rk]*globals->rk2[rk-1];
            }
            vecParticle[i]->e += vecParticle[i]->de[rk]*globals->rk2[rk-1];
            vecParticle[i]->d += vecParticle[i]->dd[rk]*globals->rk2[rk-1];
        }

        vecParticle[i]->x[0] += globals->time_step;
        vecParticle[i]->u[0] = sqrt(1. 
                    + vecParticle[i]->u[1]*vecParticle[i]->u[1] 
                    + vecParticle[i]->u[2]*vecParticle[i]->u[2] 
                    + vecParticle[i]->u[3]*vecParticle[i]->u[3]*vecParticle[i]->x[0]*vecParticle[i]->x[0]);

        if(globals->bulk_viscosity_mode >= 1){
            for(int rk = 1; rk < globals->rkn+1; rk++)
                vecParticle[i]->bulk += vecParticle[i]->dbulk[rk]*globals->rk2[rk-1];
        }

        if(globals->shear_viscosity_mode >= 1){
            for(int rk = 1; rk < globals->rkn+1; rk++){  

                for(int nu = 1; nu <= 3; nu++){
                    for(int mu = nu; mu <= 3; mu++){ 
                        vecParticle[i]->shear[mu][nu] += vecParticle[i]->dshear[mu][nu][rk]*globals->rk2[rk-1];

                    }
                }

            }
        }

        if(globals->baryon_density_mode >= 1)
            for(int rk = 1; rk < globals->rkn+1; rk++)    
                vecParticle[i]->nb += vecParticle[i]->dnb[rk]*globals->rk2[rk-1];

        if(globals->electric_density_mode >= 1)
            for(int rk = 1; rk < globals->rkn+1; rk++)    
                vecParticle[i]->ne += vecParticle[i]->dne[rk]*globals->rk2[rk-1];

        if(globals->axial_density_mode >= 1)
            for(int rk = 1; rk < globals->rkn+1; rk++)    
                vecParticle[i]->n5 += vecParticle[i]->dn5[rk]*globals->rk2[rk-1];

        if(globals->baryon_diffusion_mode >= 1){
            for(int rk = 1; rk < globals->rkn+1; rk++){  
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->Vb[ii] += vecParticle[i]->dVb[ii][rk]*globals->rk2[rk-1];
                }
            }

            vecParticle[i]->Vb[0] = (vecParticle[i]->Vb[1]*vecParticle[i]->u[1] 
                                   + vecParticle[i]->Vb[2]*vecParticle[i]->u[2] 
                                   + vecParticle[i]->Vb[3]*vecParticle[i]->u[3]*vecParticle[i]->x[0]*vecParticle[i]->x[0])/vecParticle[i]->u[0];
        }   

        if(globals->electric_diffusion_mode >= 1){
            for(int rk = 1; rk < globals->rkn+1; rk++){  
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->Ve[ii] += vecParticle[i]->dVe[ii][rk]*globals->rk2[rk-1];
                }
            }

            vecParticle[i]->Ve[0] = (vecParticle[i]->Ve[1]*vecParticle[i]->u[1] 
                                   + vecParticle[i]->Ve[2]*vecParticle[i]->u[2] 
                                   + vecParticle[i]->Ve[3]*vecParticle[i]->u[3]*vecParticle[i]->x[0]*vecParticle[i]->x[0])/vecParticle[i]->u[0];
        }

        if(globals->axial_diffusion_mode >= 1){
            for(int rk = 1; rk < globals->rkn+1; rk++){  
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->V5[ii] += vecParticle[i]->dV5[ii][rk]*globals->rk2[rk-1];
                }
            }

            vecParticle[i]->V5[0] = (vecParticle[i]->V5[1]*vecParticle[i]->u[1] 
                                   + vecParticle[i]->V5[2]*vecParticle[i]->u[2] 
                                   + vecParticle[i]->V5[3]*vecParticle[i]->u[3]*vecParticle[i]->x[0]*vecParticle[i]->x[0])/vecParticle[i]->u[0];
        }

        if(globals->electromagnetic_field_mode >= 1){
            for(int rk = 1; rk < globals->rkn+1; rk++){  
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->E[ii] += vecParticle[i]->dE[ii][rk]*globals->rk2[rk-1];
                    vecParticle[i]->B[ii] += vecParticle[i]->dB[ii][rk]*globals->rk2[rk-1];
                }
            }

            vecParticle[i]->E[0] = (vecParticle[i]->E[1]*vecParticle[i]->u[1] 
                                  + vecParticle[i]->E[2]*vecParticle[i]->u[2] 
                                  + vecParticle[i]->E[3]*vecParticle[i]->u[3]*vecParticle[i]->x[0]*vecParticle[i]->x[0])/vecParticle[i]->u[0];

            vecParticle[i]->B[0] = (vecParticle[i]->B[1]*vecParticle[i]->u[1] 
                                  + vecParticle[i]->B[2]*vecParticle[i]->u[2] 
                                  + vecParticle[i]->B[3]*vecParticle[i]->u[3]*vecParticle[i]->x[0]*vecParticle[i]->x[0])/vecParticle[i]->u[0];
        }

    }

    // Exclude negative-energy densities
    for(int i = 0; i < vecParticle.size(); i++){
        if(vecParticle[i]->e <= 0.) {
            std::cout<<"DEU RUIM e = "<<vecParticle[i]->e<<std::endl;
            std::cout<<"x1 = "<<vecParticle[i]->_x[1]<<" x2 = "<<vecParticle[i]->_x[2]<<" x3 = "<<vecParticle[i]->_x[3]<<std::endl;
            std::cout<<"u1 = "<<vecParticle[i]->_u[1]<<" u2 = "<<vecParticle[i]->_u[2]<<" u3 = "<<vecParticle[i]->_u[3]<<std::endl;
            vecParticle[i]->e = 1e-4;
            vecParticle[i]->u[0] = 1.;
            vecParticle[i]->u[1] = 0.;
            vecParticle[i]->u[2] = 0.;
            vecParticle[i]->u[3] = 0.;
        }

    }
    setGridsatEvolution();
    setNu();
    update(x0+globals->time_step, 0);
};

void ParticleSystem::ConservedCharge(double x0){

    Ne_charge = 0.;
    Ve_charge = 0.;
    Nb_charge = 0.;
    Vb_charge = 0.;
    Ns_charge = 0.;
    Vs_charge = 0.;
    S = 0.;
    N5_charge = 0.;
    V5_charge = 0.;
    Nspecific = 0.;
    E_ = 0;

    /*#pragma omp parallel for
    for(int i = 0; i < vecParticle.size(); i++){
    
        TTem[0][0][i] = 0.;
    
        for(int mu = 0; mu < 4; mu ++){
        for(int nu = 0; nu < 4; nu ++){
            TTem[0][0][i] += -(FF[0][mu][i]+FFs[0][mu][i])*g_[mu][nu]*(FF[0][nu][i]+FFs[0][nu][i]);
        }
        }

        for(int mu = 0; mu < 4; mu ++){
        for(int nu = 0; nu < 4; nu ++){
        for(int alpha = 0; alpha < 4; alpha ++){
        for(int beta = 0; beta < 4; beta ++){
            TTem[0][0][i] += + 1./4.*g[0][0]*(FF[mu][nu][i]+FFs[mu][nu][i])*(FF[alpha][beta][i]+FFs[alpha][beta][i])*g_[mu][alpha]*g_[nu][beta];
        }
        }
        }  
        }
    
    }*/

    //#pragma omp parallel for
    for(int i = 0; i < vecParticle.size(); i++){
        Ne_charge += vecParticle[i]->nu/vecParticle[i]->d*(vecParticle[i]->ne*vecParticle[i]->u[0] + vecParticle[i]->Ve[0])*x0;
        Nb_charge += vecParticle[i]->nu/vecParticle[i]->d*(vecParticle[i]->nb*vecParticle[i]->u[0] + vecParticle[i]->Vb[0])*x0;
        //Ns_charge += vecParticle[i]->nu/vecParticle[i]->d*(vecParticle[i]->ns*vecParticle[i]->u[0] + vecParticle[i]->Vs[0])*x0;
        Ve_charge += vecParticle[i]->nu/vecParticle[i]->d*vecParticle[i]->Ve[0]*x0;
        Vb_charge += vecParticle[i]->nu/vecParticle[i]->d*vecParticle[i]->Vb[0]*x0;
        //Vs += vecParticle[i]->nu/vecParticle[i]->d*vecParticle[i]->Vs[0]*x0;
        S += vecParticle[i]->nu/vecParticle[i]->d*s[i]*vecParticle[i]->u[0]*x0;
        N5_charge += vecParticle[i]->nu/vecParticle[i]->d*(vecParticle[i]->n5*vecParticle[i]->u[0] + vecParticle[i]->V5[0])*x0;
        V5_charge += vecParticle[i]->nu/vecParticle[i]->d*vecParticle[i]->V5[0]*x0;
        Nspecific += vecParticle[i]->nu;
        E_ += vecParticle[i]->nu/vecParticle[i]->d*x0*(TT[0][0][i])*hbarc;
    }
}

double ParticleSystem::getD(double x1, double x2, double x3){
    double d = 0.;
    int igrid = getGridx1(x1);
    int jgrid = getGridx2(x2);
    int kgrid = getGridx3(x3);

    for(int i = igrid - 1; i <= igrid + 1; i++){
    for(int j = jgrid - 1; j <= jgrid + 1; j++){
    for(int k = kgrid - 1; k <= kgrid + 1; k++){ 

        if(vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->start_part == -1) continue; 

        for(int jj = vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->start_part;
                jj <= vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->final_part; 
                jj++){

            Particle* part_j = vecParticle[part_number[jj]];
            double 	r1 = x1 - part_j->x[1],
                    r2 = x2 - part_j->x[2],
                    r3 = x3 - part_j->x[3];
            d += part_j->nu*kernel(r1, r2, r3, globals->hx, globals->hy, globals->heta);
        }	
    }
    }
    }
    return d;
};

void ParticleSystem::setNu(){
    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        double sum1 = 0;

        for(int l = vecParticle[i]->grid1 - 1; l <= vecParticle[i]->grid1 + 1; l++){
        for(int m = vecParticle[i]->grid2 - 1; m <= vecParticle[i]->grid2 + 1; m++){
        for(int n = vecParticle[i]->grid3 - 1; n <= vecParticle[i]->grid3 + 1; n++){
            
            if(vecGrid[l + m*ngrid1 + n*ngrid1*ngrid2]->start_part == -1) continue;
            
            for(int jj = vecGrid[l + m*ngrid1 + n*ngrid1*ngrid2]->start_part;
                    jj <= vecGrid[l + m*ngrid1 + n*ngrid1*ngrid2]->final_part; 
                    jj++){

                Particle* part_j = vecParticle[part_number[jj]];
                double  r1 = vecParticle[i]->x[1] - part_j->x[1],
                        r2 = vecParticle[i]->x[2] - part_j->x[2],
                        r3 = vecParticle[i]->x[3] - part_j->x[3];
                sum1 +=  kernel(r1, r2, r3, globals->hx, globals->hy, globals->heta);
            }	
        }
        } 
        }
        vecParticle[i]->nu = vecParticle[i]->d/sum1;
    }
}

void ParticleSystem::initializeElectromagnetism(){

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        cleanCache(i,0);
    }

    double scaling = 0.8*1.7125;//00.;

    int n = 200;
    double y0 = fabs(vecSpectator[0]->y_b),
           yi = -y0,
           yf = y0,
           dy = (yf - yi)/double(n-1),
           a = 1./2.;
    double x0 = globals->initial_time;

    g_[3][3] = -x0*x0;
    g[3][3] = -1./x0/x0;

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        for(int ii = 0; ii <= 3; ii++){
            u[ii][i] = vecParticle[i]->u[ii];
            u_[ii][i] = g_[ii][ii]*u[ii][i];
            x[ii][i] = vecParticle[i]->x[ii];
        }


        for(int nu = 0; nu <= 3; nu++){
            v[nu][i] = u[nu][i]/u[0][i];
        }

    }

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        double Ex = 0, Ey = 0, Eeta = 0;
        double Bx = 0, By = 0, Beta = 0;
        double J0 = 0.;
       

        for(int i_part = 0; i_part < vecParticipant.size(); i_part++){
            double X = vecParticle[i]->x[1] - vecParticipant[i_part]->x,
                   Y = vecParticle[i]->x[2] - vecParticipant[i_part]->y;

            double J0factor = kernelb(X,scaling)*kernelb(Y, scaling)/globals->initial_time;

            for(int i_int = 0; i_int < n; i_int++){
                double p = 1.;
                if (i_int == 0) p = 1./2.;
                if (i_int == n-1) p = 1./2.;

                double y_b = yi + dy*double(i_int);
                double ETA = vecParticle[i]->x[3] - y_b;
                double Z = x0*sinh(ETA);
                double r = sqrt(X*X + Y*Y + Z*Z);

                double f_dist = a*exp(a*y_b*vecParticipant[i_part]->y_b)/(2.*sinh(a*y0));

                Ex   += alpha*cosh(ETA)*X/(r * r * r)*f_dist*p*dy;
                Ey   += alpha*cosh(ETA)*Y/(r * r * r)*f_dist*p*dy;
                Eeta += alpha*Z/x0/(r * r * r)*f_dist*p*dy;
                Bx   += alpha*sinh(ETA)*Y/(r * r * r)/x0*f_dist*p*dy;
                By   +=-alpha*sinh(ETA)*X/(r * r * r)/x0*f_dist*p*dy;
                J0   += J0factor*kernelb(ETA, scaling)*f_dist*p*dy;
            }

            
        }

        vecParticle[i]->Ex = Ex;
        vecParticle[i]->Ey = Ey;
        vecParticle[i]->Eeta = Eeta;
        vecParticle[i]->Bx = Bx;
        vecParticle[i]->By = By;

        Je[0][i] = J0;

        /*E[1][i] = u[0][i]*Ex - u[3][i]*By*x0*x0;
        E[2][i] = u[0][i]*Ey + u[3][i]*Bx*x0*x0;
        E[3][i] = u[0][i]*Eeta + u[1][i]*By - u[2][i]*Bx;

        B[1][i] = u[0][i]*Bx*x0 - u[2][i]*Eeta*x0 + u[3][i]*Ey/x0*x0*x0;
        B[2][i] = u[0][i]*By*x0 + u[1][i]*Eeta*x0 - u[3][i]*Ex/x0*x0*x0;
        B[3][i] = - u[1][i]*Ey/x0 + u[2][i]*Ex/x0;

        B[0][i] = (B[1][i]*u[1][i] + B[2][i]*u[2][i] + B[3][i]*u[3][i]*x0*x0)/u[0][i];
        E[0][i] = (E[1][i]*u[1][i] + E[2][i]*u[2][i] + E[3][i]*u[3][i]*x0*x0)/u[0][i];


        
        vecParticle[i]->ne = Je[0][i]*u[0][i] - Je[1][i]*u[1][i] - Je[2][i]*u[2][i] - Je[3][i]*u[3][i]*x[0][i]*x[0][i];
        for(int ii = 0; ii < 4; ii++) vecParticle[i]->Ve[ii] = Je[ii][i] - vecParticle[i]->ne*u[ii][i];*/
    }



    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        double sum1 = 0;

        for(int l = vecParticle[i]->grid1 - 1; l <= vecParticle[i]->grid1 + 1; l++){
        for(int m = vecParticle[i]->grid2 - 1; m <= vecParticle[i]->grid2 + 1; m++){
        for(int n = vecParticle[i]->grid3 - 1; n <= vecParticle[i]->grid3 + 1; n++){
            
            if(vecGrid[l + m*ngrid1 + n*ngrid1*ngrid2]->start_part == -1) continue;
            
            for(int jj = vecGrid[l + m*ngrid1 + n*ngrid1*ngrid2]->start_part;
                    jj <= vecGrid[l + m*ngrid1 + n*ngrid1*ngrid2]->final_part; 
                    jj++){

                Particle* part_j = vecParticle[part_number[jj]];
                double  r1 = vecParticle[i]->x[1] - part_j->x[1],
                        r2 = vecParticle[i]->x[2] - part_j->x[2],
                        r3 = vecParticle[i]->x[3] - part_j->x[3];
                sum1 += kernel(r1, r2, r3, scaling, scaling, scaling);
            }	
        }
        } 
        }
        nu[i] = 1./sum1;
        d[i] = 1.;
    }

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){

        double Ex = 0., Ey = 0., Eeta = 0.;
        double Bx = 0., By = 0., Beta = 0.;

        for(int l = vecParticle[i]->grid1 - 1; l <= vecParticle[i]->grid1 + 1; l++){
        for(int m = vecParticle[i]->grid2 - 1; m <= vecParticle[i]->grid2 + 1; m++){
        for(int n = vecParticle[i]->grid3 - 1; n <= vecParticle[i]->grid3 + 1; n++){
            
            if(vecGrid[l + m*ngrid1 + n*ngrid1*ngrid2]->start_part == -1) continue;
            
            for(int jj = vecGrid[l + m*ngrid1 + n*ngrid1*ngrid2]->start_part;
                    jj <= vecGrid[l + m*ngrid1 + n*ngrid1*ngrid2]->final_part; 
                    jj++){

                Particle* part_j = vecParticle[part_number[jj]];
                int j = part_number[jj];
                double r1 = x[1][i] - x[1][j],
                       r2 = x[2][i] - x[2][j],
                       r3 = x[3][i] - x[3][j],
                       k = kernel(r1, r2, r3, scaling, scaling, scaling);

                Ex   += nu[j]/d[j]*vecParticle[j]->Ex*k;
                Ey   += nu[j]/d[j]*vecParticle[j]->Ey*k;
                Eeta += nu[j]/d[j]*vecParticle[j]->Eeta*k;

                Bx   += nu[j]/d[j]*vecParticle[j]->Bx*k;
                By   += nu[j]/d[j]*vecParticle[j]->By*k;
            }	
        }
        } 
        }

        E[1][i] = u[0][i]*Ex - u[3][i]*By*x0*x0;
        E[2][i] = u[0][i]*Ey + u[3][i]*Bx*x0*x0;
        E[3][i] = u[0][i]*Eeta + u[1][i]*By - u[2][i]*Bx;

        B[1][i] = u[0][i]*Bx*x0 - u[2][i]*Eeta*x0 + u[3][i]*Ey/x0*x0*x0;
        B[2][i] = u[0][i]*By*x0 + u[1][i]*Eeta*x0 - u[3][i]*Ex/x0*x0*x0;
        B[3][i] = - u[1][i]*Ey/x0 + u[2][i]*Ex/x0;

        B[0][i] = (B[1][i]*u[1][i] + B[2][i]*u[2][i] + B[3][i]*u[3][i]*x0*x0)/u[0][i];
        E[0][i] = (E[1][i]*u[1][i] + E[2][i]*u[2][i] + E[3][i]*u[3][i]*x0*x0)/u[0][i];
    }

    N = 0.;
    for(int i = 0; i < vecParticle.size(); i++){
        N += vecParticle[i]->nu/d[i]*Je[0][i]*x0;
    }
    std::cout<<" Initial N charge = "<<N<<std::endl;

    double factor = 1.0;//*double(protons)/double(N);

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        Je[0][i] *= factor;

        vecParticle[i]->E[0] = E[0][i];
        vecParticle[i]->E[1] = E[1][i];
        vecParticle[i]->E[2] = E[2][i];
        vecParticle[i]->E[3] = E[3][i];

        vecParticle[i]->B[0] = B[0][i];
        vecParticle[i]->B[1] = B[1][i];
        vecParticle[i]->B[2] = B[2][i];
        vecParticle[i]->B[3] = B[3][i];

        vecParticle[i]->ne = Je[0][i]*u[0][i] - Je[1][i]*u[1][i] - Je[2][i]*u[2][i] - Je[3][i]*u[3][i]*x[0][i]*x[0][i];
        for(int ii = 0; ii < 4; ii++) vecParticle[i]->Ve[ii] = Je[ii][i] - vecParticle[i]->ne*u[ii][i];
    }


    /*#pragma omp parallel for
    for(int i = 0; i < vecParticle.size(); i++){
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

            FF[mu][nu][i] += u_[alpha][i]*g_[beta][beta]*B[beta][i]/x0;
            GG[mu][nu][i] -= u_[alpha][i]*g_[beta][beta]*E[beta][i]/x0;


            mu = odd[ii][0];
            nu = odd[ii][1];
            alpha = odd[ii][2];
            beta = odd[ii][3];

            FF[mu][nu][i] -= u_[alpha][i]*g_[beta][beta]*B[beta][i]/x0;
            GG[mu][nu][i] += u_[alpha][i]*g_[beta][beta]*E[beta][i]/x0;
        }
    }

    for(int i = 0; i < vecParticle.size(); i++){
        std::cout<<"Ey/F10"<<" = "<<vecParticle[i]->Ex/(FF[0][1][i])<<std::endl;
        std::cout<<"Ey/F20"<<" = "<<vecParticle[i]->Ey/(FF[0][2][i])<<std::endl;    
        std::cout<<"Ez/F30"<<" = "<<vecParticle[i]->Eeta/(FF[0][3][i])<<std::endl;
        std::cout<<"-By/F31"<<" = "<<-vecParticle[i]->By/(FF[1][3][i])<<std::endl;
        std::cout<<"Bx/F32"<<" = "<<vecParticle[i]->Bx/(FF[2][3][i])<<std::endl;
        //std::cout<<Je[0][i]<<" "<<Je[1][i]<<" "<<Je[2][i]<<" "<<Je[3][i]<<" "<<std::endl;
    }

    exit(0);*/

    /*#pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        vecParticle[i]->n5 = (1.23)*(1.23)/16./pi/pi*globals->initial_time*(
            (E[0][i] + Es[0][i])*(B[0][i] + Bs[0][i]) -
            (E[1][i] + Es[1][i])*(B[1][i] + Bs[1][i]) - 
            (E[2][i] + Es[2][i])*(B[2][i] + Bs[2][i]) - 
            (E[3][i] + Es[3][i])*(B[3][i] + Bs[3][i])*x0*x0);
        
        double aa = pi*pi*t[i]*t[i],
            b = 3.*pi*pi*vecParticle[i]->n5/Nc/Nf,
            c = 3.*pi*pi*vecParticle[i]->ne/Nc/Nf,
            p_u = aa,
            q_u = -(b + c),
            uu = solveCubic(p_u, q_u),
            p_v = aa,
            q_v = -(b - c),
            vv = solveCubic(p_v, q_v);

        mu_5[i] = (uu + vv) / 2.0;
        mu_e[i] = (uu - vv) / 2.0;

        for(int ii = 0; ii < 4; ii++) vecParticle[i]->V5[ii] = 3.*Nc/(2.*pi*pi)*mu_e[i]*(1.-mu_e[i]*vecParticle[i]->ne/(e[i]+p[i]))*(B[ii][i] + Bs[ii][i]) ;
    }*/

    /*for(int i = 0; i < vecParticle.size(); i++){
        std::cout<<"mu_e = "<<mu_e[i]<<" mu_5 = "<<mu_5[i]<<std::endl;
        std::cout<<"ne = "<<vecParticle[i]->ne<<" n5 = "<<vecParticle[i]->n5<<std::endl;
        std::cout<<"v1 = "<<vecParticle[i]->B[0]<<std::endl;
    }*/

    /*#pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        computeFields(i, x0);
        
    }

    for(int i = 0; i < vecParticle.size(); i++){
        std::cout<<"Ey/F10"<<" = "<<vecParticle[i]->Ex/(FF[1][0][i])<<std::endl;
        std::cout<<"Ey/F20"<<" = "<<vecParticle[i]->Ey/(FF[2][0][i])<<std::endl;    
        std::cout<<"Ez/F30"<<" = "<<vecParticle[i]->Eeta/(FF[3][0][i])<<std::endl;
        std::cout<<"-By/F31"<<" = "<<-vecParticle[i]->By/(FF[3][1][i])<<std::endl;
        std::cout<<"Bx/F32"<<" = "<<vecParticle[i]->Bx/(FF[3][2][i])<<std::endl;
        //std::cout<<Je[0][i]<<" "<<Je[1][i]<<" "<<Je[2][i]<<" "<<Je[3][i]<<" "<<std::endl;
    }

    exit(0); */



}

int ParticleSystem::getGridx1(double x1){
    if( x1 > globals->x_min && x1 < globals->x_max ){
        int igrid = int((x1 - globals->x_min)/gridsizex1);
        if(x1 > globals->x_min + gridsizex1*igrid) return igrid + 1 ;
        else return igrid;

    } else {
        std::cout<<x1<<" < "<<globals->x_min<<" or > "<<globals->x_max<<std::endl;
        std::cout<<"Particle Exceeded Grid Limit in x1 axis"<<std::endl;
        exit(1);
    }

    return 0;
};

int ParticleSystem::getGridx2(double x2){
    if( x2 > globals->y_min && x2 < globals->y_max ){
        int igrid = int((x2 - globals->y_min)/gridsizex2);
        if(x2 > globals->y_min + gridsizex2*igrid) return igrid + 1 ;
        else return igrid;

    } else {
        std::cout<<x2<<" < "<<globals->y_min<<"  or > "<<globals->y_max<<std::endl;
        std::cout<<"Particles Exceeded Grid Limit in x2 axis"<<std::endl;
        exit(1);
    }

    return 0;
};

int ParticleSystem::getGridx3(double x3){
    if( x3 > globals->eta_min && x3 < globals->eta_max ){
        int igrid = int((x3 - globals->eta_min)/gridsizex3);
        if(x3 > globals->eta_min + gridsizex3*igrid) return igrid + 1 ;
        else return igrid;

    } else {
        std::cout<<x3<<" < "<<globals->eta_min<<" or > "<<globals->eta_max<<std::endl;
        std::cout<<"Particles Exceeded Grid Limit in x3 axis"<<std::endl;
        exit(1);
    }

    return 0;
};

void ParticleSystem::getValues5(double *_stress_, double *_vorticity_){

    *_stress_ = 0.;
    *_vorticity_ = 0;

    int igrid = getGridx1(0.);
    int jgrid = getGridx2(0.);
    int kgrid = getGridx3(0.);


    for(int i = igrid - 1; i <= igrid + 1; i++){
    for(int j = jgrid - 1; j <= jgrid + 1; j++){
    for(int k = kgrid - 1; k <= kgrid + 1; k++){ 

        if(vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->start_part == -1) continue;

        for(int jj = vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->start_part;
                jj <= vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->final_part; 
                jj++){
            
            Particle* part_j = vecParticle[part_number[jj]];

            int llllj = part_number[jj];
            double 	r1 = - part_j->x[1],
                    r2 = - part_j->x[2],
                    r3 = - part_j->x[3],
                    W_ij = kernel(r1, r2, r3, globals->hx, globals->hy, globals->heta);     

            double x0 = part_j->x[0];

            double www = vorticity_vector[0][llllj]*vorticity_vector[0][llllj] -
                         vorticity_vector[1][llllj]*vorticity_vector[0][llllj] -
                         vorticity_vector[2][llllj]*vorticity_vector[0][llllj] -
                         vorticity_vector[3][llllj]*vorticity_vector[0][llllj]*x0*x0;

        

            double wwwwww = 0.;
            
            for(int alpha = 0; alpha<4; alpha++){
            for(int beta = 0; beta<4; beta++){
            for(int gamma = 0; gamma<4; gamma++){
            for(int delta = 0; delta<4; delta++){

                wwwwww += g_[alpha][gamma]*g_[beta][delta]*vorticity[alpha][beta][i]*vorticity[gamma][delta][i];


            }
            }
            }
            }
            
            

            *_stress_+= part_j->nu/part_j->d*wwwwww*W_ij;

            *_vorticity_ += part_j->nu/part_j->d*www*W_ij;
                
        }
    }    
    }
    }



}

void ParticleSystem::getValues4(double *jx, double *jy, double *jz, double *j_j){

    *jx = 0.;
    *jy = 0.;
    *jz = 0.;
    *j_j = 0.;

    int igrid = getGridx1(0.);
    int jgrid = getGridx2(0.);
    int kgrid = getGridx3(0.);


    for(int i = igrid - 1; i <= igrid + 1; i++){
    for(int j = jgrid - 1; j <= jgrid + 1; j++){
    for(int k = kgrid - 1; k <= kgrid + 1; k++){ 

        if(vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->start_part == -1) continue;

        for(int jj = vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->start_part;
                jj <= vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->final_part; 
                jj++){
            
            Particle* part_j = vecParticle[part_number[jj]];
            double 	r1 = - part_j->x[1],
                    r2 = - part_j->x[2],
                    r3 = - part_j->x[3],
                    W_ij = kernel(r1, r2, r3, globals->hx, globals->hy, globals->heta);     

            double x0 = part_j->x[0];

            /*double j1 = part_j->ne*part_j->u[1] + part_j->Ve[1],
                   j2 = part_j->ne*part_j->u[2] + part_j->Ve[2],
                   j3 = part_j->ne*part_j->u[3] + part_j->Ve[3],
                   j0 = part_j->ne*part_j->u[0] + part_j->Ve[0];*/

            double j1 = part_j->u[1],
                   j2 = part_j->u[2],
                   j3 = part_j->u[3],
                   j0 = part_j->u[0];

            *jx += part_j->nu/part_j->d*j1*W_ij;
            *jy += part_j->nu/part_j->d*j2*W_ij;
            *jz += part_j->nu/part_j->d*j3*W_ij;
            *j_j += part_j->nu/part_j->d*(
                j0*j0 - j1*j1 - j2*j2 - j3*j3*x0*x0
            )*W_ij;
                
        }
    }    
    }
    }



};

void ParticleSystem::getValues3(double x0,
                                double* f10t, double* f20t, double* f30t, 
                                double* f21t, double* f31t, double* f32t, 
                                double* f10s, double* f20s, double* f30s, 
                                double* f21s, double* f31s, double* f32s){


    *f10t = 0;
    *f20t = 0;
    *f30t = 0;
    *f21t = 0;
    *f31t = 0;
    *f32t = 0;
    *f10s = 0;
    *f20s = 0;
    *f30s = 0;
    *f21s = 0;
    *f31s = 0;
    *f32s = 0;

    int igrid = getGridx1(0.);
    int jgrid = getGridx2(0.);
    int kgrid = getGridx3(0.);

    for(int ii = igrid - 1; ii <= igrid + 1; ii++){
    for(int jj = jgrid - 1; jj <= jgrid + 1; jj++){
    for(int kk = kgrid - 1; kk <= kgrid + 1; kk++){ 

        if(vecGrid[ii + jj*ngrid1 + kk*ngrid1*ngrid2]->start_part == -1) continue;

        for(int pjj = vecGrid[ii + jj*ngrid1 + kk*ngrid1*ngrid2]->start_part;
                pjj <= vecGrid[ii + jj*ngrid1 + kk*ngrid1*ngrid2]->final_part; 
                pjj++){

            
            int j = part_number[pjj];
            Particle* part_j = vecParticle[part_number[pjj]];
            double 	r1 = - part_j->x[1],
                    r2 = - part_j->x[2],
                    r3 = - part_j->x[3],
                    W_ij = kernel(r1, r2, r3, globals->hx, globals->hy, globals->heta);


            *f10t += part_j->nu/part_j->d*(FFs[1][0][j]+FF[1][0][j])*W_ij;
            *f20t += part_j->nu/part_j->d*(FFs[2][0][j]+FF[2][0][j])*W_ij;
            *f30t += part_j->nu/part_j->d*(FFs[3][0][j]+FF[3][0][j])*W_ij;
            *f21t += part_j->nu/part_j->d*(FFs[2][1][j]+FF[2][1][j])*W_ij;
            *f31t += part_j->nu/part_j->d*(FFs[3][1][j]+FF[3][1][j])*W_ij;
            *f32t += part_j->nu/part_j->d*(FFs[3][2][j]+FF[3][2][j])*W_ij;

            *f10s += part_j->nu/part_j->d*FFs[1][0][j]*W_ij;
            *f20s += part_j->nu/part_j->d*FFs[2][0][j]*W_ij;
            *f30s += part_j->nu/part_j->d*FFs[3][0][j]*W_ij;
            *f21s += part_j->nu/part_j->d*FFs[2][1][j]*W_ij;
            *f31s += part_j->nu/part_j->d*FFs[3][1][j]*W_ij;
            *f32s += part_j->nu/part_j->d*FFs[3][2][j]*W_ij;

        }
    }
    }
    }   
 };

void ParticleSystem::getValues2(double x1, double x2, double x3, 
                                double* ee1, double* ee2, double* ee3, 
                                double* bb1, double* bb2, double* bb3){

    *ee1 = 0;
    *ee2 = 0;
    *ee3 = 0;
    *bb1 = 0;
    *bb2 = 0;
    *bb3 = 0;

    int igrid = getGridx1(x1);
    int jgrid = getGridx2(x2);
    int kgrid = getGridx3(x3);

    for(int i = igrid - 1; i <= igrid + 1; i++){
    for(int j = jgrid - 1; j <= jgrid + 1; j++){
    for(int k = kgrid - 1; k <= kgrid + 1; k++){ 

        if(vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->start_part == -1) continue;

        for(int jj = vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->start_part;
                jj <= vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->final_part; 
                jj++){
            
            Particle* part_j = vecParticle[part_number[jj]];
            double 	r1 = x1 - part_j->x[1],
                    r2 = x2 - part_j->x[2],
                    r3 = x3 - part_j->x[3],
                    W_ij = kernel(r1, r2, r3, globals->hx, globals->hy, globals->heta);     

        double E0 = part_j->E[0], 
               E1 = part_j->E[1], 
               E2 = part_j->E[2], 
               E3 = part_j->E[3],
               Es0 = part_j->Es[0], 
               Es1 = part_j->Es[1], 
               Es2 = part_j->Es[2], 
               Es3 = part_j->Es[3];

        double B0 = part_j->B[0], 
               B1 = part_j->B[1], 
               B2 = part_j->B[2], 
               B3 = part_j->B[3],
               Bs0 = part_j->Bs[0], 
               Bs1 = part_j->Bs[1], 
               Bs2 = part_j->Bs[2], 
               Bs3 = part_j->Bs[3];

        double x0 = part_j->x[0];

        double EE1 = E0 * E0 - E1 * E1 - E2 * E2 - x0*x0*E3 * E3,
               EE2 = Es0*Es0 - Es1*Es1 - Es2*Es2 - x0*x0*Es3*Es3,
               EE3 = (Es0+E0)*(Es0+E0) - (Es1+E1)*(Es1+E1) - (Es2+E2)*(Es2+E2) - x0*x0*(Es3+E3)*(Es3+E3),
               BB1 = B0 * B0 - B1 * B1 - B2 * B2 - x0*x0*B3 * B3,
               BB2 = Bs0*Bs0 - Bs1*Bs1 - Bs2*Bs2 - x0*x0*Bs3*Bs3,
               BB3 = (Bs0+B0)*(Bs0+B0) - (Bs1+B1)*(Bs1+B1) - (Bs2+B2)*(Bs2+B2) - x0*x0*(Bs3+B3)*(Bs3+B3);

            *ee1 += part_j->nu/part_j->d*(EE1)*W_ij;
            *ee2 += part_j->nu/part_j->d*(EE2)*W_ij;
            *ee3 += part_j->nu/part_j->d*(EE3)*W_ij;
            *bb1 += part_j->nu/part_j->d*(BB1)*W_ij;
            *bb2 += part_j->nu/part_j->d*(BB2)*W_ij;
            *bb3 += part_j->nu/part_j->d*(BB3)*W_ij;
        }	
    }
    }
    }
}

void ParticleSystem::getValues(double x1, double x2, double x3, double* e, double* u_1, double* u_2, double* u_3){

    *e = 0;
    *u_1 = 0;
    *u_2 = 0;
    *u_3 = 0;

    double ratio = 0;

    int igrid = getGridx1(x1);
    int jgrid = getGridx2(x2);
    int kgrid = getGridx3(x3);

    //std::cout<<"B "<<igrid<<" "<<jgrid<<" "<<kgrid<<std::endl;
    for(int i = igrid - 1; i <= igrid + 1; i++){
    for(int j = jgrid - 1; j <= jgrid + 1; j++){
    for(int k = kgrid - 1; k <= kgrid + 1; k++){ 

        if(vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->start_part == -1) continue;

        for(int jj = vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->start_part;
                jj <= vecGrid[i + j*ngrid1 + k*ngrid1*ngrid2]->final_part; 
                jj++){
            
            Particle* part_j = vecParticle[part_number[jj]];
            double 	r1 = x1 - part_j->x[1],
                    r2 = x2 - part_j->x[2],
                    r3 = x3 - part_j->x[3],
                    W_ij = kernel(r1, r2, r3, globals->hx, globals->hy, globals->heta);     

            *u_1 += part_j->nu/part_j->d*part_j->u[1]*W_ij;
            *u_2 += part_j->nu/part_j->d*part_j->u[2]*W_ij;
            *u_3 += part_j->nu/part_j->d*part_j->u[3]*W_ij;
            *e += part_j->nu/part_j->d*part_j->e*W_ij;
            *u_1 += part_j->nu/part_j->d*part_j->bulk*W_ij;
        }	
    }
    }
    }
    
};

#include <cmath>
#include <iostream>

void ParticleSystem::inversion4x4(double (*M)[4], double (*Minv)[4]) {
    // parâmetros que você pode ajustar
    const double eps_det = 1e-15; // threshold para considerar det ~= 0
    const double lambdas[] = {0.0, 1e-16, 1e-14, 1e-12, 1e-10, 1e-8, 1e-6}; // tentativas de regularização
    const int nlambda = sizeof(lambdas) / sizeof(lambdas[0]);

    double Mreg[4][4];
    double Minv_candidate[4][4];
    double det = 0.0;
    bool success = false;
    double used_lambda = 0.0;

    // loop sobre lambdas: inclui lambda=0 (inversa direta) primeiro
    for (int il = 0; il < nlambda && !success; ++il) {
        double lambda = lambdas[il];

        // constrói Mreg = M + lambda * I
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                Mreg[i][j] = M[i][j] + ((i == j) ? lambda : 0.0);

        // calcula determinante de Mreg (expansão por cofatores hardcoded)
        det =
            Mreg[0][0] * (Mreg[1][1] * (Mreg[2][2] * Mreg[3][3] - Mreg[2][3] * Mreg[3][2]) -
                         Mreg[1][2] * (Mreg[2][1] * Mreg[3][3] - Mreg[2][3] * Mreg[3][1]) +
                         Mreg[1][3] * (Mreg[2][1] * Mreg[3][2] - Mreg[2][2] * Mreg[3][1])) -
            Mreg[0][1] * (Mreg[1][0] * (Mreg[2][2] * Mreg[3][3] - Mreg[2][3] * Mreg[3][2]) -
                         Mreg[1][2] * (Mreg[2][0] * Mreg[3][3] - Mreg[2][3] * Mreg[3][0]) +
                         Mreg[1][3] * (Mreg[2][0] * Mreg[3][2] - Mreg[2][2] * Mreg[3][0])) +
            Mreg[0][2] * (Mreg[1][0] * (Mreg[2][1] * Mreg[3][3] - Mreg[2][3] * Mreg[3][1]) -
                         Mreg[1][1] * (Mreg[2][0] * Mreg[3][3] - Mreg[2][3] * Mreg[3][0]) +
                         Mreg[1][3] * (Mreg[2][0] * Mreg[3][1] - Mreg[2][1] * Mreg[3][0])) -
            Mreg[0][3] * (Mreg[1][0] * (Mreg[2][1] * Mreg[3][2] - Mreg[2][2] * Mreg[3][1]) -
                         Mreg[1][1] * (Mreg[2][0] * Mreg[3][2] - Mreg[2][2] * Mreg[3][0]) +
                         Mreg[1][2] * (Mreg[2][0] * Mreg[3][1] - Mreg[2][1] * Mreg[3][0]));

        if (std::fabs(det) < eps_det) {
            // det muito pequeno; vai tentar próximo lambda
            continue;
        }

        // calculamos invDet e a matriz de cofatores (adjunta transposta) para Mreg
        double invDet = 1.0 / det;

        Minv_candidate[0][0] = invDet * (Mreg[1][1] * (Mreg[2][2] * Mreg[3][3] - Mreg[2][3] * Mreg[3][2]) -
                                         Mreg[1][2] * (Mreg[2][1] * Mreg[3][3] - Mreg[2][3] * Mreg[3][1]) +
                                         Mreg[1][3] * (Mreg[2][1] * Mreg[3][2] - Mreg[2][2] * Mreg[3][1]));
        Minv_candidate[0][1] = -invDet * (Mreg[0][1] * (Mreg[2][2] * Mreg[3][3] - Mreg[2][3] * Mreg[3][2]) -
                                          Mreg[0][2] * (Mreg[2][1] * Mreg[3][3] - Mreg[2][3] * Mreg[3][1]) +
                                          Mreg[0][3] * (Mreg[2][1] * Mreg[3][2] - Mreg[2][2] * Mreg[3][1]));
        Minv_candidate[0][2] = invDet * (Mreg[0][1] * (Mreg[1][2] * Mreg[3][3] - Mreg[1][3] * Mreg[3][2]) -
                                         Mreg[0][2] * (Mreg[1][1] * Mreg[3][3] - Mreg[1][3] * Mreg[3][1]) +
                                         Mreg[0][3] * (Mreg[1][1] * Mreg[3][2] - Mreg[1][2] * Mreg[3][1]));
        Minv_candidate[0][3] = -invDet * (Mreg[0][1] * (Mreg[1][2] * Mreg[2][3] - Mreg[1][3] * Mreg[2][2]) -
                                          Mreg[0][2] * (Mreg[1][1] * Mreg[2][3] - Mreg[1][3] * Mreg[2][1]) +
                                          Mreg[0][3] * (Mreg[1][1] * Mreg[2][2] - Mreg[1][2] * Mreg[2][1]));

        Minv_candidate[1][0] = -invDet * (Mreg[1][0] * (Mreg[2][2] * Mreg[3][3] - Mreg[2][3] * Mreg[3][2]) -
                                          Mreg[1][2] * (Mreg[2][0] * Mreg[3][3] - Mreg[2][3] * Mreg[3][0]) +
                                          Mreg[1][3] * (Mreg[2][0] * Mreg[3][2] - Mreg[2][2] * Mreg[3][0]));
        Minv_candidate[1][1] = invDet * (Mreg[0][0] * (Mreg[2][2] * Mreg[3][3] - Mreg[2][3] * Mreg[3][2]) -
                                         Mreg[0][2] * (Mreg[2][0] * Mreg[3][3] - Mreg[2][3] * Mreg[3][0]) +
                                         Mreg[0][3] * (Mreg[2][0] * Mreg[3][2] - Mreg[2][2] * Mreg[3][0]));
        Minv_candidate[1][2] = -invDet * (Mreg[0][0] * (Mreg[1][2] * Mreg[3][3] - Mreg[1][3] * Mreg[3][2]) -
                                          Mreg[0][2] * (Mreg[1][0] * Mreg[3][3] - Mreg[1][3] * Mreg[3][0]) +
                                          Mreg[0][3] * (Mreg[1][0] * Mreg[3][2] - Mreg[1][2] * Mreg[3][0]));
        Minv_candidate[1][3] = invDet * (Mreg[0][0] * (Mreg[1][2] * Mreg[2][3] - Mreg[1][3] * Mreg[2][2]) -
                                         Mreg[0][2] * (Mreg[1][0] * Mreg[2][3] - Mreg[1][3] * Mreg[2][0]) +
                                         Mreg[0][3] * (Mreg[1][0] * Mreg[2][2] - Mreg[1][2] * Mreg[2][0]));

        Minv_candidate[2][0] = invDet * (Mreg[1][0] * (Mreg[2][1] * Mreg[3][3] - Mreg[2][3] * Mreg[3][1]) -
                                         Mreg[1][1] * (Mreg[2][0] * Mreg[3][3] - Mreg[2][3] * Mreg[3][0]) +
                                         Mreg[1][3] * (Mreg[2][0] * Mreg[3][1] - Mreg[2][1] * Mreg[3][0]));
        Minv_candidate[2][1] = -invDet * (Mreg[0][0] * (Mreg[2][1] * Mreg[3][3] - Mreg[2][3] * Mreg[3][1]) -
                                          Mreg[0][1] * (Mreg[2][0] * Mreg[3][3] - Mreg[2][3] * Mreg[3][0]) +
                                          Mreg[0][3] * (Mreg[2][0] * Mreg[3][1] - Mreg[2][1] * Mreg[3][0]));
        Minv_candidate[2][2] = invDet * (Mreg[0][0] * (Mreg[1][1] * Mreg[3][3] - Mreg[1][3] * Mreg[3][1]) -
                                         Mreg[0][1] * (Mreg[1][0] * Mreg[3][3] - Mreg[1][3] * Mreg[3][0]) +
                                         Mreg[0][3] * (Mreg[1][0] * Mreg[3][1] - Mreg[1][1] * Mreg[3][0]));
        Minv_candidate[2][3] = -invDet * (Mreg[0][0] * (Mreg[1][1] * Mreg[2][3] - Mreg[1][3] * Mreg[2][1]) -
                                          Mreg[0][1] * (Mreg[1][0] * Mreg[2][3] - Mreg[1][3] * Mreg[2][0]) +
                                          Mreg[0][3] * (Mreg[1][0] * Mreg[2][1] - Mreg[1][1] * Mreg[2][0]));

        Minv_candidate[3][0] = -invDet * (Mreg[1][0] * (Mreg[2][1] * Mreg[3][2] - Mreg[2][2] * Mreg[3][1]) -
                                          Mreg[1][1] * (Mreg[2][0] * Mreg[3][2] - Mreg[2][2] * Mreg[3][0]) +
                                          Mreg[1][2] * (Mreg[2][0] * Mreg[3][1] - Mreg[2][1] * Mreg[3][0]));
        Minv_candidate[3][1] = invDet * (Mreg[0][0] * (Mreg[2][1] * Mreg[3][2] - Mreg[2][2] * Mreg[3][1]) -
                                         Mreg[0][1] * (Mreg[2][0] * Mreg[3][2] - Mreg[2][2] * Mreg[3][0]) +
                                         Mreg[0][2] * (Mreg[2][0] * Mreg[3][1] - Mreg[2][1] * Mreg[3][0]));
        Minv_candidate[3][2] = -invDet * (Mreg[0][0] * (Mreg[1][1] * Mreg[3][2] - Mreg[1][2] * Mreg[3][1]) -
                                          Mreg[0][1] * (Mreg[1][0] * Mreg[3][2] - Mreg[1][2] * Mreg[3][0]) +
                                          Mreg[0][2] * (Mreg[1][0] * Mreg[3][1] - Mreg[1][1] * Mreg[3][0]));
        Minv_candidate[3][3] = invDet * (Mreg[0][0] * (Mreg[1][1] * Mreg[2][2] - Mreg[1][2] * Mreg[2][1]) -
                                         Mreg[0][1] * (Mreg[1][0] * Mreg[2][2] - Mreg[1][2] * Mreg[2][0]) +
                                         Mreg[0][2] * (Mreg[1][0] * Mreg[2][1] - Mreg[1][1] * Mreg[2][0]));

        // sucesso: copia Minv_candidate para Minv e marca sucesso
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                Minv[i][j] = Minv_candidate[i][j];

        used_lambda = lambda;
        success = true;
    } // fim for lambdas

    if (!success) {
        // nenhuma tentativa obteve det aceitável: devolve zeros e imprime aviso
        std::cerr << "[inversion4x4] matriz singular / quase singular; nenhuma regularizacao obteve det numerico aceitavel." << std::endl;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                Minv[i][j] = 0.0;
        return;
    }

    // Se chegou aqui, Minv foi preenchida com a inversa (possivelmente regularizada).
    if (used_lambda != 0.0) {
        std::cerr << "[inversion4x4] usado regularizador lambda = " << used_lambda << std::endl;
    }
}


/*void ParticleSystem::inversion4x4(double (*M)[4], double (*Minv)[4]) {
    // Calcula o determinante da matriz M 4x4
    double det = 
        M[0][0] * (M[1][1] * (M[2][2] * M[3][3] - M[2][3] * M[3][2]) -
                 M[1][2] * (M[2][1] * M[3][3] - M[2][3] * M[3][1]) +
                 M[1][3] * (M[2][1] * M[3][2] - M[2][2] * M[3][1])) -
        M[0][1] * (M[1][0] * (M[2][2] * M[3][3] - M[2][3] * M[3][2]) -
                 M[1][2] * (M[2][0] * M[3][3] - M[2][3] * M[3][0]) +
                 M[1][3] * (M[2][0] * M[3][2] - M[2][2] * M[3][0])) +
        M[0][2] * (M[1][0] * (M[2][1] * M[3][3] - M[2][3] * M[3][1]) -
                 M[1][1] * (M[2][0] * M[3][3] - M[2][3] * M[3][0]) +
                 M[1][3] * (M[2][0] * M[3][1] - M[2][1] * M[3][0])) -
        M[0][3] * (M[1][0] * (M[2][1] * M[3][2] - M[2][2] * M[3][1]) -
                 M[1][1] * (M[2][0] * M[3][2] - M[2][2] * M[3][0]) +
                 M[1][2] * (M[2][0] * M[3][1] - M[2][1] * M[3][0]));

    if (fabs(det) < 1e-15) {  // Usando um epsilon para verificar singularidade
        std::cout << "A matriz é singular e não possui inversa (det = " << det << ")." << std::endl;

        for(int i = 0; i <= 3; i++){
            for(int j = 0; j <= 3; j++){
                std::cout<<M[i][j];
                if (j == 3) std::cout<<std::endl;
                else std::cout<<"\t";
            }
        }

        //std::cout<<"Freeze-Out Particles: "<<fo->nf<<" from "<<partsys->vecParticle.size()<<std::endl;
        //fo->FreezeoutExport();
        exit(1);
    }

    double invDet = 1.0 / det;

    // Calcula a matriz de cofatores (adjunta transposta) com sinais corretos
    // Linha 0
    Minv[0][0] = invDet * (M[1][1] * (M[2][2] * M[3][3] - M[2][3] * M[3][2]) -
                          M[1][2] * (M[2][1] * M[3][3] - M[2][3] * M[3][1]) +
                          M[1][3] * (M[2][1] * M[3][2] - M[2][2] * M[3][1]));
    Minv[0][1] = -invDet * (M[0][1] * (M[2][2] * M[3][3] - M[2][3] * M[3][2]) -
                           M[0][2] * (M[2][1] * M[3][3] - M[2][3] * M[3][1]) +
                           M[0][3] * (M[2][1] * M[3][2] - M[2][2] * M[3][1]));
    Minv[0][2] = invDet * (M[0][1] * (M[1][2] * M[3][3] - M[1][3] * M[3][2]) -
                          M[0][2] * (M[1][1] * M[3][3] - M[1][3] * M[3][1]) +
                          M[0][3] * (M[1][1] * M[3][2] - M[1][2] * M[3][1]));
    Minv[0][3] = -invDet * (M[0][1] * (M[1][2] * M[2][3] - M[1][3] * M[2][2]) -
                            M[0][2] * (M[1][1] * M[2][3] - M[1][3] * M[2][1]) +
                            M[0][3] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]));

    // Linha 1
    Minv[1][0] = -invDet * (M[1][0] * (M[2][2] * M[3][3] - M[2][3] * M[3][2]) -
                           M[1][2] * (M[2][0] * M[3][3] - M[2][3] * M[3][0]) +
                           M[1][3] * (M[2][0] * M[3][2] - M[2][2] * M[3][0]));
    Minv[1][1] = invDet * (M[0][0] * (M[2][2] * M[3][3] - M[2][3] * M[3][2]) -
                         M[0][2] * (M[2][0] * M[3][3] - M[2][3] * M[3][0]) +
                         M[0][3] * (M[2][0] * M[3][2] - M[2][2] * M[3][0]));
    Minv[1][2] = -invDet * (M[0][0] * (M[1][2] * M[3][3] - M[1][3] * M[3][2]) -
                            M[0][2] * (M[1][0] * M[3][3] - M[1][3] * M[3][0]) +
                            M[0][3] * (M[1][0] * M[3][2] - M[1][2] * M[3][0]));
    Minv[1][3] = invDet * (M[0][0] * (M[1][2] * M[2][3] - M[1][3] * M[2][2]) -
                        M[0][2] * (M[1][0] * M[2][3] - M[1][3] * M[2][0]) +
                        M[0][3] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]));

    // Linha 2
    Minv[2][0] = invDet * (M[1][0] * (M[2][1] * M[3][3] - M[2][3] * M[3][1]) -
                        M[1][1] * (M[2][0] * M[3][3] - M[2][3] * M[3][0]) +
                        M[1][3] * (M[2][0] * M[3][1] - M[2][1] * M[3][0]));
    Minv[2][1] = -invDet * (M[0][0] * (M[2][1] * M[3][3] - M[2][3] * M[3][1]) -
                            M[0][1] * (M[2][0] * M[3][3] - M[2][3] * M[3][0]) +
                            M[0][3] * (M[2][0] * M[3][1] - M[2][1] * M[3][0]));
    Minv[2][2] = invDet * (M[0][0] * (M[1][1] * M[3][3] - M[1][3] * M[3][1]) -
                        M[0][1] * (M[1][0] * M[3][3] - M[1][3] * M[3][0]) +
                        M[0][3] * (M[1][0] * M[3][1] - M[1][1] * M[3][0]));
    Minv[2][3] = -invDet * (M[0][0] * (M[1][1] * M[2][3] - M[1][3] * M[2][1]) -
                            M[0][1] * (M[1][0] * M[2][3] - M[1][3] * M[2][0]) +
                            M[0][3] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]));

    // Linha 3
    Minv[3][0] = -invDet * (M[1][0] * (M[2][1] * M[3][2] - M[2][2] * M[3][1]) -
                            M[1][1] * (M[2][0] * M[3][2] - M[2][2] * M[3][0]) +
                            M[1][2] * (M[2][0] * M[3][1] - M[2][1] * M[3][0]));
    Minv[3][1] = invDet * (M[0][0] * (M[2][1] * M[3][2] - M[2][2] * M[3][1]) -
                        M[0][1] * (M[2][0] * M[3][2] - M[2][2] * M[3][0]) +
                        M[0][2] * (M[2][0] * M[3][1] - M[2][1] * M[3][0]));
    Minv[3][2] = -invDet * (M[0][0] * (M[1][1] * M[3][2] - M[1][2] * M[3][1]) -
                            M[0][1] * (M[1][0] * M[3][2] - M[1][2] * M[3][0]) +
                            M[0][2] * (M[1][0] * M[3][1] - M[1][1] * M[3][0]));
    Minv[3][3] = invDet * (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
                      M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
                      M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]));
};*/

double ParticleSystem::delta_ij(int i, int j){
    return (i == j) ? 1. : 0.;
};

