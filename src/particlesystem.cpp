#include "particlesystem.hpp"
#include "kernel.hpp"
#include <iostream>
#include <string>
#include <fstream>
#include <omp.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip> 

ParticleSystem::ParticleSystem(
    Globals* globals_, EOS *eos_, IC* ic
    ){

    globals = globals_;
    vecParticle = ic->vecParticle;
    startParticle = ic->vecParticle[0];
    vecSpectator = ic->vecSpectator;
    vecParticipant = ic->vecParticipant;
    eos = eos_;
    protons = ic->protons;
        sph_particle_number = vecParticle.size();

    double gmin[3] = {globals->x_min, globals->y_min, globals->eta_min};
    double gmax[3] = {globals->x_max, globals->y_max, globals->eta_max};
    double gsize[3] = {2*globals->hx, 2.*globals->hx, 2.*globals->hx};

    grid = new Grid(3, gmin, gmax, gsize, vecParticle.size());
    setGrids();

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
    protons = ic->protons;
    sph_particle_number = vecParticle.size();

    std::cout<<"SPH Particles = "<<sph_particle_number<<std::endl;
    
    double gmin[3] = {globals->x_min, globals->y_min, globals->eta_min};
    double gmax[3] = {globals->x_max, globals->y_max, globals->eta_max};
    double gsize[3] = {2.*globals->hx, 2.*globals->hx, 2.*globals->hx};

    grid = new Grid(3, gmin, gmax, gsize, vecParticle.size());
    setGrids();

    startDerivativesandGradients(); // Creates Arrays 
    setNu(); // Compute SPH mass

    if(globals->hydrodynamic_mode == 1 && globals->electromagnetic_field_mode >= 1)
        initializeElectromagnetism(); // Initialize the Electromagnetic Field
    
    update(globals->initial_time, 0); // Atualize the System and compute the first k from runge-kutta
};

void ParticleSystem::setGrids(){
    grid->clearGrid();

    #pragma omp parallel for
    for(int i = 0; i < vecParticle.size(); i++) {
        double position[3] = {vecParticle[i]->x[1], vecParticle[i]->x[2], vecParticle[i]->x[3]};
        grid->setGridatParticles(i, position);
    }
    
    grid->setParticlesatGrid();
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
        deledx[mu] = new double[vecParticle.size()];
        delmu_b_t_dx[mu] = new double[vecParticle.size()];
    }

    dd = new double[vecParticle.size()];
    d = new double[vecParticle.size()];
    nu = new double[vecParticle.size()]; 
    
    de = new double[vecParticle.size()];
    e = new double[vecParticle.size()];

    bulk = new double[vecParticle.size()];        
    theta = new double[vecParticle.size()];
    dbulk = new double[vecParticle.size()];
    zeta_bulk = new double[vecParticle.size()];
    tau_bulk = new double[vecParticle.size()];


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
        vorticity_vector[mu] = new double[vecParticle.size()];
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


    // KNUDSEN AND REYNOLDS NUMBERS
    Kn_shear = new double[vecParticle.size()];
    Re_1_shear = new double[vecParticle.size()];
    Kn_bulk = new double[vecParticle.size()];
    Re_1_bulk = new double[vecParticle.size()];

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
        deledx[mu][i] = 0.0;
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
    zeta_bulk[i] = 0.0;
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
        vorticity_vector[mu][i] = 0;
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

    // KNUDSEN AND REYNOLDS NUMBERS
    Kn_shear[i] = 0.0;
    Re_1_shear[i] = 0.0;
    Kn_bulk[i] = 0.0;
    Re_1_bulk[i] = 0.0;

};

void ParticleSystem::computeGradients(int i, double x0){

    for(int l = grid->grid[i][0] - 1; l <= grid->grid[i][0] + 1; l++){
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
                   gk[4] = {0.,
                            grad_kernel1(r1, r2, r3, globals->hx),
                            grad_kernel2(r1, r2, r3, globals->hx),
                            grad_kernel3(r1, r2, r3, globals->hx)};

            for(int ij = 1; ij <= 3; ij++){
                for(int mu = 0; mu <= 3; mu++){
                    d_iuj[ij][mu][i] += nu[j]*(u[mu][j] - u[mu][i])*gk[ij];
                }
            }

            for(int ii = 1; ii <= 3; ii++){
                for(int ij = 1; ij <= 3; ij++){
                    _T_[ii][i] += nu[j]*x0*(
                        (TT[0][ii][i]*v[ij][i] - TT[ij][ii][i])/d[i]/d[i] +
                        (TT[0][ii][j]*v[ij][j] - TT[ij][ii][j])/d[j]/d[j] 
                    )*gk[ij];
                }
            }

            for(int ii = 1; ii <= 3; ii++) 
                dd[i] += nu[j]*(v[ii][i]-v[ii][j])*gk[ii];

            if(globals->baryon_density_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    _Nb_[i] += nu[j]*x0*(
                        (Jb[0][i]*v[ii][i] - Jb[ii][i])/d[i]/d[i] + 
                        (Jb[0][j]*v[ii][j] - Jb[ii][j])/d[j]/d[j] 
                    )*gk[ii];
                }
            }

            if(globals->electric_density_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    _Ne_[i] += nu[j]*x0*(
                        (Je[0][i]*v[ii][i] - Je[ii][i])/d[i]/d[i] + 
                        (Je[0][j]*v[ii][j] - Je[ii][j])/d[j]/d[j] 
                    )*gk[ii];
                }
            }


            if(globals->axial_density_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    _N5_[i] += nu[j]*x0*(
                        (J5[0][i]*v[ii][i] - J5[ii][i])/d[i]/d[i] + 
                        (J5[0][j]*v[ii][j] - J5[ii][j])/d[j]/d[j] 
                    )*gk[ii];
                }
            }

            if(globals->electromagnetic_field_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    for(int ij = 1; ij <= 3; ij++){
                        _F_[ii][i] += nu[j]*x0*(
                            (FF[0][ii][i]*v[ij][i] - FF[ij][ii][i])/d[i]/d[i] +
                            (FF[0][ii][j]*v[ij][j] - FF[ij][ii][j])/d[j]/d[j] 
                        )*gk[ij];

                        _G_[ii][i] += nu[j]*x0*(
                            (GG[0][ii][i]*v[ij][i] - GG[ij][ii][i])/d[i]/d[i] +
                            (GG[0][ii][j]*v[ij][j] - GG[ij][ii][j])/d[j]/d[j] 
                        )*gk[ij];
                    }
                }
            }

            for(int ii = 1; ii <= 3; ii++){
                deltdx[ii][i] += nu[j]*(
                    (t[i]/d[i]/d[i] + t[j]/d[j]/d[j])*gk[ii]
                );
                deledx[ii][i] += nu[j]*(
                    (e[i]/d[i]/d[i] + e[j]/d[j]/d[j])*gk[ii]
                );
            }


            /*if(globals->eos >= 2){
                for(int ii = 1; ii <= 3; ii++){
                    delmu_b_t_dx[ii][i] += nu[j]*(
                        ((mu_b[i]/t[i])/d[i]/d[i] + (mu_b[j]/t[j])/d[j]/d[j])*gk[ii]
                    );
                }
            }*/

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
        deledx[ij][i] *= d[i];
        delmu_b_t_dx[ij][i] *= d[i];
    }
    
    d_iuj[3][3][i] += (1./x0)*u[0][i];
    d_iuj[3][0][i] += x0*u[3][i];

    double eee = 1.; // backgound field

    if(globals->hydrodynamic_mode == 0) eee = 0.; 
    
    //if(globals->spectator_field_mode == 1){
        for(int ii = 1; ii <= 3; ii++){
            _T_[ii][i] += (E[ii][i] + Es[ii][i])*ne[i]*(x0/d[i])*eee;
            _F_[ii][i] += Je[ii][i]*(x0/d[i])*mu0;
            for(int nu = 0; nu <= 3; nu++){
                _T_[ii][i] += (FF[ii][nu][i] + FFs[ii][nu][i])*(Ve_[nu][i])*(x0/d[i])*eee;
            }
        }
    //}

    if(globals->axial_density_mode >= 1){
        _N5_[i] += //-3.*Nc/(2.*pi*pi)
                   //-g1*g1/16./pi/pi*x0*(
                   -Nc*vecParticipant.size()/(2.*pi*pi)*(
            (E[0][i] + Es[0][i])*(B[0][i] + Bs[0][i]) -
            (E[1][i] + Es[1][i])*(B[1][i] + Bs[1][i]) - 
            (E[2][i] + Es[2][i])*(B[2][i] + Bs[2][i]) - 
            (E[3][i] + Es[3][i])*(B[3][i] + Bs[3][i])*x0*x0 
        )*x0/d[i];
    }
};

// Compute Gradients and Derivatives
void ParticleSystem::update(double x0, int rk){
    g[3][3] = -1./x0/x0;
    g_[3][3] = -x0*x0;

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        cleanCache(i,rk);
    }

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        loadingDynamics(i, rk, x0);
    }

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        d[i] = getD(x[1][i], x[2][i], x[3][i]);
    }

    //#pragma omp parallel for 
    //for(int i = 0; i < vecParticle.size(); i++){
    //    updateQuantites(i, rk, x0);
    //}
    
    if(globals->spectator_field_mode == 1){
        #pragma omp parallel for 
        for(int i = 0; i < vecParticle.size(); i++){
            computeSpectatorField(i, x0);
        }
    }
    
    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        computeGradients(i, x0);
    }

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        loadDynamics(i, x0); 
    }

    if(rk == 0){
        // KNUDSEN AND REYNOLDS NUMBERS

        #pragma omp parallel for 
        for(int i = 0; i < vecParticle.size(); i++){

            if(globals->bulk_viscosity_mode >= 1) {
                Kn_bulk[i] = fabs(tau_bulk[i]*theta[i]);
                Re_1_bulk[i] = fabs(bulk[i]/p[i]);
            }

            if(globals->shear_viscosity_mode >= 1) {
                double Kn_shear_aux = 0,
                        Re_1_shear_aux = 0;

                for(int alpha = 0; alpha<4; alpha++){
                for(int beta = 0; beta<4; beta++){
                for(int gamma = 0; gamma<4; gamma++){
                for(int delta = 0; delta<4; delta++){

                        Kn_shear_aux  += g_[alpha][gamma]*
                                        g_[beta][delta]*
                                        stress[alpha][beta][i]*
                                        stress[gamma][delta][i];

                        Re_1_shear_aux  += g_[alpha][gamma]*
                                        g_[beta][delta]*
                                        shear[alpha][beta][i]*
                                        shear[gamma][delta][i];
                }
                }
                }
                }
                Kn_shear[i] = tau_shear[i]*sqrt(Kn_shear_aux),
                Re_1_shear[i] = sqrt(Re_1_shear_aux)/p[i];
            }
        }

        if(globals->freezeout >= 1)
            fo->FreezeoutCheck();

        #pragma omp parallel for 
        for(int i = 0; i < vecParticle.size(); i++){
            vecParticle[i]->d = d[i];
            for(int nu = 0; nu <= 3; nu++){
                vecParticle[i]->Es[nu] = Es[nu][i];
                vecParticle[i]->Bs[nu] = Bs[nu][i];
                vecParticle[i]->deltdx[nu] = deltdx[nu][i];
                vecParticle[i]->deledx[nu] = deledx[nu][i];
            }
        }
    }
};

void ParticleSystem::evolve(double x0){

    //COMPUTE QUANTITIES IN RUNGE KUTTA STEPS
    for(int rk = 0; rk < globals->rkn ; rk++){
        if(rk != 0) update(x0 + globals->rk1[rk]*globals->time_step, rk);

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
            vecParticle[i]->_deledx[nu] = vecParticle[i]->deledx[nu];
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

        double e_old = vecParticle[i]->e;
        double de = 0.;

        for(int rk = 1; rk < globals->rkn+1; rk++)
            de += vecParticle[i]->de[rk]*globals->rk2[rk-1];

        vecParticle[i]->e += de;

        for(int rk = 1; rk < globals->rkn+1; rk++){
            for(int j = 1; j <= 3; j++){ 
                vecParticle[i]->u[j] += vecParticle[i]->du[j][rk]*globals->rk2[rk-1];
                vecParticle[i]->x[j] += vecParticle[i]->dx[j][rk]*globals->rk2[rk-1];
            }
            
            //vecParticle[i]->d += vecParticle[i]->dd[rk]*globals->rk2[rk-1];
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
            std::cout<<"[WARNING]"<<std::endl;
            std::cout<<"i = "<<i<<", e = "<<vecParticle[i]->e<<std::endl;
            std::cout<<"x1 = ("<<vecParticle[i]->_x[1]<<", "<<vecParticle[i]->_x[2]<<", "<<vecParticle[i]->_x[3]<<")"<<std::endl;
            std::cout<<"u1 = ("<<vecParticle[i]->_u[1]<<", "<<vecParticle[i]->_u[2]<<", "<<vecParticle[i]->_u[3]<<")"<<std::endl;
            std::cout<<"freezeout = "<<vecParticle[i]->fo<<std::endl;
            vecParticle[i]->e = 1e-3/hbarc;//*(1.-0.5);
            for(int mu = 0; mu < 3; mu++){
            for(int nu = 0; nu < 3; nu++){
                vecParticle[i]->shear[mu][nu] = 0;
            }
            }
            vecParticle[i]->bulk = 0.;
            vecParticle[i]->u[0] = 1.;
            vecParticle[i]->u[1] = 0.;
            vecParticle[i]->u[2] = 0.;
            vecParticle[i]->u[3] = 0.;
        }
    }
    
    setGrids();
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

    total_internal_energy = 0;
    transverse_momentum_anisotropy  = 0;
    transverse_geometry_anisotropy  = 0;
    longitudinal_momentum_anisotropy  = 0;
    longitudinal_geometry_anisotropy = 0;
    vortices  = 0;
    vb_aligment = 0;

    torque[0] = 0;
    torque[1] = 0;
    torque[2] = 0;
    torque[3] = 0;

    
    power = 0;

    double tma_num = 0, tma_den = 0;
    double lma_num = 0, lma_den = 0;

    double vba_num = 0, vba_den1 = 0, vba_den2 = 0;

    double average_x[4] = {0, 0, 0, 0};

    int ii = 0;

    // Primeiro loop: médias, energia, anisotropias de momento,
    // vorticidade, alinhamento B-vorticidade, torque e potência.
    for(int i = 0; i < int(sph_particle_number); i++){

        if(e[i] > globals->efo){
        //if(sqrt(x[1][i]*x[1][i] + x[2][i]*x[2][i] ) < 5.){
        //if(fabs(x[3][i]) < 4.5){
            ii++;

            total_internal_energy += e[i]*x0*nu[i]/d[i];

            average_x[1] += x[1][i]*e[i]*x0*nu[i]/d[i];
            average_x[2] += x[2][i]*e[i]*x0*nu[i]/d[i];
            average_x[3] += x[3][i]*e[i]*x0*nu[i]/d[i];

            // ------------------------------------------------------------
            // Anisotropia de momento transversa:
            //
            // epsilon_p = int (Txx - Tyy) dV / int (Txx + Tyy) dV
            //
            // Se TT já é o tensor energia-momento local, NÃO multiplique por e.
            // ------------------------------------------------------------
            tma_num += (TT[1][1][i] - TT[2][2][i])*x0*nu[i]/d[i];
            tma_den += (TT[1][1][i] + TT[2][2][i])*x0*nu[i]/d[i];

            // ------------------------------------------------------------
            // Anisotropia longitudinal-transversa de momento:
            //
            // compara tau^2 T^{eta eta} com (Txx+Tyy)/2.
            //
            // Isso assume que TT[3][3] = T^{eta eta} contravariante em Milne.
            // ------------------------------------------------------------
            lma_num += (x0*x0*TT[3][3][i]
                    - 0.5*(TT[1][1][i] + TT[2][2][i]))*x0*nu[i]/d[i];

            lma_den += (x0*x0*TT[3][3][i]
                    + 0.5*(TT[1][1][i] + TT[2][2][i]))*x0*nu[i]/d[i];

            // ------------------------------------------------------------
            // Alinhamento campo magnético-vorticidade.
            //
            // Em Milne:
            // b_mu omega^mu =
            // b0 w0 - bx wx - by wy - tau^2 beta weta.
            //
            // Para que alinhamento positivo corresponda a
            // B . omega > 0 no LRF, usamos - b_mu omega^mu.
            // ------------------------------------------------------------
            vba_num += -(
                        (B[0][i]+Bs[0][i])*vorticity_vector[0][i]
                    - (B[1][i]+Bs[1][i])*vorticity_vector[1][i]
                    - (B[2][i]+Bs[2][i])*vorticity_vector[2][i]
                    - (B[3][i]+Bs[3][i])*vorticity_vector[3][i]*x[0][i]*x[0][i]
                    )*e[i]*x0*nu[i]/d[i];

            vba_den1 += std::abs(
                        (B[0][i]+Bs[0][i])*(B[0][i]+Bs[0][i])
                    - (B[1][i]+Bs[1][i])*(B[1][i]+Bs[1][i])
                    - (B[2][i]+Bs[2][i])*(B[2][i]+Bs[2][i])
                    - (B[3][i]+Bs[3][i])*(B[3][i]+Bs[3][i])*x[0][i]*x[0][i]
                    )*e[i]*x0*nu[i]/d[i];

            vba_den2 += std::abs(
                        vorticity_vector[0][i]*vorticity_vector[0][i]
                    - vorticity_vector[1][i]*vorticity_vector[1][i]
                    - vorticity_vector[2][i]*vorticity_vector[2][i]
                    - vorticity_vector[3][i]*vorticity_vector[3][i]*x[0][i]*x[0][i]
                    )*e[i]*x0*nu[i]/d[i];

            // ------------------------------------------------------------
            // Norma rms da vorticidade relativística.
            //
            // omega^2 = omega_mu omega^mu.
            // Como omega^mu é espacial no LRF, omega^2 < 0.
            // Então usamos abs(omega^2).
            // ------------------------------------------------------------
            vortices += std::abs(
                        vorticity_vector[0][i]*vorticity_vector[0][i]
                        - vorticity_vector[1][i]*vorticity_vector[1][i]
                        - vorticity_vector[2][i]*vorticity_vector[2][i]
                        - vorticity_vector[3][i]*vorticity_vector[3][i]*x[0][i]*x[0][i]
                        )*e[i]*x0*nu[i]/d[i];

            // ------------------------------------------------------------
            // Aqui você precisa preencher lorentz_force[0], [1], [2]
            // com as componentes físicas da força de Lorentz.
            //
            // Assumindo:
            // lorentz_force[0] = f_x
            // lorentz_force[1] = f_y
            // lorentz_force[2] = f_z
            //
            // Se sua terceira componente for f^eta, converta antes para f_z.
            // ------------------------------------------------------------
            double lorentz_force[4] = {0,0,0,0};

            for(int mu = 0; mu <= 3; mu++){
                for(int alpha = 0; alpha <= 3; alpha++){
                    lorentz_force[mu] += (FF[mu][alpha][i] + FFs[mu][alpha][i])
                                    * (ne[i]*u_[alpha][i] + Ve_[alpha][i]);
                }
            }


            // torque espacial: N = r x f
            //
            // x_cart = x[1]
            // y_cart = x[2]
            // z_cart = tau sinh(eta)
            //
            // lorentz_force[0] = f^tau
            // lorentz_force[1] = f^x
            // lorentz_force[2] = f^y
            // lorentz_force[3] = f^eta
            double z_cart = x0*sinh(x[3][i]);

            double force_z = sinh(x[3][i])*lorentz_force[0]
                        + x0*cosh(x[3][i])*lorentz_force[3];

            double weight = e[i]*x0*nu[i]/d[i];

            torque[1] += (x[2][i]*force_z
                        - z_cart*lorentz_force[2])*weight;

            torque[2] += (z_cart*lorentz_force[1]
                        - x[1][i]*force_z)*weight;

            torque[3] += (x[1][i]*lorentz_force[2]
                        - x[2][i]*lorentz_force[1])*weight;


            // potência mecânica da força de Lorentz:
            //
            // usando componentes cartesianas espaciais:
            // f . v = f_x v_x + f_y v_y + f_z v_z
            //
            // Aqui assume-se que v[1], v[2], v[3] são velocidades físicas cartesianas.
            // Se v[3] for velocidade em eta/Milne, precisa converter também.
            power += (lorentz_force[1]*v[1][i]
                    + lorentz_force[2]*v[2][i]
                    + force_z*v[3][i])*weight;
        }
    }

    std::cout<<"Active Particles = "<<ii<<std::endl;

    /*if(ii + fo->nf > int(sph_particle_number*1.01)){
        std::cout<<"Active "<<ii<<std::endl;
        std::cout<<"Freezeout "<<fo->nf<<std::endl;
        std::cout<<"Tot "<<fo->nf + ii<<std::endl;
        fo->FreezeoutExport();
        std::cout<<"Freeze-Out Particles: "<<fo->nf<<" from "<<vecParticle.size()<<" at time "<<(time)<<" fm "<<std::endl;
        std::cout<<"################################################################"<<std::endl;
        std::cout<<"All fluid did Freezeout \\^._.^(  )ƨ "<<std::endl;
        exit(0);
    }*/

    if(tma_den != 0){
        transverse_momentum_anisotropy = tma_num/tma_den;
    }

    if(lma_den != 0){
        longitudinal_momentum_anisotropy = lma_num/lma_den;
    }

    if(vba_den1 > 0 && vba_den2 > 0){
        vb_aligment = vba_num/(sqrt(vba_den1)*sqrt(vba_den2));
    }

    if(total_internal_energy > 0){
        vortices /= total_internal_energy;
        vortices = sqrt(vortices);

        average_x[1] /= total_internal_energy;
        average_x[2] /= total_internal_energy;
        average_x[3] /= total_internal_energy;

        torque[1] /= total_internal_energy;
        torque[2] /= total_internal_energy;
        torque[3] /= total_internal_energy;

        power /= total_internal_energy;
    }


    // Segundo loop: anisotropias geométricas usando o centro calculado acima.
    double tga_num = 0, tga_den = 0;

    for(int i = 0; i < int(sph_particle_number); i++){

        if(e[i] > globals->efo){
        //if(sqrt(x[1][i]*x[1][i] + x[2][i]*x[2][i] ) < 5.){
        //if(fabs(x[3][i]) < 4.5){ 
         tga_num += (
                        pow(x[2][i] - average_x[2], 2)
                    - pow(x[1][i] - average_x[1], 2)
                    )*e[i]*x0*nu[i]/d[i];

            tga_den += (
                        pow(x[2][i] - average_x[2], 2)
                    + pow(x[1][i] - average_x[1], 2)
                    )*e[i]*x0*nu[i]/d[i];

            longitudinal_geometry_anisotropy +=
                    pow(x[3][i] - average_x[3], 2)
                    *e[i]*x0*nu[i]/d[i];
        }
    }

    if(tga_den != 0){
        transverse_geometry_anisotropy = tga_num/tga_den;
    }

    if(total_internal_energy > 0){
        longitudinal_geometry_anisotropy /= total_internal_energy;
    }


    tmax = 0.; emax = 0., nbmax = 0., mu_b_max = 0.;
    Re_1_bulk_min = 1e10; Re_1_shear_min = 1e10;
    Re_1_bulk_max = -1e10; Re_1_shear_max = -1e10;
    Kn_bulk_min = 1e10; Kn_shear_min = 1e10;
    Kn_bulk_max = -1e10; Kn_shear_max = -1e10;

    //#pragma omp parallel for
    for(int i = 0; i < vecParticle.size(); i++){
        if(t[i] > tmax) tmax = t[i];
        if(e[i] > emax) emax = e[i];
        if(nb[i] > nbmax) nbmax = nb[i];
        if(mu_b[i] > mu_b_max) mu_b_max = mu_b[i];

        if(Re_1_bulk[i] < Re_1_bulk_min) Re_1_bulk_min = Re_1_bulk[i];
        if(Re_1_shear[i] < Re_1_shear_min) Re_1_shear_min = Re_1_shear[i];
        if(Re_1_bulk[i] > Re_1_bulk_max) Re_1_bulk_max = Re_1_bulk[i];
        if(Re_1_shear[i] > Re_1_shear_max) Re_1_shear_max = Re_1_shear[i];
        if(Kn_bulk[i] < Kn_bulk_min) Kn_bulk_min = Kn_bulk[i];
        if(Kn_shear[i] < Kn_shear_min) Kn_shear_min = Kn_shear[i];
        if(Kn_bulk[i] > Kn_bulk_max) Kn_bulk_max = Kn_bulk[i];
        if(Kn_shear[i] > Kn_shear_max) Kn_shear_max = Kn_shear[i];

        Ne_charge += nu[i]/d[i]*(ne[i]*u[0][i] + Ve[0][i])*x0;
        Nb_charge += nu[i]/d[i]*(nb[i]*u[0][i] + Vb[0][i])*x0;
        //Ns_charge += nu[i]/d[i]*(ns[i]*u[0][i] + Vs[0][i])*x0;
        //N5_charge += nu[i]/d[i]*(n5[i]*u[0][i] + V5[0][i])*x0;
        Ve_charge += nu[i]/d[i]*Ve[0][i]*x0;
        Vb_charge += nu[i]/d[i]*Vb[0][i]*x0;
        //Vs_charge += nu[i]/d[i]*Vs[0][i]*x0;
        //V5_charge += nu[i]/d[i]*V5[0][i]*x0;
        //Nspecific += nu[i];

        S += nu[i]/d[i]*s[i]*u[0][i]*x0;
        E_ += nu[i]/d[i]*x0*(TT[0][0][i])*hbarc;
    }
}

double ParticleSystem::getD(double x1, double x2, double x3){
    double d = 0.;
    int igrid = grid->getGridIndex(0, x1);
    int jgrid = grid->getGridIndex(1, x2);
    int kgrid = grid->getGridIndex(2, x3);

    for(int l = igrid - 1; l <= igrid + 1; l++){
    for(int m = jgrid - 1; m <= jgrid + 1; m++){
    for(int n = kgrid - 1; n <= kgrid + 1; n++){ 

        int i_grid = l + m*grid->ngrid[0] + n*grid->ngrid[0]*grid->ngrid[1];

        if(grid->grid_start_at_particle[i_grid] == -1) continue;

        for(int jj = grid->grid_start_at_particle[i_grid]; 
                jj <= grid->grid_end_at_particle[i_grid]; 
                jj++){

            int j = grid->particle_position_at_grid[jj];
            double 	r1 = x1 - x[1][j],
                    r2 = x2 - x[2][j],
                    r3 = x3 - x[3][j];
            d += vecParticle[j]->nu*kernel(r1, r2, r3, globals->hx);
        }	
    }
    }
    }
    return d;
};

void ParticleSystem::setNu(){


    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        /*double sum1 = 0;

        for(int l = grid->grid[i][0] - 1; l <= grid->grid[i][0] + 1; l++){
        for(int m = grid->grid[i][1] - 1; m <= grid->grid[i][1] + 1; m++){
        for(int n = grid->grid[i][2] - 1; n <= grid->grid[i][2] + 1; n++){



            int i_grid = l + m*grid->ngrid[0] + n*grid->ngrid[0]*grid->ngrid[1];
            
            if(grid->grid_start_at_particle[i_grid] == -1) continue;

            for(int jj = grid->grid_start_at_particle[i_grid]; 
                    jj <= grid->grid_end_at_particle[i_grid];
                    jj++){

                int j = grid->particle_position_at_grid[jj];
                double  r1 = vecParticle[i]->x[1] - vecParticle[j]->x[1],
                        r2 = vecParticle[i]->x[2] - vecParticle[j]->x[2],
                        r3 = vecParticle[i]->x[3] - vecParticle[j]->x[3];
                sum1 +=  kernel(r1, r2, r3, globals->hx);
            }	
        }
        } 
        }*/
        vecParticle[i]->nu = 1.;
        //vecParticle[i]->nu = vecParticle[i]->d/sum1;
    }

 
    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        double d = 0.;
        int igrid = grid->getGridIndex(0, vecParticle[i]->x[1]);
        int jgrid = grid->getGridIndex(1, vecParticle[i]->x[2]);
        int kgrid = grid->getGridIndex(2, vecParticle[i]->x[3]);

        for(int l = igrid - 1; l <= igrid + 1; l++){
        for(int m = jgrid - 1; m <= jgrid + 1; m++){
        for(int n = kgrid - 1; n <= kgrid + 1; n++){ 

            int i_grid = l + m*grid->ngrid[0] + n*grid->ngrid[0]*grid->ngrid[1];

            if(grid->grid_start_at_particle[i_grid] == -1) continue;

            for(int jj = grid->grid_start_at_particle[i_grid]; 
                    jj <= grid->grid_end_at_particle[i_grid]; 
                    jj++){

                int j = grid->particle_position_at_grid[jj];
                double 	r1 = vecParticle[i]->x[1] - vecParticle[j]->x[1],
                        r2 = vecParticle[i]->x[2] - vecParticle[j]->x[2],
                        r3 = vecParticle[i]->x[3] - vecParticle[j]->x[3];
                d += vecParticle[j]->nu*kernel(r1, r2, r3, globals->hx);
            }	
        }
        }
        }
        vecParticle[i]->d = d;
    }
}

void ParticleSystem::initializeElectromagnetism(){

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        cleanCache(i,0);
    }

    double scaling = 0.8;//00.;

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

        vecParticle[i]->ne = Je[0][i]*u[0][i] - Je[1][i]*u[1][i] - Je[2][i]*u[2][i] - Je[3][i]*u[3][i]*x[0][i]*x[0][i];

        if(globals->electric_diffusion_mode < 1) continue;
        for(int ii = 0; ii < 4; ii++) vecParticle[i]->Ve[ii] = Je[ii][i] - vecParticle[i]->ne*u[ii][i];
    }

    /*// GRID FOR PARTICIPANTS 

    double gmin[3] = {globals->x_min, globals->y_min, globals->eta_min};
    double gmax[3] = {globals->x_max, globals->y_max, globals->eta_max};
    double gsize[3] = {2.*scaling , 2.*scaling, 2.*scaling};

    Grid grid_participant(gmin, gmax, gsize, vecParticipant.size());
    grid_participant.clearGrid();

    #pragma omp parallel for
    for(int i = 0; i < vecParticipant.size(); i++) {
        double position[3] = {vecParticipant[i]->x, vecParticipant[i]->y, 0.};
        grid_participant.setGridatParticles(i, position);
    }
    grid_participant.setParticlesatGrid();


    // SMEARING PARTICIPANT FIELD 

    double mass[vecParticipant.size()];
    double density[vecParticipant.size()];

        double mass[vecParticipant.size()];
    double density[vecParticipant.size()];


    #pragma omp parallel for 
    for(int i = 0; i < vecParticipant.size(); i++){
        double sum1 = 0;

        for(int l = grid_participant.grid[i][0] - 1; l <= grid_participant.grid[i][0] + 1; l++){
        for(int m = grid_participant.grid[i][1] - 1; m <= grid_participant.grid[i][1] + 1; m++){
        for(int n = grid_participant.grid[i][2] - 1; n <= grid_participant.grid[i][2] + 1; n++){
            
            int i_grid = grid_participant.particle_grid[i];

            if(grid_participant.grid_start_at_particle[i_grid] == -1) continue;
            
            for(int jj = grid_participant.grid_start_at_particle[i_grid] ;
                    jj < grid_participant.grid_end_at_particle[i_grid] + 1; 
                    jj++){

                int j = grid_participant.particle_position_at_grid[jj];
                double  r1 = vecParticipant[i]->x - vecParticipant[j]->x[1],
                        r2 = vecParticipant[i]->y - vecParticipant[j]->x[2],
                        r3 = vecParticipant[i]->x[3] - vecParticipant[j]->x[3];

                sum1 += kernelb(r1,scaling)*kernelb(r2,scaling)*kernelb(r3,scaling);
            }	
        }
        } 
        }
        nu[i] = 1./sum1;
        d[i] = 1.;
    }*/

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){
        double sum1 = 0;

        for(int l = grid->grid[i][0] - 1; l <= grid->grid[i][0] + 1; l++){
        for(int m = grid->grid[i][1] - 1; m <= grid->grid[i][1] + 1; m++){
        for(int n = grid->grid[i][2] - 1; n <= grid->grid[i][2] + 1; n++){

            int i_grid = l + m*grid->ngrid[0] + n*grid->ngrid[0]*grid->ngrid[1];//grid->particle_grid[i];

            if(grid->grid_start_at_particle[i_grid] == -1) continue;
            
            for(int jj = grid->grid_start_at_particle[i_grid]; 
                    jj <= grid->grid_end_at_particle[i_grid]; 
                    jj++){

                Particle* part_j = vecParticle[grid->particle_position_at_grid[jj]];
                double  r1 = vecParticle[i]->x[1] - part_j->x[1],
                        r2 = vecParticle[i]->x[2] - part_j->x[2],
                        r3 = vecParticle[i]->x[3] - part_j->x[3];
                sum1 += kernelb(r1,scaling)*kernelb(r2,scaling)*kernelb(r3,scaling);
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
        double a = 0;

        for(int l = grid->grid[i][0] - 1; l <= grid->grid[i][0] + 1; l++){
        for(int m = grid->grid[i][1] - 1; m <= grid->grid[i][1] + 1; m++){
        for(int n = grid->grid[i][2] - 1; n <= grid->grid[i][2] + 1; n++){

            int i_grid = l + m*grid->ngrid[0] + n*grid->ngrid[0]*grid->ngrid[1];//grid->particle_grid[i];

            if(grid->grid_start_at_particle[i_grid] == -1) continue;
            
            for(int jj = grid->grid_start_at_particle[i_grid]; 
                    jj <= grid->grid_end_at_particle[i_grid]; 
                    jj++){

                int j = grid->particle_position_at_grid[jj];
                double r1 = x[1][i] - x[1][j],
                       r2 = x[2][i] - x[2][j],
                       r3 = x[3][i] - x[3][j],
                       k = kernelb(r1,scaling)*kernelb(r2,scaling)*kernelb(r3,scaling);

                a += nu[j]/d[j]*k;
                Ex   += nu[j]/d[j]*vecParticle[j]->Ex*k;
                Ey   += nu[j]/d[j]*vecParticle[j]->Ey*k;
                Eeta += nu[j]/d[j]*vecParticle[j]->Eeta*k;

                Bx   += nu[j]/d[j]*vecParticle[j]->Bx*k;
                By   += nu[j]/d[j]*vecParticle[j]->By*k;
            }	
        }
        } 
        }

        FF[1][0][i] = Ex/a;
        FF[2][0][i] = Ey/a;
        FF[3][0][i] = Eeta/a;
        FF[3][1][i] = -By/a;
        FF[3][2][i] = Bx/a;

        FF[0][1][i] = -Ex/a;
        FF[0][2][i] = -Ey/a;
        FF[0][3][i] = -Eeta/a;
        FF[1][3][i] = By/a;
        FF[2][3][i] = -Bx/a;

        //vecParticle[i]->Ex = Ex;
        //vecParticle[i]->Ey = Ey;
        //vecParticle[i]->Eeta = Eeta;
        //vecParticle[i]->Bx = Bx;
        //vecParticle[i]->By = By;

        // Levi-Civita Terms
        for(int ii = 0; ii < 12; ii++){
            int mu = even[ii][0];
            int nu = even[ii][1];
            int alpha = even[ii][2];
            int beta = even[ii][3];

            GG[mu][nu][i] -= (1./2.)*FF[alpha][beta][i]*g_[alpha][alpha]*g_[beta][beta]/x0;

            mu = odd[ii][0];
            nu = odd[ii][1];
            alpha = odd[ii][2];
            beta = odd[ii][3];

            GG[mu][nu][i] += (1./2.)*FF[alpha][beta][i]*g_[alpha][alpha]*g_[beta][beta]/x0;
        }

        for(int mu = 0; mu <=3; mu++){            
        for(int nu = 0; nu <=3; nu++){
            vecParticle[i]->E[mu] += FF[mu][nu][i]*u_[nu][i];
            vecParticle[i]->B[mu] += GG[mu][nu][i]*u_[nu][i];
            //E[mu][i] += FF[mu][nu][i]*u_[nu][i];
            //B[mu][i] += GG[mu][nu][i]*u_[nu][i];
        }
        }
    }

    std::cout<<x0<<std::endl;

    double Ne_from_Je = 0.0;
    for(int i = 0; i < vecParticle.size(); i++){
        double vol = nu[i]/d[i] * x0;
        Ne_from_Je   += vol * Je[0][i];
    }

    std::cout << "Integral Je0        = " << Ne_from_Je << std::endl;

    //exit(0);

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

            FF[mu][nu][i] -= u_[alpha][i]*g_[beta][beta]*B[beta][i]/x0;
            GG[mu][nu][i] += u_[alpha][i]*g_[beta][beta]*E[beta][i]/x0;


            mu = odd[ii][0];
            nu = odd[ii][1];
            alpha = odd[ii][2];
            beta = odd[ii][3];

            FF[mu][nu][i] += u_[alpha][i]*g_[beta][beta]*B[beta][i]/x0;
            GG[mu][nu][i] -= u_[alpha][i]*g_[beta][beta]*E[beta][i]/x0;
        }
    }*/

    // Lembrar de inicializar variáveis para fazer esse teste
    //for(int i = 0; i < vecParticle.size(); i++){
    //    std::cout<<"Ey/F10"<<" = "<<vecParticle[i]->Ex/(FF[0][1][i])<<std::endl;
    //    std::cout<<"Ey/F20"<<" = "<<vecParticle[i]->Ey/(FF[0][2][i])<<std::endl;    
    //    std::cout<<"Ez/F30"<<" = "<<vecParticle[i]->Eeta/(FF[0][3][i])<<std::endl;
    //    std::cout<<"-By/F31"<<" = "<<-vecParticle[i]->By/(FF[1][3][i])<<std::endl;
    //    std::cout<<"Bx/F32"<<" = "<<vecParticle[i]->Bx/(FF[2][3][i])<<std::endl;
    //}
    //exit(0);


    if(globals->axial_density_mode < 1) return;

    #pragma omp parallel for 
    for(int i = 0; i < vecParticle.size(); i++){

        computeSpectatorField(0,x0);

        vecParticle[i]->n5 = - g1*g1/16./pi/pi*globals->initial_time*(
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

        //for(int ii = 0; ii < 4; ii++) vecParticle[i]->V5[ii] = 0;// 3.*Nc/(2.*pi*pi)*mu_e[i]*(1.-mu_e[i]*vecParticle[i]->ne/(e[i]+p[i]))*(B[ii][i] + Bs[ii][i]) ;
    }
}

void ParticleSystem::getValues5(double *_stress_, double *_vorticity_){

    *_stress_ = 0.;
    *_vorticity_ = 0;

    double a = 0;

    int igrid = grid->getGridIndex(0, 0.);
    int jgrid = grid->getGridIndex(1, 0.);
    int kgrid = grid->getGridIndex(2, 0.);

    for(int l = igrid - 1; l <= igrid + 1; l++){
    for(int m = jgrid - 1; m <= jgrid + 1; m++){
    for(int n = kgrid - 1; n <= kgrid + 1; n++){ 

        int i_grid = l + m*grid->ngrid[0] + n*grid->ngrid[0]*grid->ngrid[1];

        if(grid->grid_start_at_particle[i_grid] == -1) continue;

        for(int jj = grid->grid_start_at_particle[i_grid]; 
                jj <= grid->grid_end_at_particle[i_grid]; 
                jj++){

            int j = grid->particle_position_at_grid[jj];
            double 	r1 = - x[1][j],
                    r2 = - x[2][j],
                    r3 = - x[3][j],
                    W_ij = kernel(r1, r2, r3, globals->hx);     

            double x0 = x[0][j];

            double www = vorticity_vector[0][j]*vorticity_vector[0][j] -
                         vorticity_vector[1][j]*vorticity_vector[0][j] -
                         vorticity_vector[2][j]*vorticity_vector[0][j] -
                         vorticity_vector[3][j]*vorticity_vector[0][j]*x0*x0;

            double wwwwww = 0.;
            
            for(int alpha = 0; alpha<4; alpha++){
            for(int beta = 0; beta<4; beta++){
            for(int gamma = 0; gamma<4; gamma++){
            for(int delta = 0; delta<4; delta++){
                wwwwww += g_[alpha][gamma]*g_[beta][delta]*vorticity[alpha][beta][j]*vorticity[gamma][delta][j];
            }
            }
            }
            }
            
            *_stress_+= nu[j]/d[j]*wwwwww*W_ij;
            *_vorticity_ += nu[j]/d[j]*www*W_ij;
            a += nu[j]/d[j]*W_ij;
        }
    }    
    }
    }

    *_stress_ /= a;
    *_vorticity_ /= a;

}

void ParticleSystem::getValues4(double *jx, double *jy, double *jz, double *j_j){

    *jx = 0.;
    *jy = 0.;
    *jz = 0.;
    *j_j = 0.;

    double a = 0;

    int igrid = grid->getGridIndex(0, 0.);
    int jgrid = grid->getGridIndex(1, 0.);
    int kgrid = grid->getGridIndex(2, 0.);

    for(int l = igrid - 1; l <= igrid + 1; l++){
    for(int m = jgrid - 1; m <= jgrid + 1; m++){
    for(int n = kgrid - 1; n <= kgrid + 1; n++){ 

        int i_grid = l + m*grid->ngrid[0] + n*grid->ngrid[0]*grid->ngrid[1];

        if(grid->grid_start_at_particle[i_grid] == -1) continue;

        for(int jj = grid->grid_start_at_particle[i_grid]; 
                jj <= grid->grid_end_at_particle[i_grid]; 
                jj++){

            int j = grid->particle_position_at_grid[jj];
            double 	r1 = - x[1][j],
                    r2 = - x[2][j],
                    r3 = - x[3][j],
                    W_ij = kernel(r1, r2, r3, globals->hx);  

            double x0 = x[0][j];

            double j1 = u[1][j],
                   j2 = u[2][j],
                   j3 = u[3][j],
                   j0 = u[0][j];

                    a +=nu[j]/d[j]*W_ij;

            *jx += nu[j]/d[j]*j1*W_ij;
            *jy += nu[j]/d[j]*j2*W_ij;
            *jz += nu[j]/d[j]*j3*W_ij;
            *j_j += nu[j]/d[j]*(
                j0*j0 - j1*j1 - j2*j2 - j3*j3*x0*x0
            )*W_ij;
                
        }
    }    
    }
    }

    *jx /= a;
    *jy /= a;
    *jz /= a;
    *j_j /= a;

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

    double a = 0;

    int igrid = grid->getGridIndex(0, 0.);
    int jgrid = grid->getGridIndex(1, 0.);
    int kgrid = grid->getGridIndex(2, 0.);


    double Ex_smooth_recalc = 0;
    double Ey_smooth_recalc = 0;
    double Eeta_smooth_recalc = 0;

    double Bx_smooth_recalc = 0;
    double  By_smooth_recalc = 0;

    double xx = 0, yy = 0, etaeta = 0;

    for(int l = igrid - 1; l <= igrid + 1; l++){
    for(int m = jgrid - 1; m <= jgrid + 1; m++){
    for(int n = kgrid - 1; n <= kgrid + 1; n++){ 

        int i_grid = l + m*grid->ngrid[0] + n*grid->ngrid[0]*grid->ngrid[1];

        if(grid->grid_start_at_particle[i_grid] == -1) continue;

        for(int jj = grid->grid_start_at_particle[i_grid]; 
                jj <= grid->grid_end_at_particle[i_grid]; 
                jj++){

            int j = grid->particle_position_at_grid[jj];
            double 	r1 = 0. - x[1][j],
                    r2 = 0. - x[2][j],
                    r3 = 0. - x[3][j],
                    W_ij = kernel(r1, r2, r3, globals->hx);  


                    double Ex_recalc = 0.0;
                    double Ey_recalc = 0.0;
                    double Eeta_recalc = 0.0;
                    double Bx_recalc = 0.0;
                    double By_recalc = 0.0;

                    for (int s = 0; s < vecSpectator.size(); s++) {
                        double X   = x[1][j] - vecSpectator[s]->x;
                        double Y   = x[2][j] - vecSpectator[s]->y;
                        double ETA = x[3][j] - vecSpectator[s]->y_b;
                        double Z   = x0 * sinh(ETA);
                        double r   = sqrt(X*X + Y*Y + Z*Z);

                        Ex_recalc   += alpha * cosh(ETA) * X / (r*r*r);
                        Ey_recalc   += alpha * cosh(ETA) * Y / (r*r*r);
                        Eeta_recalc += alpha * Z / x0 / (r*r*r);

                        Bx_recalc   +=  alpha * sinh(ETA) * Y / (r*r*r) / x0;
                        By_recalc   += -alpha * sinh(ETA) * X / (r*r*r) / x0;
                    }

                    double w = nu[j] / d[j] * W_ij;

                    Ex_smooth_recalc += w * Ex_recalc;
                    Ey_smooth_recalc += w * Ey_recalc;
                    Eeta_smooth_recalc += w * Eeta_recalc;

                    Bx_smooth_recalc += w * Bx_recalc;
                    By_smooth_recalc += w * By_recalc;
                    xx += x[1][j]*w;
                    yy += x[2][j]*w;
                    etaeta += x[3][j]*w;

            a += nu[j]/d[j]*W_ij;

            *f10t += nu[j]/d[j]*(FF[1][0][j])*W_ij;
            *f20t += nu[j]/d[j]*(FF[2][0][j])*W_ij;
            *f30t += nu[j]/d[j]*(FF[3][0][j])*W_ij;
            *f21t += nu[j]/d[j]*(FF[2][1][j])*W_ij;
            *f31t += nu[j]/d[j]*(FF[3][1][j])*W_ij;
            *f32t += nu[j]/d[j]*(FF[3][2][j])*W_ij;

            *f10s += nu[j]/d[j]*FFs[1][0][j]*W_ij;
            *f20s += nu[j]/d[j]*FFs[2][0][j]*W_ij;
            *f30s += nu[j]/d[j]*FFs[3][0][j]*W_ij;
            *f21s += nu[j]/d[j]*FFs[2][1][j]*W_ij;
            *f31s += nu[j]/d[j]*FFs[3][1][j]*W_ij;
            *f32s += nu[j]/d[j]*FFs[3][2][j]*W_ij;

        }
    }
    }
    }   

    std::cout<<"Center = "<<xx/a<<" "<<yy/a<<" "<<etaeta/a<<std::endl;

    *f10t /= a;
    *f20t /= a;
    *f30t /= a;
    *f21t /= a;
    *f31t /= a;
    *f32t /= a;
    *f10s = Ex_smooth_recalc/a;
    *f20s = Ey_smooth_recalc/a;
    *f30s = Eeta_smooth_recalc/a;
    *f21s = Eeta_smooth_recalc/a;
    *f31s = -By_smooth_recalc/a;
    *f32s = Bx_smooth_recalc/a ;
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
    int igrid = grid->getGridIndex(0, 0.);
    int jgrid = grid->getGridIndex(1, 0.);
    int kgrid = grid->getGridIndex(2, 0.);
    double a = 0;

    for(int l = igrid - 1; l <= igrid + 1; l++){
    for(int m = jgrid - 1; m <= jgrid + 1; m++){
    for(int n = kgrid - 1; n <= kgrid + 1; n++){ 

        int i_grid = l + m*grid->ngrid[0] + n*grid->ngrid[0]*grid->ngrid[1];

        if(grid->grid_start_at_particle[i_grid] == -1) continue;

        for(int jj = grid->grid_start_at_particle[i_grid]; 
                jj <= grid->grid_end_at_particle[i_grid]; 
                jj++){

            int j = grid->particle_position_at_grid[jj];
            double 	r1 = - x[1][j],
                    r2 = - x[2][j],
                    r3 = - x[3][j],
                    W_ij = kernel(r1, r2, r3, globals->hx);  

        double E0 = E[0][j], 
               E1 = E[1][j], 
               E2 = E[2][j], 
               E3 = E[3][j],
               Es0 = Es[0][j], 
               Es1 = Es[1][j], 
               Es2 = Es[2][j], 
               Es3 = Es[3][j];

        double B0 = B[0][j], 
               B1 = B[1][j], 
               B2 = B[2][j], 
               B3 = B[3][j],
               Bs0 = Bs[0][j], 
               Bs1 = Bs[1][j], 
               Bs2 = Bs[2][j], 
               Bs3 = Bs[3][j];

        double x0 = x[0][j];

        double EE1 = E0 * E0 - E1 * E1 - E2 * E2 - x0*x0*E3 * E3,
               EE2 = Es0*Es0 - Es1*Es1 - Es2*Es2 - x0*x0*Es3*Es3,
               EE3 = (Es0+E0)*(Es0+E0) - (Es1+E1)*(Es1+E1) - (Es2+E2)*(Es2+E2) - x0*x0*(Es3+E3)*(Es3+E3),
               BB1 = B0 * B0 - B1 * B1 - B2 * B2 - x0*x0*B3 * B3,
               BB2 = Bs0*Bs0 - Bs1*Bs1 - Bs2*Bs2 - x0*x0*Bs3*Bs3,
               BB3 = (Bs0+B0)*(Bs0+B0) - (Bs1+B1)*(Bs1+B1) - (Bs2+B2)*(Bs2+B2) - x0*x0*(Bs3+B3)*(Bs3+B3);

            a += nu[j]/d[j]*W_ij;
            *ee1 += nu[j]/d[j]*(EE1)*W_ij;
            *ee2 += nu[j]/d[j]*(EE2)*W_ij;
            *ee3 += nu[j]/d[j]*(EE3)*W_ij;
            *bb1 += nu[j]/d[j]*(BB1)*W_ij;
            *bb2 += nu[j]/d[j]*(BB2)*W_ij;
            *bb3 += nu[j]/d[j]*(BB3)*W_ij;
        }	
    }
    }
    }

    *ee1 /= a;
    *ee2 /= a;
    *ee3 /= a;
    *bb1 /= a;
    *bb2 /= a;
    *bb3 /= a;
}

void ParticleSystem::getValues(double x1, double x2, double x3, double* e, double* u_1, double* u_2, double* u_3){

    *e = 0;
    *u_1 = 0;
    *u_2 = 0;
    *u_3 = 0;

    double ratio = 0;

    int igrid = grid->getGridIndex(0, 0.);
    int jgrid = grid->getGridIndex(1, 0.);
    int kgrid = grid->getGridIndex(2, 0.);

    double a = 0;

    for(int l = igrid - 1; l <= igrid + 1; l++){
    for(int m = jgrid - 1; m <= jgrid + 1; m++){
    for(int n = kgrid - 1; n <= kgrid + 1; n++){ 

        int i_grid = l + m*grid->ngrid[0] + n*grid->ngrid[0]*grid->ngrid[1];

        if(grid->grid_start_at_particle[i_grid] == -1) continue;

        for(int jj = grid->grid_start_at_particle[i_grid]; 
                jj <= grid->grid_end_at_particle[i_grid]; 
                jj++){

            int j = grid->particle_position_at_grid[jj];
            double 	r1 = x1 - x[1][j],
                    r2 = x2 - x[2][j],
                    r3 = x3 - x[3][j],
                    W_ij = kernel(r1, r2, r3, globals->hx);     

            a += nu[j]/d[j]*W_ij;
            *u_1 += nu[j]/d[j]*u[1][j]*W_ij;
            *u_2 += nu[j]/d[j]*u[2][j]*W_ij;
            *u_3 += nu[j]/d[j]*u[3][j]*W_ij;
            *e += nu[j]/d[j]*e[j]*W_ij;
            *u_1 += nu[j]/d[j]*bulk[j]*W_ij;
        }	
    }
    }
    }

    *e /= a;
    *u_1 /= a;
    *u_2 /= a;
    *u_3 /= a;   
    
};


void ParticleSystem::getThermo(double *epsilon, double *baryondens){


    *epsilon = 0.;
    *baryondens = 0;

    int igrid = grid->getGridIndex(0, 0.);
    int jgrid = grid->getGridIndex(1, 0.);
    int kgrid = grid->getGridIndex(2, 0.);

    double a = 0;

    for(int l = igrid - 1; l <= igrid + 1; l++){
    for(int m = jgrid - 1; m <= jgrid + 1; m++){
    for(int n = kgrid - 1; n <= kgrid + 1; n++){ 

        int i_grid = l + m*grid->ngrid[0] + n*grid->ngrid[0]*grid->ngrid[1];

        if(grid->grid_start_at_particle[i_grid] == -1) continue;

        for(int jj = grid->grid_start_at_particle[i_grid]; 
                jj <= grid->grid_end_at_particle[i_grid]; 
                jj++){

            int j = grid->particle_position_at_grid[jj];
            double 	r1 = - x[1][j],
                    r2 = - x[2][j],
                    r3 = - x[3][j],
                    W_ij = kernel(r1, r2, r3, globals->hx);     

            //double x0 = x[0][j];
            a += nu[j]/d[j]*W_ij;
            *epsilon += nu[j]/d[j]*e[j]*W_ij;
            *baryondens += nu[j]/d[j]*nb[j]*W_ij;
        }
    }    
    }
    }

    *epsilon /= a;
    *baryondens /= a;




}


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

double ParticleSystem::delta_ij(int i, int j){
    return (i == j) ? 1. : 0.;
};

