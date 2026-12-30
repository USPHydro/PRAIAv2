#include "particlesystem.h"
#include "systemdynamics_2.h"
#include "systemdynamics_3.h"
#include "kernel.h"
#include "proton_field.h"
#include "axial_glasma.h"
#include "axial_tubes.h"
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
    vecSpectatorNucleon = ic->vecSpectatorNucleon;
    vecParticipant = ic->vecParticipant;
    eos = eos_;
    protons = ic->protons;
    sph_particle_number = vecParticle.size();

    double gmin[3] = {globals->x_min, globals->y_min, globals->eta_min};
    double gmax[3] = {globals->x_max, globals->y_max, globals->eta_max};
    double gsize[3] = {2*globals->hx, 2.*globals->hx, 2.*globals->hx};

    grid = new Grid(3, gmin, gmax, gsize, sph_particle_number);
    setGrids();

    allocateMemory();
    setNu();

    if(globals->electromagnetic_field_mode >= 1 && globals->field_gradient_mode == 1)
        field_sph.reset(new FieldSPH(globals, sph_particle_number));

    if(globals->hydrodynamic_mode >= 1) initializeCharges();

    update(globals->initial_time, 0);
};

ParticleSystem::ParticleSystem( 
    Globals* globals_, EOS *eos_, IC* ic, Switching *sw_
    ){

    globals = globals_;
    sw = sw_;
    vecParticle = ic->vecParticle;
    startParticle = ic->vecParticle[0];
    vecSpectatorNucleon = ic->vecSpectatorNucleon;
    vecParticipant = ic->vecParticipant; 
    eos = eos_;
    protons = ic->protons;
    sph_particle_number = vecParticle.size();

    //std::cout<<"SPH Particles = "<<sph_particle_number<<std::endl;
    
    double gmin[3] = {globals->x_min, globals->y_min, globals->eta_min};
    double gmax[3] = {globals->x_max, globals->y_max, globals->eta_max};
    double gsize[3] = {2.*globals->hx, 2.*globals->hx, 2.*globals->hx};

    grid = new Grid(3, gmin, gmax, gsize, sph_particle_number);
    setGrids();

    for(int i = 0; i < sph_particle_number; i++) {
        
        if(vecParticle[i]->e <= 0.) {
            std::cout<<"[WARNING]"<<std::endl;
            std::cout<<"i = "<<i<<", e = "<<vecParticle[i]->e<<std::endl;

            exit(0);
        }
    }

    


    allocateMemory(); // Creates Arrays 
    setNu(); // Compute SPH mass

    if(globals->electromagnetic_field_mode >= 1 && globals->field_gradient_mode == 1)
        field_sph.reset(new FieldSPH(globals, sph_particle_number));

    if(globals->hydrodynamic_mode >= 1)
        initializeCharges(); // Electromagnetic field, n_Q and n_5
    
    update(globals->initial_time, 0); // Atualize the System and compute the first k from runge-kutta
};

void ParticleSystem::setGrids(){
    grid->clearGrid();

    #pragma omp parallel for
    for(int i = 0; i < sph_particle_number; i++) {
        double position[3] = {vecParticle[i]->x[1], vecParticle[i]->x[2], vecParticle[i]->x[3]};
        grid->setGridatParticles(i, position);
    }
    
    grid->setParticlesatGrid();
}

void ParticleSystem::allocateMemory(){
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
        du[mu] = new double[sph_particle_number];
        ddu[mu] = new double[sph_particle_number];
        u[mu] = new double[sph_particle_number];
        u_[mu] = new double[sph_particle_number];

        dx[mu] = new double[sph_particle_number];
        x[mu] = new double[sph_particle_number];

        v[mu] = new double[sph_particle_number];

        delpdx[mu] = new double[sph_particle_number];
        deltdx[mu] = new double[sph_particle_number];
        deledx[mu] = new double[sph_particle_number];
        for(int a = 0; a < 4; a++){
            delchemical_potential_t_dx[a][mu] = new double[sph_particle_number];
        }
    }

    dd = new double[sph_particle_number];
    d = new double[sph_particle_number];
    nu = new double[sph_particle_number]; 

    de = new double[sph_particle_number];
    e = new double[sph_particle_number];

    bulk = new double[sph_particle_number];        
    theta = new double[sph_particle_number];
    dbulk = new double[sph_particle_number];
    zeta_bulk = new double[sph_particle_number];
    tau_bulk = new double[sph_particle_number];


    for(int mu = 0; mu < 4; mu++){
        vorticity_vector[mu] = new double[sph_particle_number];
        for(int nu = 0; nu < 4; nu++){
            shear[mu][nu] = new double[sph_particle_number];
            dshear[mu][nu] = new double[sph_particle_number];
            stress[mu][nu] = new double[sph_particle_number];
            vorticity[mu][nu] = new double[sph_particle_number];
        }
    }

    eta_shear = new double[sph_particle_number];
    tau_shear = new double[sph_particle_number];

    for(int a = 0; a < 4; a++){
        charge_density[a] = new double[sph_particle_number];
        dcharge_density[a] = new double[sph_particle_number];
    }

    for(int mu = 0; mu <= 3; mu++){
        E[mu] = new double[sph_particle_number];
        dE[mu] = new double[sph_particle_number];
        Es[mu] = new double[sph_particle_number];

        B[mu] = new double[sph_particle_number];
        dB[mu] = new double[sph_particle_number];
        Bs[mu] = new double[sph_particle_number];

        for(int a = 0; a < 4; a++){
            dcharge_diffusion[a][mu] = new double[sph_particle_number];
            charge_diffusion[a][mu] = new double[sph_particle_number];
            charge_diffusion_cov[a][mu] = new double[sph_particle_number];
            charge_current[a][mu] = new double[sph_particle_number];
        }
        vorticity_vector[mu] = new double[sph_particle_number];
    }

    for(int a = 0; a < 4; a++){
        tau_charge_diffusion[a] = new double[sph_particle_number];
        delta_charge_diffusion[a] = new double[sph_particle_number];
        electric_conductivity[a] = new double[sph_particle_number];
        magnetic_conductivity[a] = new double[sph_particle_number];
        vortical_conductivity[a] = new double[sph_particle_number];

    for(int b = 0; b < 4; b++){
        kappa[a][b] = new double[sph_particle_number];
    }
    }

    diffusion_singular = new bool[sph_particle_number];
    diffusion_kappa_removed = new bool[sph_particle_number];
    diffusion_vd2 = new double[sph_particle_number];
    diffusion_vd2_bare = new double[sph_particle_number];
    diffusion_tau_factor = new double[sph_particle_number];

    p   = new double[sph_particle_number];
    cs2 = new double[sph_particle_number];
    xi  = new double[sph_particle_number];
    t   = new double[sph_particle_number];
    s   = new double[sph_particle_number];
    eos_fit_BQ = new double[sph_particle_number];
    eos_fit_5 = new double[sph_particle_number];
    delp_de = new double[sph_particle_number]; 
    delt_de = new double[sph_particle_number]; 
    for(int a = 0; a < 4; a++){
        chemical_potential[a] = new double[sph_particle_number];
        delchemical_potential_de[a] = new double[sph_particle_number];
        chemical_potential_t[a] = new double[sph_particle_number];
        delchemical_potential_t_de[a] = new double[sph_particle_number];
        delp_dcharge_density[a] = new double[sph_particle_number];
        delt_dcharge_density[a] = new double[sph_particle_number];
        for(int b = 0; b < 4; b++){
            delchemical_potential_dcharge_density[a][b] = new double[sph_particle_number];
            delchemical_potential_t_dcharge_density[a][b] = new double[sph_particle_number];
        }
    }


    for(int mu = 0; mu <= 3; mu++){
        for(int nu = 0; nu <= 3; nu++){
            TT[mu][nu] = new double[sph_particle_number];
            TTem[mu][nu] = new double[sph_particle_number];
            FF[mu][nu] = new double[sph_particle_number];
            GG[mu][nu] = new double[sph_particle_number];
            FFs[mu][nu] = new double[sph_particle_number];
            GGs[mu][nu] = new double[sph_particle_number];
            d_iuj[mu][nu] = new double[sph_particle_number];
        }

        _T_[mu] = new double[sph_particle_number];
        _F_[mu] = new double[sph_particle_number];
        _G_[mu] = new double[sph_particle_number];
    }

    for(int a = 0; a < 4; a++){
        _N_charge[a] = new double[sph_particle_number];
    }

    // M AND F for the original matrix-coefficients method.
    if (globals->system_dynamics_mode != 2) {
        F_theta = new double[sph_particle_number];
        F_bulk = new double[sph_particle_number];
        F_e = new double[sph_particle_number];
        F_p = new double[sph_particle_number];
        for(int a = 0; a < 4; a++){
            F_charge_density[a] = new double[sph_particle_number];
        }

        for(int mu = 0; mu <= 3; mu++){
            F[mu] = new double[sph_particle_number];

            M_theta[mu] = new double[sph_particle_number];
            M_bulk[mu] = new double[sph_particle_number];
            M_e[mu] = new double[sph_particle_number];
            M_p[mu] = new double[sph_particle_number];

            for(int a = 0; a < 4; a++){
                M_charge_density[a][mu] = new double[sph_particle_number];
                F_charge_diffusion[a][mu] = new double[sph_particle_number];
            }
            
            for(int nu = 0; nu <= 3; nu++){
                M[mu][nu] = new double[sph_particle_number];

                F_shear[mu][nu] = new double[sph_particle_number];
                F_stress[mu][nu] = new double[sph_particle_number];
                F_vorticity[mu][nu] = new double[sph_particle_number];
                for(int alpha = 0; alpha <= 3; alpha++) {
                    M_shear[mu][nu][alpha] = new double[sph_particle_number];
                    M_stress[mu][nu][alpha] = new double[sph_particle_number];
                    M_vorticity[mu][nu][alpha] = new double[sph_particle_number];
                }

                for(int a = 0; a < 4; a++){
                    M_charge_diffusion[a][mu][nu] = new double[sph_particle_number];
                }
            }
        }
    }

    for(int mu = 0; mu <= 3; mu++){
    for(int nu = 0; nu <= 3; nu++){
        M_E_F[mu][nu] = new double[sph_particle_number];
        M_B_F[mu][nu] = new double[sph_particle_number];
        M_U_F[mu][nu] = new double[sph_particle_number];
        M_E_G[mu][nu] = new double[sph_particle_number];
        M_B_G[mu][nu] = new double[sph_particle_number];
        M_U_G[mu][nu] = new double[sph_particle_number];
    }
    }


    // KNUDSEN AND REYNOLDS NUMBERS
    Kn_shear = new double[sph_particle_number];
    Re_1_shear = new double[sph_particle_number];
    Kn_bulk = new double[sph_particle_number];
    Re_1_bulk = new double[sph_particle_number];
    Kn_Vb = new double[sph_particle_number];
    Re_1_Vb = new double[sph_particle_number];
    Kn_Ve = new double[sph_particle_number];
    Re_1_Ve = new double[sph_particle_number];
    Kn_V5 = new double[sph_particle_number];
    Re_1_V5 = new double[sph_particle_number];

    for(int a = 0; a < 4; a++){
        V_parallel_E[a] = new double[sph_particle_number];
        V_parallel_B[a] = new double[sph_particle_number];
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
        deledx[mu][i] = 0.0;
        for(int a = 0; a < 4; a++){
            delchemical_potential_t_dx[a][mu][i] = 0.0;
        }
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

    for(int a = 0; a < 4; a++){
        charge_density[a][i] = 0.0;
        dcharge_density[a][i] = 0.0;
    }

    de[i] = 0.0;
    for(int mu = 0; mu < 4; mu++){
        E[mu][i] = 0.0;
        dE[mu][i] = 0.0;
        Es[mu][i] = 0.0;
        
        B[mu][i] = 0.0;
        dB[mu][i] = 0.0;
        Bs[mu][i] = 0.0;

        for(int a = 0; a < 4; a++){
            dcharge_diffusion[a][mu][i] = 0.0;
            charge_diffusion[a][mu][i] = 0.0;
            charge_diffusion_cov[a][mu][i] = 0.0;
            charge_current[a][mu][i] = 0.0;
        }
        vorticity_vector[mu][i] = 0;
    }

    for(int a = 0; a < 4; a++){
        tau_charge_diffusion[a][i] = 0.0;
        delta_charge_diffusion[a][i] = 0.0;
        electric_conductivity[a][i] = 0.0;
        magnetic_conductivity[a][i] = 0.0;
        vortical_conductivity[a][i] = 0.0;

    for(int b = 0; b < 4; b++){
        kappa[a][b][i] = 0.0;
    }
    }

    diffusion_singular[i] = false;
    diffusion_kappa_removed[i] = false;
    diffusion_vd2[i] = 0.0;
    diffusion_vd2_bare[i] = 0.0;
    diffusion_tau_factor[i] = 1.0;

    p[i] = 0.0;
    cs2[i] = 0.0;
    xi[i] = 0.0;
    t[i] = 0.0;
    s[i] = 0.0;
    eos_fit_BQ[i] = 1.0;
    eos_fit_5[i] = 1.0;
    delp_de[i] = 0.0;
    delt_de[i] = 0.0;
    for(int a = 0; a < 4; a++){
        chemical_potential[a][i] = 0.0;
        delchemical_potential_de[a][i] = 0.0;
        chemical_potential_t[a][i] = 0.0;
        delchemical_potential_t_de[a][i] = 0.0;
        delp_dcharge_density[a][i] = 0.0;
        delt_dcharge_density[a][i] = 0.0;
        for(int b = 0; b < 4; b++){
            delchemical_potential_dcharge_density[a][b][i] = 0.0;
            delchemical_potential_t_dcharge_density[a][b][i] = 0.0;
        }
    }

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
    for(int a = 0; a < 4; a++){
        _N_charge[a][i] = 0.0;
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
    Kn_Vb[i] = 0.0;
    Re_1_Vb[i] = 0.0;
    Kn_Ve[i] = 0.0;
    Re_1_Ve[i] = 0.0;
    Kn_V5[i] = 0.0;
    Re_1_V5[i] = 0.0;
    for(int a = 0; a < 4; a++){
        V_parallel_E[a][i] = 0.0;
        V_parallel_B[a][i] = 0.0;
    }

};

void ParticleSystem::cleanCacheMatrixMethod1(int i){
    F_theta[i] = 0.0;
    F_bulk[i] = 0.0;
    F_e[i] = 0.0;
    F_p[i] = 0.0;
    for(int a = 0; a < 4; a++){
        F_charge_density[a][i] = 0.0;
    }

    for(int mu = 0; mu <= 3; mu++){
        F[mu][i] = 0.0;

        M_theta[mu][i] = 0.0;
        M_bulk[mu][i] = 0.0;
        M_e[mu][i] = 0.0;
        M_p[mu][i] = 0.0;

        for(int a = 0; a < 4; a++){
            M_charge_density[a][mu][i] = 0.0;
            F_charge_diffusion[a][mu][i] = 0.0;
        }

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
            for(int a = 0; a < 4; a++){
                M_charge_diffusion[a][mu][nu][i] = 0.0;
            }
        }
    }
};

void ParticleSystem::cleanCacheMatrixMethod2(int i){
    (void)i;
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
                    _N_charge[0][i] += nu[j]*x0*(
                        (charge_current[0][0][i]*v[ii][i] - charge_current[0][ii][i])/d[i]/d[i] + 
                        (charge_current[0][0][j]*v[ii][j] - charge_current[0][ii][j])/d[j]/d[j] 
                    )*gk[ii];
                }
            }

            if(globals->electric_density_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    _N_charge[1][i] += nu[j]*x0*(
                        (charge_current[1][0][i]*v[ii][i] - charge_current[1][ii][i])/d[i]/d[i] + 
                        (charge_current[1][0][j]*v[ii][j] - charge_current[1][ii][j])/d[j]/d[j] 
                    )*gk[ii];
                }
            }


            if(globals->axial_density_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    _N_charge[3][i] += nu[j]*x0*(
                        (charge_current[3][0][i]*v[ii][i] - charge_current[3][ii][i])/d[i]/d[i] + 
                        (charge_current[3][0][j]*v[ii][j] - charge_current[3][ii][j])/d[j]/d[j] 
                    )*gk[ii];
                }
            }

            // Antisymetric 
            /*if(globals->electromagnetic_field_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    for(int ij = 1; ij <= 3; ij++){
                        _F_[ii][i] -= nu[j]*x0*(
                            (FF[0][ii][i]*v[ij][i] - FF[ij][ii][i]) -
                            (FF[0][ii][j]*v[ij][j] - FF[ij][ii][j]) 
                        )*gk[ij];

                        _G_[ii][i] -= nu[j]*x0*(
                            (GG[0][ii][i]*v[ij][i] - GG[ij][ii][i]) -
                            (GG[0][ii][j]*v[ij][j] - GG[ij][ii][j]) 
                        )*gk[ij];
                    }
                }
            }
*/
            if(globals->electromagnetic_field_mode >= 1 && !field_sph){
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


            // d_i alpha_X (covariante), na forma de diferença: alpha uniforme dá gradiente nulo.
            for(int a = 0; a < 2; a++){
                if(!chargeDiffusionIsOn(a)) continue;
                for(int ii = 1; ii <= 3; ii++){
                    delchemical_potential_t_dx[a][ii][i] += nu[j]*(chemical_potential_t[a][j] - chemical_potential_t[a][i])*gk[ii];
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
        //_F_[ij][i] /= (d[i]*d[i]);
        //_G_[ij][i] /= (d[i]*d[i]);
        deltdx[ij][i] *= d[i];
        deledx[ij][i] *= d[i];
        for(int a = 0; a < 2; a++) delchemical_potential_t_dx[a][ij][i] /= d[i];
    }
    
    d_iuj[3][3][i] += (1./x0)*u[0][i];
    d_iuj[3][0][i] += x0*u[3][i];

    
    if(globals->nucleon_field_mode >= 1 || globals->electromagnetic_field_mode >= 1 ){
        for(int ii = 1; ii <= 3; ii++){
            _T_[ii][i] += (E[ii][i] + Es[ii][i])*charge_density[1][i]*(x0/d[i])*double(globals->backreaction);
            _F_[ii][i] += charge_current[1][ii][i]*(x0/d[i])*mu0;
            for(int nu = 0; nu <= 3; nu++){
                _T_[ii][i] += (FF[ii][nu][i] + FFs[ii][nu][i])*(charge_diffusion_cov[1][nu][i])*(x0/d[i])*double(globals->backreaction)    ;
            }
        }
    }

    if(globals->axial_density_mode >= 1 && globals->anomalous_current_mode >= 1){
        // Anomalia axial: d_mu J_5^mu = C E.B, com o B físico = - B[mu], logo E.B = E^mu B_mu do código
        double EB = 0.;
        for(int mu = 0; mu <= 3; mu++) EB += g_[mu][mu]*(E[mu][i] + Es[mu][i])*(B[mu][i] + Bs[mu][i]);
        _N_charge[3][i] += C_anomaly*EB*x0/d[i];
    }
};

// Field derivatives of field_gradient_mode = 1. The factor 1/d is there because loadElectromagneticDynamics
// multiplies _F_ and _G_ by d, the SPH density without the vacuum particles.
void ParticleSystem::addFieldRates(){
    #pragma omp parallel for
    for(int i = 0; i < sph_particle_number; i++){
        for(int ii = 1; ii <= 3; ii++){
            _F_[ii][i] += field_sph->rate_F[ii - 1][i]/d[i];
            _G_[ii][i] += field_sph->rate_G[ii - 1][i]/d[i];
        }
    }
}

// Compute Gradients and Derivatives
void ParticleSystem::update(double x0, int rk){
    g[3][3] = -1./x0/x0;
    g_[3][3] = -x0*x0;

    void (ParticleSystem::*cleanMatrixCache)(int) =
        (globals->system_dynamics_mode == 2)
        ? &ParticleSystem::cleanCacheMatrixMethod2
        : &ParticleSystem::cleanCacheMatrixMethod1;

    #pragma omp parallel for 
    for(int i = 0; i < sph_particle_number; i++){
        cleanCache(i,rk);
        (this->*cleanMatrixCache)(i);
    }

    #pragma omp parallel for 
    for(int i = 0; i < sph_particle_number; i++){
        loadRungeKuttaState(i, rk, x0);
    }

    //#pragma omp parallel for 
    //for(int i = 0; i < sph_particle_number; i++){
    //    d[i] = getD(x[1][i], x[2][i], x[3][i]);
    //}
    
    if(globals->nucleon_field_mode == 1){
        #pragma omp parallel for 
        for(int i = 0; i < sph_particle_number; i++){
            computeSpectatorField(i);
        }
    }
    
    #pragma omp parallel for 
    for(int i = 0; i < sph_particle_number; i++){
        computeGradients(i, x0);
        
    }

    if(field_sph){
        field_sph->computeRates(this, x0, rk);
        addFieldRates();
    }

    #pragma omp parallel for 
    for(int i = 0; i < sph_particle_number; i++){
        if(globals->system_dynamics_mode == 2)
            loadDynamics2(this, i);
        else if(globals->system_dynamics_mode == 3)
            loadDynamics3(this, i);
        else
            computeDynamicsDerivatives(i); 

        
        if(globals->electromagnetic_field_mode >= 1) 
            loadElectromagneticDynamics(i);
    }

    checkChargeDiffusion(x0, rk);

    if(rk == 0){
        checkEosDomain(x0);

        // KNUDSEN AND REYNOLDS NUMBERS

        #pragma omp parallel for 
        for(int i = 0; i < sph_particle_number; i++){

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

            if(globals->transport_diagnostics_mode >= 1) {
                const double density_floor = 1e-16;
                const double field_floor = 1e-30;
                const int charges[3] = {0, 1, 3};

                for(int charge : charges){
                    const bool diffusion_is_on =
                        (charge == 0 && globals->baryon_diffusion_mode >= 1) ||
                        (charge == 1 && globals->electric_diffusion_mode >= 1) ||
                        (charge == 3 && globals->axial_diffusion_mode >= 1);
                    if(!diffusion_is_on) continue;

                    double V2 = 0.0, E2 = 0.0, B2 = 0.0;
                    double VdotE = 0.0, VdotB = 0.0;
                    for(int mu = 0; mu <= 3; mu++){
                        const double Etot = E[mu][i] + Es[mu][i];
                        const double Btot = B[mu][i] + Bs[mu][i];
                        V2 += g_[mu][mu]*charge_diffusion[charge][mu][i]*charge_diffusion[charge][mu][i];
                        E2 += g_[mu][mu]*Etot*Etot;
                        B2 += g_[mu][mu]*Btot*Btot;
                        VdotE += g_[mu][mu]*charge_diffusion[charge][mu][i]*Etot;
                        VdotB += g_[mu][mu]*charge_diffusion[charge][mu][i]*Btot;
                    }

                    const double current_norm = sqrt(std::max(0.0, -V2));
                    const double inverse_reynolds = current_norm /
                        std::max(fabs(charge_density[charge][i]), density_floor);
                    const double knudsen = fabs(tau_charge_diffusion[charge][i]*theta[i]);
                    V_parallel_E[charge][i] = (-E2 > field_floor) ? -VdotE/sqrt(-E2) : 0.0;
                    V_parallel_B[charge][i] = (-B2 > field_floor) ? -VdotB/sqrt(-B2) : 0.0;

                    if(charge == 0){ Kn_Vb[i] = knudsen; Re_1_Vb[i] = inverse_reynolds; }
                    if(charge == 1){ Kn_Ve[i] = knudsen; Re_1_Ve[i] = inverse_reynolds; }
                    if(charge == 3){ Kn_V5[i] = knudsen; Re_1_V5[i] = inverse_reynolds; }
                }
            }
        }



        #pragma omp parallel for 
        for(int i = 0; i < sph_particle_number; i++){
            vecParticle[i]->d = d[i];
            for(int nu = 0; nu <= 3; nu++){
                vecParticle[i]->Es[nu] = Es[nu][i];
                vecParticle[i]->Bs[nu] = Bs[nu][i];
                vecParticle[i]->deltdx[nu] = deltdx[nu][i];
                vecParticle[i]->deledx[nu] = deledx[nu][i];
            }
            if(globals->switching >= 1 && globals->surface_format == 1) loadSurfaceFields(i);
        }

        if(globals->switching >= 1)
            sw->SwitchingCheck();
    }
};

void ParticleSystem::evolve(double x0){

    //COMPUTE QUANTITIES IN RUNGE KUTTA STEPS
    for(int rk = 0; rk < globals->rkn ; rk++){
        if(rk != 0) update(x0 + globals->rk1[rk]*globals->time_step, rk);
        if(field_sph) field_sph->storeIncrements(rk);

        #pragma omp parallel for 
        for(int i = 0; i < sph_particle_number; i++){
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
                vecParticle[i]->dcharge_density[0][rk + 1]  = dcharge_density[0][i]*globals->time_step;

            if(globals->electric_density_mode >= 1)
                vecParticle[i]->dcharge_density[1][rk + 1]  = dcharge_density[1][i]*globals->time_step;

            if(globals->axial_density_mode >= 1)
                vecParticle[i]->dcharge_density[3][rk + 1]  = dcharge_density[3][i]*globals->time_step;

            if(globals->baryon_diffusion_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->dcharge_diffusion[0][ii][rk + 1] = dcharge_diffusion[0][ii][i]*globals->time_step;
                }
            }

            if(globals->electric_diffusion_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->dcharge_diffusion[1][ii][rk + 1] = dcharge_diffusion[1][ii][i]*globals->time_step;
                }
            }

            if(globals->axial_diffusion_mode >= 1){
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->dcharge_diffusion[3][ii][rk + 1] = dcharge_diffusion[3][ii][i]*globals->time_step;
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
    for(int i = 0; i < sph_particle_number; i++){
        for(int nu = 0; nu <= 3; nu++){
            vecParticle[i]->_u[nu] = vecParticle[i]->u[nu];
            vecParticle[i]->_x[nu] = vecParticle[i]->x[nu];
            vecParticle[i]->_deltdx[nu] = vecParticle[i]->deltdx[nu];
            vecParticle[i]->_deledx[nu] = vecParticle[i]->deledx[nu];
            vecParticle[i]->_Es[nu] = vecParticle[i]->Es[nu];
            vecParticle[i]->_Bs[nu] = vecParticle[i]->Bs[nu];
        }

        vecParticle[i]->_d = vecParticle[i]->d;
        vecParticle[i]->_e = vecParticle[i]->e;
        vecParticle[i]->_nu = vecParticle[i]->nu;

        for(int k = 0; k < 6; k++){
            vecParticle[i]->_thermal_vorticity[k] = vecParticle[i]->thermal_vorticity[k];
            vecParticle[i]->_kinematic_vorticity[k] = vecParticle[i]->kinematic_vorticity[k];
        }
        for(int mu = 0; mu <= 3; mu++) vecParticle[i]->_vorticity_vector[mu] = vecParticle[i]->vorticity_vector[mu];
        for(int k = 0; k < 3; k++) vecParticle[i]->_kappa[k] = vecParticle[i]->kappa[k];
        for(int a = 0; a < 2; a++) vecParticle[i]->_tau_charge_diffusion[a] = vecParticle[i]->tau_charge_diffusion[a];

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
            vecParticle[i]->_charge_density[0]  = vecParticle[i]->charge_density[0];

        if(globals->electric_density_mode >= 1)
            vecParticle[i]->_charge_density[1]  = vecParticle[i]->charge_density[1];

        if(globals->axial_density_mode >= 1)
            vecParticle[i]->_charge_density[3]  = vecParticle[i]->charge_density[3];


        if(globals->baryon_diffusion_mode >= 1){
            for(int nu = 0; nu <= 3; nu++) {
                vecParticle[i]->_charge_diffusion[0][nu] = vecParticle[i]->charge_diffusion[0][nu];
            }
        }

        if(globals->electric_diffusion_mode >= 1){
            for(int nu = 0; nu <= 3; nu++) {
                vecParticle[i]->_charge_diffusion[1][nu] = vecParticle[i]->charge_diffusion[1][nu];
            }
        }
        if(globals->axial_diffusion_mode >= 1){
            for(int nu = 0; nu <= 3; nu++) {
                vecParticle[i]->_charge_diffusion[3][nu] = vecParticle[i]->charge_diffusion[3][nu];
            }
        }

        if(globals->electromagnetic_field_mode >= 1){
            for(int nu = 0; nu <= 3; nu++) {
                vecParticle[i]->_E[nu] = vecParticle[i]->E[nu];
                vecParticle[i]->_B[nu] = vecParticle[i]->B[nu];
            }
        }
    }

    if(field_sph) field_sph->advance();

    // ATUALIZE THE NEXT STEP
    #pragma omp parallel for 
    for(int i = 0; i < sph_particle_number; i++){
        for(int rk = 1; rk < globals->rkn+1; rk++)
            vecParticle[i]->e += vecParticle[i]->de[rk]*globals->rk2[rk-1];

        for(int rk = 1; rk < globals->rkn+1; rk++){
            for(int j = 1; j <= 3; j++){ 
                vecParticle[i]->u[j] += vecParticle[i]->du[j][rk]*globals->rk2[rk-1];
                vecParticle[i]->x[j] += vecParticle[i]->dx[j][rk]*globals->rk2[rk-1];
            }
            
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
                vecParticle[i]->charge_density[0] += vecParticle[i]->dcharge_density[0][rk]*globals->rk2[rk-1];

        if(globals->electric_density_mode >= 1)
            for(int rk = 1; rk < globals->rkn+1; rk++)    
                vecParticle[i]->charge_density[1] += vecParticle[i]->dcharge_density[1][rk]*globals->rk2[rk-1];

        if(globals->axial_density_mode >= 1)
            for(int rk = 1; rk < globals->rkn+1; rk++)    
                vecParticle[i]->charge_density[3] += vecParticle[i]->dcharge_density[3][rk]*globals->rk2[rk-1];

        if(globals->baryon_diffusion_mode >= 1){
            for(int rk = 1; rk < globals->rkn+1; rk++){  
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->charge_diffusion[0][ii] += vecParticle[i]->dcharge_diffusion[0][ii][rk]*globals->rk2[rk-1];
                }
            }

            vecParticle[i]->charge_diffusion[0][0] = (vecParticle[i]->charge_diffusion[0][1]*vecParticle[i]->u[1] 
                                   + vecParticle[i]->charge_diffusion[0][2]*vecParticle[i]->u[2] 
                                   + vecParticle[i]->charge_diffusion[0][3]*vecParticle[i]->u[3]*vecParticle[i]->x[0]*vecParticle[i]->x[0])/vecParticle[i]->u[0];
        }   

        if(globals->electric_diffusion_mode >= 1){
            for(int rk = 1; rk < globals->rkn+1; rk++){  
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->charge_diffusion[1][ii] += vecParticle[i]->dcharge_diffusion[1][ii][rk]*globals->rk2[rk-1];
                }
            }

            vecParticle[i]->charge_diffusion[1][0] = (vecParticle[i]->charge_diffusion[1][1]*vecParticle[i]->u[1] 
                                   + vecParticle[i]->charge_diffusion[1][2]*vecParticle[i]->u[2] 
                                   + vecParticle[i]->charge_diffusion[1][3]*vecParticle[i]->u[3]*vecParticle[i]->x[0]*vecParticle[i]->x[0])/vecParticle[i]->u[0];
        }

        if(globals->axial_diffusion_mode >= 1){
            for(int rk = 1; rk < globals->rkn+1; rk++){  
                for(int ii = 1; ii <= 3; ii++){ 
                    vecParticle[i]->charge_diffusion[3][ii] += vecParticle[i]->dcharge_diffusion[3][ii][rk]*globals->rk2[rk-1];
                }
            }

            vecParticle[i]->charge_diffusion[3][0] = (vecParticle[i]->charge_diffusion[3][1]*vecParticle[i]->u[1] 
                                   + vecParticle[i]->charge_diffusion[3][2]*vecParticle[i]->u[2] 
                                   + vecParticle[i]->charge_diffusion[3][3]*vecParticle[i]->u[3]*vecParticle[i]->x[0]*vecParticle[i]->x[0])/vecParticle[i]->u[0];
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
    for(int i = 0; i < sph_particle_number; i++){
        if(vecParticle[i]->e <= 0.) {
            std::cout<<"[WARNING]"<<std::endl;
            std::cout<<"i = "<<i<<", e = "<<vecParticle[i]->e<<std::endl;
            std::cout<<"x1 = ("<<vecParticle[i]->_x[1]<<", "<<vecParticle[i]->_x[2]<<", "<<vecParticle[i]->_x[3]<<")"<<std::endl;
            std::cout<<"u1 = ("<<vecParticle[i]->_u[1]<<", "<<vecParticle[i]->_u[2]<<", "<<vecParticle[i]->_u[3]<<")"<<std::endl;
            std::cout<<"switching = "<<vecParticle[i]->sw<<std::endl;

            if(globals->hydrodynamic_mode == 1){
                vecParticle[i]->e = 1.5e-6 ;
                //vecParticle[i]->e = 1.5e-1;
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
    }
    
    setGrids();
    update(x0+globals->time_step, 0);
};

void ParticleSystem::computeConservedCharges(double x0){

    total_charge[1] = 0.;
    total_charge_diffusion[1] = 0.;
    total_charge[0] = 0.;
    total_charge_diffusion[0] = 0.;
    total_charge[2] = 0.;
    total_charge_diffusion[2] = 0.;
    S = 0.;
    total_charge[3] = 0.;
    total_charge_diffusion[3] = 0.;
    Nspecific = 0.;
    E_ = 0;

    /*#pragma omp parallel for
    for(int i = 0; i < sph_particle_number; i++){
    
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
    bool conditions = true;

    // Primeiro loop: médias, energia, anisotropias de momento,
    // vorticidade, alinhamento B-vorticidade, torque e potência.
    for(int i = 0; i < int(sph_particle_number); i++){

        
        if(globals->hydrodynamic_mode == 1) conditions = (e[i] >= globals->esw);
        if(globals->hydrodynamic_mode == 0) conditions = (sqrt(x[1][i]*x[1][i] + x[2][i]*x[2][i] ) < 5.);

        if(conditions){
            total_internal_energy += e[i]*x0*nu[i]/d[i];
            average_x[1] += x[1][i]*e[i]*x0*nu[i]/d[i];
            average_x[2] += x[2][i]*e[i]*x0*nu[i]/d[i];
            average_x[3] += x[3][i]*e[i]*x0*nu[i]/d[i];

            // ------------------------------------------------------------
            // Anisotropia de momento transversa: 
            // epsilon_p = int (Txx - Tyy) dV / int (Txx + Tyy) dV 
            // Se TT já é o tensor energia-momento local, NÃO multiplique por e.
            // ------------------------------------------------------------
            tma_num += (TT[1][1][i] - TT[2][2][i])*x0*nu[i]/d[i];
            tma_den += (TT[1][1][i] + TT[2][2][i])*x0*nu[i]/d[i];

            // ------------------------------------------------------------
            // Anisotropia longitudinal-transversa de momento: 
            // compara tau^2 T^{eta eta} com (Txx+Tyy)/2. 
            // Isso assume que TT[3][3] = T^{eta eta} contravariante em Milne.
            // ------------------------------------------------------------
            lma_num += (x0*x0*TT[3][3][i] - 0.5*(TT[1][1][i] + TT[2][2][i]))*x0*nu[i]/d[i];
            lma_den += (x0*x0*TT[3][3][i] + 0.5*(TT[1][1][i] + TT[2][2][i]))*x0*nu[i]/d[i];

            // ------------------------------------------------------------
            // Alinhamento campo magnético-vorticidade.
            // Em Milne:
            // b_mu omega^mu =
            // b0 w0 - bx wx - by wy - tau^2 beta weta.
            // Para que alinhamento positivo corresponda a
            // B . omega > 0 no LRF, usamos - b_mu omega^mu.
            // ------------------------------------------------------------
            vba_num += -((B[0][i]+Bs[0][i])*vorticity_vector[0][i]
                       - (B[1][i]+Bs[1][i])*vorticity_vector[1][i]
                       - (B[2][i]+Bs[2][i])*vorticity_vector[2][i]
                       - (B[3][i]+Bs[3][i])*vorticity_vector[3][i]*x[0][i]*x[0][i]
                    )*e[i]*x0*nu[i]/d[i];

            vba_den1 += std::abs((B[0][i]+Bs[0][i])*(B[0][i]+Bs[0][i])
                               - (B[1][i]+Bs[1][i])*(B[1][i]+Bs[1][i])
                               - (B[2][i]+Bs[2][i])*(B[2][i]+Bs[2][i])
                               - (B[3][i]+Bs[3][i])*(B[3][i]+Bs[3][i])*x[0][i]*x[0][i]
                    )*e[i]*x0*nu[i]/d[i];

            vba_den2 += std::abs(vorticity_vector[0][i]*vorticity_vector[0][i]
                               - vorticity_vector[1][i]*vorticity_vector[1][i]
                               - vorticity_vector[2][i]*vorticity_vector[2][i]
                               - vorticity_vector[3][i]*vorticity_vector[3][i]*x[0][i]*x[0][i]
                    )*e[i]*x0*nu[i]/d[i];

            // ------------------------------------------------------------
            // Norma rms da vorticidade relativística.
            // omega^2 = omega_mu omega^mu.
            // Como omega^mu é espacial no LRF, omega^2 < 0.
            // Então usamos abs(omega^2).
            // ------------------------------------------------------------
            vortices += std::abs(vorticity_vector[0][i]*vorticity_vector[0][i]
                               - vorticity_vector[1][i]*vorticity_vector[1][i]
                               - vorticity_vector[2][i]*vorticity_vector[2][i]
                               - vorticity_vector[3][i]*vorticity_vector[3][i]*x[0][i]*x[0][i]
                        )*e[i]*x0*nu[i]/d[i];

            // ------------------------------------------------------------
            // Aqui você precisa preencher lorentz_force[0], [1], [2]
            // com as componentes físicas da força de Lorentz. 
            // Assumindo:
            // lorentz_force[0] = f_x
            // lorentz_force[1] = f_y
            // lorentz_force[2] = f_z 
            // Se sua terceira componente for f^eta, converta antes para f_z.
            // ------------------------------------------------------------
            double lorentz_force[4] = {0,0,0,0};

            for(int mu = 0; mu <= 3; mu++){
                for(int alpha = 0; alpha <= 3; alpha++){
                    lorentz_force[mu] += (FF[mu][alpha][i] + FFs[mu][alpha][i])
                                    * (charge_density[1][i]*u_[alpha][i] + charge_diffusion_cov[1][alpha][i]);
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
            double force_z = sinh(x[3][i])*lorentz_force[0] + x0*cosh(x[3][i])*lorentz_force[3];
            double weight = e[i]*x0*nu[i]/d[i];
            torque[1] += (x[2][i]*force_z - z_cart*lorentz_force[2])*weight;
            torque[2] += (z_cart*lorentz_force[1] - x[1][i]*force_z)*weight;
            torque[3] += (x[1][i]*lorentz_force[2] - x[2][i]*lorentz_force[1])*weight;

            // potência mecânica da força de Lorentz:
            // usando componentes cartesianas espaciais:
            // f . v = f_x v_x + f_y v_y + f_z v_z
            // Aqui assume-se que v[1], v[2], v[3] são velocidades físicas cartesianas.
            // Se v[3] for velocidade em eta/Milne, precisa converter também.
            power += (lorentz_force[1]*v[1][i] + lorentz_force[2]*v[2][i] + force_z*v[3][i])*weight;
        }
    }

    if(tma_den != 0) transverse_momentum_anisotropy = tma_num/tma_den;
    if(lma_den != 0) longitudinal_momentum_anisotropy = lma_num/lma_den;
    if(vba_den1 > 0 && vba_den2 > 0) vb_aligment = vba_num/(sqrt(vba_den1)*sqrt(vba_den2));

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

        if(globals->hydrodynamic_mode == 1) conditions = (e[i] > globals->esw);
        if(globals->hydrodynamic_mode == 0) conditions = (sqrt(x[1][i]*x[1][i] + x[2][i]*x[2][i] ) < 5.);

        if(conditions){
            tga_num += (pow(x[2][i] - average_x[2], 2) - pow(x[1][i] - average_x[1], 2))*e[i]*x0*nu[i]/d[i];
            tga_den += (pow(x[2][i] - average_x[2], 2) + pow(x[1][i] - average_x[1], 2))*e[i]*x0*nu[i]/d[i];
            longitudinal_geometry_anisotropy +=  pow(x[3][i] - average_x[3], 2)*e[i]*x0*nu[i]/d[i];
        }
    }

    if(tga_den != 0){
        transverse_geometry_anisotropy = tga_num/tga_den;
    }

    if(total_internal_energy > 0){
        longitudinal_geometry_anisotropy /= total_internal_energy;
    }

    tmax = 0.; emax = 0., nbmax = 0.;
    for(int a = 0; a < 4; a++) chemical_potential_max[a] = 0.;
    Re_1_bulk_min = 1e10; Re_1_shear_min = 1e10;
    Re_1_bulk_max = -1e10; Re_1_shear_max = -1e10;
    Kn_bulk_min = 1e10; Kn_shear_min = 1e10;
    Kn_bulk_max = -1e10; Kn_shear_max = -1e10;
    for(int a = 0; a < 4; a++){
        Kn_V_min[a] = 1e10;
        Kn_V_max[a] = -1e10;
        Re_1_V_min[a] = 1e10;
        Re_1_V_max[a] = -1e10;
    }

    //#pragma omp parallel for
    for(int i = 0; i < sph_particle_number; i++){
        if(t[i] > tmax) tmax = t[i];
        if(e[i] > emax) emax = e[i];
        if(charge_density[0][i] > nbmax) nbmax = charge_density[0][i];
        if(chemical_potential[0][i] > chemical_potential_max[0]) chemical_potential_max[0] = chemical_potential[0][i];

        if(Re_1_bulk[i] < Re_1_bulk_min) Re_1_bulk_min = Re_1_bulk[i];
        if(Re_1_shear[i] < Re_1_shear_min) Re_1_shear_min = Re_1_shear[i];
        if(Re_1_bulk[i] > Re_1_bulk_max) Re_1_bulk_max = Re_1_bulk[i];
        if(Re_1_shear[i] > Re_1_shear_max) Re_1_shear_max = Re_1_shear[i];
        if(Kn_bulk[i] < Kn_bulk_min) Kn_bulk_min = Kn_bulk[i];
        if(Kn_shear[i] < Kn_shear_min) Kn_shear_min = Kn_shear[i];
        if(Kn_bulk[i] > Kn_bulk_max) Kn_bulk_max = Kn_bulk[i];
        if(Kn_shear[i] > Kn_shear_max) Kn_shear_max = Kn_shear[i];

        if(globals->transport_diagnostics_mode >= 1){
            const int charges[3] = {0, 1, 3};
            const double knudsen[4] = {Kn_Vb[i], Kn_Ve[i], 0.0, Kn_V5[i]};
            const double reynolds[4] = {Re_1_Vb[i], Re_1_Ve[i], 0.0, Re_1_V5[i]};
            for(int charge : charges){
                const bool diffusion_is_on =
                    (charge == 0 && globals->baryon_diffusion_mode >= 1) ||
                    (charge == 1 && globals->electric_diffusion_mode >= 1) ||
                    (charge == 3 && globals->axial_diffusion_mode >= 1);
                if(!diffusion_is_on) continue;
                Kn_V_min[charge] = std::min(Kn_V_min[charge], knudsen[charge]);
                Kn_V_max[charge] = std::max(Kn_V_max[charge], knudsen[charge]);
                Re_1_V_min[charge] = std::min(Re_1_V_min[charge], reynolds[charge]);
                Re_1_V_max[charge] = std::max(Re_1_V_max[charge], reynolds[charge]);
            }
        }

        total_charge[1] += nu[i]/d[i]*(charge_density[1][i]*u[0][i] + charge_diffusion[1][0][i])*x0;
        total_charge[0] += nu[i]/d[i]*(charge_density[0][i]*u[0][i] + charge_diffusion[0][0][i])*x0;
        //total_charge[2] += nu[i]/d[i]*(charge_density[2][i]*u[0][i] + charge_diffusion[2][0][i])*x0;
        total_charge[3] += nu[i]/d[i]*(charge_density[3][i]*u[0][i] + charge_diffusion[3][0][i])*x0;
        total_charge_diffusion[1] += nu[i]/d[i]*charge_diffusion[1][0][i]*x0;
        total_charge_diffusion[0] += nu[i]/d[i]*charge_diffusion[0][0][i]*x0;
        //total_charge_diffusion[2] += nu[i]/d[i]*charge_diffusion[2][0][i]*x0;
        total_charge_diffusion[3] += nu[i]/d[i]*charge_diffusion[3][0][i]*x0;
        //Nspecific += nu[i];

        S += nu[i]/d[i]*s[i]*u[0][i]*x0;
        E_ += nu[i]/d[i]*x0*(TT[0][0][i])*hbarc;
    }

    if(globals->transport_diagnostics_mode >= 1){
        const bool diffusion_is_on[4] = {
            globals->baryon_diffusion_mode >= 1,
            globals->electric_diffusion_mode >= 1,
            false,
            globals->axial_diffusion_mode >= 1
        };
        for(int a = 0; a < 4; a++){
            if(!diffusion_is_on[a]){
                Kn_V_min[a] = Kn_V_max[a] = 0.0;
                Re_1_V_min[a] = Re_1_V_max[a] = 0.0;
            }
        }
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

    /*#pragma omp parallel for 
    for(int i = 0; i < sph_particle_number; i++){
        cleanCache(i,0);
    }*/

    /*#pragma omp parallel for 
    for(int i = 0; i < sph_particle_number; i++){

        double p_aux, s_aux, t_aux, mu_b_aux,
            delp_de_aux, delp_dnb_aux, 
            delt_de_aux, delt_dnb_aux,
            delmu_b_de_aux, delmu_b_dnb_aux,
            cs2_aux;

        eos->getValues(vecParticle[i]->e, vecParticle[i]->charge_density[0],
                        &p_aux, &s_aux, &t_aux,  &mu_b_aux,
                        &delp_de_aux, &delp_dnb_aux, 
                        &delt_de_aux, &delt_dnb_aux,
                        &delmu_b_de_aux, &delmu_b_dnb_aux,
                        &cs2_aux, nullptr);         

        vecParticle[i]->d = s_aux*globals->initial_time*vecParticle[i]->u[0];
    }*/

    #pragma omp parallel for 
    for(int i = 0; i < sph_particle_number; i++){
        double sum1 = 0;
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
        }
        vecParticle[i]->nu = 1.;
        vecParticle[i]->d = sum1;
        //vecParticle[i]->nu = vecParticle[i]->d/sum1;
    }
 
    /*#pragma omp parallel for 
    for(int i = 0; i < sph_particle_number; i++){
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
                        r3 = vecParticle[i]->x[3] - vecParticle[j]->x[3],
                        k = kernel(r1, r2, r3, globals->hx);

                e[i] += vecParticle[j]->e*vecParticle[j]->nu/vecParticle[j]->d*k;
                charge_density[0][i] += vecParticle[j]->charge_density[0]*vecParticle[j]->nu/vecParticle[j]->d*k;            
                u[1][i] += vecParticle[j]->u[1]*vecParticle[j]->nu/vecParticle[j]->d*k;
                u[2][i] += vecParticle[j]->u[2]*vecParticle[j]->nu/vecParticle[j]->d*k;
                u[3][i] += vecParticle[j]->u[3]*vecParticle[j]->nu/vecParticle[j]->d*k;
                bulk[i] += vecParticle[j]->bulk*vecParticle[j]->nu/vecParticle[j]->d*k;
                for(int mu = 0; mu <= 3; mu++){
                for(int nu = mu; nu <= 3; nu++){
                    shear[mu][nu][i] += vecParticle[j]->shear[mu][nu]*vecParticle[j]->nu/vecParticle[j]->d*k;
                }
                }
            }	
        }
        }
        }
    }*/


    
    //#pragma omp parallel for 
    /*for(int i = 0; i < sph_particle_number; i++){
        vecParticle[i]->e = e[i];
        vecParticle[i]->charge_density[0] = charge_density[0][i];
        vecParticle[i]->u[1] = u[1][i];
        vecParticle[i]->u[2] = u[2][i];
        vecParticle[i]->u[3] = u[3][i];
        vecParticle[i]->u[0] = sqrt(1. + u[1][i]*u[1][i] + u[2][i]*u[2][i] + u[3][i]*u[3][i]*vecParticle[i]->x[0]*vecParticle[i]->x[0]);
        vecParticle[i]->bulk = bulk[i];
        for(int mu = 0; mu <= 3; mu++){
        for(int nu = mu; nu <= 3; nu++){
            vecParticle[i]->shear[mu][nu] = shear[mu][nu][i];
        }
        }
    }*/

    //exit(0);

}

void ParticleSystem::initializeElectromagnetism(){

    #pragma omp parallel for 
    for(int i = 0; i < sph_particle_number; i++){
        cleanCache(i,0);
    }

    const bool gaussian_proton = globals->participant_field_mode == 1;
    const bool diffusion = globals->electric_diffusion_mode >= 1;
    const double sigma = globals->proton_sigma,
                 h_t = globals->field_smearing_t,
                 h_eta = globals->field_smearing_eta;

    // Beam rapidity, as in IC::initializeNucleons
    const double beam_energy = globals->energy/2., m_p = 0.938;

    int n = 200;
    double y0 = fabs(atanh(sqrt(beam_energy*beam_energy - m_p*m_p)/beam_energy)),
           yi = -y0,
           yf = y0,
           dy = (yf - yi)/double(n-1),
           a = 1./2.;
    double x0 = globals->initial_time;

    g_[3][3] = -x0*x0;
    g[3][3] = -1./x0/x0;

    #pragma omp parallel for 
    for(int i = 0; i < sph_particle_number; i++){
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
    for(int i = 0; i < sph_particle_number; i++){
        double Ex = 0, Ey = 0, Eeta = 0;
        double Bx = 0, By = 0;
        double J0 = 0., J3 = 0.;

        for(int i_part = 0; i_part < vecParticipant.size(); i_part++){
            double X = x[1][i] - vecParticipant[i_part]->x,
                   Y = x[2][i] - vecParticipant[i_part]->y;

            double J0factor = gaussian_proton ? 0. : kernelb(X, h_t)*kernelb(Y, h_t)/x0;

            for(int i_int = 0; i_int < n; i_int++){
                double p = 1.;
                if (i_int == 0) p = 1./2.;
                if (i_int == n-1) p = 1./2.;

                double y_b = yi + dy*double(i_int);
                double ETA = vecParticle[i]->x[3] - y_b;
                double Z = x0*sinh(ETA);
                double r = sqrt(X*X + Y*Y + Z*Z);

                double f_dist = a*exp(a*y_b*vecParticipant[i_part]->y_b)/(2.*sinh(a*y0));

                double w = f_dist*p*dy;
                double g_r = gaussian_proton ? protonFieldFactor(r, sigma) : 1./(r * r * r);

                Ex   += alpha*cosh(ETA)*X*g_r*w;
                Ey   += alpha*cosh(ETA)*Y*g_r*w;
                Eeta += alpha*Z/x0*g_r*w;
                Bx   += alpha*sinh(ETA)*Y*g_r/x0*w;
                By   +=-alpha*sinh(ETA)*X*g_r/x0*w;

                if(gaussian_proton){
                    // The proton moves with rapidity y_b, so J^eta != 0 away from its center
                    double rho = protonChargeDensity(r*r, sigma);
                    J0 += rho*cosh(ETA)*w;
                    J3 += -rho*sinh(ETA)/x0*w;
                }
                else J0 += J0factor*kernelb(ETA, h_eta)*w;
            }
        }

        vecParticle[i]->Ex = Ex;
        vecParticle[i]->Ey = Ey;
        vecParticle[i]->Eeta = Eeta;
        vecParticle[i]->Bx = Bx;
        vecParticle[i]->By = By;

        charge_current[1][0][i] = J0;
        charge_current[1][3][i] = J3;

        const double u_i[4] = {u[0][i], u[1][i], u[2][i], u[3][i]};
        projectCurrent(J0, J3, u_i, x0, diffusion,
                       vecParticle[i]->charge_density[1], vecParticle[i]->charge_diffusion[1]);
    }

    // Electric charge in the fluid, with the volumes nu/d of setNu()
    double total_electric_charge = 0.;
    for(int i = 0; i < sph_particle_number; i++)
        total_electric_charge += vecParticle[i]->nu/vecParticle[i]->d*x0*charge_current[1][0][i];

    std::cout << "Initial electric charge in the fluid = " << total_electric_charge
              << " | Participant protons = " << vecParticipant.size() << std::endl;

    // Mode 0: smoothing of the point-proton field. The kernel reaches 2h, which may be more than one cell.
    const int reach_t = int(ceil(2.*h_t/(2.*globals->hx))),
              reach_eta = int(ceil(2.*h_eta/(2.*globals->hx)));

    auto forSmoothingNeighbors = [&](int i, auto &&visit){
        const int *cell = grid->grid[i];
        const int l_min = std::max(cell[0] - reach_t, 0), l_max = std::min(cell[0] + reach_t, grid->ngrid[0] - 1),
                  m_min = std::max(cell[1] - reach_t, 0), m_max = std::min(cell[1] + reach_t, grid->ngrid[1] - 1),
                  n_min = std::max(cell[2] - reach_eta, 0), n_max = std::min(cell[2] + reach_eta, grid->ngrid[2] - 1);

        for(int l = l_min; l <= l_max; l++){
        for(int m = m_min; m <= m_max; m++){
        for(int n = n_min; n <= n_max; n++){

            int i_grid = l + m*grid->ngrid[0] + n*grid->ngrid[0]*grid->ngrid[1];

            if(grid->grid_start_at_particle[i_grid] == -1) continue;

            for(int jj = grid->grid_start_at_particle[i_grid];
                    jj <= grid->grid_end_at_particle[i_grid];
                    jj++){

                int j = grid->particle_position_at_grid[jj];
                double k = kernelb(x[1][i] - x[1][j], h_t)
                          *kernelb(x[2][i] - x[2][j], h_t)
                          *kernelb(x[3][i] - x[3][j], h_eta);
                visit(j, k);
            }
        }
        }
        }
    };

    if(!gaussian_proton){
        #pragma omp parallel for
        for(int i = 0; i < sph_particle_number; i++){
            double sum1 = 0.;
            forSmoothingNeighbors(i, [&](int, double k){ sum1 += k; });
            nu[i] = 1./sum1;
            d[i] = 1.;
        }
    }

    #pragma omp parallel for 
    for(int i = 0; i < sph_particle_number; i++){

        double Ex = 0., Ey = 0., Eeta = 0.;
        double Bx = 0., By = 0.;

        if(gaussian_proton){
            Ex   = vecParticle[i]->Ex;
            Ey   = vecParticle[i]->Ey;
            Eeta = vecParticle[i]->Eeta;
            Bx   = vecParticle[i]->Bx;
            By   = vecParticle[i]->By;
        }
        else forSmoothingNeighbors(i, [&](int j, double k){
            const double weight = nu[j]/d[j]*k;
            Ex   += weight*vecParticle[j]->Ex;
            Ey   += weight*vecParticle[j]->Ey;
            Eeta += weight*vecParticle[j]->Eeta;
            Bx   += weight*vecParticle[j]->Bx;
            By   += weight*vecParticle[j]->By;
        });

        FF[1][0][i] = Ex;
        FF[2][0][i] = Ey;
        FF[3][0][i] = Eeta;
        FF[3][1][i] = -By;
        FF[3][2][i] = Bx;

        FF[0][1][i] = -Ex;
        FF[0][2][i] = -Ey;
        FF[0][3][i] = -Eeta;
        FF[1][3][i] = By;
        FF[2][3][i] = -Bx;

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
        }
        }
    }

    // Vacuum particles: the same field of the participant protons, outside the fluid
    if(field_sph && globals->vacuum_field_mode >= 1){
        field_sph->buildVacuum(this, [&](double x1, double x2, double x3, double (&field)[5]){
            for(double &component : field) component = 0.;
            for(size_t i_part = 0; i_part < vecParticipant.size(); i_part++){
                const double X = x1 - vecParticipant[i_part]->x,
                             Y = x2 - vecParticipant[i_part]->y;
                for(int i_int = 0; i_int < n; i_int++){
                    const double y_b = yi + dy*double(i_int),
                                 ETA = x3 - y_b,
                                 Z = x0*sinh(ETA),
                                 p = (i_int == 0 || i_int == n-1) ? 1./2. : 1.,
                                 w = alpha*protonFieldFactor(sqrt(X*X + Y*Y + Z*Z), sigma)*p*dy
                                     *a*exp(a*y_b*vecParticipant[i_part]->y_b)/(2.*sinh(a*y0));
                    field[0] += cosh(ETA)*X*w;         // F10
                    field[1] += cosh(ETA)*Y*w;         // F20
                    field[2] += Z/x0*w;                // F30
                    field[3] += sinh(ETA)*X/x0*w;      // F31 = -By
                    field[4] += sinh(ETA)*Y/x0*w;      // F32 = Bx
                }
            }
        });
    }

    //exit(0);

    /*#pragma omp parallel for
    for(int i = 0; i < sph_particle_number; i++){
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
    //for(int i = 0; i < sph_particle_number; i++){
    //    std::cout<<"Ey/F10"<<" = "<<vecParticle[i]->Ex/(FF[0][1][i])<<std::endl;
    //    std::cout<<"Ey/F20"<<" = "<<vecParticle[i]->Ey/(FF[0][2][i])<<std::endl;    
    //    std::cout<<"Ez/F30"<<" = "<<vecParticle[i]->Eeta/(FF[0][3][i])<<std::endl;
    //    std::cout<<"-By/F31"<<" = "<<-vecParticle[i]->By/(FF[1][3][i])<<std::endl;
    //    std::cout<<"Bx/F32"<<" = "<<vecParticle[i]->Bx/(FF[2][3][i])<<std::endl;
    //}
    //exit(0);
}

// Charges that depend on the whole event (hydrodynamic_mode = 1): n_Q and the field of the participant protons,
// and n_5. With eos >= 3 they change the pressure at the same energy density, and the initial bulk pressure is
// corrected so that p + Pi stays that of the initial condition.
void ParticleSystem::initializeCharges(){
    const bool correct_bulk = eos->hasAllCharges() && globals->bulk_viscosity_mode == 1;

    auto pressure = [this](int i){
        EosState state;
        eos->getState(vecParticle[i]->e, vecParticle[i]->charge_density, state);
        return state.p;
    };

    if(correct_bulk){
        #pragma omp parallel for
        for(int i = 0; i < sph_particle_number; i++) vecParticle[i]->bulk += pressure(i);
    }

    if(globals->electromagnetic_field_mode >= 1) initializeElectromagnetism();
    if(globals->axial_density_mode >= 1) initializeAxialCharge();

    if(correct_bulk){
        #pragma omp parallel for
        for(int i = 0; i < sph_particle_number; i++) vecParticle[i]->bulk -= pressure(i);
    }

    // The temperature of eos >= 3 also depends on n_Q and n_5
    if(eos->hasAllCharges() && globals->switching == 1) sw->findInitialSwitching(vecParticle);
}

// Initial n_5: n5_over_s*s, the flux tubes of axial_tubes.h, or the random field of axial_glasma.h.
void ParticleSystem::initializeAxialCharge(){
    std::unique_ptr<AxialTubes> tubes;
    std::unique_ptr<AxialGlasma> glasma;
    const int mode = globals->axial_initial_mode;
    if(mode == 1 || mode == 2) tubes.reset(new AxialTubes(*globals));
    if(mode == 3) glasma.reset(new AxialGlasma(globals->initial_time, globals->axial_alpha_s, globals->axial_seed));

    // above freeze-out: energy, sum of e (n_5/s)^2, charges, and the charge that does not fit in the EoS
    double sum_e = 0., sum_qs = 0., sum_ratio2 = 0., net = 0., absolute = 0., removed = 0., largest = 0.;

    #pragma omp parallel for reduction(+:sum_e,sum_qs,sum_ratio2,net,absolute,removed) reduction(max:largest)
    for(int i = 0; i < sph_particle_number; i++){
        Particle *part = vecParticle[i];
        double &n5 = part->charge_density[3];
        EosState state;

        n5 = 0.;
        for(int mu = 0; mu <= 3; mu++) part->charge_diffusion[3][mu] = 0.;
        eos->getState(part->e, part->charge_density, state);

        if(tubes) n5 = tubes->current(part->x[1], part->x[2], part->x[3])/part->u[0];
        else if(glasma) n5 = glasma->current(part->x[1], part->x[2], part->e)/part->u[0];
        else n5 = globals->n5_over_s*state.s;

        double excess = 0.;
        if(eos->hasAllCharges()){
            // s changes with n_5
            const double limit = 1. - 1e-3;
            for(int k = 0; k < 30 && mode == 0; k++){
                eos->getState(part->e, part->charge_density, state);
                const double next = globals->n5_over_s*state.s;
                const bool done = fabs(next - n5) <= 1e-12*fabs(next);
                n5 = next;
                if(done) break;
            }

            // largest n_5 of this sign that fits in the EoS with this e, n_B and n_Q
            eos->getState(part->e, part->charge_density, state);
            if(state.fit_5 < limit){
                const double wanted = n5;
                double low = 0., high = 1.;
                for(int k = 0; k < 30; k++){
                    const double middle = (low + high)/2.;
                    n5 = middle*wanted;
                    eos->getState(part->e, part->charge_density, state);
                    (state.fit_5 < limit ? high : low) = middle;
                }
                n5 = low*wanted;
                excess = wanted - n5;
                eos->getState(part->e, part->charge_density, state);
            }
        }

        const bool hot = globals->switching == 1 ? state.T > globals->tsw
                       : globals->switching == 2 ? part->e > globals->esw : true;
        if(!hot) continue;
        const double volume = part->nu/part->d*globals->initial_time*part->u[0], ratio = n5/state.s;
        sum_e += volume*part->e;
        double time;
        if(glasma) sum_qs += volume*part->e*glasma->saturationScale(part->e, time);
        sum_ratio2 += volume*part->e*ratio*ratio;
        net += volume*n5;
        absolute += volume*fabs(n5);
        removed += volume*fabs(excess);
        largest = std::max(largest, fabs(ratio));
    }

    if(tubes){
        int sum = 0;
        for(const AxialTube &tube : tubes->tubes) sum += tube.sign;
        std::cout << "Axial flux tubes: " << tubes->tubes.size() << " collisions, sum of the signs = " << sum
                  << ", |dN_5/deta| per tube = " << tubes->charge << ", Q_s^2 = " << tubes->qs2
                  << " GeV^2, sigma_NN = " << tubes->sigma_nn << " mb, seed = " << globals->axial_seed << std::endl;
        tubes->save(globals->data_path + "/axial_tubes.dat");
    }
    if(glasma)
        std::cout << "Axial charge of the glasma: alpha_s = " << globals->axial_alpha_s << ", mean Q_s = "
                  << (sum_e > 0. ? sum_qs/sum_e*hbarc : 0.) << " GeV, seed = " << globals->axial_seed << std::endl;
    std::cout << "Initial axial charge above freeze-out: net = " << net << ", sum of |n_5| = " << absolute
              << ", rms n_5/s = " << (sum_e > 0. ? sqrt(sum_ratio2/sum_e) : 0.) << ", largest |n_5|/s = " << largest;
    if(eos->hasAllCharges()) std::cout << ", removed because it does not fit in the EoS = " << removed;
    std::cout << std::endl;
}

void ParticleSystem::getValues5(double *_stress_, double *_vorticity_){

    *_stress_ = 0.;
    *_vorticity_ = 0;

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
                         vorticity_vector[1][j]*vorticity_vector[1][j] -
                         vorticity_vector[2][j]*vorticity_vector[2][j] -
                         vorticity_vector[3][j]*vorticity_vector[3][j]*x0*x0;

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
            double 	r1 = 0. - x[1][j],
                    r2 = 0. - x[2][j],
                    r3 = 0. - x[3][j],
                    W_ij = kernel(r1, r2, r3, globals->hx);  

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
}

void ParticleSystem::getValues(double x1, double x2, double x3, double* e, double* u_1, double* u_2, double* u_3){

    *e = 0;
    *u_1 = 0;
    *u_2 = 0;
    *u_3 = 0;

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
            double 	r1 = x1 - x[1][j],
                    r2 = x2 - x[2][j],
                    r3 = x3 - x[3][j],
                    W_ij = kernel(r1, r2, r3, globals->hx);     
            *u_1 += nu[j]/d[j]*u[1][j]*W_ij;
            *u_2 += nu[j]/d[j]*u[2][j]*W_ij;
            *u_3 += nu[j]/d[j]*u[3][j]*W_ij;
            *e += nu[j]/d[j]*e[j]*W_ij;
            *u_1 += nu[j]/d[j]*bulk[j]*W_ij;
        }	
    }
    }
    }
    
};


void ParticleSystem::getThermo(double *epsilon, double (&densities)[4]){

    *epsilon = 0.;
    for(int a = 0; a < 4; a++) densities[a] = 0.;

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
            *epsilon += nu[j]/d[j]*e[j]*W_ij;
            for(int a = 0; a < 4; a++) densities[a] += nu[j]/d[j]*charge_density[a][j]*W_ij;
        }
    }    
    }
    }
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
