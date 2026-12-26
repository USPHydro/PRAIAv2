#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>


#include "simulation.h"
#include "particle.h"
#include "kernel.h"
#include "regions.h"

Simulation::Simulation(
    Globals* globals_, EOS *eos_, ParticleSystem* partsys_
    ){
    globals = globals_;
    eos = eos_;
    partsys = partsys_;
};

Simulation::Simulation(
    Globals* globals_, EOS *eos_, Switching* sw_, ParticleSystem* partsys_
    ){
    globals = globals_;
    eos = eos_;
    sw = sw_;
    partsys = partsys_;
};

void Simulation::evolve(){
    double time = globals->initial_time;
    int step = 0;
    
    // FILE TO SAVE SOME QUANTITIES
    std::ofstream outfile(globals->data_path+"/evolution.dat");
    if(globals->transport_diagnostics_mode >= 1){
        outfile << "# Columns 65-76: KnVb_min KnVb_max ReInvVb_min ReInvVb_max "
                   "KnVe_min KnVe_max ReInvVe_min ReInvVe_max "
                   "KnV5_min KnV5_max ReInvV5_min ReInvV5_max\n";
    }

    RegionIntegrals regions(globals, partsys);

    double f10t = 0., f20t = 0., f30t = 0.,
           f21t = 0., f31t = 0., f32t = 0.,
           f10s = 0., f20s = 0., f30s = 0.,
           f21s = 0., f31s = 0., f32s = 0.;

    double ee1= 0, ee2= 0, ee3= 0,
           bb1= 0, bb2= 0, bb3= 0;

    double jx= 0, jy= 0, jz= 0, j_j= 0;

    double stress = 0, vorticity = 0;

    double epsilon = 0, baryondens = 0;

    double p_aux, s_aux, t_aux, mu_b_aux,
           delp_de_aux, delp_dnb_aux, 
           delt_de_aux, delt_dnb_aux,
           delmu_b_de_aux, delmu_b_dnb_aux,
           cs2_aux;

    if(globals->switching >= 1){
        do{

            partsys->computeConservedCharges(time);
            regions.write(time);

            if(globals->nucleon_field_mode >= 1 || globals->electromagnetic_field_mode >= 1){

                partsys->getValues2(0.,0.,0., &ee1, &ee2, &ee3, &bb1, &bb2, &bb3);
                partsys->getValues3(time, 
                                    &f10t, &f20t, &f30t, 
                                    &f21t, &f31t, &f32t, 
                                    &f10s, &f20s, &f30s, 
                                    &f21s, &f31s, &f32s);
            }

            partsys->getValues4(&jx, &jy, &jz, &j_j);
            partsys->getValues5(&stress, &vorticity);
            partsys->getThermo(&epsilon, &baryondens);

            eos->getValues(epsilon, baryondens,                   
                            &p_aux, &s_aux, &t_aux,  &mu_b_aux,
                            &delp_de_aux, &delp_dnb_aux, 
                            &delt_de_aux, &delt_dnb_aux,
                            &delmu_b_de_aux, &delmu_b_dnb_aux,
                            &cs2_aux, nullptr);
            
            std::cout<<"Switching Particles: "<<sw->nf<<" from "<<partsys->vecParticle.size()
                     <<" | Total B Charge = "<<partsys->total_charge[0]
                     <<" | Diff B Chagre = "<<partsys->total_charge_diffusion[0]
                     <<" | Total Q Charge = "<<partsys->total_charge[1]
                     <<" | Diff Q Charge = "<<partsys->total_charge_diffusion[1]
                     <<" | Total S Charge = "<<partsys->total_charge[2]
                     <<" | Diff S Charge = "<<partsys->total_charge_diffusion[2]
                     <<" | Total 5 Charge = "<<partsys->total_charge[3]
                     <<" | Diff 5 Charge = "<<partsys->total_charge_diffusion[3]
                     <<" | Entropy = "<<partsys->S  
                     <<" | Energy = "<<partsys->E_
                     <<" | Tmax = "<<partsys->tmax*hbarc
                     <<" | muB_max = "<<partsys->chemical_potential_max[0]*hbarc
                     <<" | eps_max = "<<partsys->emax*hbarc
                     <<" | nb_max = "<<partsys->nbmax
                     <<" | Re_1_bulk_min = "<<partsys->Re_1_bulk_min
                     <<" | Re_1_bulk_max = "<<partsys->Re_1_bulk_max
                     <<" | Re_1_shear_min = "<<partsys->Re_1_shear_min
                     <<" | Re_1_shear_max = "<<partsys->Re_1_shear_max
                     <<" | Kn_bulk_min = "<<partsys->Kn_bulk_min
                     <<" | Kn_bulk_max = "<<partsys->Kn_bulk_max
                     <<" | Kn_shear_min = "<<partsys->Kn_shear_min
                     <<" | Kn_shear_max = "<<partsys->Kn_shear_max
                     <<" at time "<<time<<" fm and step "<<step<<std::endl;

                    outfile<<time<<" "                        // 0 - Time
                        <<partsys->total_charge[0]<<" "            // 1 - Total Baryon Charge
                        <<partsys->total_charge_diffusion[0]<<" "            // 2 - Total Baryon Diffusion
                        <<partsys->total_charge[1]<<" "            // 3 - Total Electric Charge
                        <<partsys->total_charge_diffusion[1]<<" "            // 4 - Total Electric Diffusion
                        <<partsys->total_charge[2]<<" "            // 5 - Total Strange Charge
                        <<partsys->total_charge_diffusion[2]<<" "            // 6 - Total Strange Diffusion
                        <<partsys->total_charge[3]<<" "            // 7 - Total Axial Charge
                        <<partsys->total_charge_diffusion[3]<<" "            // 8 - Total Axial Diffusion
                        <<partsys->S<<" "                    // 9 - Total Entropy
                        <<partsys->E_<<" "                   // 10 - Total Energy
                        <<f10t<<" "                          // 11 - Ex total
                        <<f20t<<" "                          // 12 - Ey total
                        <<f30t<<" "                          // 13 - Ez total
                        <<f21t<<" "                          // 14 - Bz total
                        <<f31t<<" "                          // 15 - (-By) total
                        <<f32t<<" "                          // 16 - Bx total
                        <<f10s<<" "                          // 17 - Ex spectator
                        <<f20s<<" "                          // 18 - Ey spectator
                        <<f30s<<" "                          // 19 - Ez spectator
                        <<f21s<<" "                          // 20 - Bz spectator
                        <<f31s<<" "                          // 21 - (-By) spectator
                        <<f32s<<" "                          // 22 - Bx spectator
                        <<ee1<<" "                           // 23 - E.E fluid
                        <<ee3<<" "                           // 24 - E.E total
                        <<ee2<<" "                           // 25 - E.E spectator
                        <<bb1<<" "                           // 26 - B.B fluid
                        <<bb3<<" "                           // 27 - B.B total
                        <<bb2<<" "                           // 28 - B.B spectator
                        <<jx<<" "                            // 29 - u1
                        <<jy<<" "                            // 30 - u2
                        <<jz<<" "                            // 31 - u3
                        <<j_j<<" "                           // 32 - j_j
                        <<vorticity<<" "                     // 33 - vorticity at center
                        <<stress<<" "                        // 34 - sqrt(sigma_ab sigma^ab) at center
                        <<partsys->Nspecific<<" "            // 35 - Total Specific Charge
                        <<partsys->tmax*hbarc<<" "           // 36 - Maximum Temperature
                        <<partsys->emax*hbarc<<" "           // 37 - Maximum Energy Density
                        <<epsilon*hbarc<<" "                 // 38 - Energy Density at Center
                        <<baryondens<<" "                    // 39 - Baryon Density at Center
                        <<t_aux*hbarc<<" "                   // 40 - Temperature at Center
                        <<mu_b_aux*hbarc<<" "                // 41 - Baryon Chemical Potential at Center
                        <<p_aux*hbarc<<" "                   // 42 - Pressure at Center
                        <<s_aux<<" "                         // 43 - Entropy Density at Center
                        <<partsys->chemical_potential_max[0]*hbarc<<" "       // 44 - Maximum Baryon Chemical Potential
                        <<partsys->nbmax<<" "                // 45 - Maximum Baryon Density
                        <<partsys->Re_1_bulk_min<<" "        // 46 - Minimum Inverse Reynolds Number - Bulk
                        <<partsys->Re_1_bulk_max<<" "        // 47 - Maximum Inverse Reynolds Number - Bulk
                        <<partsys->Re_1_shear_min<<" "       // 48 - Minimum Inverse Reynolds Number - Shear
                        <<partsys->Re_1_shear_max<<" "       // 49 - Maximum Inverse Reynolds Number - Shear
                        <<partsys->Kn_bulk_min<<" "          // 50 - Minimum Knudsen Number - Bulk
                        <<partsys->Kn_bulk_max<<" "          // 51 - Maximum Knudsen Number - Bulk
                        <<partsys->Kn_shear_min<<" "         // 52 - Minimum Knudsen Number - Shear
                        <<partsys->Kn_shear_max<<" "         // 53 - Maximum Knudsen Number - Shear
                        <<partsys->total_internal_energy<<" "                 // 54 - Integrated Internal Energy
                        <<partsys->transverse_momentum_anisotropy<<" "         // 55 - Transverse Momentum Anisotropy
                        <<partsys->transverse_geometry_anisotropy<<" "         // 56 - Transverse Geometry Anisotropy
                        <<partsys->longitudinal_momentum_anisotropy<<" "       // 57 - Longitudinal-Transverse Momentum Anisotropy
                        <<partsys->longitudinal_geometry_anisotropy<<" "       // 58 - Longitudinal Geometry Width
                        <<partsys->vortices<<" "                               // 59 - RMS Relativistic Vorticity
                        <<partsys->vb_aligment<<" "                            // 60 - Magnetic-Field--Vorticity Alignment
                        <<partsys->torque[1]<<" "                              // 61 - Electromagnetic Torque Nx
                        <<partsys->torque[2]<<" "                              // 62 - Electromagnetic Torque Ny
                        <<partsys->torque[3]<<" "                              // 63 - Electromagnetic Torque Nz
                        <<partsys->power;                                      // 64 - Lorentz-Force Power
                    if(globals->transport_diagnostics_mode >= 1){
                        const int charges[3] = {0, 1, 3};
                        for(int charge : charges){
                            outfile << " " << partsys->Kn_V_min[charge]
                                    << " " << partsys->Kn_V_max[charge]
                                    << " " << partsys->Re_1_V_min[charge]
                                    << " " << partsys->Re_1_V_max[charge];
                        }
                    }
                    outfile << std::endl;

            if(globals->save_evolution == 1 || time == globals->initial_time){
                if(step % (globals->save_evolution_step) == 0){
                    exportData(step);
                }
            }

            partsys->evolve(time);
            step++;
            time += globals->time_step;
            if(time > globals->final_time) break;
        //}while(sw->nf < partsys->vecParticle.size() && 1. - double(sw->nf)/double(partsys->vecParticle.size()) > 0.005);
        }while(sw->nf < partsys->vecParticle.size());
        // The loop ends before the state in which the last particles freeze is written
        if(sw->nf >= int(partsys->vecParticle.size())) regions.write(time);
        sw->SwitchingExport();
        std::cout<<"Switching Particles: "<<sw->nf<<" from "<<partsys->vecParticle.size()<<" at time "<<(time)<<" fm "<<std::endl;
        std::cout<<"################################################################"<<std::endl;
        std::cout<<"All fluid did Switching \\^._.^(  )ƨ "<<std::endl;
    } else {
        do{
            if(globals->save_evolution == 1){
                if(step % (globals->save_evolution_step) == 0)

                    exportData(step);
            }

            regions.write(time);

            std::cout<<"Step is "<<step<<" and Time-Step is "<<time<<" fm "<<std::endl;

            partsys->evolve(time);
            step++;
            time += globals->time_step;
        }while(time <= globals->final_time);
    }
    outfile.close();
    std::cout<<"Simulation ends at "<<time<<" fm."<<std::endl;
    std::cout<<"################################################################"<<std::endl;
};

void Simulation::exportData(int step){
    std::ofstream outfile(globals->data_path+"/"+std::to_string(step)+".dat");
    if(globals->transport_diagnostics_mode >= 1){
        outfile << "# Columns 73-84: Kn_Vb ReInv_Vb Kn_Ve ReInv_Ve Kn_V5 ReInv_V5 "
                   "Vb_parallel_E Vb_parallel_B Ve_parallel_E Ve_parallel_B "
                   "V5_parallel_E V5_parallel_B\n";
    }
    
    for(int i = 0; i < partsys->vecParticle.size(); i++){
        double Ef0 = partsys->E[0][i],
               Ef1 = partsys->E[1][i],
               Ef2 = partsys->E[2][i],
               Ef3 = partsys->E[3][i],
               Es0 = partsys->Es[0][i],
               Es1 = partsys->Es[1][i],
               Es2 = partsys->Es[2][i],
               Es3 = partsys->Es[3][i];

        double Bf0 = partsys->B[0][i],
               Bf1 = partsys->B[1][i],
               Bf2 = partsys->B[2][i],
               Bf3 = partsys->B[3][i],
               Bs0 = partsys->Bs[0][i],
               Bs1 = partsys->Bs[1][i],
               Bs2 = partsys->Bs[2][i],
               Bs3 = partsys->Bs[3][i];


        double EdotE_f = Ef0*Ef0 - Ef1*Ef1 - Ef2*Ef2 - partsys->x[0][i]*partsys->x[0][i]*Ef3*Ef3,
               EdotE_s = Es0*Es0 - Es1*Es1 - Es2*Es2 - partsys->x[0][i]*partsys->x[0][i]*Es3*Es3,
               EdotE_t = (Es0+Ef0)*(Es0+Ef0) - (Es1+Ef1)*(Es1+Ef1) - (Es2+Ef2)*(Es2+Ef2) - partsys->x[0][i]*partsys->x[0][i]*(Es3+Ef3)*(Es3+Ef3),
               BdotB_f = Bf0*Bf0 - Bf1*Bf1 - Bf2*Bf2 - partsys->x[0][i]*partsys->x[0][i]*Bf3*Bf3,
               BdotB_s = Bs0*Bs0 - Bs1*Bs1 - Bs2*Bs2 - partsys->x[0][i]*partsys->x[0][i]*Bs3*Bs3,
               BdotB_t = (Bs0+Bf0)*(Bs0+Bf0) - (Bs1+Bf1)*(Bs1+Bf1) - (Bs2+Bf2)*(Bs2+Bf2) - partsys->x[0][i]*partsys->x[0][i]*(Bs3+Bf3)*(Bs3+Bf3);

        double Kn_shear_aux = 0;

       for(int alpha = 0; alpha<4; alpha++){
       for(int beta = 0; beta<4; beta++){
       for(int gamma = 0; gamma<4; gamma++){
       for(int delta = 0; delta<4; delta++){

              Kn_shear_aux  += partsys->g_[alpha][gamma]*
                            partsys->g_[beta][delta]*
                            partsys->stress[alpha][beta][i]*
                            partsys->stress[gamma][delta][i];;
       }
       }
       }
       }
       
        outfile << partsys->x[0][i] << " " //0
                << partsys->x[1][i] << " " //1
                << partsys->x[2][i] << " " //2
                << partsys->x[3][i] << " " //3
                << partsys->u[1][i] << " " //4
                << partsys->u[2][i] << " " //5
                << partsys->u[3][i] << " " //6
                << partsys->e[i]*hbarc << " " //7
                << partsys->p[i]*hbarc << " " //8
                << partsys->t[i]*hbarc << " " //9
                << partsys->d[i]    << " " //10
                << partsys->bulk[i]*hbarc << " " //11
                << partsys->charge_density[0][i]   << " " //12
                << partsys->charge_diffusion[0][1][i]   << " " //13
                << partsys->charge_diffusion[0][2][i]   << " " //14
                << partsys->charge_diffusion[0][3][i]   << " " //15
                << partsys->charge_density[1][i]   << " " //16
                << partsys->charge_diffusion[1][1][i]   << " " //17
                << partsys->charge_diffusion[1][2][i]   << " " //18
                << partsys->charge_diffusion[1][3][i]   << " " //19
                << partsys->shear[1][1][i]*hbarc << " " //20
                << partsys->shear[2][1][i]*hbarc << " " //21
                << partsys->shear[2][2][i]*hbarc << " " //22
                << partsys->shear[3][1][i]*hbarc << " " //23
                << partsys->shear[3][2][i]*hbarc << " " //24
                << partsys->shear[3][3][i]*hbarc << " " //25
                << sqrt(Kn_shear_aux) << " " //26
                << partsys->Kn_bulk[i] << " " //27
                << partsys->Kn_shear[i] << " " //28
                << partsys->Re_1_bulk[i] << " " //29
                << partsys->Re_1_shear[i] << " " //30
                << Ef0 << " " //31
                << Ef1 << " " //32
                << Ef2 << " " //33
                << Ef3 << " " //34
                << Bf0 << " " //35
                << Bf1 << " " //36
                << Bf2 << " " //37
                << Bf3 << " " //38
                << Es0 << " " //39
                << Es1 << " " //40
                << Es2 << " " //41
                << Es3 << " " //42
                << Bs0 << " " //43
                << Bs1 << " " //44
                << Bs2 << " " //45
                << Bs3 << " " //46
                << partsys->FF[1][0][i] << " " //47
                << partsys->FF[2][0][i] << " " //48
                << partsys->FF[3][0][i] << " " //49
                << partsys->FF[3][2][i] << " " //50
                << -partsys->FF[3][1][i] << " " //51
                << partsys->FF[2][1][i] << " " //52
                << partsys->FFs[1][0][i] << " " //53
                << partsys->FFs[2][0][i] << " " //54
                << partsys->FFs[3][0][i] << " " //55
                << partsys->FFs[3][2][i] << " " //56
                << -partsys->FFs[3][1][i] << " " //57
                << partsys->FFs[2][1][i] << " " //58
                << EdotE_f<<" " //59
                << EdotE_s<<" " //60
                << EdotE_t<<" " //61
                << BdotB_f<<" " //62
                << BdotB_s<<" " //63
                << BdotB_t<<" " //64
                << partsys->charge_density[3][i] << " " //65
                << partsys->charge_diffusion[3][1][i] << " " //66
                << partsys->charge_diffusion[3][2][i] << " " //67
                << partsys->charge_diffusion[3][3][i] << " " //68
                << partsys->chemical_potential[1][i] << " " //69
                << partsys->chemical_potential[3][i] << " " //70
                << partsys->chemical_potential[0][i]*hbarc << " " //71
                << partsys->s[i]/partsys->charge_density[0][i]; //72
        if(globals->transport_diagnostics_mode >= 1){
            outfile << " " << partsys->Kn_Vb[i]                 //73
                    << " " << partsys->Re_1_Vb[i]               //74
                    << " " << partsys->Kn_Ve[i]                 //75
                    << " " << partsys->Re_1_Ve[i]               //76
                    << " " << partsys->Kn_V5[i]                 //77
                    << " " << partsys->Re_1_V5[i]               //78
                    << " " << partsys->V_parallel_E[0][i]       //79
                    << " " << partsys->V_parallel_B[0][i]       //80
                    << " " << partsys->V_parallel_E[1][i]       //81
                    << " " << partsys->V_parallel_B[1][i]       //82
                    << " " << partsys->V_parallel_E[3][i]       //83
                    << " " << partsys->V_parallel_B[3][i];      //84
        }
        outfile << std::endl;
    }
    outfile.close(); 

/*double L = 10.;
    double N = 101.;
    double dx = 2.*L/double(N-1.);

    
    std::ofstream outfile1(globals->data_path+"/transversalxy_"+std::to_string(step)+".dat");

    
    for(int i = 0; i < N; i++){
    for(int j = 0; j < N; j++){
        double x1 = -L + i*dx;
        double x2 = -L + j*dx;
        double x3 = 0.;

        double a = 0;

        double EX_spec = 0., EY_spec = 0., Eeta_spec = 0.,
               BX_spec = 0., BY_spec = 0., Beta_spec = 0.,
               EX_fluid = 0., EY_fluid = 0., Eeta_fluid = 0.,
               BX_fluid = 0., BY_fluid = 0., Beta_fluid = 0.,
               EdotE_spec = 0., EdotE_fluid = 0., EdotE_total = 0.,
               BdotB_spec = 0., BdotB_fluid = 0., BdotB_total = 0.;

        double charge_density_q = 0.,
               u1 = 0.,
               u2 = 0.,
               u3 = 0.,
               V1 = 0., 
               V2 = 0.,
               V3 = 0.;

        double x0 = partsys->vecParticle[0]->x[0];

        int igrid = partsys->grid->getGridIndex(0, x1);
        int jgrid = partsys->grid->getGridIndex(1, x2);
        int kgrid = partsys->grid->getGridIndex(2, x3);

        for(int l = igrid - 1; l <= igrid + 1; l++){
        for(int m = jgrid - 1; m <= jgrid + 1; m++){
        for(int n = kgrid - 1; n <= kgrid + 1; n++){
            
        int i_grid = l + m*partsys->grid->ngrid[0] + n*partsys->grid->ngrid[0]*partsys->grid->ngrid[1];

        if(partsys->grid->grid_start_at_particle[i_grid] == -1) continue;

        for(int jj = partsys->grid->grid_start_at_particle[i_grid]; 
                jj <= partsys->grid->grid_end_at_particle[i_grid]; 
                jj++){

                int ijij = partsys->grid->particle_position_at_grid[jj];
                double  r1 = x1 - partsys->x[1][ijij],
                        r2 = x2 - partsys->x[2][ijij],
                        r3 = x3 - partsys->x[3][ijij],
                        k = kernel(r1, r2, r3, globals->hx);

                double Ef0 = partsys->E[0][ijij], 
                       Ef1 = partsys->E[1][ijij], 
                       Ef2 = partsys->E[2][ijij], 
                       Ef3 = partsys->E[3][ijij],
                       Es0 = partsys->Es[0][ijij], 
                       Es1 = partsys->Es[1][ijij], 
                       Es2 = partsys->Es[2][ijij], 
                       Es3 = partsys->Es[3][ijij];

                double Bf0 = partsys->B[0][ijij], 
                       Bf1 = partsys->B[1][ijij], 
                       Bf2 = partsys->B[2][ijij], 
                       Bf3 = partsys->B[3][ijij],
                       Bs0 = partsys->Bs[0][ijij], 
                       Bs1 = partsys->Bs[1][ijij], 
                       Bs2 = partsys->Bs[2][ijij], 
                       Bs3 = partsys->Bs[3][ijij];

                //x0 = x[0];
        
                a += partsys->nu[j]/partsys->d[j];

                double EdotE_f = Ef0*Ef0 - Ef1*Ef1 - Ef2*Ef2 - x0*x0*Ef3*Ef3,
                       EdotE_s = Es0*Es0 - Es1*Es1 - Es2*Es2 - x0*x0*Es3*Es3,
                       EdotE_t = (Es0+Ef0)*(Es0+Ef0) - (Es1+Ef1)*(Es1+Ef1) - (Es2+Ef2)*(Es2+Ef2) - x0*x0*(Es3+Ef3)*(Es3+Ef3),
                       BdotB_f = Bf0*Bf0 - Bf1*Bf1 - Bf2*Bf2 - x0*x0*Bf3*Bf3,
                       BdotB_s = Bs0*Bs0 - Bs1*Bs1 - Bs2*Bs2 - x0*x0*Bs3*Bs3,
                       BdotB_t = (Bs0+Bf0)*(Bs0+Bf0) - (Bs1+Bf1)*(Bs1+Bf1) - (Bs2+Bf2)*(Bs2+Bf2) - x0*x0*(Bs3+Bf3)*(Bs3+Bf3);

                EdotE_spec  += EdotE_s*k*partsys->nu[j]/partsys->d[j];
                EdotE_fluid += EdotE_f*k*partsys->nu[j]/partsys->d[j];
                EdotE_total += EdotE_t*k*partsys->nu[j]/partsys->d[j];

                BdotB_spec  += BdotB_s*k*partsys->nu[j]/partsys->d[j];
                BdotB_fluid += BdotB_f*k*partsys->nu[j]/partsys->d[j];
                BdotB_total += BdotB_t*k*partsys->nu[j]/partsys->d[j];
 
                EX_fluid   += partsys->FF[1][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                EY_fluid   += partsys->FF[2][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Eeta_fluid += partsys->FF[3][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BX_fluid   += partsys->FF[3][2][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BY_fluid   -= partsys->FF[3][1][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Beta_fluid += partsys->FF[2][1][ijij]*partsys->nu[j]/partsys->d[j]*k;

                EX_spec    += partsys->FFs[1][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                EY_spec    += partsys->FFs[2][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Eeta_spec  += partsys->FFs[3][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BX_spec    += partsys->FFs[3][2][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BY_spec    -= partsys->FFs[3][1][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Beta_spec  += partsys->FFs[2][1][ijij]*partsys->nu[j]/partsys->d[j]*k;

                charge_density_q += charge_density_q*k*partsys->nu[j]/partsys->d[j];
                u1 += partsys->u[1][ijij]*k*partsys->nu[j]/partsys->d[j];
                u2 += partsys->u[2][ijij]*k*partsys->nu[j]/partsys->d[j];
                u3 += partsys->u[3][ijij]*k*partsys->nu[j]/partsys->d[j];
                V1 += partsys->charge_diffusion[1][1][ijij]*k*partsys->nu[j]/partsys->d[j];
                V2 += partsys->charge_diffusion[1][2][ijij]*k*partsys->nu[j]/partsys->d[j];
                V3 += partsys->charge_diffusion[1][3][ijij]*k*partsys->nu[j]/partsys->d[j];

            }	
        }
        } 
        }

        outfile1<<x0<<" "
                <<x1<<" "
                <<x2<<" "
                <<x3<<" "
                <<charge_density_q/a<<" "
                <<u1/a<<" "
                <<u2/a<<" "
                <<u3/a<<" "
                <<V1/a<<" "
                <<V2/a<<" "
                <<V3/a<<" "
                <<EX_fluid/a<<" "
                <<EY_fluid/a<<" "
                <<Eeta_fluid/a<<" "
                <<BX_fluid/a<<" "
                <<BY_fluid/a<<" "   // 15
                <<Beta_fluid/a<<" " // 16
                <<EX_spec/a<<" "
                <<EY_spec/a<<" "
                <<Eeta_spec/a<<" "
                <<BX_spec/a<<" "
                <<BY_spec/a<<" "
                <<Beta_spec/a<<" "
                <<EdotE_fluid/a<<" "
                <<EdotE_spec/a<<" "
                <<EdotE_total/a<<" "
                <<BdotB_fluid/a<<" "
                <<BdotB_spec/a<<" "
                <<BdotB_total/a
                <<std::endl;
    }    
    }

    outfile1.close();

    std::ofstream outfile2(globals->data_path+"/transversalxz_"+std::to_string(step)+".dat");

    for(int i = 0; i < N; i++){
    for(int j = 0; j < N; j++){
        double x1 = -L + i*dx;
        double x3 = -L + j*dx;
        double x2 = 0.;

        double a = 0;

        double EX_spec = 0., EY_spec = 0., Eeta_spec = 0.,
               BX_spec = 0., BY_spec = 0., Beta_spec = 0.,
               EX_fluid = 0., EY_fluid = 0., Eeta_fluid = 0.,
               BX_fluid = 0., BY_fluid = 0., Beta_fluid = 0.,
               EdotE_spec = 0., EdotE_fluid = 0., EdotE_total = 0.,
               BdotB_spec = 0., BdotB_fluid = 0., BdotB_total = 0.;

        double charge_density_q = 0.,
               u1 = 0.,
               u2 = 0.,
               u3 = 0.,
               V1 = 0., 
               V2 = 0.,
               V3 = 0.;

        double x0 = partsys->vecParticle[0]->x[0];

        int igrid = partsys->grid->getGridIndex(0, x1);
        int jgrid = partsys->grid->getGridIndex(1, x2);
        int kgrid = partsys->grid->getGridIndex(2, x3);

        for(int l = igrid - 1; l <= igrid + 1; l++){
        for(int m = jgrid - 1; m <= jgrid + 1; m++){
        for(int n = kgrid - 1; n <= kgrid + 1; n++){
            
        int i_grid = l + m*partsys->grid->ngrid[0] + n*partsys->grid->ngrid[0]*partsys->grid->ngrid[1];

        if(partsys->grid->grid_start_at_particle[i_grid] == -1) continue;

        for(int jj = partsys->grid->grid_start_at_particle[i_grid]; 
                jj <= partsys->grid->grid_end_at_particle[i_grid]; 
                jj++){

                int ijij = partsys->grid->particle_position_at_grid[jj];
                double  r1 = x1 - partsys->x[1][ijij],
                        r2 = x2 - partsys->x[2][ijij],
                        r3 = x3 - partsys->x[3][ijij],
                        k = kernel(r1, r2, r3, globals->hx);

                double Ef0 = partsys->E[0][ijij], 
                       Ef1 = partsys->E[1][ijij], 
                       Ef2 = partsys->E[2][ijij], 
                       Ef3 = partsys->E[3][ijij],
                       Es0 = partsys->Es[0][ijij], 
                       Es1 = partsys->Es[1][ijij], 
                       Es2 = partsys->Es[2][ijij], 
                       Es3 = partsys->Es[3][ijij];

                double Bf0 = partsys->B[0][ijij], 
                       Bf1 = partsys->B[1][ijij], 
                       Bf2 = partsys->B[2][ijij], 
                       Bf3 = partsys->B[3][ijij],
                       Bs0 = partsys->Bs[0][ijij], 
                       Bs1 = partsys->Bs[1][ijij], 
                       Bs2 = partsys->Bs[2][ijij], 
                       Bs3 = partsys->Bs[3][ijij];

                //x0 = x[0];
        
                a += partsys->nu[j]/partsys->d[j];

                double EdotE_f = Ef0*Ef0 - Ef1*Ef1 - Ef2*Ef2 - x0*x0*Ef3*Ef3,
                       EdotE_s = Es0*Es0 - Es1*Es1 - Es2*Es2 - x0*x0*Es3*Es3,
                       EdotE_t = (Es0+Ef0)*(Es0+Ef0) - (Es1+Ef1)*(Es1+Ef1) - (Es2+Ef2)*(Es2+Ef2) - x0*x0*(Es3+Ef3)*(Es3+Ef3),
                       BdotB_f = Bf0*Bf0 - Bf1*Bf1 - Bf2*Bf2 - x0*x0*Bf3*Bf3,
                       BdotB_s = Bs0*Bs0 - Bs1*Bs1 - Bs2*Bs2 - x0*x0*Bs3*Bs3,
                       BdotB_t = (Bs0+Bf0)*(Bs0+Bf0) - (Bs1+Bf1)*(Bs1+Bf1) - (Bs2+Bf2)*(Bs2+Bf2) - x0*x0*(Bs3+Bf3)*(Bs3+Bf3);

                EdotE_spec  += EdotE_s*k*partsys->nu[j]/partsys->d[j];
                EdotE_fluid += EdotE_f*k*partsys->nu[j]/partsys->d[j];
                EdotE_total += EdotE_t*k*partsys->nu[j]/partsys->d[j];

                BdotB_spec  += BdotB_s*k*partsys->nu[j]/partsys->d[j];
                BdotB_fluid += BdotB_f*k*partsys->nu[j]/partsys->d[j];
                BdotB_total += BdotB_t*k*partsys->nu[j]/partsys->d[j];
 
                EX_fluid   += partsys->FF[1][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                EY_fluid   += partsys->FF[2][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Eeta_fluid += partsys->FF[3][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BX_fluid   += partsys->FF[3][2][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BY_fluid   -= partsys->FF[3][1][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Beta_fluid += partsys->FF[2][1][ijij]*partsys->nu[j]/partsys->d[j]*k;

                EX_spec    += partsys->FFs[1][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                EY_spec    += partsys->FFs[2][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Eeta_spec  += partsys->FFs[3][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BX_spec    += partsys->FFs[3][2][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BY_spec    -= partsys->FFs[3][1][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Beta_spec  += partsys->FFs[2][1][ijij]*partsys->nu[j]/partsys->d[j]*k;

                charge_density_q += charge_density_q*k*partsys->nu[j]/partsys->d[j];
                u1 += partsys->u[1][ijij]*k*partsys->nu[j]/partsys->d[j];
                u2 += partsys->u[2][ijij]*k*partsys->nu[j]/partsys->d[j];
                u3 += partsys->u[3][ijij]*k*partsys->nu[j]/partsys->d[j];
                V1 += partsys->charge_diffusion[1][1][ijij]*k*partsys->nu[j]/partsys->d[j];
                V2 += partsys->charge_diffusion[1][2][ijij]*k*partsys->nu[j]/partsys->d[j];
                V3 += partsys->charge_diffusion[1][3][ijij]*k*partsys->nu[j]/partsys->d[j];

            }	
        }
        } 
        }

        outfile2<<x0<<" "
                <<x1<<" "
                <<x2<<" "
                <<x3<<" "
                <<charge_density_q/a<<" "
                <<u1/a<<" "
                <<u2/a<<" "
                <<u3/a<<" "
                <<V1/a<<" "
                <<V2/a<<" "
                <<V3/a<<" "
                <<EX_fluid/a<<" "
                <<EY_fluid/a<<" "
                <<Eeta_fluid/a<<" "
                <<BX_fluid/a<<" "
                <<BY_fluid/a<<" "   // 15
                <<Beta_fluid/a<<" " // 16
                <<EX_spec/a<<" "
                <<EY_spec/a<<" "
                <<Eeta_spec/a<<" "
                <<BX_spec/a<<" "
                <<BY_spec/a<<" "
                <<Beta_spec/a<<" "
                <<EdotE_fluid/a<<" "
                <<EdotE_spec/a<<" "
                <<EdotE_total/a<<" "
                <<BdotB_fluid/a<<" "
                <<BdotB_spec/a<<" "
                <<BdotB_total/a
                <<std::endl;
    }    
    }

    outfile2.close();

    std::ofstream outfile3(globals->data_path+"/transversalyz_"+std::to_string(step)+".dat");

    for(int i = 0; i < N; i++){
    for(int j = 0; j < N; j++){
        double x2 = -L + i*dx;
        double x3 = -L + j*dx;
        double x1 = 0.;

        double a = 0;

        double EX_spec = 0., EY_spec = 0., Eeta_spec = 0.,
               BX_spec = 0., BY_spec = 0., Beta_spec = 0.,
               EX_fluid = 0., EY_fluid = 0., Eeta_fluid = 0.,
               BX_fluid = 0., BY_fluid = 0., Beta_fluid = 0.,
               EdotE_spec = 0., EdotE_fluid = 0., EdotE_total = 0.,
               BdotB_spec = 0., BdotB_fluid = 0., BdotB_total = 0.;

        double charge_density_q = 0.,
               u1 = 0.,
               u2 = 0.,
               u3 = 0.,
               V1 = 0., 
               V2 = 0.,
               V3 = 0.;

        double x0 = partsys->vecParticle[0]->x[0];

        int igrid = partsys->grid->getGridIndex(0, x1);
        int jgrid = partsys->grid->getGridIndex(1, x2);
        int kgrid = partsys->grid->getGridIndex(2, x3);

        for(int l = igrid - 1; l <= igrid + 1; l++){
        for(int m = jgrid - 1; m <= jgrid + 1; m++){
        for(int n = kgrid - 1; n <= kgrid + 1; n++){
            
        int i_grid = l + m*partsys->grid->ngrid[0] + n*partsys->grid->ngrid[0]*partsys->grid->ngrid[1];

        if(partsys->grid->grid_start_at_particle[i_grid] == -1) continue;

        for(int jj = partsys->grid->grid_start_at_particle[i_grid]; 
                jj <= partsys->grid->grid_end_at_particle[i_grid]; 
                jj++){

                int ijij = partsys->grid->particle_position_at_grid[jj];
                double  r1 = x1 - partsys->x[1][ijij],
                        r2 = x2 - partsys->x[2][ijij],
                        r3 = x3 - partsys->x[3][ijij],
                        k = kernel(r1, r2, r3, globals->hx);

                double Ef0 = partsys->E[0][ijij], 
                       Ef1 = partsys->E[1][ijij], 
                       Ef2 = partsys->E[2][ijij], 
                       Ef3 = partsys->E[3][ijij],
                       Es0 = partsys->Es[0][ijij], 
                       Es1 = partsys->Es[1][ijij], 
                       Es2 = partsys->Es[2][ijij], 
                       Es3 = partsys->Es[3][ijij];

                double Bf0 = partsys->B[0][ijij], 
                       Bf1 = partsys->B[1][ijij], 
                       Bf2 = partsys->B[2][ijij], 
                       Bf3 = partsys->B[3][ijij],
                       Bs0 = partsys->Bs[0][ijij], 
                       Bs1 = partsys->Bs[1][ijij], 
                       Bs2 = partsys->Bs[2][ijij], 
                       Bs3 = partsys->Bs[3][ijij];

                //x0 = x[0];
        
                a += partsys->nu[j]/partsys->d[j];

                double EdotE_f = Ef0*Ef0 - Ef1*Ef1 - Ef2*Ef2 - x0*x0*Ef3*Ef3,
                       EdotE_s = Es0*Es0 - Es1*Es1 - Es2*Es2 - x0*x0*Es3*Es3,
                       EdotE_t = (Es0+Ef0)*(Es0+Ef0) - (Es1+Ef1)*(Es1+Ef1) - (Es2+Ef2)*(Es2+Ef2) - x0*x0*(Es3+Ef3)*(Es3+Ef3),
                       BdotB_f = Bf0*Bf0 - Bf1*Bf1 - Bf2*Bf2 - x0*x0*Bf3*Bf3,
                       BdotB_s = Bs0*Bs0 - Bs1*Bs1 - Bs2*Bs2 - x0*x0*Bs3*Bs3,
                       BdotB_t = (Bs0+Bf0)*(Bs0+Bf0) - (Bs1+Bf1)*(Bs1+Bf1) - (Bs2+Bf2)*(Bs2+Bf2) - x0*x0*(Bs3+Bf3)*(Bs3+Bf3);

                EdotE_spec  += EdotE_s*k*partsys->nu[j]/partsys->d[j];
                EdotE_fluid += EdotE_f*k*partsys->nu[j]/partsys->d[j];
                EdotE_total += EdotE_t*k*partsys->nu[j]/partsys->d[j];

                BdotB_spec  += BdotB_s*k*partsys->nu[j]/partsys->d[j];
                BdotB_fluid += BdotB_f*k*partsys->nu[j]/partsys->d[j];
                BdotB_total += BdotB_t*k*partsys->nu[j]/partsys->d[j];
 
                EX_fluid   += partsys->FF[1][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                EY_fluid   += partsys->FF[2][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Eeta_fluid += partsys->FF[3][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BX_fluid   += partsys->FF[3][2][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BY_fluid   -= partsys->FF[3][1][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Beta_fluid += partsys->FF[2][1][ijij]*partsys->nu[j]/partsys->d[j]*k;

                EX_spec    += partsys->FFs[1][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                EY_spec    += partsys->FFs[2][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Eeta_spec  += partsys->FFs[3][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BX_spec    += partsys->FFs[3][2][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BY_spec    -= partsys->FFs[3][1][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Beta_spec  += partsys->FFs[2][1][ijij]*partsys->nu[j]/partsys->d[j]*k;

                charge_density_q += charge_density_q*k*partsys->nu[j]/partsys->d[j];
                u1 += partsys->u[1][ijij]*k*partsys->nu[j]/partsys->d[j];
                u2 += partsys->u[2][ijij]*k*partsys->nu[j]/partsys->d[j];
                u3 += partsys->u[3][ijij]*k*partsys->nu[j]/partsys->d[j];
                V1 += partsys->charge_diffusion[1][1][ijij]*k*partsys->nu[j]/partsys->d[j];
                V2 += partsys->charge_diffusion[1][2][ijij]*k*partsys->nu[j]/partsys->d[j];
                V3 += partsys->charge_diffusion[1][3][ijij]*k*partsys->nu[j]/partsys->d[j];

            }	
        }
        } 
        }

        outfile3<<x0<<" "
                <<x1<<" "
                <<x2<<" "
                <<x3<<" "
                <<charge_density_q/a<<" "
                <<u1/a<<" "
                <<u2/a<<" "
                <<u3/a<<" "
                <<V1/a<<" "
                <<V2/a<<" "
                <<V3/a<<" "
                <<EX_fluid/a<<" "
                <<EY_fluid/a<<" "
                <<Eeta_fluid/a<<" "
                <<BX_fluid/a<<" "
                <<BY_fluid/a<<" "   // 15
                <<Beta_fluid/a<<" " // 16
                <<EX_spec/a<<" "
                <<EY_spec/a<<" "
                <<Eeta_spec/a<<" "
                <<BX_spec/a<<" "
                <<BY_spec/a<<" "
                <<Beta_spec/a<<" "
                <<EdotE_fluid/a<<" "
                <<EdotE_spec/a<<" "
                <<EdotE_total/a<<" "
                <<BdotB_fluid/a<<" "
                <<BdotB_spec/a<<" "
                <<BdotB_total/a
                <<std::endl;
    }    
    }

    outfile3.close();*/

}



Simulation::~Simulation(){
    delete partsys;
    //delete eos;
    delete sw;
}


    /*double L = 10.;
    double N = 101.;
    double dx = 2.*L/double(N-1.);

    
    std::ofstream outfile1(globals->data_path+"/transversalxy_"+std::to_string(step)+".dat");

    for(int i = 0; i < N; i++){
    for(int j = 0; j < N; j++){
        double x1 = -L + i*dx;
        double x2 = -L + j*dx;
        double x3 = 0.;

        double EX_spec = 0., EY_spec = 0., Eeta_spec = 0.,
               BX_spec = 0., BY_spec = 0., Beta_spec = 0.,
               EX_fluid = 0., EY_fluid = 0., Eeta_fluid = 0.,
               BX_fluid = 0., BY_fluid = 0., Beta_fluid = 0.,
               EdotE_spec = 0., EdotE_fluid = 0., EdotE_total = 0.,
               BdotB_spec = 0., BdotB_fluid = 0., BdotB_total = 0.;

        double charge_density_q = 0.,
               u1 = 0.,
               u2 = 0.,
               u3 = 0.,
               V1 = 0., 
               V2 = 0.,
               V3 = 0.;

        double x0 = partsys->vecParticle[0]->x[0];

        int igrid = partsys->getGridx1(x1);
        int jgrid = partsys->getGridx2(x2);
        int kgrid = partsys->getGridx3(x3);

        for(int l = igrid - 1; l <= igrid + 1; l++){
        for(int m = jgrid - 1; m <= jgrid + 1; m++){
        for(int n = kgrid - 1; n <= kgrid + 1; n++){
            
            if(partsys->vecGrid[l + m*partsys->ngrid1 + n*partsys->ngrid1*partsys->ngrid2]->start_part == -1) continue;

            for(int jj = partsys->vecGrid[l + m*partsys->ngrid1 + n*partsys->ngrid1*partsys->ngrid2]->start_part;
                    jj <= partsys->vecGrid[l + m*partsys->ngrid1 + n*partsys->ngrid1*partsys->ngrid2]->final_part;
                    jj++){

                Particle* part_j = partsys->vecParticle[partsys->part_number[jj]];
                int ijij = partsys->part_number[jj];
                double  r1 = x1 - partsys->vecParticle[ijij]->x[1],
                        r2 = x2 - partsys->vecParticle[ijij]->x[2],
                        r3 = x3 - partsys->vecParticle[ijij]->x[3],
                        k = kernel(r1, r2, r3, globals->hx, globals->hy, globals->heta);

                double Ef0 = E[0], 
                       Ef1 = E[1], 
                       Ef2 = E[2], 
                       Ef3 = E[3],
                       Es0 = Es[0], 
                       Es1 = Es[1], 
                       Es2 = Es[2], 
                       Es3 = Es[3];

                double Bf0 = B[0], 
                       Bf1 = B[1], 
                       Bf2 = B[2], 
                       Bf3 = B[3],
                       Bs0 = Bs[0], 
                       Bs1 = Bs[1], 
                       Bs2 = Bs[2], 
                       Bs3 = Bs[3];
        
                double EdotE_f = Ef0*Ef0 - Ef1*Ef1 - Ef2*Ef2 - x0*x0*Ef3*Ef3,
                       EdotE_s = Es0*Es0 - Es1*Es1 - Es2*Es2 - x0*x0*Es3*Es3,
                       EdotE_t = (Es0+Ef0)*(Es0+Ef0) - (Es1+Ef1)*(Es1+Ef1) - (Es2+Ef2)*(Es2+Ef2) - x0*x0*(Es3+Ef3)*(Es3+Ef3),
                       BdotB_f = Bf0*Bf0 - Bf1*Bf1 - Bf2*Bf2 - x0*x0*Bf3*Bf3,
                       BdotB_s = Bs0*Bs0 - Bs1*Bs1 - Bs2*Bs2 - x0*x0*Bs3*Bs3,
                       BdotB_t = (Bs0+Bf0)*(Bs0+Bf0) - (Bs1+Bf1)*(Bs1+Bf1) - (Bs2+Bf2)*(Bs2+Bf2) - x0*x0*(Bs3+Bf3)*(Bs3+Bf3);

                EdotE_spec  += EdotE_s*k*partsys->nu[j]/partsys->d[j];
                EdotE_fluid += EdotE_f*k*partsys->nu[j]/partsys->d[j];
                EdotE_total += EdotE_t*k*partsys->nu[j]/partsys->d[j];

                BdotB_spec  += BdotB_s*k*partsys->nu[j]/partsys->d[j];
                BdotB_fluid += BdotB_f*k*partsys->nu[j]/partsys->d[j];
                BdotB_total += BdotB_t*k*partsys->nu[j]/partsys->d[j];
 
                EX_fluid   += partsys->FF[1][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                EY_fluid   += partsys->FF[2][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Eeta_fluid += partsys->FF[3][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BX_fluid   += partsys->FF[3][2][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BY_fluid   -= partsys->FF[3][1][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Beta_fluid += partsys->FF[2][1][ijij]*partsys->nu[j]/partsys->d[j]*k;

                EX_spec    += partsys->FFs[1][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                EY_spec    += partsys->FFs[2][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Eeta_spec  += partsys->FFs[3][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BX_spec    += partsys->FFs[3][2][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BY_spec    -= partsys->FFs[3][1][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Beta_spec  += partsys->FFs[2][1][ijij]*partsys->nu[j]/partsys->d[j]*k;

                charge_density_q += charge_density_q*k*partsys->nu[j]/partsys->d[j];
                u1 += u[1]*k*partsys->nu[j]/partsys->d[j];
                u2 += u[2]*k*partsys->nu[j]/partsys->d[j];
                u3 += u[3]*k*partsys->nu[j]/partsys->d[j];
                V1 += charge_diffusion_q[1]*k*partsys->nu[j]/partsys->d[j];
                V2 += charge_diffusion_q[2]*k*partsys->nu[j]/partsys->d[j];
                V3 += charge_diffusion_q[3]*k*partsys->nu[j]/partsys->d[j];

            }	
        }
        } 
        }

        outfile1<<x0<<" "
                <<x1<<" "
                <<x2<<" "
                <<x3<<" "
                <<charge_density_q<<" "
                <<u1<<" "
                <<u2<<" "
                <<u3<<" "
                <<V1<<" "
                <<V2<<" "
                <<V3<<" "
                <<EX_fluid<<" "
                <<EY_fluid<<" "
                <<Eeta_fluid<<" "
                <<BX_fluid<<" "
                <<BY_fluid<<" "   // 15
                <<Beta_fluid<<" " // 16
                <<EX_spec<<" "
                <<EY_spec<<" "
                <<Eeta_spec<<" "
                <<BX_spec<<" "
                <<BY_spec<<" "
                <<Beta_spec<<" "
                <<EdotE_fluid<<" "
                <<EdotE_spec<<" "
                <<EdotE_total<<" "
                <<BdotB_fluid<<" "
                <<BdotB_spec<<" "
                <<BdotB_total
                <<std::endl;
    }    
    }

    outfile1.close();

    std::ofstream outfile2(globals->data_path+"/transversalxz_"+std::to_string(step)+".dat");

    for(int i = 0; i < N; i++){
    for(int j = 0; j < N; j++){
        double x1 = -L + i*dx;
        double x3 = -L + j*dx;
        double x2 = 0.;

        double EX_spec = 0., EY_spec = 0., Eeta_spec = 0.,
               BX_spec = 0., BY_spec = 0., Beta_spec = 0.,
               EX_fluid = 0., EY_fluid = 0., Eeta_fluid = 0.,
               BX_fluid = 0., BY_fluid = 0., Beta_fluid = 0.,
               EdotE_spec = 0., EdotE_fluid = 0., EdotE_total = 0.,
               BdotB_spec = 0., BdotB_fluid = 0., BdotB_total = 0.;

        double charge_density_q = 0.,
               u1 = 0.,
               u2 = 0.,
               u3 = 0.,
               V1 = 0., 
               V2 = 0.,
               V3 = 0.;

        double x0 = partsys->vecParticle[0]->x[0];

        int igrid = partsys->getGridx1(x1);
        int jgrid = partsys->getGridx2(x2);
        int kgrid = partsys->getGridx3(x3);

       //std::cout<<" igrid = "<<igrid<<" jgrid = "<<jgrid<<" kgrid = "<<kgrid<<std::endl;
       //std::cout<<" ngrid1 = "<<partsys->ngrid1<<" ngrid2 = "<<partsys->ngrid2<<" ngrid3 = "<<partsys->ngrid3<<std::endl;

        for(int l = igrid - 1; l <= igrid + 1; l++){
        for(int m = jgrid - 1; m <= jgrid + 1; m++){
        for(int n = kgrid - 1; n <= kgrid + 1; n++){
            
            if(partsys->vecGrid[l + m*partsys->ngrid1 + n*partsys->ngrid1*partsys->ngrid2]->start_part == -1) continue;

            for(int jj = partsys->vecGrid[l + m*partsys->ngrid1 + n*partsys->ngrid1*partsys->ngrid2]->start_part;
                    jj <= partsys->vecGrid[l + m*partsys->ngrid1 + n*partsys->ngrid1*partsys->ngrid2]->final_part;
                    jj++){

                Particle* part_j = partsys->vecParticle[partsys->part_number[jj]];
                int ijij = partsys->part_number[jj];
                double  r1 = x1 - partsys->vecParticle[ijij]->x[1],
                        r2 = x2 - partsys->vecParticle[ijij]->x[2],
                        r3 = x3 - partsys->vecParticle[ijij]->x[3],
                        k = kernel(r1, r2, r3, globals->hx, globals->hy, globals->heta);

                double Ef0 = E[0], 
                       Ef1 = E[1], 
                       Ef2 = E[2], 
                       Ef3 = E[3],
                       Es0 = Es[0], 
                       Es1 = Es[1], 
                       Es2 = Es[2], 
                       Es3 = Es[3];

                double Bf0 = B[0], 
                       Bf1 = B[1], 
                       Bf2 = B[2], 
                       Bf3 = B[3],
                       Bs0 = Bs[0], 
                       Bs1 = Bs[1], 
                       Bs2 = Bs[2], 
                       Bs3 = Bs[3];

                //x0 = x[0];
        

                double EdotE_f = Ef0*Ef0 - Ef1*Ef1 - Ef2*Ef2 - x0*x0*Ef3*Ef3,
                       EdotE_s = Es0*Es0 - Es1*Es1 - Es2*Es2 - x0*x0*Es3*Es3,
                       EdotE_t = (Es0+Ef0)*(Es0+Ef0) - (Es1+Ef1)*(Es1+Ef1) - (Es2+Ef2)*(Es2+Ef2) - x0*x0*(Es3+Ef3)*(Es3+Ef3),
                       BdotB_f = Bf0*Bf0 - Bf1*Bf1 - Bf2*Bf2 - x0*x0*Bf3*Bf3,
                       BdotB_s = Bs0*Bs0 - Bs1*Bs1 - Bs2*Bs2 - x0*x0*Bs3*Bs3,
                       BdotB_t = (Bs0+Bf0)*(Bs0+Bf0) - (Bs1+Bf1)*(Bs1+Bf1) - (Bs2+Bf2)*(Bs2+Bf2) - x0*x0*(Bs3+Bf3)*(Bs3+Bf3);

                EdotE_spec  += EdotE_s*k*partsys->nu[j]/partsys->d[j];
                EdotE_fluid += EdotE_f*k*partsys->nu[j]/partsys->d[j];
                EdotE_total += EdotE_t*k*partsys->nu[j]/partsys->d[j];

                BdotB_spec  += BdotB_s*k*partsys->nu[j]/partsys->d[j];
                BdotB_fluid += BdotB_f*k*partsys->nu[j]/partsys->d[j];
                BdotB_total += BdotB_t*k*partsys->nu[j]/partsys->d[j];
 
                EX_fluid   += partsys->FF[1][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                EY_fluid   += partsys->FF[2][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Eeta_fluid += partsys->FF[3][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BX_fluid   += partsys->FF[3][2][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BY_fluid   -= partsys->FF[3][1][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Beta_fluid += partsys->FF[2][1][ijij]*partsys->nu[j]/partsys->d[j]*k;

                EX_spec    += partsys->FFs[1][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                EY_spec    += partsys->FFs[2][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Eeta_spec  += partsys->FFs[3][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BX_spec    += partsys->FFs[3][2][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BY_spec    -= partsys->FFs[3][1][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Beta_spec  += partsys->FFs[2][1][ijij]*partsys->nu[j]/partsys->d[j]*k;

                charge_density_q += charge_density_q*k*partsys->nu[j]/partsys->d[j];
                u1 += u[1]*k*partsys->nu[j]/partsys->d[j];
                u2 += u[2]*k*partsys->nu[j]/partsys->d[j];
                u3 += u[3]*k*partsys->nu[j]/partsys->d[j];
                V1 += charge_diffusion_q[1]*k*partsys->nu[j]/partsys->d[j];
                V2 += charge_diffusion_q[2]*k*partsys->nu[j]/partsys->d[j];
                V3 += charge_diffusion_q[3]*k*partsys->nu[j]/partsys->d[j];

            }	
        }
        } 
        }

        outfile2<<x0<<" "
                <<x1<<" "
                <<x2<<" "
                <<x3<<" "
                <<charge_density_q<<" "
                <<u1<<" "
                <<u2<<" "
                <<u3<<" "
                <<V1<<" "
                <<V2<<" "
                <<V3<<" "
                <<EX_fluid<<" "
                <<EY_fluid<<" "
                <<Eeta_fluid<<" "
                <<BX_fluid<<" "
                <<BY_fluid<<" "
                <<Beta_fluid<<" "
                <<EX_spec<<" "
                <<EY_spec<<" "
                <<Eeta_spec<<" "
                <<BX_spec<<" "
                <<BY_spec<<" "
                <<Beta_spec<<" "
                <<EdotE_fluid<<" "
                <<EdotE_spec<<" "
                <<EdotE_total<<" "
                <<BdotB_fluid<<" "
                <<BdotB_spec<<" "
                <<BdotB_total
                <<std::endl;
    }    
    }

    outfile2.close();

    std::ofstream outfile3(globals->data_path+"/transversalyz_"+std::to_string(step)+".dat");

    for(int i = 0; i < N; i++){
    for(int j = 0; j < N; j++){
        double x2 = -L + i*dx;
        double x3 = -L + j*dx;
        double x1 = 0.;

        double EX_spec = 0., EY_spec = 0., Eeta_spec = 0.,
               BX_spec = 0., BY_spec = 0., Beta_spec = 0.,
               EX_fluid = 0., EY_fluid = 0., Eeta_fluid = 0.,
               BX_fluid = 0., BY_fluid = 0., Beta_fluid = 0.,
               EdotE_spec = 0., EdotE_fluid = 0., EdotE_total = 0.,
               BdotB_spec = 0., BdotB_fluid = 0., BdotB_total = 0.;

        double charge_density_q = 0.,
               u1 = 0.,
               u2 = 0.,
               u3 = 0.,
               V1 = 0., 
               V2 = 0.,
               V3 = 0.;

        double x0 = partsys->vecParticle[0]->x[0];

        int igrid = partsys->getGridx1(x1);
        int jgrid = partsys->getGridx2(x2);
        int kgrid = partsys->getGridx3(x3);

        for(int l = igrid - 1; l <= igrid + 1; l++){
        for(int m = jgrid - 1; m <= jgrid + 1; m++){
        for(int n = kgrid - 1; n <= kgrid + 1; n++){
            
            if(partsys->vecGrid[l + m*partsys->ngrid1 + n*partsys->ngrid1*partsys->ngrid2]->start_part == -1) continue;

            for(int jj = partsys->vecGrid[l + m*partsys->ngrid1 + n*partsys->ngrid1*partsys->ngrid2]->start_part;
                    jj <= partsys->vecGrid[l + m*partsys->ngrid1 + n*partsys->ngrid1*partsys->ngrid2]->final_part;
                    jj++){

                Particle* part_j = partsys->vecParticle[partsys->part_number[jj]];
                int ijij = partsys->part_number[jj];
                double  r1 = x1 - partsys->vecParticle[ijij]->x[1],
                        r2 = x2 - partsys->vecParticle[ijij]->x[2],
                        r3 = x3 - partsys->vecParticle[ijij]->x[3],
                        k = kernel(r1, r2, r3, globals->hx, globals->hy, globals->heta);

                double Ef0 = E[0], 
                       Ef1 = E[1], 
                       Ef2 = E[2], 
                       Ef3 = E[3],
                       Es0 = Es[0], 
                       Es1 = Es[1], 
                       Es2 = Es[2], 
                       Es3 = Es[3];

                double Bf0 = B[0], 
                       Bf1 = B[1], 
                       Bf2 = B[2], 
                       Bf3 = B[3],
                       Bs0 = Bs[0], 
                       Bs1 = Bs[1], 
                       Bs2 = Bs[2], 
                       Bs3 = Bs[3];

                //x0 = x[0];
        

                double EdotE_f = Ef0*Ef0 - Ef1*Ef1 - Ef2*Ef2 - x0*x0*Ef3*Ef3,
                       EdotE_s = Es0*Es0 - Es1*Es1 - Es2*Es2 - x0*x0*Es3*Es3,
                       EdotE_t = (Es0+Ef0)*(Es0+Ef0) - (Es1+Ef1)*(Es1+Ef1) - (Es2+Ef2)*(Es2+Ef2) - x0*x0*(Es3+Ef3)*(Es3+Ef3),
                       BdotB_f = Bf0*Bf0 - Bf1*Bf1 - Bf2*Bf2 - x0*x0*Bf3*Bf3,
                       BdotB_s = Bs0*Bs0 - Bs1*Bs1 - Bs2*Bs2 - x0*x0*Bs3*Bs3,
                       BdotB_t = (Bs0+Bf0)*(Bs0+Bf0) - (Bs1+Bf1)*(Bs1+Bf1) - (Bs2+Bf2)*(Bs2+Bf2) - x0*x0*(Bs3+Bf3)*(Bs3+Bf3);

                EdotE_spec  += EdotE_s*k*partsys->nu[j]/partsys->d[j];
                EdotE_fluid += EdotE_f*k*partsys->nu[j]/partsys->d[j];
                EdotE_total += EdotE_t*k*partsys->nu[j]/partsys->d[j];

                BdotB_spec  += BdotB_s*k*partsys->nu[j]/partsys->d[j];
                BdotB_fluid += BdotB_f*k*partsys->nu[j]/partsys->d[j];
                BdotB_total += BdotB_t*k*partsys->nu[j]/partsys->d[j];
 
                EX_fluid   += partsys->FF[1][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                EY_fluid   += partsys->FF[2][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Eeta_fluid += partsys->FF[3][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BX_fluid   += partsys->FF[3][2][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BY_fluid   -= partsys->FF[3][1][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Beta_fluid += partsys->FF[2][1][ijij]*partsys->nu[j]/partsys->d[j]*k;

                EX_spec    += partsys->FFs[1][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                EY_spec    += partsys->FFs[2][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Eeta_spec  += partsys->FFs[3][0][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BX_spec    += partsys->FFs[3][2][ijij]*partsys->nu[j]/partsys->d[j]*k;
                BY_spec    -= partsys->FFs[3][1][ijij]*partsys->nu[j]/partsys->d[j]*k;
                Beta_spec  += partsys->FFs[2][1][ijij]*partsys->nu[j]/partsys->d[j]*k;

                charge_density_q += charge_density_q*k*partsys->nu[j]/partsys->d[j];
                u1 += u[1]*k*partsys->nu[j]/partsys->d[j];
                u2 += u[2]*k*partsys->nu[j]/partsys->d[j];
                u3 += u[3]*k*partsys->nu[j]/partsys->d[j];
                V1 += charge_diffusion_q[1]*k*partsys->nu[j]/partsys->d[j];
                V2 += charge_diffusion_q[2]*k*partsys->nu[j]/partsys->d[j];
                V3 += charge_diffusion_q[3]*k*partsys->nu[j]/partsys->d[j];

            }	
        }
        } 
        }

        outfile3<<x0<<" "
                <<x1<<" "
                <<x2<<" "
                <<x3<<" "
                <<charge_density_q<<" "
                <<u1<<" "
                <<u2<<" "
                <<u3<<" "
                <<V1<<" "
                <<V2<<" "
                <<V3<<" "
                <<EX_fluid<<" "
                <<EY_fluid<<" "
                <<Eeta_fluid<<" "
                <<BX_fluid<<" "
                <<BY_fluid<<" "
                <<Beta_fluid<<" "
                <<EX_spec<<" "
                <<EY_spec<<" "
                <<Eeta_spec<<" "
                <<BX_spec<<" "
                <<BY_spec<<" "
                <<Beta_spec<<" "
                <<EdotE_fluid<<" "
                <<EdotE_spec<<" "
                <<EdotE_total<<" "
                <<BdotB_fluid<<" "
                <<BdotB_spec<<" "
                <<BdotB_total
                <<std::endl;
    }    
    }

    outfile3.close();*/
