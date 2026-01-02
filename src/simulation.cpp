#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>


#include "simulation.hpp"
#include "particle.hpp"
#include "kernel.hpp"

Simulation::Simulation(
    Globals* globals_, EOS *eos_, ParticleSystem* partsys_
    ){
    globals = globals_;
    eos = eos_;
    partsys = partsys_;
};

Simulation::Simulation(
    Globals* globals_, EOS *eos_, Freezeout* fo_, ParticleSystem* partsys_
    ){
    globals = globals_;
    eos = eos_;
    fo = fo_;
    partsys = partsys_;
};

void Simulation::evolve(){
    double time = globals->initial_time;
    int step = 0;
    
    // FILE TO SAVE SOME QUANTITIES
    std::ofstream outfile(globals->data_path+"/evolution.dat");

    double f10t = 0, f20t = 0, f30t = 0,
           f21t = 0, f31t = 0, f32t = 0,
           f10s = 0, f20s = 0, f30s = 0,
           f21s = 0, f31s = 0, f32s = 0;

    double ee1= 0, ee2= 0, ee3= 0,
           bb1= 0, bb2= 0, bb3= 0;

    double jx= 0, jy= 0, jz= 0, j_j= 0;

    double stress = 0, vorticity = 0;


    if(globals->freezeout >= 1){
        do{
            partsys->getValues2(0.,0.,0., &ee1, &ee2, &ee3, &bb1, &bb2, &bb3);

            partsys->getValues3(time, 
                                &f10t, &f20t, &f30t, 
                                &f21t, &f31t, &f32t, 
                                &f10s, &f20s, &f30s, 
                                &f21s, &f31s, &f32s);

            partsys->getValues4(&jx, &jy, &jz, &j_j);

            partsys->getValues5(&stress, &vorticity);

            partsys->ConservedCharge(time);
            
            std::cout<<"Freeze-Out Particles: "<<fo->nf<<" from "<<partsys->vecParticle.size()
                     <<" | Nb = "<<partsys->Nb_charge
                     <<" | Vb = "<<partsys->Vb_charge
                     <<" | Ne = "<<partsys->Ne_charge
                     <<" | Ve = "<<partsys->Ve_charge
                     <<" | Ns = "<<partsys->Ns_charge
                     <<" | Vs = "<<partsys->Vs_charge
                     <<" | N5 = "<<partsys->N5_charge
                     <<" | V5 = "<<partsys->V5_charge
                     <<" | S = "<<partsys->S  
                     <<" | E = "<<partsys->E_
                     <<" | Ns = "<<partsys->Nspecific  
                     <<" | tmax = "<<partsys->tmax*hbarc
                     <<" | emax = "<<partsys->emax*hbarc
                     <<" at time "<<time<<" fm and step "<<step<<std::endl;

              outfile<<time<<" "                        // 0 - Time
                   <<partsys->Nb_charge<<" "            // 1 - Total Baryon Charge
                   <<partsys->Vb_charge<<" "            // 2 - Total Baryon Diffusion
                   <<partsys->Ne_charge<<" "            // 3 - Total Electric Charge
                   <<partsys->Ve_charge<<" "            // 4 - Total Electric Diffusion
                   <<partsys->Ns_charge<<" "            // 5 - Total Strange Charge
                   <<partsys->Vs_charge<<" "            // 6 - Total Strange Diffusion
                   <<partsys->N5_charge<<" "            // 7 - Total Axial Charge
                   <<partsys->V5_charge<<" "            // 8 - Total Axial Diffusion
                   <<partsys->S<<" "                    // 9 - Total Entropy
                   <<partsys->E_<<" "                   // 10 - Total Energy
                   <<f10t<<" "                          // 11 - Ex total
                   <<f20t<<" "                          // 12 - Ey total
                   <<f30t<<" "                          // 13 - Ez total
                   <<f21t<<" "                          // 14 - Bz total
                   <<f31t<<" "                          // 15 - (-By) total
                   <<f32t<<" "                          // 16 - Bx total
                   <<f10s<<" "                          // 17 - Ex spec
                   <<f20s<<" "                          // 18 - Ey spec
                   <<f30s<<" "                          // 19 - Ez spec
                   <<f21s<<" "                          // 20 - Bz spec
                   <<f31s<<" "                          // 21 - (-By) spec
                   <<f32s<<" "                          // 22 - Bx spec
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
                   <<vorticity<<" "                     // 33 - vorticity
                   <<stress<<" "                     // 34 - vorticity2
                   <<partsys->Nspecific<<" " // 35 - Total Specific Charge
                   <<partsys->tmax*hbarc<<" "
                   <<partsys->emax*hbarc<<std::endl;    

            if(globals->save_evolution == 1){
                if(step % (globals->save_evolution_step) == 0){
                    exportData(step);
                }
            }

            partsys->evolve(time);
            step++;
            time += globals->time_step;
            if(time > globals->final_time) break;
        }while(fo->nf < partsys->vecParticle.size());
        fo->FreezeoutExport();
        std::cout<<"Freeze-Out Particles: "<<fo->nf<<" from "<<partsys->vecParticle.size()<<" at time "<<(time)<<" fm "<<std::endl;
        std::cout<<"################################################################"<<std::endl;
        std::cout<<"All fluid did Freezeout \\^._.^(  )ƨ "<<std::endl;
    } else {
        do{
            if(globals->save_evolution == 1){
                if(step % (globals->save_evolution_step) == 0)

                    exportData(step);
            }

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
    
    for(int i = 0; i < partsys->vecParticle.size(); i++){

        double e = partsys->vecParticle[i]->e,
               nb = partsys->vecParticle[i]->nb,
               x0 = partsys->vecParticle[i]->x[0];

        double Ef0 = partsys->vecParticle[i]->E[0],
               Ef1 = partsys->vecParticle[i]->E[1],
               Ef2 = partsys->vecParticle[i]->E[2],
               Ef3 = partsys->vecParticle[i]->E[3],
               Es0 = partsys->vecParticle[i]->Es[0],
               Es1 = partsys->vecParticle[i]->Es[1],
               Es2 = partsys->vecParticle[i]->Es[2],
               Es3 = partsys->vecParticle[i]->Es[3];

        double Bf0 = partsys->vecParticle[i]->B[0],
               Bf1 = partsys->vecParticle[i]->B[1],
               Bf2 = partsys->vecParticle[i]->B[2],
               Bf3 = partsys->vecParticle[i]->B[3],
               Bs0 = partsys->vecParticle[i]->Bs[0],
               Bs1 = partsys->vecParticle[i]->Bs[1],
               Bs2 = partsys->vecParticle[i]->Bs[2],
               Bs3 = partsys->vecParticle[i]->Bs[3];


        double EdotE_f = Ef0*Ef0 - Ef1*Ef1 - Ef2*Ef2 - x0*x0*Ef3*Ef3,
               EdotE_s = Es0*Es0 - Es1*Es1 - Es2*Es2 - x0*x0*Es3*Es3,
               EdotE_t = (Es0+Ef0)*(Es0+Ef0) - (Es1+Ef1)*(Es1+Ef1) - (Es2+Ef2)*(Es2+Ef2) - x0*x0*(Es3+Ef3)*(Es3+Ef3),
               BdotB_f = Bf0*Bf0 - Bf1*Bf1 - Bf2*Bf2 - x0*x0*Bf3*Bf3,
               BdotB_s = Bs0*Bs0 - Bs1*Bs1 - Bs2*Bs2 - x0*x0*Bs3*Bs3,
               BdotB_t = (Bs0+Bf0)*(Bs0+Bf0) - (Bs1+Bf1)*(Bs1+Bf1) - (Bs2+Bf2)*(Bs2+Bf2) - x0*x0*(Bs3+Bf3)*(Bs3+Bf3);

        double aa = pi*pi*partsys->t[i]*partsys->t[i],
               b = 3.*pi*pi*partsys->vecParticle[i]->n5/Nc/Nf,
               c = 3.*pi*pi*partsys->vecParticle[i]->ne/Nc/Nf,
               p_u = aa,
               q_u = -(b + c),
               uu = solveCubic(p_u, q_u),
               p_v = aa,
               q_v = -(b - c),
               vv = solveCubic(p_v, q_v);

        partsys->mu_5[i] = (uu + vv) / 2.0;
        partsys->mu_e[i] = (uu - vv) / 2.0;


        double Kn_shear_aux = 0,
               Re_1_shear_aux = 0, 
               Kn_bulk = partsys->tau_bulk[i]*partsys->theta[i], 
               Re_1_bulk = fabs(partsys->bulk[i])/partsys->p[i];

       for(int alpha = 0; alpha<4; alpha++){
       for(int beta = 0; beta<4; beta++){
       for(int gamma = 0; gamma<4; gamma++){
       for(int delta = 0; delta<4; delta++){

              Kn_shear_aux  += partsys->g_[alpha][gamma]*
                            partsys->g_[beta][delta]*
                            partsys->stress[alpha][beta][i]*
                            partsys->stress[gamma][delta][i];

              Re_1_shear_aux  += partsys->g_[alpha][gamma]*
                            partsys->g_[beta][delta]*
                            partsys->shear[alpha][beta][i]*
                            partsys->shear[gamma][delta][i];


       }
       }
       }
       }
       
       double Kn_shear = partsys->tau_shear[i]*sqrt(Kn_shear_aux),
              Re_1_shear = sqrt(Re_1_shear_aux)/partsys->p[i];

        outfile << x0 << " "
                << partsys->vecParticle[i]->x[1] << " "
                << partsys->vecParticle[i]->x[2] << " "
                << partsys->vecParticle[i]->x[3] << " "
                << partsys->vecParticle[i]->u[1] << " "
                << partsys->vecParticle[i]->u[2] << " "
                << partsys->vecParticle[i]->u[3] << " "
                << partsys->e[i]*hbarc << " " 
                << partsys->p[i]*hbarc << " " 
                << partsys->t[i]*hbarc << " "
                << partsys->vecParticle[i]-> d    << " " 
                << partsys->vecParticle[i]-> bulk*hbarc << " "
                << partsys->vecParticle[i]-> nb   << " " 
                << partsys->vecParticle[i]-> Vb[1]   << " " 
                << partsys->vecParticle[i]-> Vb[2]   << " "
                << partsys->vecParticle[i]-> Vb[3]   << " " 
                << partsys->vecParticle[i]-> ne   << " " 
                << partsys->vecParticle[i]-> Ve[1]   << " " 
                << partsys->vecParticle[i]-> Ve[2]   << " "
                << partsys->vecParticle[i]-> Ve[3]   << " " 
                << partsys->vecParticle[i]-> shear[1][1]*hbarc << " "
                << partsys->vecParticle[i]-> shear[2][1]*hbarc << " "
                << partsys->vecParticle[i]-> shear[2][2]*hbarc << " "
                << partsys->vecParticle[i]-> shear[3][1]*hbarc << " "
                << partsys->vecParticle[i]-> shear[3][2]*hbarc << " "
                << partsys->vecParticle[i]-> shear[3][3]*hbarc << " "
                << Ef1  << " "
                << Ef2  << " "
                << Ef3 << " "
                << Bf1 << " "
                << Bf2 << " "
                << Bf3 << " "
                << sqrt(Kn_shear_aux) << " "
                << Kn_bulk << " "
                << Kn_shear << " "
                << Re_1_bulk << " "
                << Re_1_shear << " "
                << partsys->FF[1][0][i] << " "
                << partsys->FF[2][0][i] << " "
                << partsys->FF[3][0][i] << " "
                << partsys->FF[3][2][i] << " "
                << -partsys->FF[3][1][i] << " "
                << partsys->FF[2][1][i] << " "
                << partsys->FFs[1][0][i] << " "
                << partsys->FFs[2][0][i] << " "
                << partsys->FFs[3][0][i] << " "
                << partsys->FFs[3][2][i] << " "
                << -partsys->FFs[3][1][i] << " "
                << partsys->FFs[2][1][i] << " "
                << EdotE_f<<" "
                << EdotE_s<<" "
                << EdotE_t<<" "
                << BdotB_f<<" "
                << BdotB_s<<" "
                << BdotB_t<<" "
                << partsys->vecParticle[i]-> n5 << " "
                << partsys->vecParticle[i]-> V5[1] << " "
                << partsys->vecParticle[i]-> V5[2] << " "
                << partsys->vecParticle[i]-> V5[3] << " "
                << partsys->mu_e[i] << " "
                << partsys->mu_5[i] << " "
                << partsys->mu_b[i]*hbarc << " "
                << partsys->s[i]/partsys->nb[i] <<std::endl;
    }
    outfile.close(); 



}



Simulation::~Simulation(){
    delete partsys;
    //delete eos;
    delete fo;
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

        double ne = 0.,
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

                double Ef0 = part_j->E[0], 
                       Ef1 = part_j->E[1], 
                       Ef2 = part_j->E[2], 
                       Ef3 = part_j->E[3],
                       Es0 = part_j->Es[0], 
                       Es1 = part_j->Es[1], 
                       Es2 = part_j->Es[2], 
                       Es3 = part_j->Es[3];

                double Bf0 = part_j->B[0], 
                       Bf1 = part_j->B[1], 
                       Bf2 = part_j->B[2], 
                       Bf3 = part_j->B[3],
                       Bs0 = part_j->Bs[0], 
                       Bs1 = part_j->Bs[1], 
                       Bs2 = part_j->Bs[2], 
                       Bs3 = part_j->Bs[3];
        
                double EdotE_f = Ef0*Ef0 - Ef1*Ef1 - Ef2*Ef2 - x0*x0*Ef3*Ef3,
                       EdotE_s = Es0*Es0 - Es1*Es1 - Es2*Es2 - x0*x0*Es3*Es3,
                       EdotE_t = (Es0+Ef0)*(Es0+Ef0) - (Es1+Ef1)*(Es1+Ef1) - (Es2+Ef2)*(Es2+Ef2) - x0*x0*(Es3+Ef3)*(Es3+Ef3),
                       BdotB_f = Bf0*Bf0 - Bf1*Bf1 - Bf2*Bf2 - x0*x0*Bf3*Bf3,
                       BdotB_s = Bs0*Bs0 - Bs1*Bs1 - Bs2*Bs2 - x0*x0*Bs3*Bs3,
                       BdotB_t = (Bs0+Bf0)*(Bs0+Bf0) - (Bs1+Bf1)*(Bs1+Bf1) - (Bs2+Bf2)*(Bs2+Bf2) - x0*x0*(Bs3+Bf3)*(Bs3+Bf3);

                EdotE_spec  += EdotE_s*k*part_j->nu/part_j->d;
                EdotE_fluid += EdotE_f*k*part_j->nu/part_j->d;
                EdotE_total += EdotE_t*k*part_j->nu/part_j->d;

                BdotB_spec  += BdotB_s*k*part_j->nu/part_j->d;
                BdotB_fluid += BdotB_f*k*part_j->nu/part_j->d;
                BdotB_total += BdotB_t*k*part_j->nu/part_j->d;
 
                EX_fluid   += partsys->FF[1][0][ijij]*part_j->nu/part_j->d*k;
                EY_fluid   += partsys->FF[2][0][ijij]*part_j->nu/part_j->d*k;
                Eeta_fluid += partsys->FF[3][0][ijij]*part_j->nu/part_j->d*k;
                BX_fluid   += partsys->FF[3][2][ijij]*part_j->nu/part_j->d*k;
                BY_fluid   -= partsys->FF[3][1][ijij]*part_j->nu/part_j->d*k;
                Beta_fluid += partsys->FF[2][1][ijij]*part_j->nu/part_j->d*k;

                EX_spec    += partsys->FFs[1][0][ijij]*part_j->nu/part_j->d*k;
                EY_spec    += partsys->FFs[2][0][ijij]*part_j->nu/part_j->d*k;
                Eeta_spec  += partsys->FFs[3][0][ijij]*part_j->nu/part_j->d*k;
                BX_spec    += partsys->FFs[3][2][ijij]*part_j->nu/part_j->d*k;
                BY_spec    -= partsys->FFs[3][1][ijij]*part_j->nu/part_j->d*k;
                Beta_spec  += partsys->FFs[2][1][ijij]*part_j->nu/part_j->d*k;

                ne += part_j->ne*k*part_j->nu/part_j->d;
                u1 += part_j->u[1]*k*part_j->nu/part_j->d;
                u2 += part_j->u[2]*k*part_j->nu/part_j->d;
                u3 += part_j->u[3]*k*part_j->nu/part_j->d;
                V1 += part_j->Ve[1]*k*part_j->nu/part_j->d;
                V2 += part_j->Ve[2]*k*part_j->nu/part_j->d;
                V3 += part_j->Ve[3]*k*part_j->nu/part_j->d;

            }	
        }
        } 
        }

        outfile1<<x0<<" "
                <<x1<<" "
                <<x2<<" "
                <<x3<<" "
                <<ne<<" "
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

        double ne = 0.,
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

                double Ef0 = part_j->E[0], 
                       Ef1 = part_j->E[1], 
                       Ef2 = part_j->E[2], 
                       Ef3 = part_j->E[3],
                       Es0 = part_j->Es[0], 
                       Es1 = part_j->Es[1], 
                       Es2 = part_j->Es[2], 
                       Es3 = part_j->Es[3];

                double Bf0 = part_j->B[0], 
                       Bf1 = part_j->B[1], 
                       Bf2 = part_j->B[2], 
                       Bf3 = part_j->B[3],
                       Bs0 = part_j->Bs[0], 
                       Bs1 = part_j->Bs[1], 
                       Bs2 = part_j->Bs[2], 
                       Bs3 = part_j->Bs[3];

                //x0 = part_j->x[0];
        

                double EdotE_f = Ef0*Ef0 - Ef1*Ef1 - Ef2*Ef2 - x0*x0*Ef3*Ef3,
                       EdotE_s = Es0*Es0 - Es1*Es1 - Es2*Es2 - x0*x0*Es3*Es3,
                       EdotE_t = (Es0+Ef0)*(Es0+Ef0) - (Es1+Ef1)*(Es1+Ef1) - (Es2+Ef2)*(Es2+Ef2) - x0*x0*(Es3+Ef3)*(Es3+Ef3),
                       BdotB_f = Bf0*Bf0 - Bf1*Bf1 - Bf2*Bf2 - x0*x0*Bf3*Bf3,
                       BdotB_s = Bs0*Bs0 - Bs1*Bs1 - Bs2*Bs2 - x0*x0*Bs3*Bs3,
                       BdotB_t = (Bs0+Bf0)*(Bs0+Bf0) - (Bs1+Bf1)*(Bs1+Bf1) - (Bs2+Bf2)*(Bs2+Bf2) - x0*x0*(Bs3+Bf3)*(Bs3+Bf3);

                EdotE_spec  += EdotE_s*k*part_j->nu/part_j->d;
                EdotE_fluid += EdotE_f*k*part_j->nu/part_j->d;
                EdotE_total += EdotE_t*k*part_j->nu/part_j->d;

                BdotB_spec  += BdotB_s*k*part_j->nu/part_j->d;
                BdotB_fluid += BdotB_f*k*part_j->nu/part_j->d;
                BdotB_total += BdotB_t*k*part_j->nu/part_j->d;
 
                EX_fluid   += partsys->FF[1][0][ijij]*part_j->nu/part_j->d*k;
                EY_fluid   += partsys->FF[2][0][ijij]*part_j->nu/part_j->d*k;
                Eeta_fluid += partsys->FF[3][0][ijij]*part_j->nu/part_j->d*k;
                BX_fluid   += partsys->FF[3][2][ijij]*part_j->nu/part_j->d*k;
                BY_fluid   -= partsys->FF[3][1][ijij]*part_j->nu/part_j->d*k;
                Beta_fluid += partsys->FF[2][1][ijij]*part_j->nu/part_j->d*k;

                EX_spec    += partsys->FFs[1][0][ijij]*part_j->nu/part_j->d*k;
                EY_spec    += partsys->FFs[2][0][ijij]*part_j->nu/part_j->d*k;
                Eeta_spec  += partsys->FFs[3][0][ijij]*part_j->nu/part_j->d*k;
                BX_spec    += partsys->FFs[3][2][ijij]*part_j->nu/part_j->d*k;
                BY_spec    -= partsys->FFs[3][1][ijij]*part_j->nu/part_j->d*k;
                Beta_spec  += partsys->FFs[2][1][ijij]*part_j->nu/part_j->d*k;

                ne += part_j->ne*k*part_j->nu/part_j->d;
                u1 += part_j->u[1]*k*part_j->nu/part_j->d;
                u2 += part_j->u[2]*k*part_j->nu/part_j->d;
                u3 += part_j->u[3]*k*part_j->nu/part_j->d;
                V1 += part_j->Ve[1]*k*part_j->nu/part_j->d;
                V2 += part_j->Ve[2]*k*part_j->nu/part_j->d;
                V3 += part_j->Ve[3]*k*part_j->nu/part_j->d;

            }	
        }
        } 
        }

        outfile2<<x0<<" "
                <<x1<<" "
                <<x2<<" "
                <<x3<<" "
                <<ne<<" "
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

        double ne = 0.,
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

                double Ef0 = part_j->E[0], 
                       Ef1 = part_j->E[1], 
                       Ef2 = part_j->E[2], 
                       Ef3 = part_j->E[3],
                       Es0 = part_j->Es[0], 
                       Es1 = part_j->Es[1], 
                       Es2 = part_j->Es[2], 
                       Es3 = part_j->Es[3];

                double Bf0 = part_j->B[0], 
                       Bf1 = part_j->B[1], 
                       Bf2 = part_j->B[2], 
                       Bf3 = part_j->B[3],
                       Bs0 = part_j->Bs[0], 
                       Bs1 = part_j->Bs[1], 
                       Bs2 = part_j->Bs[2], 
                       Bs3 = part_j->Bs[3];

                //x0 = part_j->x[0];
        

                double EdotE_f = Ef0*Ef0 - Ef1*Ef1 - Ef2*Ef2 - x0*x0*Ef3*Ef3,
                       EdotE_s = Es0*Es0 - Es1*Es1 - Es2*Es2 - x0*x0*Es3*Es3,
                       EdotE_t = (Es0+Ef0)*(Es0+Ef0) - (Es1+Ef1)*(Es1+Ef1) - (Es2+Ef2)*(Es2+Ef2) - x0*x0*(Es3+Ef3)*(Es3+Ef3),
                       BdotB_f = Bf0*Bf0 - Bf1*Bf1 - Bf2*Bf2 - x0*x0*Bf3*Bf3,
                       BdotB_s = Bs0*Bs0 - Bs1*Bs1 - Bs2*Bs2 - x0*x0*Bs3*Bs3,
                       BdotB_t = (Bs0+Bf0)*(Bs0+Bf0) - (Bs1+Bf1)*(Bs1+Bf1) - (Bs2+Bf2)*(Bs2+Bf2) - x0*x0*(Bs3+Bf3)*(Bs3+Bf3);

                EdotE_spec  += EdotE_s*k*part_j->nu/part_j->d;
                EdotE_fluid += EdotE_f*k*part_j->nu/part_j->d;
                EdotE_total += EdotE_t*k*part_j->nu/part_j->d;

                BdotB_spec  += BdotB_s*k*part_j->nu/part_j->d;
                BdotB_fluid += BdotB_f*k*part_j->nu/part_j->d;
                BdotB_total += BdotB_t*k*part_j->nu/part_j->d;
 
                EX_fluid   += partsys->FF[1][0][ijij]*part_j->nu/part_j->d*k;
                EY_fluid   += partsys->FF[2][0][ijij]*part_j->nu/part_j->d*k;
                Eeta_fluid += partsys->FF[3][0][ijij]*part_j->nu/part_j->d*k;
                BX_fluid   += partsys->FF[3][2][ijij]*part_j->nu/part_j->d*k;
                BY_fluid   -= partsys->FF[3][1][ijij]*part_j->nu/part_j->d*k;
                Beta_fluid += partsys->FF[2][1][ijij]*part_j->nu/part_j->d*k;

                EX_spec    += partsys->FFs[1][0][ijij]*part_j->nu/part_j->d*k;
                EY_spec    += partsys->FFs[2][0][ijij]*part_j->nu/part_j->d*k;
                Eeta_spec  += partsys->FFs[3][0][ijij]*part_j->nu/part_j->d*k;
                BX_spec    += partsys->FFs[3][2][ijij]*part_j->nu/part_j->d*k;
                BY_spec    -= partsys->FFs[3][1][ijij]*part_j->nu/part_j->d*k;
                Beta_spec  += partsys->FFs[2][1][ijij]*part_j->nu/part_j->d*k;

                ne += part_j->ne*k*part_j->nu/part_j->d;
                u1 += part_j->u[1]*k*part_j->nu/part_j->d;
                u2 += part_j->u[2]*k*part_j->nu/part_j->d;
                u3 += part_j->u[3]*k*part_j->nu/part_j->d;
                V1 += part_j->Ve[1]*k*part_j->nu/part_j->d;
                V2 += part_j->Ve[2]*k*part_j->nu/part_j->d;
                V3 += part_j->Ve[3]*k*part_j->nu/part_j->d;

            }	
        }
        } 
        }

        outfile3<<x0<<" "
                <<x1<<" "
                <<x2<<" "
                <<x3<<" "
                <<ne<<" "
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
