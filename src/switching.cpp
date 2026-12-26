#include "switching.h"
#include "kernel.h"
#include "globals.h"
#include "charge_diffusion.h"


#include <cmath>
#include <fstream>
#include <iostream>
#include <omp.h>

//#define SWITCHING(var) sw_var = aux * (part->var - part->_##var) + part->_##var
#define SWITCHING(var) (aux * (part->var - part->_##var) + part->_##var)


Switching::Switching(Globals* globals_, EOS* eos_, std::vector<Particle*> vecParticle_){
    tsw = globals_->tsw;
    esw = globals_->esw;
    sw_output = globals_->data_path+"/"+globals_->surface_path;
    eos = eos_;
    startParticle = vecParticle_[0];
    globals = globals_;

    double e_aux, nb_aux, 
           p_aux, s_aux, t_aux, mu_b_aux,
           delp_de_aux, delp_dnb_aux, 
           delt_de_aux, delt_dnb_aux,
           delmu_b_de_aux, delmu_b_dnb_aux,
           cs2_aux;

    //#pragma omp parallel for 
    if(globals->switching == 1){ // Switching with Temperature
        for(int i = 0; i < vecParticle_.size(); i++){
            e_aux = vecParticle_[i]->e;
            nb_aux = vecParticle_[i]->charge_density[0];

            eos->getValues(e_aux, nb_aux, 
                        &p_aux, &s_aux, &t_aux, &mu_b_aux,
                        &delp_de_aux, &delp_dnb_aux, 
                        &delt_de_aux, &delt_dnb_aux,
                        &delmu_b_de_aux, &delmu_b_dnb_aux,
                        &cs2_aux, nullptr);

            if(
                vecParticle_[i]->sw == 0 
                && 
                t_aux <= tsw
            ){
                vecParticle_[i]->sw = 1;
                nf++;
            }
        }
    }

    if(globals->switching == 2){ // Energy Density
        for(int i = 0; i < vecParticle_.size(); i++){
            e_aux = vecParticle_[i]->e;

            if(
                vecParticle_[i]->sw == 0 
                && 
                e_aux <= esw
            ){
                vecParticle_[i]->sw = 1;
                nf++;
            }
        }
    }
    //std::cout<<"SW init "<<nf<<std::endl;
};

void Switching::SwitchingCheck(){
    Particle *part = startParticle;
    do{
        if(part->sw == 0 && part->x[0] > globals->initial_time) 
            getPoint(part);
        part = part->next;
    }while(part);
}


void Switching::getPoint(Particle *part){

    if(part->x[0] <= globals->initial_time) return;

    double aux = 0;

    double e_aux, nb_aux, 
        p_aux, s_aux, t_aux, mu_b_aux,
        delp_de_aux, delp_dnb_aux, 
        delt_de_aux, delt_dnb_aux,
        delmu_b_de_aux, delmu_b_dnb_aux,
        cs2_aux;
    double ti, tj;

    if(globals->switching == 1){
        eos->getValues(part->e, part->charge_density[0], 
                    &p_aux, &s_aux, &tj,  &mu_b_aux,
                    &delp_de_aux, &delp_dnb_aux, 
                    &delt_de_aux, &delt_dnb_aux,
                    &delmu_b_de_aux, &delmu_b_dnb_aux,
                    &cs2_aux, nullptr);

        eos->getValues(part->_e, part->_charge_density[0], 
                    &p_aux, &s_aux, &ti,  &mu_b_aux,
                    &delp_de_aux, &delp_dnb_aux, 
                    &delt_de_aux, &delt_dnb_aux,
                    &delmu_b_de_aux, &delmu_b_dnb_aux,
                    &cs2_aux, nullptr);

        if (ti > tsw && tj <= tsw){
            part->sw = 1;
            nf++;
            aux = (tsw - ti)/(tj - ti);
        } else return;
    }
        

    if(globals->switching == 2){
        if (part->_e > esw && part->e <= esw){
            part->sw = 1;
            nf++;
            aux = (esw - part->_e)/(part->e - part->_e);
        } else return;
    }

    part->sw_aux = aux;

    double sw_nu = 0,
            sw_x[4] = {0, 0, 0, 0}, 
            sw_u[4] = {0, 0, 0, 0}, 
            sw_deltdx[4] = {0, 0, 0, 0}, 
            sw_deledx[4] = {0, 0, 0, 0}, 
            sw_e = 0, 
            sw_d = 0, 
            sw_ds = 0,
            sw_charge_density[4] = {0, 0, 0, 0},
            sw_charge_diffusion[4][4],
            sw_bulk = 0, 
            sw_shear[4][4],// = {0, 0, 0, 0},
            sw_E[4] = {0, 0, 0, 0}, 
            sw_B[4] = {0, 0, 0, 0},
            sw_Es[4] = {0, 0, 0, 0}, 
            sw_Bs[4] = {0, 0, 0, 0},
            sw_ucdotn = 0,
            sw_dsigma_[4] = {0, 0, 0, 0};

    for(int mu = 0; mu < 4; mu++){
        for(int a = 0; a < 4; a++){
            sw_charge_diffusion[a][mu] = 0;
        }
        for(int nu = 0; nu < 4; nu++){
            sw_shear[mu][nu] = 0;
        }
    }

    sw_nu = part->nu;// SWITCHING(nu);

    for(int ii = 0; ii < 4; ii++){
        sw_x[ii] = SWITCHING(x[ii]);
        sw_u[ii] = SWITCHING(u[ii]);
        sw_deltdx[ii] =  SWITCHING(deltdx[ii]);
        sw_deledx[ii] =  SWITCHING(deledx[ii]);
    }
    
    sw_e  = SWITCHING(e);
    sw_d  = SWITCHING(d);
    sw_ds = sw_d/sw_x[0]/sw_u[0];

    if(globals->switching == 1){
        sw_ucdotn = fabs(sw_u[0]*sw_deltdx[0] + sw_u[1]*sw_deltdx[1] + sw_u[2]*sw_deltdx[2] + sw_u[3]*sw_deltdx[3]);
        
        for(int ii = 0; ii <=3; ii++){
            sw_dsigma_[ii] = - sw_nu/sw_ds*sw_deltdx[ii]/sw_ucdotn;            
        }   
    }   

    if(globals->switching == 2){
        sw_ucdotn = fabs(sw_u[0]*sw_deledx[0] + sw_u[1]*sw_deledx[1] + sw_u[2]*sw_deledx[2] + sw_u[3]*sw_deledx[3]);
        //sw_ucdotn = fabs(sw_deledx[0]*sw_deledx[0] - sw_deledx[1]*sw_deledx[1] - sw_deledx[2]*sw_deledx[2] - sw_deledx[3]*sw_deledx[3]/sw_x[0]/sw_x[0]);
        
        for(int ii = 0; ii <=3; ii++){
            sw_dsigma_[ii] = - sw_nu/sw_ds*sw_deledx[ii]/sw_ucdotn;
            //sw_dsigma_[ii] = - sw_deledx[ii]/sw_ucdotn;            
        }   
    }   

    if(globals->bulk_viscosity_mode >= 1)
        sw_bulk = SWITCHING(bulk);

    if(globals->shear_viscosity_mode >= 1){
        for(int ij = 1; ij <= 3 ; ij++){
            for(int ii = ij; ii <= 3; ii++){
                sw_shear[ii][ij] = SWITCHING(shear[ii][ij]);
            }
        }
    
        sw_shear[0][0] = sw_shear[1][1] + sw_shear[2][2] + sw_shear[3][3]*sw_x[0]*sw_x[0];  
    
    }

    

    if(globals->baryon_density_mode >= 1) 
        sw_charge_density[0] = aux * (part->charge_density[0] - part->_charge_density[0]) + part->_charge_density[0];

    if(globals->baryon_diffusion_mode >= 1){
        for(int ii = 0; ii < 4; ii++){
            sw_charge_diffusion[0][ii] = aux * (part->charge_diffusion[0][ii] - part->_charge_diffusion[0][ii]) + part->_charge_diffusion[0][ii];
        }
    }

    if(globals->electric_density_mode >= 1)
        sw_charge_density[1] = aux * (part->charge_density[1] - part->_charge_density[1]) + part->_charge_density[1];

    if(globals->electric_diffusion_mode >= 1){  
        for(int ii = 0; ii < 4; ii++){
            sw_charge_diffusion[1][ii] = aux * (part->charge_diffusion[1][ii] - part->_charge_diffusion[1][ii]) + part->_charge_diffusion[1][ii];
        }
    }


    if(globals->axial_density_mode >= 1)
        sw_charge_density[3] = SWITCHING(charge_density[3]);

    if(globals->axial_diffusion_mode >= 1){
        for(int ii = 0; ii < 4; ii++) sw_charge_diffusion[3][ii] = SWITCHING(charge_diffusion[3][ii]);
    }

    if(globals->electromagnetic_field_mode >= 1){  
        for(int ii = 0; ii < 4; ii++){
            sw_E[ii] = SWITCHING(E[ii]);
            sw_B[ii] = SWITCHING(B[ii]);
        }
    }

    if(globals->nucleon_field_mode >= 1){  
        for(int ii = 0; ii < 4; ii++){
            sw_Es[ii] = SWITCHING(Es[ii]);
            sw_Bs[ii] = SWITCHING(Bs[ii]);
        }
    }

    eos->getValues(sw_e, sw_charge_density[0],
                    &p_aux, &s_aux, &t_aux,  &mu_b_aux,
                    &delp_de_aux, &delp_dnb_aux, 
                    &delt_de_aux, &delt_dnb_aux,
                    &delmu_b_de_aux, &delmu_b_dnb_aux,
                    &cs2_aux, nullptr);

    // Fechamento linear, mu_X = n_X/(chi_X T^2), para as mesmas cargas de loadChemicalPotentialOverT
    double mu_q_aux = 0.;
    if(globals->charge_eos_mode == 1){
        const double T = t_aux + 1e-16;
        if(globals->baryon_density_mode >= 1 && globals->eos != 2)
            mu_b_aux = sw_charge_density[0]/(globals->chi_b*T*T);
        if(globals->electric_density_mode >= 1 && globals->axial_density_mode < 1)
            mu_q_aux = sw_charge_density[1]/(globals->chi_q*T*T);
    }

    double mu_5_aux = 0.;
    if(globals->axial_density_mode >= 1)
        axialChemicalPotentials(t_aux, sw_charge_density[1], sw_charge_density[3], mu_q_aux, mu_5_aux);

    x0.push_back(sw_x[0]);
    x1.push_back(sw_x[1]);
    x2.push_back(sw_x[2]);
    x3.push_back(sw_x[3]);
    
    u0.push_back(sw_u[0]);
    u1.push_back(sw_u[1]);
    u2.push_back(sw_u[2]);
    u3.push_back(sw_u[3]);
    
    dsigma_0.push_back(sw_dsigma_[0]);
    dsigma_1.push_back(sw_dsigma_[1]);
    dsigma_2.push_back(sw_dsigma_[2]);
    dsigma_3.push_back(sw_dsigma_[3]);
    nu_sigma.push_back(sw_nu/sw_ds);

    shear00.push_back(sw_shear[0][0]);
    shear11.push_back(sw_shear[1][1]);
    shear21.push_back(sw_shear[2][1]);
    shear22.push_back(sw_shear[2][2]);
    shear31.push_back(sw_shear[3][1]);
    shear32.push_back(sw_shear[3][2]);
    shear33.push_back(sw_shear[3][3]);
    
    t.push_back(t_aux);
    s.push_back(s_aux);
    p.push_back(p_aux);
    e.push_back(sw_e);
    chemical_potential[0].push_back(mu_b_aux);
    chemical_potential[1].push_back(mu_q_aux);
    chemical_potential[2].push_back(0);
    chemical_potential[3].push_back(mu_5_aux);
    cs2.push_back(cs2_aux);
    
    bulk.push_back(sw_bulk);

    for(int a = 0; a < 4; a++){
        charge_density[a].push_back(sw_charge_density[a]);
        for(int mu = 0; mu < 4; mu++){
            charge_diffusion[a][mu].push_back(sw_charge_diffusion[a][mu]);
        }
    }
    
    E0.push_back(sw_E[0]+sw_Es[0]);
    E1.push_back(sw_E[1]+sw_Es[1]);
    E2.push_back(sw_E[2]+sw_Es[2]);
    E3.push_back(sw_E[3]+sw_Es[3]);

    B0.push_back(sw_B[0]+sw_Bs[0]);
    B1.push_back(sw_B[1]+sw_Bs[1]);
    B2.push_back(sw_B[2]+sw_Bs[2]);
    B3.push_back(sw_B[3]+sw_Bs[3]);

    if(globals->surface_format == 1){
        for(int k = 0; k < 6; k++){
            thermal_vorticity[k].push_back(SWITCHING(thermal_vorticity[k]));
            kinematic_vorticity[k].push_back(SWITCHING(kinematic_vorticity[k]));
        }
        for(int mu = 0; mu < 4; mu++) vorticity_vector[mu].push_back(SWITCHING(vorticity_vector[mu]));
        for(int k = 0; k < 3; k++) kappa[k].push_back(SWITCHING(kappa[k]));
        for(int a = 0; a < 2; a++) tau_charge_diffusion[a].push_back(SWITCHING(tau_charge_diffusion[a]));
    }
}	

int Switching::SwitchingExport(){
    std::ofstream outfile(sw_output);
    for(int i = 0; i < x0.size(); i++){        
        outfile	<<(x0[i])<<" " //1
                <<(x1[i])<<" " //2
                <<(x2[i])<<" " //3
                <<(x3[i])<<" " //4

                <<(u1[i])<<" " //5
                <<(u2[i])<<" " //6
                <<(u3[i])<<" " //7

                <<(dsigma_1[i])<<" " //8
                <<(dsigma_2[i])<<" " //9
                <<(dsigma_3[i])<<" " //10
                <<(dsigma_0[i])<<" " //11

                <<(e[i]*hbarc)<<" " //12
                <<(p[i]*hbarc)<<" " //13
                <<(t[i]*hbarc)<<" " //14

                <<(s[i])<<" " //15

                <<(bulk[i]*hbarc)<<" " //16 

                <<(shear11[i]*hbarc)<<" " //17
                <<(shear21[i]*hbarc)<<" " //18
                <<(shear22[i]*hbarc)<<" " //19
                <<(shear31[i]*hbarc)<<" " //20
                <<(shear32[i]*hbarc)<<" " //21
                <<(shear33[i]*hbarc)<<" "; //22

                //<<(chemical_potential[0][i]*hbarc)<<" " //23
            for(int a = 0; a < 4; a++){
                outfile<<(chemical_potential[a][i]*hbarc)<<" " //23 29 35 41
                <<(charge_density[a][i])<<" " //24 30 36 42
                <<(charge_diffusion[a][0][i])<<" " //25 31 37 43
                <<(charge_diffusion[a][1][i])<<" " //26 32 38 44
                <<(charge_diffusion[a][2][i])<<" " //27 33 39 45
                <<(charge_diffusion[a][3][i])<<" "; //28 34 40 46
            }
                outfile<<(E0[i])<<" " //47
                <<(E1[i])<<" " //48
                <<(E2[i])<<" " //49
                <<(E3[i])<<" " //50

                <<(B0[i])<<" " //51
                <<(B1[i])<<" " //51
                <<(B2[i])<<" " //53
                <<(B3[i]); //54

        if(globals->surface_format == 1){
            for(int k = 0; k < 6; k++) outfile<<" "<<thermal_vorticity[k][i];      //55-60
            for(int k = 0; k < 6; k++) outfile<<" "<<kinematic_vorticity[k][i];    //61-66
            for(int mu = 0; mu < 4; mu++) outfile<<" "<<vorticity_vector[mu][i];   //67-70
            for(int k = 0; k < 3; k++) outfile<<" "<<kappa[k][i];                  //71-73
            for(int a = 0; a < 2; a++) outfile<<" "<<tau_charge_diffusion[a][i];   //74-75
        }
        outfile<<std::endl;
    }
    outfile.close();

    return 0;
}
