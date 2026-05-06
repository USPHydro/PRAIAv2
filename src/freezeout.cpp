#include "freezeout.hpp"
#include "kernel.hpp"
#include "globals.hpp"


#include <cmath>
#include <fstream>
#include <iostream>
#include <omp.h>

//#define FREEZEOUT(var) fz_var = aux * (part->var - part->_##var) + part->_##var
#define FREEZEOUT(var) (aux * (part->var - part->_##var) + part->_##var)


Freezeout::Freezeout(Globals* globals_, EOS* eos_, std::vector<Particle*> vecParticle_){
    tfo = globals_->tfo;
    efo = globals_->efo;
    fo_output = globals_->data_path+"/"+globals_->surface_path;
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
    if(globals->freezeout == 1){ // Freezeout with Temperature
        for(int i = 0; i < vecParticle_.size(); i++){
            e_aux = vecParticle_[i]->e;
            nb_aux = vecParticle_[i]->nb;

            eos->getValues(e_aux, nb_aux, 
                        &p_aux, &s_aux, &t_aux, &mu_b_aux,
                        &delp_de_aux, &delp_dnb_aux, 
                        &delt_de_aux, &delt_dnb_aux,
                        &delmu_b_de_aux, &delmu_b_dnb_aux,
                        &cs2_aux);

            if(
                vecParticle_[i]->fo == 0 
                && 
                t_aux <= tfo
            ){
                vecParticle_[i]->fo = 1;
                nf++;
            }
        }
    }

    if(globals->freezeout == 2){ // Energy Density
        for(int i = 0; i < vecParticle_.size(); i++){
            e_aux = vecParticle_[i]->e;

            if(
                vecParticle_[i]->fo == 0 
                && 
                e_aux <= efo
            ){
                vecParticle_[i]->fo = 1;
                nf++;
            }
        }
    }
    //std::cout<<"FO init "<<nf<<std::endl;
};

void Freezeout::FreezeoutCheck(){
    Particle *part = startParticle;
    do{
        if(part->fo == 0 && part->x[0] > globals->initial_time) 
            getPoint(part);
        part = part->next;
    }while(part);
}


void Freezeout::getPoint(Particle *part){

    if(part->x[0] <= globals->initial_time) return;

    double aux = 0;

    double e_aux, nb_aux, 
        p_aux, s_aux, t_aux, mu_b_aux,
        delp_de_aux, delp_dnb_aux, 
        delt_de_aux, delt_dnb_aux,
        delmu_b_de_aux, delmu_b_dnb_aux,
        cs2_aux;
    double ti, tj;

    if(globals->freezeout == 1){
        eos->getValues(part->e, part->nb, 
                    &p_aux, &s_aux, &tj,  &mu_b_aux,
                    &delp_de_aux, &delp_dnb_aux, 
                    &delt_de_aux, &delt_dnb_aux,
                    &delmu_b_de_aux, &delmu_b_dnb_aux,
                    &cs2_aux);

        eos->getValues(part->_e, part->_nb, 
                    &p_aux, &s_aux, &ti,  &mu_b_aux,
                    &delp_de_aux, &delp_dnb_aux, 
                    &delt_de_aux, &delt_dnb_aux,
                    &delmu_b_de_aux, &delmu_b_dnb_aux,
                    &cs2_aux);

        if (ti > tfo && tj <= tfo){
            part->fo = 1;
            nf++;
            double aux = (tfo - ti)/(tj - ti);
        } else return;
    }
        

    if(globals->freezeout == 2){
        if (part->_e > efo && part->e <= efo){
            part->fo = 1;
            nf++;
            double aux = (efo - part->_e)/(part->e - part->_e);
        } else return;
    }



    double fz_nu = 0,
            fz_x[4] = {0, 0, 0, 0}, 
            fz_u[4] = {0, 0, 0, 0}, 
            fz_deltdx[4] = {0, 0, 0, 0}, 
            fz_deledx[4] = {0, 0, 0, 0}, 
            fz_e = 0, 
            fz_d = 0, 
            fz_ds = 0,
            fz_nb = 0, fz_Vb[4] = {0, 0, 0, 0},
            fz_ne = 0, fz_Ve[4] = {0, 0, 0, 0},
            fz_ns = 0, fz_Vs[4] = {0, 0, 0, 0},
            fz_bulk = 0, 
            fz_shear[4][4],// = {0, 0, 0, 0},
            fz_E[4] = {0, 0, 0, 0}, 
            fz_B[4] = {0, 0, 0, 0},
            fz_Es[4] = {0, 0, 0, 0}, 
            fz_Bs[4] = {0, 0, 0, 0},
            fz_ucdotn = 0,
            fz_dsigma_[4] = {0, 0, 0, 0};

    for(int mu = 0; mu < 4; mu++){
        for(int nu = 0; nu < 4; nu++){
            fz_shear[mu][nu] = 0;
        }
    }

    fz_nu = part->nu;// FREEZEOUT(nu);

    for(int ii = 0; ii < 4; ii++){
        fz_x[ii] = FREEZEOUT(x[ii]);
        fz_u[ii] = FREEZEOUT(u[ii]);
        fz_deltdx[ii] =  FREEZEOUT(deltdx[ii]);
        fz_deledx[ii] =  FREEZEOUT(deledx[ii]);
    }
    
    fz_e  = FREEZEOUT(e);
    fz_d  = FREEZEOUT(d);
    fz_ds = fz_d/fz_x[0]/fz_u[0];

    if(globals->freezeout == 1){
        fz_ucdotn = fabs(fz_u[0]*fz_deltdx[0] + fz_u[1]*fz_deltdx[1] + fz_u[2]*fz_deltdx[2] + fz_u[3]*fz_deltdx[3]);
        
        for(int ii = 0; ii <=3; ii++){
            fz_dsigma_[ii] = - fz_nu/fz_ds*fz_deltdx[ii]/fz_ucdotn;            
        }   
    }   

    if(globals->freezeout == 2){
        fz_ucdotn = fabs(fz_u[0]*fz_deledx[0] + fz_u[1]*fz_deledx[1] + fz_u[2]*fz_deledx[2] + fz_u[3]*fz_deledx[3]);
        //fz_ucdotn = fabs(fz_deledx[0]*fz_deledx[0] - fz_deledx[1]*fz_deledx[1] - fz_deledx[2]*fz_deledx[2] - fz_deledx[3]*fz_deledx[3]/fz_x[0]/fz_x[0]);
        
        for(int ii = 0; ii <=3; ii++){
            fz_dsigma_[ii] = - fz_nu/fz_ds*fz_deledx[ii]/fz_ucdotn;
            //fz_dsigma_[ii] = - fz_deledx[ii]/fz_ucdotn;            
        }   
    }   

    if(globals->bulk_viscosity_mode >= 1)
        fz_bulk = FREEZEOUT(bulk);

    if(globals->shear_viscosity_mode >= 1){
        for(int ij = 1; ij <= 3 ; ij++){
            for(int ii = ij; ii <= 3; ii++){
                fz_shear[ii][ij] = FREEZEOUT(shear[ii][ij]);
            }
        }
    
        fz_shear[0][0] = fz_shear[1][1] + fz_shear[2][2] + fz_shear[3][3]*fz_x[0]*fz_x[0];  
    
    }

    

    if(globals->baryon_density_mode >= 1) 
        fz_nb = FREEZEOUT(nb);

    if(globals->baryon_diffusion_mode >= 1){
        for(int ii = 0; ii < 4; ii++){
            fz_Vb[ii] = FREEZEOUT(Vb[ii]);
        }
    }

    if(globals->electric_density_mode >= 1)
        fz_ne = FREEZEOUT(ne);

    if(globals->electric_diffusion_mode >= 1){  
        for(int ii = 0; ii < 4; ii++){
            fz_Ve[ii] = FREEZEOUT(Ve[ii]);
        }
    }


    if(globals->electromagnetic_field_mode >= 1){  
        for(int ii = 0; ii < 4; ii++){
            fz_E[ii] = FREEZEOUT(E[ii]);
            fz_B[ii] = FREEZEOUT(B[ii]);
            fz_Es[ii] = FREEZEOUT(Es[ii]);
            fz_Bs[ii] = FREEZEOUT(Bs[ii]);
        }
    }

    eos->getValues(fz_e, fz_nb,                   
                    &p_aux, &s_aux, &t_aux,  &mu_b_aux,
                    &delp_de_aux, &delp_dnb_aux, 
                    &delt_de_aux, &delt_dnb_aux,
                    &delmu_b_de_aux, &delmu_b_dnb_aux,
                    &cs2_aux);

    x0.push_back(fz_x[0]);
    x1.push_back(fz_x[1]);
    x2.push_back(fz_x[2]);
    x3.push_back(fz_x[3]);
    
    u0.push_back(fz_u[0]);
    u1.push_back(fz_u[1]);
    u2.push_back(fz_u[2]);
    u3.push_back(fz_u[3]);
    
    dsigma_0.push_back(fz_dsigma_[0]);
    dsigma_1.push_back(fz_dsigma_[1]);
    dsigma_2.push_back(fz_dsigma_[2]);
    dsigma_3.push_back(fz_dsigma_[3]);
    nu_sigma.push_back(fz_nu/fz_ds);

    shear00.push_back(fz_shear[0][0]);
    shear11.push_back(fz_shear[1][1]);
    shear21.push_back(fz_shear[2][1]);
    shear22.push_back(fz_shear[2][2]);
    shear31.push_back(fz_shear[3][1]);
    shear32.push_back(fz_shear[3][2]);
    shear33.push_back(fz_shear[3][3]);
    
    t.push_back(t_aux);
    s.push_back(s_aux);
    p.push_back(p_aux);
    e.push_back(fz_e);
    mub.push_back(mu_b_aux);
    mus.push_back(0);
    mue.push_back(0);
    cs2.push_back(cs2_aux);
    
    bulk.push_back(fz_bulk);

    ne.push_back(fz_ne);
    V0e.push_back(fz_Ve[0]);
    V1e.push_back(fz_Ve[1]);
    V2e.push_back(fz_Ve[2]);
    V3e.push_back(fz_Ve[3]);

    nb.push_back(fz_nb);
    V0b.push_back(fz_Vb[0]);
    V1b.push_back(fz_Vb[1]);
    V2b.push_back(fz_Vb[2]);
    V3b.push_back(fz_Vb[3]);

    ns.push_back(0.);
    V0s.push_back(0.);
    V1s.push_back(0.);
    V2s.push_back(0.);
    V3s.push_back(0.);
    
    E0.push_back(fz_E[0]+fz_Es[0]);
    E1.push_back(fz_E[1]+fz_Es[1]);
    E2.push_back(fz_E[2]+fz_Es[2]);
    E3.push_back(fz_E[3]+fz_Es[3]);

    B0.push_back(fz_B[0]+fz_Bs[0]);
    B1.push_back(fz_B[1]+fz_Bs[1]);
    B2.push_back(fz_B[2]+fz_Bs[2]);
    B3.push_back(fz_B[3]+fz_Bs[3]);
    
}	

int Freezeout::FreezeoutExport(){
    std::ofstream outfile(fo_output);
    for(int i = 0; i < x0.size(); i++){
        /*outfile <<(dsigma_0[i])<<" "
                <<(dsigma_1[i])<<" "
                <<(dsigma_2[i])<<" "
                <<(dsigma_3[i])<<" "
                
                <<(u0[i])<<" "
                <<(u1[i])<<" "
                <<(u2[i])<<" "
                <<(u3[i])<<" "
                
                <<(nu_sigma[i])<<" "
                
                <<(bulk[i])<< " "
                <<(shear00[i])<<" " 
                <<(shear11[i])<<" "
                <<(shear22[i])<<" "
                <<(shear33[i])<<" "
                <<(shear21[i])<<" "
                <<(shear31[i])<<" "
                <<(shear32[i])<<" "
		        
                <<(x0[i])<<" "
                <<(x1[i])<<" "
                <<(x2[i])<<" "
                <<(x3[i])<<" "

                <<(e[i])<<" "
                <<(t[i]*hbarc)<<" "
                <<(mub[i])<<" "
                <<(mus[i])<<" "
                <<(mue[i])<<" "
                
                <<(e[i] + p[i])<<" "
                <<(cs2[i])<<" "
                <<(nb[i])<<" "
                <<(ns[i])<<" "
                <<(ne[i])<<" "

                <<(V0b[i])<<" "
                <<(V1b[i])<<" "
                <<(V2b[i])<<" "
                <<(V3b[i])<<" "

                <<(V0s[i])<<" "
                <<(V1s[i])<<" "
                <<(V2s[i])<<" "
                <<(V3s[i])<<" "

                <<(V0e[i])<<" "
                <<(V1e[i])<<" "
                <<(V2e[i])<<" "
                <<(V3e[i])<<" " 
                
                <<(E0[i])<<" "
                <<(E1[i])<<" "
                <<(E2[i])<<" "
                <<(E3[i])<<" "

                <<(B0[i])<<" "
                <<(B1[i])<<" "
                <<(B2[i])<<" "
                <<(B3[i])<<std::endl;*/
        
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
                <<(shear33[i]*hbarc)<<" " //22

                <<(mub[i]*hbarc)<<" " //23
                <<(nb[i])<<" " //24
                <<(V0b[i])<<" " //25
                <<(V1b[i])<<" " //26
                <<(V2b[i])<<" " //27
                <<(V3b[i])<<" " //28

                <<(E0[i])<<" " //29
                <<(E1[i])<<" " //30
                <<(E2[i])<<" " //31
                <<(E3[i])<<" " //32

                <<(B0[i])<<" " //33
                <<(B1[i])<<" " //34
                <<(B2[i])<<" " //35
                <<(B3[i])<<std::endl; //36
    }
    outfile.close();

    return 0;
}