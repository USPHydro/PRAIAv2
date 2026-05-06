#include <iostream>
#include <fstream>
#include <sstream>
#include <cmath>

#include "ic.hpp"
#include <omp.h>

IC::IC(Globals* globals_, EOS* eos_){

    globals = globals_;
    eos = eos_;

    if(globals->hydrodynamic_mode == 0) hydrodynamic_mode0();
    if(globals->hydrodynamic_mode == 1) hydrodynamic_mode1();
};

// Hydrodynamic Mode 0: Hydrodynamic Test
void IC::hydrodynamic_mode0(){
         
    Particle *part = new Particle(globals);
    
    std::string line;

    int l = 0;
    
    double x1 = 0, x2 = 0, x3 = 0, 
           u1 = 0, u2 = 0, u3 = 0, 
           e = 0, bulk = 0;
    double shear11 = 0, 
           shear21 = 0, shear22 = 0, 
           shear31 = 0,  shear32 = 0, shear33 = 0;
    double E1 = 0, E2 = 0, E3 = 0., B1 = 0, B2 = 0, B3 = 0;
    double ne; 
    double dummy;

    

    std::ifstream ic_file(globals->ic_path);

    if (!ic_file.is_open()) {
        std::cout<<"IC file "<<globals->ic_path<<" does not exist!"<<std::endl;
        exit(1);
    } else if (ic_file.peek() == std::ifstream::traits_type::eof()) {
        std::cout<<"IC file "<<globals->ic_path<<" is empty!"<<std::endl;
        exit(1);
    }

    while (getline(ic_file, line)){

        std::istringstream  iss(line);

        if(!(
            iss >> x1 >> x2 >> x3 
                >> u1 >> u2 >> u3
                >> e
                >> bulk
                >> shear11 
                >> shear21 >> shear22 
                >> shear31 >> shear32 >> shear33
                >> ne
                >> E1 >> E2 >> E3
                >> B1 >> B2 >> B3
            )){
            std::cout<<"Invalid ICO File. Data line must be"<<std::endl;
            std::cout<<"x(fm) y(fm) eta(fm) ux(cont) uy(cont) ueta(cont) e(fm-4) shear11 shear21 shear22 shear31 shear32 shear33"<<std::endl;
            std::cout<<"File "<<globals->ic_path<<" has"<<std::endl;
            std::cout<<line<<std::endl;
            exit(1);
        } else {

            if( e >= 1e-5 ){
            part->e = e;
            part->x[0] = globals->initial_time;
            part->x[1] = x1;
            part->x[2] = x2;
            part->x[3] = x3;

            part->u[0] = sqrt(1. + u1*u1 + u2*u2 + u3*u3*globals->initial_time*globals->initial_time);
            part->u[1] = u1;
            part->u[2] = u2;
            part->u[3] = u3;

            if(globals->bulk_viscosity_mode == 1)
                part->bulk = bulk;
            
            if(globals->shear_viscosity_mode == 1){
                part->shear[1][1] = shear11;
                part->shear[2][1] = shear21;
                part->shear[2][2] = shear22;
                part->shear[3][1] = shear31;
                part->shear[3][2] = shear32;
                part->shear[3][3] = shear33;
            }


            if(globals->electric_density_mode == 1)
                part->ne = ne;

            if(globals->electromagnetic_field_mode == 1){
                part->E[1] = E1;
                part->E[2] = E2;
                part->E[3] = E3;

                part->E[0] = (
                                  part->E[1]*part->u[1] 
                                + part->E[2]*part->u[2] 
                                + part->E[3]*part->u[3]*part->x[0]*part->x[0]
                            )/part->u[0];

                part->B[1] = B1;
                part->B[2] = B2;
                part->B[3] = B3;

                part->B[0] = (
                                  part->B[1]*part->u[1] 
                                + part->B[2]*part->u[2] 
                                + part->B[3]*part->u[3]*part->x[0]*part->x[0]
                            )/part->u[0];
            }


            part->d = 1.;

            vecParticle.push_back(part);

            part->index = l;

            l++;

            part->next = new Particle(globals);
            part = part->next;
        }
        
        }
    }


    vecParticle[l-1]->next = NULL;
    ic_file.close();
};

// Hydrodynamic Mode 1: AMPT Genesis Initial Conditions
void IC::hydrodynamic_mode1(){

    Particle *part = new Particle(globals);

    std::string line;

    int l = 0;
    
    double x1 = 0, x2 = 0, x3 = 0, 
           u1 = 0, u2 = 0, u3 = 0, 
           e = 0, trace = 0,
           nb = 0, Vb1 = 0, Vb2 = 0, Vb3 = 0,
           ne = 0, Ve1 = 0, Ve2 = 0, Ve3 = 0;
    double shear11 = 0, 
           shear21 = 0, shear22 = 0, 
           shear31 = 0,  shear32 = 0, shear33 = 0;   
    double dummy;

    std::ifstream ic_file(globals->ic_path);

    if (!ic_file.is_open()) {
        std::cout<<"IC file "<<globals->ic_path<<" does not exist!"<<std::endl;
        exit(1);
    } else if (ic_file.peek() == std::ifstream::traits_type::eof()) {
        std::cout<<"IC file "<<globals->ic_path<<" is empty!"<<std::endl;
        exit(1);
    }

    //# nx = 71
    //# ny = 71
    //# neta = 36
    //# Lx = 28
    //# Ly = 28
    //# Leta = 12
    /*
    x y eta 
    epsilon 
    ux uy ueta 
    trace pitautau 
    pitaux pitauy pitaueta 
    pixx pixy pixeta 
    piyy piyeta 
    pietaeta 
    rhob qt qx qy qeta 
    rhoe q0e q1e q2e q3e 
    rhos q0s q1s q2s q3s
    
    */
    // pi00 pi01 pi02 pi03
    //      pi11 pi12 pi13
    //           pi22 pi23
    //                pi33

    getline(ic_file, line);
    getline(ic_file, line);
    getline(ic_file, line);
    getline(ic_file, line);
    getline(ic_file, line);
    getline(ic_file, line);
    getline(ic_file, line);

    double e_aux, nb_aux, 
           p_aux, s_aux, t_aux, mu_b_aux,
           delp_de_aux, delp_dnb_aux, 
           delt_de_aux, delt_dnb_aux,
           delmu_b_de_aux, delmu_b_dnb_aux,
           cs2_aux;

        int bulkcont1 = 0;
        int bulkcont2 = 0;
        int bulkcont3 = 0;
        int bulkcont4 = 0;

    while (getline(ic_file, line)){

        std::istringstream  iss(line);

        if(!(
            iss >> x1 >> x2 >> x3 
                >> e
                >> u1 >> u2 >> u3
                >> trace
                >> dummy >> dummy >> dummy >> dummy
                >> shear11 >> shear21 >> shear31 
                >> shear22 >> shear32 
                >> shear33
                >> nb >> dummy >> Vb1 >> Vb2 >> Vb3
                >> ne >> dummy >> Ve1 >> Ve2 >> Ve3
                >> dummy >> dummy >> dummy >> dummy >> dummy         
            )){
            std::cout<<"Invalid ICO File. Data line must be"<<std::endl;
            std::cout<<"x(fm) y(fm) eta(fm) ux(cont) uy(cont) ueta(cont) e(fm-4) shear11 shear21 shear22 shear31 shear32 shear33"<<std::endl;
            std::cout<<"File "<<globals->ic_path<<" has"<<std::endl;
            std::cout<<line<<std::endl;
            exit(1);
        } else {

            //if( e >= 1.5e-1){
            double umag = sqrt(u1*u1 + u2*u2 + u3*u3*globals->initial_time*globals->initial_time);


            eos->getValues(e/hbarc , nb,                       
                        &p_aux, &s_aux, &t_aux, &mu_b_aux,
                        &delp_de_aux, &delp_dnb_aux, 
                        &delt_de_aux, &delt_dnb_aux,
                        &delmu_b_de_aux, &delmu_b_dnb_aux,
                        &cs2_aux);

// 
            if( e > 1e-3 && fabs(mu_b_aux/t_aux) <= 2.15){
            //if( e > 1e-3 ){



                //u2 *= 0.0;
                //u1 *= 0.0;
                


            //if( e >= 1e-5){
                //if( e < 1e-3) e = 1e-3;
                //if(umag > 10.){
                //    double f = 8./umag;
                //    u1 *= f;
                //    u2 *= f;
                //    u3 *= f;
                //}

                //double K = 1.5*1.1;
                double K = globals->K;//3.5;
                // 19p6 1.5*3.5*1.25
                e *= K/hbarc;
                
                //K = 0.2;

                trace *= K/hbarc;

                //K = 0.;
                shear11 *= K/hbarc;
                shear21 *= K/hbarc;
                shear22 *= K/hbarc;
                shear31 *= K/hbarc;
                shear32 *= K/hbarc;
                shear33 *= K/hbarc;

            
                part->e = e;
                part->x[0] = globals->initial_time;
                part->x[1] = x1;
                part->x[2] = x2;
                part->x[3] = x3;

                if(globals->reset_velocity == 1) part->u[0] = 1.; 
                else{
                    part->u[0] = sqrt(1. + u1*u1 + u2*u2 + u3*u3*globals->initial_time*globals->initial_time);
                    part->u[1] = u1;
                    part->u[2] = u2;
                    part->u[3] = u3;  
                }

                if(globals->baryon_density_mode == 1)
                    part->nb = nb;

                if(globals->baryon_diffusion_mode == 1){
                    part->Vb[1] = Vb1;
                    part->Vb[2] = Vb2;
                    part->Vb[3] = Vb3;
                    part->Vb[0] = (
                                     part->Vb[1]*part->u[1] 
                                   + part->Vb[2]*part->u[2] 
                                   + part->Vb[3]*part->u[3]*part->x[0]*part->x[0]
                                )/part->u[0];
                }

                if(globals->electromagnetic_field_mode < 1){
                    if(globals->electric_density_mode == 1)
                        part->ne = ne;

                    if(globals->electric_diffusion_mode == 1){
                        part->Ve[1] = Ve1;
                        part->Ve[2] = Ve2;
                        part->Ve[3] = Ve3;
                        part->Ve[0] = (
                                    part->Ve[1]*part->u[1] 
                                    + part->Ve[2]*part->u[2] 
                                    + part->Ve[3]*part->u[3]*part->x[0]*part->x[0]
                                    )/part->u[0];
                    }
                }

                eos->getValues(part->e , part->nb,                       
                               &p_aux, &s_aux, &t_aux, &mu_b_aux,
                               &delp_de_aux, &delp_dnb_aux, 
                               &delt_de_aux, &delt_dnb_aux,
                               &delmu_b_de_aux, &delmu_b_dnb_aux,
                               &cs2_aux);

                if(globals->bulk_viscosity_mode == 1)                
                    part->bulk = (part->e - trace)/3. - p_aux;

        double ratiooo = abs(part->bulk)/(part->e + p_aux);


        if (ratiooo < 0.01) bulkcont1++;
        if (ratiooo >= 0.01 && ratiooo < 0.1) bulkcont2++;
        if (ratiooo >= 0.1 && ratiooo < 0.3) bulkcont3++;
        if (ratiooo >= 0.3) bulkcont4++;

                if(globals->shear_viscosity_mode == 1){
                    part->shear[1][1] = shear11;
                    part->shear[2][1] = shear21;
                    part->shear[2][2] = shear22;
                    part->shear[3][1] = shear31;
                    part->shear[3][2] = shear32;
                    part->shear[3][3] = shear33;
                }
               
                part->d = 1.;

                vecParticle.push_back(part);

                part->index = l;

                l++;

                part->next = new Particle(globals);
                part = part->next;
            }
        }
    }

    std::cout << "Bulk viscous pressure distribution:" << std::endl;
    std::cout << "Ratio |Pi|/(E+P) < 0.01: " << bulkcont1 << " cells" << std::endl;
    std::cout << "0.01 <= Ratio |Pi|/(E+P) < 0.1: " << bulkcont2 << " cells" << std::endl;
    std::cout << "0.1 <= Ratio |Pi|/(E+P) < 0.3: " << bulkcont3 << " cells" << std::endl;
    std::cout << "Ratio |Pi|/(E+P) >= 0.3: " << bulkcont4 << " cells" << std::endl;

    vecParticle[l-1]->next = NULL;
    ic_file.close();

    if(globals->electromagnetic_field_mode >= 1 || globals->spectator_field_mode == 1)
        initializeNucleons();

}

void IC::initializeNucleons(){

     std::string line;

    std::ifstream spec_file(globals->spec_path);

    if (!spec_file.is_open()) {
        std::cout<<"SPEC file "<<globals->spec_path<<" does not exist!"<<std::endl;
        exit(1);
    } else if (spec_file.peek() == std::ifstream::traits_type::eof()) {
        std::cout<<"SPEC file "<<globals->spec_path<<" is empty!"<<std::endl;
        exit(1);
    }

    double participants = 0., spectators = 0.;
    double charge = 0, status = 0, part1 = 0, part2 = 0, nn = 0, dummy; 
    double energy = globals->energy/2.; 
    double m_p = 0.938; // Proton Mass GeV
    double x, y,z, y_b = fabs(
        atanh(sqrt(energy*energy - m_p*m_p)/energy)
    );

    double x0 =  globals->initial_time;
    

    getline(spec_file, line);
    std::istringstream  iss1(line);

    while (getline(spec_file, line)){

        std::istringstream  iss(line);
        
        if(!(
            iss >> x >> y >> nn >> status >>  z >> part1 >> part2
        )){
            std::cout<<"Invalid ICO File. Data line must be"<<std::endl;
            std::cout<<"x(fm) y(fm) n_nucleon status z(fm) part1 part2"<<std::endl;
            std::cout<<"File "<<globals->spec_path<<" has"<<std::endl;
            std::cout<<line<<std::endl;
            exit(1);
        } {

            if(part2 == 2212) protons++;

            if(status == 0 && part2 == 2212){
                Spectator* spec;
                if(nn < 0) spec = new Spectator(x,y,z,-y_b);
                else spec = new Spectator(x,y,z,y_b);
                spec->part1 = part1;
                spec->part2 = part2;  
                spectators++;
                vecSpectator.push_back(spec);
            }
            
            if(status != 0 && part2 == 2212){
                Spectator* spec;
                if(nn < 0) spec = new Spectator(x,y,z,-1);
                else spec = new Spectator(x,y,z,1);
                vecParticipant.push_back(spec);
                spec->part1 = part1;
                spec->part2 = part2;   
                participants++;
            }
            

        }
    }
    spec_file.close();


    
    std::cout<<"\t Protons = "<<protons<<std::endl;
    std::cout<<"\t Participants = "<<participants<<std::endl;
    std::cout<<"\t Spectators = "<<spectators<<std::endl;
}


IC::~IC(){



};


