
#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>

#include "globals.h"
#include "eos2d.h"
#include "ic.h"
#include "switching.h"
#include "particlesystem.h"
#include "kernel.h"
#include "simulation.h"

int main(int argc, char** argv){
	std::cout<<"#######################################################################################"<<std::endl;
    std::cout<<"///////////////////////////////////////////////////////////////////////////////////////"<<std::endl;
    std::cout<<"//                                                                                   //"<<std::endl;
    std::cout<<"// 8 888888888o   8 888888888o.            .8.           8 8888          .8.         //"<<std::endl;
    std::cout<<"// 8 8888    `88. 8 8888    `88.          .888.          8 8888         .888.        //"<<std::endl;
    std::cout<<"// 8 8888     `88 8 8888     `88         :88888.         8 8888        :88888.       //"<<std::endl;
    std::cout<<"// 8 8888     ,88 8 8888     ,88        . `88888.        8 8888       . `88888.      //"<<std::endl;
    std::cout<<"// 8 8888.   ,88' 8 8888.   ,88'       .8. `88888.       8 8888      .8. `88888.     //"<<std::endl;
    std::cout<<"// 8 888888888P'  8 888888888P'       .8`8. `88888.      8 8888     .8`8. `88888.    //"<<std::endl;
    std::cout<<"// 8 8888         8 8888`8b          .8' `8. `88888.     8 8888    .8' `8. `88888.   //"<<std::endl;
    std::cout<<"// 8 8888         8 8888 `8b.       .8'   `8. `88888.    8 8888   .8'   `8. `88888.  //"<<std::endl;
    std::cout<<"// 8 8888         8 8888   `8b.    .888888888. `88888.   8 8888  .888888888. `88888. //"<<std::endl;
    std::cout<<"// 8 8888         8 8888     `88. .8'       `8. `88888.  8 8888 .8'       `8. `88888.//"<<std::endl;
    std::cout<<"//                                                                                   //"<<std::endl;
    std::cout<<"///////////////////////////////////////////////////////////////////////////////////////"<<std::endl;
    std::cout<<"#######################################################################################"<<std::endl;
    std::cout<<"                                "<<std::endl;
    std::cout<<"                 /%#                       "<<std::endl;       
    std::cout<<"                ###//                             "<<std::endl;
    std::cout<<"               %###//#                            "<<std::endl;
    std::cout<<"               ####//(/      /%(####%.                       "<<std::endl;           
    std::cout<<"               &###////  /*#####///(                               "<<std::endl;
    std::cout<<"               .####*//%####(////(                                  "<<std::endl;
    std::cout<<"  .%#&####&#####(###/(##%#(/////                           "<<std::endl;
    std::cout<<"%//////////**#%####/###%###%###&###%                   @@@"<<std::endl;
    std::cout<<"     #%/%///(//###&##(##//////*/%#%#%&(         @ @@@@(@@(/@ @@@ "<<std::endl;
    std::cout<<"            (%###%/// (*/%(/(//(///////%(          @@@@@@@@@@@ "<<std::endl;
    std::cout<<"          /%%##(//*,   /*//                  @@@@@@@@@@@@(/(((((@@(((@@"<<std::endl;
    std::cout<<"         %####////#     (/(*            @@/@@((@@@@@@(@%((/(@((((/((@@@((%@ "<<std::endl;
    std::cout<<"        .###/*/(#        (/*/         %@((@((((@@@/@/((@@(((/((@@/((((((/@((@((@@"<<std::endl;
    std::cout<<"        .##//(           .///      @@#@/((//@/(/@@(/(/(/(/(/((/@@/(((/((/(@/(/@@@@@  "<<std::endl;
    std::cout<<"         &,               #((/     @@((((((@/(((@//((@@(((((/(((@@((((@/((((((((@@@@"<<std::endl;
    std::cout<<"                          ////*        @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@"<<std::endl;
    std::cout<<"                           (//*       @@..@@@@@&....%@,..@@@@@@@@@........%@"<<std::endl;
    std::cout<<"                          .*((/      @@.../@@@@..........@@@@@@@@@.........@@ "<<std::endl;
    std::cout<<"                          /////      @@....@@@&..........@@@@@@@@@.........@@"<<std::endl;
    std::cout<<"                          (//*       @@....@@@@..........@@@@@@@@@,........@@"<<std::endl;
    std::cout<<"                         ///*/       @@@@@@@@@@(......../@@@@@@@@@&,.......@@ "<<std::endl;
    std::cout<<"***************************************************************************************"<<std::endl;
    std::cout<<"***************************************************************************************"<<std::endl;
    std::cout<<"********* ..... .............          ....  ......*************************.....   ..."<<std::endl;
    std::cout<<".....................................//*//#######....///////......******.........    .."<<std::endl;
    std::cout<<".#..,*,.#./*...............*//(.*./.../,.(((%%#  (#.((#/....   .          .      ......"<<std::endl;
    std::cout<<".//////////*##.###(##(#./// ,...../...(%%((%%####/%%/#####(.,//...      ........,,*#///"<<std::endl;
    std::cout<<"*##/..######.....*/////././././/,/.//,//%%%#%%%%%%(###(%((*###((######.#((#.(*.#*  #///"<<std::endl;
    std::cout<<".##########///..//./././,//////..///(////%%%#######%#%%%%(%%%%(%**##(####(##(#*.((/(,,("<<std::endl;
    std::cout<<"#######################################################################################"<<std::endl;
    std::cout<<"                    VISCOUS RESISTIVE MAGNETOHYDRODYNAMIC SIMULATOR                    "<<std::endl;
    std::cout<<"#######################################################################################"<<std::endl;
    std::cout<<"    Vinícius Franção, Jonatan Sola, Kevin Pala, Gabriel Denicol & Frédérique Grassi    "<<std::endl;
    std::cout<<"#######################################################################################"<<std::endl;
  
    Globals *globals = new Globals(argc, argv);

    std::cout<<"- Loading EOS -"<<std::endl;    
    EOS *eos = new EOS(globals->eos_path, globals->eos);
    if(globals->eos == 3){
        const int on[4] = {globals->baryon_density_mode, globals->electric_density_mode, 0, globals->axial_density_mode};
        const char *name[4] = {"n_B", "n_Q", "n_S", "n_5"};
        for(int a = 0; a < 4; a++)
            if(on[a] >= 1 && !eos->hasAxis(a))
                std::cout<<"[EOS WARNING] the EoS table has no "<<name[a]<<" axis: this charge evolves, but its chemical potential is 0 "
                           "and it does not change the pressure."<<std::endl;
    }

    std::cout<<"- Load Initial Conditions -"<<std::endl;
    IC* ic = new IC(globals, eos);
    ParticleSystem* partsys;
    Simulation* sim;


    std::cout<<"- Allocating Particles and Starting System -"<<std::endl;
    if(globals->switching >= 1){
        Switching* sw = new Switching(globals, eos, ic->vecParticle);
        partsys = new ParticleSystem(globals, eos, ic, sw);
        sim = new Simulation(globals, eos, sw, partsys);
    } else {
        partsys = new ParticleSystem(globals, eos, ic);
        sim = new Simulation(globals, eos, partsys);
    }

    std::cout<<"- Evolving -"<<std::endl;
    sim->evolve();

	return 0;
};

    /*double e_aux, nb_aux,
        p_aux, s_aux, t_aux, mu_b_aux,
        delp_de_aux, delp_dnb_aux,
        delt_de_aux, delt_dnb_aux,
        delmu_b_de_aux, delmu_b_dnb_aux,
        cs2_aux;


   eos->getValues(0.47/hbarc, 0,
                    &p_aux, &s_aux, &t_aux,  &mu_b_aux,
                    &delp_de_aux, &delp_dnb_aux,
                    &delt_de_aux, &delt_dnb_aux,
                    &delmu_b_de_aux, &delmu_b_dnb_aux,
                    &cs2_aux, nullptr);

    std::cout<<"t = "<<t_aux*hbarc<<std::endl;

    exit(0);*/

/*double e_aux, nb_aux, 
        p_aux, s_aux, t_aux, mu_b_aux,
        delp_de_aux, delp_dnb_aux, 
        delt_de_aux, delt_dnb_aux,
        delmu_b_de_aux, delmu_b_dnb_aux,
        cs2_aux;


    eos->getValues(0.25/hbarc, 0, 
                    &p_aux, &s_aux, &t_aux,  &mu_b_aux,
                    &delp_de_aux, &delp_dnb_aux, 
                    &delt_de_aux, &delt_dnb_aux,
                    &delmu_b_de_aux, &delmu_b_dnb_aux,
                    &cs2_aux, nullptr);

    std::cout<<"t = "<<t_aux*hbarc<<std::endl;

    exit(0);*/

  /*std::ofstream outfile(globals->data_path+"/eos3_0.dat");
    double e = 0.,
           n = 0., 
           e_min = 0/hbarc,
           e_max = 650./hbarc,//650./hbarc,//0.8/hbarc,//
           n_min = 0.1,
           n_max = 11.,
           nn = 1000000.,
           de = (e_max - e_min)/(nn-1.),
           dn = (n_max - n_min)/(nn-1.);

    
    double e_aux = 40./hbarc, nb_aux = 2., 
        p_aux, s_aux, t_aux, mu_b_aux,
        delp_de_aux, delp_dnb_aux, 
        delt_de_aux, delt_dnb_aux,
        delmu_b_de_aux, delmu_b_dnb_aux,
        cs2_aux;

    for(int i = 0; i < int(nn); i++){

        e = e_min + de*double(i);
        //n = n_min + dn*double(i);

        eos->getValues(e, nb_aux, 
                    &p_aux, &s_aux, &t_aux,  &mu_b_aux,
                    &delp_de_aux, &delp_dnb_aux, 
                    &delt_de_aux, &delt_dnb_aux,
                    &delmu_b_de_aux, &delmu_b_dnb_aux,
                    &cs2_aux, nullptr);

        //outfile<<t_aux*hbarc<<" "<<e/pow(t_aux,4)<<" "<<p_aux/pow(t_aux,4)<<" "<<s_aux/pow(t_aux,3)<<" "<<cs2_aux<<std::endl;
        //std::cout<<s_aux*t_aux/(e + p_aux - mu_b_aux*nb_aux)<<" "<<mu_b_aux*nb_aux/(e + p_aux - s_aux*t_aux)<<" "<<n<<std::endl;
        //std::cout<<s_aux*t_aux/(e_aux + p_aux - mu_b_aux*n)<<" "<<mu_b_aux*n/(e_aux + p_aux - s_aux*t_aux)<<" "<<s_aux*t_aux<<" "<<(e_aux + p_aux - mu_b_aux*n)<<std::endl;
        //outfile<<t_aux*hbarc<<" "<<n/pow(t_aux,3)<<std::endl;
        outfile<<t_aux*hbarc<<" "<<mu_b_aux*hbarc<<" "<<e/pow(t_aux,4)<<" "<<p_aux/pow(t_aux,4)<<" "<<s_aux/pow(t_aux,3)<<" "<<delp_dnb_aux<<" "<<delp_de_aux<<std::endl;
    }

    outfile.close();
    
    exit(0);*/

    /*std::ofstream outfile(globals->data_path+"/eos2_0.dat");
    double e = 0.,
           n = 0., 
           e_min = 0.01/hbarc,
           e_max = 650./hbarc,
           n_min = 0.1,
           n_max = 2.,
           nn = 100000.,
           de = (e_max - e_min)/(nn-1.),
           dn = (n_max - n_min)/(nn-1.);

    
    double e_aux = 100./hbarc, nb_aux, 
        p_aux, s_aux, t_aux, mu_b_aux,
        delp_de_aux, delp_dnb_aux, 
        delt_de_aux, delt_dnb_aux,
        delmu_b_de_aux, delmu_b_dnb_aux,
        cs2_aux;

    for(int i = 0; i < int(nn); i++){

        //e = e_min + de*double(i);
        n = n_min + dn*double(i);

        eos->getValues(e_aux, n, 
                    &p_aux, &s_aux, &t_aux,  &mu_b_aux,
                    &delp_de_aux, &delp_dnb_aux, 
                    &delt_de_aux, &delt_dnb_aux,
                    &delmu_b_de_aux, &delmu_b_dnb_aux,
                    &cs2_aux, nullptr);

        //outfile<<t_aux*hbarc<<" "<<e/pow(t_aux,4)<<" "<<p_aux/pow(t_aux,4)<<" "<<s_aux/pow(t_aux,3)<<" "<<cs2_aux<<std::endl;
        //std::cout<<s_aux*t_aux/(e + p_aux - mu_b_aux*nb_aux)<<" "<<mu_b_aux*nb_aux/(e + p_aux - s_aux*t_aux)<<" "<<n<<std::endl;
        std::cout<<s_aux*t_aux/(e_aux + p_aux - mu_b_aux*n)<<" "<<mu_b_aux*n/(e_aux + p_aux - s_aux*t_aux)<<" "<<s_aux*t_aux<<" "<<(e_aux + p_aux - mu_b_aux*n)<<std::endl;
        outfile<<t_aux*hbarc<<" "<<n/pow(t_aux,3)<<std::endl;

    }

    outfile.close();
    
    exit(0);*/




    /*double e_aux, nb_aux, 
        p_aux, s_aux, t_aux, mu_b_aux,
        delp_de_aux, delp_dnb_aux, 
        delt_de_aux, delt_dnb_aux,
        delmu_b_de_aux, delmu_b_dnb_aux,
        cs2_aux;


        eos->getValues(0.20/hbarc, 0, 
                    &p_aux, &s_aux, &t_aux,  &mu_b_aux,
                    &delp_de_aux, &delp_dnb_aux, 
                    &delt_de_aux, &delt_dnb_aux,
                    &delmu_b_de_aux, &delmu_b_dnb_aux,
                    &cs2_aux, nullptr);

    std::cout<<"t = "<<t_aux*hbarc<<std::endl;

    exit(0);*/

    /*std::ofstream outfile(globals->data_path+"/eos_0.dat");

    double e = 0.,
           e_min = 0.01/hbarc,
           e_max = 650./hbarc,
           n = 100000.,
           de = (e_max - e_min)/(n-1.);

    
    double e_aux, nb_aux, 
        p_aux, s_aux, t_aux, mu_b_aux,
        delp_de_aux, delp_dnb_aux, 
        delt_de_aux, delt_dnb_aux,
        delmu_b_de_aux, delmu_b_dnb_aux,
        cs2_aux;

    for(int i = 0; i < int(n); i++){

        e = e_min + de*double(i);
        //lalala

        eos->getValues(e, 0., 
                    &p_aux, &s_aux, &t_aux,  &mu_b_aux,
                    &delp_de_aux, &delp_dnb_aux, 
                    &delt_de_aux, &delt_dnb_aux,
                    &delmu_b_de_aux, &delmu_b_dnb_aux,
                    &cs2_aux, nullptr);

        //outfile<<t_aux*hbarc<<" "<<e/pow(t_aux,4)<<" "<<p_aux/pow(t_aux,4)<<" "<<s_aux/pow(t_aux,3)<<" "<<cs2_aux<<std::endl;
        outfile<<t_aux*hbarc<<" "<<e*hbarc<<" "<<p_aux*hbarc<<" "<<s_aux<<" "<<cs2_aux<<std::endl;

    }

    outfile.close();

    exit(0);*/
