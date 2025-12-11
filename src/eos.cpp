/*#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>

#include "eos.hpp"
#include "globals.hpp"

EOS::EOS(std::string eos_path){
    
    std::ifstream eos_file(eos_path);

    if (!eos_file.is_open()) {
        std::cout<<"EOS file "<<eos_path<<" does not exist!"<<std::endl;
        exit(1);
    } else {
         if (eos_file.peek() == std::ifstream::traits_type::eof()) {
            std::cout<<"EOS file "<<eos_path<<" is empty!"<<std::endl;
            exit(1);
         }
    }
    
    std::string line;
    getline(eos_file, line);
    std::istringstream  iss(line);

    if(!(iss >> this->e_n >> this->e_min >> this->e_max)){
        std::cout<<"Invalid EOS File. First line must be"<<std::endl;
        std::cout<<"e_n e_min e_max"<<std::endl;
        std::cout<<"File "<<eos_path<<" has"<<std::endl;
        std::cout<<line<<std::endl;
        exit(1);
    }

    this->de = (this->e_max - this->e_min)/double(this->e_n -1);

    this->p   = new double[this->e_n];
    this->t   = new double[this->e_n];
    this->s   = new double[this->e_n];
    this->cs2 = new double[this->e_n];

    //for(int i = 0; i < this->n_n; i++){
        for(int j = 0; j < this->e_n; j++){

            getline(eos_file, line);
            iss.clear(); 
            iss.str(line);

            if(!(
                iss >>   this->p[j]
                    >>   this->t[j]
                    >>   this->s[j]
                    >> this->cs2[j]
            )){

                std::cout<<"Invalid EOS File. Content line must be"<<std::endl;
                std::cout<<"p s t cs2"<<std::endl;
                std::cout<<"File "<<eos_path<<" has"<<std::endl;
                std::cout<<line<<std::endl;
                exit(1);
       
            } else {

                // Convert Units

            }
        }
    //}
};

EOS::~EOS(){

    delete p;
    delete s;
    delete t;
    delete cs2;

};

double EOS::getP(double e){
    int en = 0;

    if(e <= this->e_min) en = 0;
    else {
        if(e >= this->e_max) en = this->e_n - 2;
        else en = (int)((this->e_n-1)*(e - this->e_min)/(this->e_max - this->e_min));
    }


    return (e - this->e_min)/(this->e_max - this->e_min)*(this->p[en+1] - this->p[en]) + this->p[en];
    //return e/3.;
};

double EOS::getS(double e){
    int en = 0;

    if(e <= this->e_min) en = 0;
    else {
        if(e >= this->e_max) en = this->e_n - 2;
        else en = (int)((this->e_n-1)*(e - this->e_min)/(this->e_max - this->e_min));
    }


    return (e - this->e_min)/(this->e_max - this->e_min)*(this->s[en+1] - this->s[en]) + this->s[en];
    //return pow(30.*e/pi/pi/g1,3./4.)*2.*pi*pi*g1/45.;
};

double EOS::getT(double e){
    int en = 0;

    if(e <= this->e_min) en = 0;
    else {
        if(e >= this->e_max) en = this->e_n - 2;
        else en = (int)((this->e_n-1)*(e - this->e_min)/(this->e_max - this->e_min));
    }


    return (e - this->e_min)/(this->e_max - this->e_min)*(this->t[en+1] - this->t[en]) + this->t[en];
    //return pow(30.*e/pi/pi/g1, 1./4.);
};

double EOS::getCs2(double e){
    // calcula dp/de como (p[en+1] - p[en]) / de
    int en = 0;

    if(e <= this->e_min) en = 0;
    else {
        if(e >= this->e_max) en = this->e_n - 2;
        else en = (int)((this->e_n-1)*(e - this->e_min)/(this->e_max - this->e_min));
    }

    // de já foi calculado no construtor: spacing uniforme em e
    double dp = this->p[en+1] - this->p[en];
    return dp / this->de;
}*/
