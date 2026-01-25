#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>

#include "eos2d.hpp"
#include "globals.hpp"

EOS::EOS(std::string eos_path, int d_){

    d = d_;

    if(d == 1){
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

        e_n = new int[1];
        de = new double[1];
        e_min = new double[1];
        e_max = new double[1];

        p = new double*[1];
        t = new double*[1];
        s = new double*[1];
        cs2 = new double*[1];

        std::string line;
        getline(eos_file, line);
        std::istringstream  iss(line);

        if(!(iss >> e_n[0] >> e_min[0] >> e_max[0])){
            std::cout<<"Invalid EOS File. First line must be"<<std::endl;
            std::cout<<"e_n e_min e_max"<<std::endl;
            std::cout<<"File "<<eos_path<<" has"<<std::endl;
            std::cout<<line<<std::endl;
            exit(1);
        }

        de[0] = (e_max[0] - e_min[0])/double(e_n[0] -1);

        p[0] = new double[e_n[0]];
        t[0] = new double[e_n[0]];
        s[0] = new double[e_n[0]];
        cs2[0] = new double[e_n[0]];

        for(int j = 0; j < e_n[0]; j++){

            getline(eos_file, line);
            iss.clear(); 
            iss.str(line);

            if(!(
                iss >> p[0][j]
                    >> t[0][j]
                    >> s[0][j]
                    >> cs2[0][j]
            )){

                std::cout<<"Invalid EOS File. Content line must be"<<std::endl;
                std::cout<<"p s t cs2"<<std::endl;
                std::cout<<"File "<<eos_path<<" has"<<std::endl;
                std::cout<<line<<std::endl;
                exit(1);
    
            } else {


            }
        }
    }


    if(d == 2){

        e_n = new int[7];
        de = new double[7];
        e_min = new double[7];
        e_max = new double[7];

        n_n = new int[7];
        dn = new double[7];
        n_min = new double[7];
        n_max = new double[7];

        p = new double*[7];
        t = new double*[7];
        u = new double*[7];
        s = new double*[7];
        cs2 = new double*[7];


        for(int i = 0; i < 7; i++){
    
            std::string path_file = eos_path+std::to_string(i+1)+".dat";

            std::ifstream eos_file(path_file);
            if (!eos_file) {
                throw std::runtime_error("EOS file " + path_file + " cannot be opened!");
            }

            std::string line;
            getline(eos_file, line);
            std::istringstream  iss(line);

            if(!(iss >> e_n[i] >> e_min[i] >> e_max[i] >> n_n[i] >> n_min[i] >> n_max[i])){
                std::cout<<"Invalid EOS File. First line must be"<<std::endl;
                std::cout<<"e_n e_min e_max n_n dn n_min n_max"<<std::endl;
                std::cout<<"File has"<<std::endl;
                std::cout<<line<<std::endl;
                exit(1);
            }

            /*std::cout<<"emin= "<<e_min[i]
                    <<" emax= "<<e_max[i]
                    <<" ne= "<<e_n[i]
                    <<" nmin= "<<n_min[i]
                    <<" nmax= "<<n_max[i]
                    <<" nn= "<<n_n[i]<<std::endl;*/



            e_min[i] /= hbarc;
            e_max[i] /= hbarc;



            de[i] = (e_max[i] - e_min[i])/double(e_n[i]);
            dn[i] = (n_max[i] - n_min[i])/double(n_n[i]);

            p[i]   = new double[e_n[i]*n_n[i]];
            t[i]   = new double[e_n[i]*n_n[i]];
            u[i]   = new double[e_n[i]*n_n[i]];
            s[i]   = new double[e_n[i]*n_n[i]];
            cs2[i] = new double[e_n[i]*n_n[i]];

            for(int e_i = 0; e_i < e_n[i]; e_i++){
                for(int n_i = 0; n_i < n_n[i]; n_i++){
                    getline(eos_file, line);
                    iss.clear(); 
                    iss.str(line);

                    if(!(
                        iss >> t[i]  [n_i + n_n[i]*e_i]
                            >> u[i]  [n_i + n_n[i]*e_i]
                            >> s[i]  [n_i + n_n[i]*e_i]
                            >> p[i]  [n_i + n_n[i]*e_i]
                            >> cs2[i][n_i + n_n[i]*e_i]
                    )){

                        std::cout<<"Invalid EOS File. Content line must be"<<std::endl;
                        std::cout<<"t u s p cs2"<<std::endl;
                        std::cout<<"File has"<<std::endl;
                        std::cout<<line<<std::endl;
                        exit(1);
            
                    } else {

                        t[i][n_i + n_n[i]*e_i] /= hbarc;
                        u[i][n_i + n_n[i]*e_i] /= hbarc;
                        p[i][n_i + n_n[i]*e_i] /= hbarc;
                    }
                }
            }

            eos_file.close();
        }
    }


};

EOS::~EOS(){

    //for(int i = 0; i < d; i++){
    //    delete
    //}

    //delete p;
    //delete s;
    //delete t;
    //delete cs2;

};


void EOS::getValues(double e_aux, double nb_aux, 
				   double *p_aux, double *s_aux, double *t_aux, double *mu_b_aux,
				   double *delp_de_aux, double *delp_dnb_aux, 
                   double *delt_de_aux, double *delt_dnb_aux,
                   double *delmu_b_de_aux, double *delmu_b_dnb_aux,
                   double *cs2_aux){

    *mu_b_aux = 0.;
    *delp_dnb_aux = 0.;
    *delt_dnb_aux = 0.;
    *delmu_b_de_aux = 0.;
    *delmu_b_dnb_aux = 0.;

    if(d == 0){
        *p_aux = e_aux/3.;
        *s_aux = pow(30.*e_aux/pi/pi/g1,3./4.)*2.*pi*pi*g1/45.;
        *t_aux = pow(30.*e_aux/pi/pi/g1,1./4.);
        *cs2_aux = 1./3.;
        *delp_de_aux = 1./3.;
        *delt_de_aux = *delp_de_aux / *s_aux;
    } 

    if (d == 1){
        int en;

        if(e_aux <= e_min[0]) en = 0;
        else {
            if(e_aux >= e_max[0]) en = e_n[0] - 2;
            else en = (int)((e_n[0]-1)*(e_aux - e_min[0])/(e_max[0] - e_min[0]));
        }

        *p_aux = (e_aux - e_min[0])/(e_max[0] - e_min[0])*(p[0][en+1] - p[0][en]) + p[0][en];
        *s_aux = (e_aux - e_min[0])/(e_max[0] - e_min[0])*(s[0][en+1] - s[0][en]) + s[0][en];
        *t_aux = (e_aux - e_min[0])/(e_max[0] - e_min[0])*(t[0][en+1] - t[0][en]) + t[0][en];
        *cs2_aux = (e_aux - e_min[0])/(e_max[0] - e_min[0])*(cs2[0][en+1] - cs2[0][en]) + cs2[0][en];
        *delp_de_aux = (p[0][en+1] - p[0][en])/de[0];
        *delt_de_aux = *delp_de_aux / *s_aux;
    }

    if(d == 2){

        /*int en, nn;
        double deltae1, deltae2, deltan1, deltan2;

        int ii = -1;

        for(int i = 0; i < 7; i++){
            if(e_aux >= e_min[i] && e_aux < e_max[i]) {
                ii = i;
                break;
            }
        }

        if(ii == -1){
            std::cerr << "getValues: (e,n) = (" << e_aux << ", " << nb_aux << ") out of EOS range!" << std::endl;
            if(e_aux > e_max[6]) { e_aux = e_max[6]; ii = 5; }   // use last interval
            if(e_aux < e_min[0]) { e_aux = e_min[0]; ii = 0; }   // use first interval
        }

        int i = ii;

        double nnn;
        if (nb_aux == 0) nnn = 0;
        else nnn = nb_aux / fabs(nb_aux);
        nb_aux = fabs(nb_aux);

        // compute en, nn (fractions mapped to integer cell indices)
        if(e_max[i] == e_min[i]){
            en = 0;
        } else {
            en = (int)((e_n[i]-1) * (e_aux - e_min[i]) / (e_max[i] - e_min[i]));
        }

        if(n_max[i] == n_min[i]){
            nn = 0;
        } else {
            nn = (nb_aux <= n_min[i]) ? 0 :
                (nb_aux >= n_max[i]) ? n_n[i] - 2 :
                (int)((n_n[i]-1) * (nb_aux - n_min[i]) / (n_max[i] - n_min[i]));
        }

        // clamp en, nn to safe ranges so en+1 and nn+1 exist
        if(en < 0) en = 0;
        if(en > e_n[i] - 2) en = e_n[i] - 2;
        if(nn < 0) nn = 0;
        if(nn > n_n[i] - 2) nn = n_n[i] - 2;

        // protect de/dn from zero (avoid division by zero). Prefer to fail earlier but guard here.
        double de_loc = de[i];
        double dn_loc = dn[i];

        deltae1 = e_aux - (e_min[i] + en * de_loc);
        deltae2 = (e_min[i] + (en+1) * de_loc) - e_aux;
        deltan1 = nb_aux - (n_min[i] + nn * dn_loc);
        deltan2 = (n_min[i] + (nn+1) * dn_loc) - nb_aux;

        double w11 = deltae2 * deltan2;
        double w12 = deltae2 * deltan1;
        double w21 = deltae1 * deltan2;
        double w22 = deltae1 * deltan1;

        int idx11 = nn     + n_n[i] * en;
        int idx12 = nn + 1 + n_n[i] * en;
        int idx21 = nn     + n_n[i] * (en + 1);
        int idx22 = nn + 1 + n_n[i] * (en + 1);

        double denom = de_loc * dn_loc;

        *t_aux  = (w11 * t[i][idx11] + w12 * t[i][idx12]
            + w21 * t[i][idx21] + w22 * t[i][idx22]) / denom;

        *s_aux   = (w11 * s[i][idx11] + w12 * s[i][idx12]
            + w21 * s[i][idx21] + w22 * s[i][idx22]) / denom;

        *p_aux   = (w11 * p[i][idx11] + w12 * p[i][idx12]
            + w21 * p[i][idx21] + w22 * p[i][idx22]) / denom;

        *cs2_aux   = (w11 * cs2[i][idx11] + w12 * cs2[i][idx12]
            + w21 * cs2[i][idx21] + w22 * cs2[i][idx22]) / denom;

        // restore sign to nb_aux for downstream usage
        nb_aux *= nnn;

        if(nb_aux != 0.) *mu_b_aux = ((e_aux + *p_aux) - (*t_aux)*(*s_aux)) / (nb_aux);

        // partial derivatives: follow bilinear derivative formulas
        *delp_de_aux = (
            (p[i][idx21] - p[i][idx11]) * deltan2 +
            (p[i][idx22] - p[i][idx12]) * deltan1
        ) / denom;

        // derivative wrt signed nb (apply nnn to convert from positive-grid derivative to signed)
        *delp_dnb_aux = (
            (p[i][idx12] - p[i][idx11]) * deltae2 +
            (p[i][idx22] - p[i][idx21]) * deltae1
        ) / denom * nnn;

        *delt_de_aux = (
            (t[i][idx21] - t[i][idx11]) * deltan2 +
            (t[i][idx22] - t[i][idx12]) * deltan1
        ) / denom;

        *delt_dnb_aux = (
            (t[i][idx12] - t[i][idx11]) * deltae2 +
            (t[i][idx22] - t[i][idx21]) * deltae1
        ) / denom * nnn;

        // derivatives of mu_b: following your comment, sign cancels so we do not multiply by nnn here
        *delmu_b_de_aux = (
            (u[i][idx21] - u[i][idx11]) * deltan2 +
            (u[i][idx22] - u[i][idx12]) * deltan1
        ) / denom * nnn;

        *delmu_b_dnb_aux = (
            (u[i][idx12] - u[i][idx11]) * deltae2 +
            (u[i][idx22] - u[i][idx21]) * deltae1
        ) / denom;*/

        /*int en, nn;
        double deltae1, deltae2, deltan1, deltan2;

        int ii = -1;

        for(int i = 0; i < 7; i++){
            if(e_aux >= e_min[i] && e_aux < e_max[i]) {
                ii = i;
                break;
            } 
        }

        if(ii == -1){
            std::cerr << "getValues: (e,n) = (" << e_aux << ", " << nb_aux << ") out of EOS range!" << std::endl;
            if(e_aux > e_max[6]) {e_aux = e_max[6]; ii = 6;}
            if(e_aux < e_min[0]) {e_aux = e_min[0]; ii = 0;}
        }

        int i = ii;


        double nnn;
        if (nb_aux == 0) nnn = 0;
        else nnn = nb_aux/fabs(nb_aux);
        nb_aux = fabs(nb_aux);

        en = (int)((e_n[i]-1)*(e_aux - e_min[i])/(e_max[i] - e_min[i]));
        nn = (nb_aux >= n_max[i]) ? n_n[i] - 1 : 
             (int)((n_n[i]-1)*(nb_aux - n_min[i])/(n_max[i] - n_min[i]));

        deltae1 = e_aux - (e_min[i] + en * de[i]); 
        deltae2 = (e_min[i] + (en+1) * de[i]) - e_aux;
        deltan1 = nb_aux - (n_min[i] + nn * dn[i]); 
        deltan2 = (n_min[i] + (nn+1) * dn[i]) - nb_aux;

        double w11 = deltae2 * deltan2;
        double w12 = deltae2 * deltan1;
        double w21 = deltae1 * deltan2;
        double w22 = deltae1 * deltan1;

        int idx11 = nn     + n_n[i] * en;
        int idx12 = nn + 1 + n_n[i] * en;
        int idx21 = nn     + n_n[i] * (en + 1);
        int idx22 = nn + 1 + n_n[i] * (en + 1);

        *t_aux  =       (w11 * t[i][idx11] + w12 * t[i][idx12]
                        + w21 * t[i][idx21] + w22 * t[i][idx22]) / (de[i] * dn[i]);

        *s_aux   =      (w11 * s[i][idx11] + w12 * s[i][idx12]
                        + w21 * s[i][idx21] + w22 * s[i][idx22]) / (de[i] * dn[i]);

        *p_aux   =      (w11 * p[i][idx11] + w12 * p[i][idx12]
                        + w21 * p[i][idx21] + w22 * p[i][idx22]) / (de[i] * dn[i]);

        *cs2_aux   =    (w11 * cs2[i][idx11] + w12 * cs2[i][idx12]
                        + w21 * cs2[i][idx21] + w22 * cs2[i][idx22]) / (de[i] * dn[i]);

        if(nb_aux != 0.){

            *mu_b_aux =     (w11 * u[i][idx11] + w12 * u[i][idx12]
                            + w21 * u[i][idx21] + w22 * u[i][idx22]) / (de[i] * dn[i]);
            nb_aux *= nnn;
            *mu_b_aux *= nnn;

        } else {
            *mu_b_aux = 0.;
        }



        //if(nb_aux != 0.) *mu_b_aux = ((e_aux + *p_aux) - (*t_aux)*(*s_aux))/(nb_aux);

        *delp_de_aux= (
            (p[i][idx21] - p[i][idx11]) * deltan2 +
            (p[i][idx22] - p[i][idx12]) * deltan1
        ) / (de[i] * dn[i]);

        *delp_dnb_aux = (
            (p[i][idx12] - p[i][idx11]) * deltae2 +
            (p[i][idx22] - p[i][idx21]) * deltae1
        ) / (dn[i] * de[i])*nnn;

        *delt_de_aux= (
            (t[i][idx21] - t[i][idx11]) * deltan2 +
            (t[i][idx22] - t[i][idx12]) * deltan1
        ) / (de[i] * dn[i]);

        *delt_dnb_aux = (
            (t[i][idx12] - t[i][idx11]) * deltae2 +
            (t[i][idx22] - t[i][idx21]) * deltae1
        ) / (dn[i] * de[i])*nnn;

        *delmu_b_de_aux = (
            (u[i][idx21] - u[i][idx11]) * deltan2 +
            (u[i][idx22] - u[i][idx12]) * deltan1
        ) / (de[i] * dn[i])*nnn;

        *delmu_b_dnb_aux = (
            (u[i][idx12] - u[i][idx11]) * deltae2 +
            (u[i][idx22] - u[i][idx21]) * deltae1
        ) / (dn[i] * de[i]);*/

        int en, nn;
        int ii = -1;

        /*--------------------------------------
        1) Identificar bloco em energia
        --------------------------------------*/
        for(int i = 0; i < 7; i++){
            if(e_aux > e_min[i] && e_aux < e_max[i]) {
                ii = i;
                break;
            }
        }

        if(ii == -1){
            std::cerr << "getValues: (e,n) = (" 
                    << e_aux << ", " << nb_aux 
                    << ") out of EOS range!" << std::endl;

            if(e_aux > e_max[6]) { e_aux = e_max[6]; ii = 6; }
            if(e_aux <  e_min[0]) { e_aux = e_min[0]; ii = 0; }
        }

        int i = ii;

        /*--------------------------------------
        2) Tratar sinal de nb
        --------------------------------------*/
        double sign_nb = (nb_aux == 0.0 ? 0.0 : std::copysign(1.0, nb_aux));
        double nb_abs  = std::abs(nb_aux);

        /*--------------------------------------
        3) Índices do grid
        --------------------------------------*/
        en = (int)((e_aux  - e_min[i]) / de[i]);
        nn = (int)((nb_abs - n_min[i]) / dn[i]);

        en = std::min(std::max(en, 0), e_n[i] - 2);
        nn = std::min(std::max(nn, 0), n_n[i] - 2);

        /*--------------------------------------
        4) Coordenadas normalizadas
        --------------------------------------*/
        double xe = (e_aux  - (e_min[i] + en*de[i])) / de[i];
        double xn = (nb_abs - (n_min[i] + nn*dn[i])) / dn[i];

        if(xe < 0.0) xe = 0.0;
        else if(xe > 1.0) xe = 1.0;

        if(xn < 0.0) xn = 0.0;
        else if(xn > 1.0) xn = 1.0;


        /*--------------------------------------
        5) Pesos bilineares
        --------------------------------------*/
        double w11 = (1.0 - xe)*(1.0 - xn);
        double w12 = (1.0 - xe)*xn;
        double w21 = xe*(1.0 - xn);
        double w22 = xe*xn;

        /*--------------------------------------
        6) Índices lineares
        --------------------------------------*/
        int idx11 = nn     + n_n[i] * en;
        int idx12 = nn + 1 + n_n[i] * en;
        int idx21 = nn     + n_n[i] * (en + 1);
        int idx22 = nn + 1 + n_n[i] * (en + 1);

        /*--------------------------------------
        7) Interpolação
        --------------------------------------*/
        *t_aux =
            w11*t[i][idx11] + w12*t[i][idx12]
        + w21*t[i][idx21] + w22*t[i][idx22];

        *s_aux =
            w11*s[i][idx11] + w12*s[i][idx12]
        + w21*s[i][idx21] + w22*s[i][idx22];

        *p_aux =
            w11*p[i][idx11] + w12*p[i][idx12]
        + w21*p[i][idx21] + w22*p[i][idx22];

        *cs2_aux =
            w11*cs2[i][idx11] + w12*cs2[i][idx12]
        + w21*cs2[i][idx21] + w22*cs2[i][idx22];

        /*--------------------------------------
        8) Potencial químico bariônico
        --------------------------------------*/
        if(nb_abs > 0.0){
            *mu_b_aux =
                w11*u[i][idx11] + w12*u[i][idx12]
            + w21*u[i][idx21] + w22*u[i][idx22];

            *mu_b_aux *= sign_nb;
        } else {
            *mu_b_aux = 0.0;
        }

        /*--------------------------------------
        9) Derivadas CONSISTENTES
        --------------------------------------*/
        *delp_de_aux =
        (
        (1.0 - xn)*(p[i][idx21] - p[i][idx11]) +
                xn *(p[i][idx22] - p[i][idx12])
        ) / de[i];

        *delp_dnb_aux =
        (
        (1.0 - xe)*(p[i][idx12] - p[i][idx11]) +
                xe *(p[i][idx22] - p[i][idx21])
        ) / dn[i] * sign_nb;

        *delt_de_aux =
        (
        (1.0 - xn)*(t[i][idx21] - t[i][idx11]) +
                xn *(t[i][idx22] - t[i][idx12])
        ) / de[i];

        *delt_dnb_aux =
        (
        (1.0 - xe)*(t[i][idx12] - t[i][idx11]) +
                xe *(t[i][idx22] - t[i][idx21])
        ) / dn[i] * sign_nb;

        *delmu_b_de_aux =
        (
        (1.0 - xn)*(u[i][idx21] - u[i][idx11]) +
                xn *(u[i][idx22] - u[i][idx12])
        ) / de[i] * sign_nb;

        *delmu_b_dnb_aux =
        (
        (1.0 - xe)*(u[i][idx12] - u[i][idx11]) +
                xe *(u[i][idx22] - u[i][idx21])
        ) / dn[i];


    }
};