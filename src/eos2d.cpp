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


    *p_aux = 0.;
    *s_aux = 0.;
    *t_aux = 0.;
    *mu_b_aux = 0.;
    *delp_dnb_aux = 0.;
    *delt_dnb_aux = 0.;
    *delmu_b_de_aux = 0.;
    *delmu_b_dnb_aux = 0.;
    *cs2_aux = 0.;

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

    if (d == 2) {

        int en, nn;
        int ii = -1;

        auto smoothstep_tanh = [](double x, double x0, double width) {
            // 1 bem antes da borda, 0 bem depois
            return 0.5 * (1.0 - std::tanh((x - x0) / width));
        };

        auto clamp01 = [](double x) {
            if (x < 0.0) return 0.0;
            if (x > 1.0) return 1.0;
            return x;
        };

        //--------------------------------------
        //1) Escolher a tabela pela energia
        //--------------------------------------
        for (int k = 6; k >= 0; --k) {
            if (e_aux >= e_min[k] && e_aux <= e_max[k]) {
                ii = k;
                break;
            }
        }

        double e_use = e_aux;

        if (ii == -1) {
            std::cerr << "getValues: (e,n) = ("
                    << e_aux << ", " << nb_aux
                    << ") fora do intervalo em energia da EOS." << std::endl;

            // escolhe a borda em energia
            if (e_aux > e_max[6]) {
                e_use = e_max[6];
                ii = 6;
            } else {
                e_use = e_min[0];
                ii = 0;
            }
        }
        int i = ii;

        //--------------------------------------
        //2) Sinal e módulo de n_B
        //--------------------------------------
        double sign_nb = (nb_aux == 0.0 ? 0.0 : std::copysign(1.0, nb_aux));
        double nb_abs  = std::abs(nb_aux);

        //--------------------------------------
        //3) Limites de n_B na tabela escolhida
        //--------------------------------------
        const double nb_min_tab = n_min[i];
        const double nb_max_tab = n_max[i];

        // largura da faixa de transição suave
        // você pode testar 2*dn[i], 5*dn[i], etc.
        const double nb_transition = std::max(2.0 * dn[i], 1e-12);

        // ponto efetivo usado na EOS normal
        double nb_eff_abs = nb_abs;

        if (nb_eff_abs < nb_min_tab) nb_eff_abs = nb_min_tab;
        if (nb_eff_abs > nb_max_tab) nb_eff_abs = nb_max_tab;

        //-------------------------------------
        //4) Interpolação bilinear da EOS normal
        //em (e_use, nb_eff_abs)
        //--------------------------------------
        en = int((e_use      - e_min[i]) / de[i]);
        nn = int((nb_eff_abs - n_min[i]) / dn[i]);

        en = std::min(std::max(en, 0), e_n[i] - 2);
        nn = std::min(std::max(nn, 0), n_n[i] - 2);

        double e0 = e_min[i] + en * de[i];
        double n0 = n_min[i] + nn * dn[i];

        double xe = clamp01((e_use      - e0) / de[i]);
        double xn = clamp01((nb_eff_abs - n0) / dn[i]);

        double w11 = (1.0 - xe) * (1.0 - xn);
        double w12 = (1.0 - xe) * xn;
        double w21 = xe * (1.0 - xn);
        double w22 = xe * xn;

        int idx11 = nn     + n_n[i] * en;
        int idx12 = nn + 1 + n_n[i] * en;
        int idx21 = nn     + n_n[i] * (en + 1);
        int idx22 = nn + 1 + n_n[i] * (en + 1);

        double t_norm =
            w11 * t[i][idx11] + w12 * t[i][idx12]
            + w21 * t[i][idx21] + w22 * t[i][idx22];

        double s_norm =
            w11 * s[i][idx11] + w12 * s[i][idx12]
            + w21 * s[i][idx21] + w22 * s[i][idx22];

        double p_norm =
            w11 * p[i][idx11] + w12 * p[i][idx12]
            + w21 * p[i][idx21] + w22 * p[i][idx22];

        double cs2_norm =
            w11 * cs2[i][idx11] + w12 * cs2[i][idx12]
            + w21 * cs2[i][idx21] + w22 * cs2[i][idx22];

        double mu_norm = 0.0;
        if (nb_eff_abs > 0.0) {
            mu_norm =
                w11 * u[i][idx11] + w12 * u[i][idx12]
                + w21 * u[i][idx21] + w22 * u[i][idx22];
            mu_norm *= sign_nb;
        }

        double delp_de_norm =
        (
            (1.0 - xn) * (p[i][idx21] - p[i][idx11]) +
                xn   * (p[i][idx22] - p[i][idx12])
        ) / de[i];

        double delp_dnb_norm =
        (
            (1.0 - xe) * (p[i][idx12] - p[i][idx11]) +
                xe   * (p[i][idx22] - p[i][idx21])
        ) / dn[i] * sign_nb;

        double delt_de_norm =
        (
            (1.0 - xn) * (t[i][idx21] - t[i][idx11]) +
                xn   * (t[i][idx22] - t[i][idx12])
        ) / de[i];

        double delt_dnb_norm =
        (
            (1.0 - xe) * (t[i][idx12] - t[i][idx11]) +
                xe   * (t[i][idx22] - t[i][idx21])
        ) / dn[i] * sign_nb;

        double delmu_b_de_norm =
        (
            (1.0 - xn) * (u[i][idx21] - u[i][idx11]) +
                xn   * (u[i][idx22] - u[i][idx12])
        ) / de[i] * sign_nb;

        double delmu_b_dnb_norm =
        (
            (1.0 - xe) * (u[i][idx12] - u[i][idx11]) +
                xe   * (u[i][idx22] - u[i][idx21])
        ) / dn[i];

        // --------------------------------------
        // 5) Backup conforme apenas fora do domínio em energia
        // --------------------------------------
        /*bool outside_e_domain = (e_aux < e_min[0] || e_aux > e_max[6]);

        double e_safe = std::max(e_aux, 1e-14);

        double p_conf   = e_safe / 3.0;
        double t_conf   = pow(30.0 * e_safe / pi / pi / g1, 1.0/4.0);
        double s_conf   = pow(30.0 * e_safe / pi / pi / g1, 3.0/4.0)
                        * 2.0 * pi * pi * g1 / 45.0;
        double cs2_conf = 1.0 / 3.0;

        double delp_de_conf = 1.0 / 3.0;
        double delt_de_conf = t_conf / (4.0 * e_safe);

        double mu_conf = 0.0;

        // distância para fora da tabela em energia
        double dist_e = 0.0;
        if (e_aux > e_max[6]) dist_e = e_aux - e_max[6];
        if (e_aux < e_min[0]) dist_e = e_min[0] - e_aux;

        // largura da transição
        double width_e = std::max(5.0 * de[i], 1e-12);

        // peso tanh: 0 perto da tabela, 1 longe
        double w = 0.0;
        if (outside_e_domain) {
            w = 0.5 * (1.0 + std::tanh((dist_e - width_e) / width_e));
            if (w < 0.0) w = 0.0;
            if (w > 1.0) w = 1.0;
        }

        // --------------------------------------
        // 6) Mistura suave tabela -> conforme
        // --------------------------------------
        *p_aux    = (1.0 - w) * p_norm   + w * p_conf;
        *t_aux    = (1.0 - w) * t_norm   + w * t_conf;
        *s_aux    = (1.0 - w) * s_norm   + w * s_conf;
        *mu_b_aux = (1.0 - w) * mu_norm  + w * mu_conf;
        *cs2_aux  = (1.0 - w) * cs2_norm + w * cs2_conf;

        *delp_de_aux    = (1.0 - w) * delp_de_norm    + w * delp_de_conf;
        *delt_de_aux    = (1.0 - w) * delt_de_norm    + w * delt_de_conf;
        *delmu_b_de_aux = (1.0 - w) * delmu_b_de_norm;

        *delp_dnb_aux    = (1.0 - w) * delp_dnb_norm;
        *delt_dnb_aux    = (1.0 - w) * delt_dnb_norm;
        *delmu_b_dnb_aux = (1.0 - w) * delmu_b_dnb_norm;*/

         *p_aux    = p_norm;
         *t_aux    = t_norm;
         *s_aux    = s_norm;
         *mu_b_aux = mu_norm;
         *cs2_aux  = cs2_norm;

         *delp_de_aux    = delp_de_norm;
         *delt_de_aux    = delt_de_norm;
         *delmu_b_de_aux = delmu_b_de_norm;


        auto smoothstep = [](double x) {
            x = std::max(0.0, std::min(1.0, x));
            return x*x*(3.0 - 2.0*x);
        };

        // começa a desligar em 90% da borda
        double nb_start = 0.90 * nb_max_tab;
        double nb_end   = 1.00 * nb_max_tab;

        double x = (nb_abs - nb_start)/(nb_end - nb_start);

        // D = 1 dentro, D = 0 na borda
        double D = 1.0 - smoothstep(x);

        *delp_dnb_aux    = D * delp_dnb_norm;
        *delt_dnb_aux    = D * delt_dnb_norm;
        *delmu_b_dnb_aux = D * delmu_b_dnb_norm;



        // Fora em nB: usa borda, mas não deixa derivada em nB empurrar
        /*if (nb_abs > nb_max_tab) {
            *delp_dnb_aux    = 0.0;
            *delt_dnb_aux    = 0.0;
            *delmu_b_dnb_aux = 0.0;
        }*/

        return;
    }

    //if(d == 2){

        /*int en, nn;
        double deltae1, deltae2, deltan1, deltan2;

        int ii = -1;

        for(int i = 6; i >= 0; i--){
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
        ) / denom;

        int en, nn;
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

        /*int en, nn;
        int ii = -1;

        //--------------------------------------
        //1) Identificar bloco em energia
        //--------------------------------------
        for(int i = 6; i >= 0; i--){
            if(e_aux >= e_min[i] && e_aux <= e_max[i]) {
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

        //--------------------------------------
        //2) Tratar sinal de nb
        //--------------------------------------
        double sign_nb = (nb_aux == 0.0 ? 0.0 : std::copysign(1.0, nb_aux));
        double nb_abs  = std::abs(nb_aux);

        //--------------------------------------
        //3) Índices do grid
        //--------------------------------------
        en = (int)((e_aux  - e_min[i]) / de[i]);
        nn = (int)((nb_abs - n_min[i]) / dn[i]);

        en = std::min(std::max(en, 0), e_n[i] - 2);
        nn = std::min(std::max(nn, 0), n_n[i] - 2);

        //--------------------------------------
        //4) Coordenadas normalizadas
        //--------------------------------------
        double xe = (e_aux  - (e_min[i] + en*de[i])) / de[i];
        double xn = (nb_abs - (n_min[i] + nn*dn[i])) / dn[i];

        if(xe < 0.0) xe = 0.0;
        else if(xe > 1.0) xe = 1.0;

        if(xn < 0.0) xn = 0.0;
        else if(xn > 1.0) xn = 1.0;


        //--------------------------------------
        //5) Pesos bilineares
        //--------------------------------------
        double w11 = (1.0 - xe)*(1.0 - xn);
        double w12 = (1.0 - xe)*xn;
        double w21 = xe*(1.0 - xn);
        double w22 = xe*xn;

        //--------------------------------------
        //6) Índices lineares
        //--------------------------------------
        int idx11 = nn     + n_n[i] * en;
        int idx12 = nn + 1 + n_n[i] * en;
        int idx21 = nn     + n_n[i] * (en + 1);
        int idx22 = nn + 1 + n_n[i] * (en + 1);

        //--------------------------------------
        //7) Interpolação
        //--------------------------------------
        *t_aux = w11*t[i][idx11] + w12*t[i][idx12]
             +   w21*t[i][idx21] + w22*t[i][idx22];

        *s_aux = w11*s[i][idx11] + w12*s[i][idx12]
             +   w21*s[i][idx21] + w22*s[i][idx22];

        *p_aux = w11*p[i][idx11] + w12*p[i][idx12]
             +   w21*p[i][idx21] + w22*p[i][idx22];

        *cs2_aux = w11*cs2[i][idx11] + w12*cs2[i][idx12]
             +     w21*cs2[i][idx21] + w22*cs2[i][idx22];

        //--------------------------------------
        //8) Potencial químico bariônico
        //--------------------------------------
        if(nb_abs > 0.0){
            *mu_b_aux =
                w11*u[i][idx11] + w12*u[i][idx12]
            + w21*u[i][idx21] + w22*u[i][idx22];

            *mu_b_aux *= sign_nb;
        } else {
            *mu_b_aux = 0.0;
        }

        //--------------------------------------
        //9) Derivadas CONSISTENTES
        //--------------------------------------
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
        ) / dn[i];*/


    //}
};