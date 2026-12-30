#include <cmath>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <sstream>

#include "eos2d.h"
#include "globals.h"
#include "massless_gas.h"
#include "table_q5.h"

namespace {
    constexpr double eos_small = 1.0e-16;
    constexpr double eos_energy_floor = 1.0e-14;
    constexpr double eos_cs2_min = 0.01;
    constexpr double eos_cs2_max = 1.0/3.0;

    double finite_or(double value, double fallback) {
        return std::isfinite(value) ? value : fallback;
    }

    double positive_or_floor(double value) {
        value = finite_or(value, eos_small);
        return std::max(eos_small, value);
    }

    double clamp_value(double value, double low, double high) {
        value = finite_or(value, low);
        return std::min(std::max(value, low), high);
    }
}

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
        xi = new double*[7];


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
                    <<" charge_density_q= "<<e_n[i]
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
            xi[i] = new double[e_n[i]*n_n[i]];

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
                            >> xi[i][n_i + n_n[i]*e_i]
                    )){

                        std::cout<<"Invalid EOS File. Content line must be"<<std::endl;
                        std::cout<<"t u s p cs2 xi"<<std::endl;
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

    if(d == 3){
        table.reset(new TableQ5);
        try {
            table->read(eos_path);
        } catch (const std::exception &error) {
            std::cerr << "Error in the EoS (eos = 3): " << error.what() << std::endl;
            exit(1);
        }
        std::cout << "EoS table " << eos_path << ", " << table->n[0] << " x " << table->n[1] << " x " << table->n[2]
                  << " x " << table->n[3] << " points in (ln e, n_B, n_Q, n_5)" << std::endl << table->comment;
    }

    if(d == 4) gas.reset(new MasslessGas(g1));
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
                   double *cs2_aux, double *xi_aux){


    *p_aux = 0.;
    *s_aux = 0.;
    *t_aux = 0.;
    *mu_b_aux = 0.;
    *delp_dnb_aux = 0.;
    *delt_dnb_aux = 0.;
    *delmu_b_de_aux = 0.;
    *delmu_b_dnb_aux = 0.;
    *cs2_aux = 0.;
    if (xi_aux != nullptr) *xi_aux = 0.;

    if(d >= 3){
        const double n[4] = {nb_aux, 0., 0., 0.};
        EosState o;
        getState(e_aux, n, o);
        *p_aux = o.p; *s_aux = o.s; *t_aux = o.T; *mu_b_aux = o.mu[0]; *cs2_aux = o.cs2;
        *delp_de_aux = o.dp_de; *delp_dnb_aux = o.dp_dn[0];
        *delt_de_aux = o.dT_de; *delt_dnb_aux = o.dT_dn[0];
        *delmu_b_de_aux = o.dmu_de[0]; *delmu_b_dnb_aux = o.dmu_dn[0][0];
        return;
    }

    if(d == 0){
        const double e_safe = std::max(e_aux, eos_energy_floor);
        *p_aux = positive_or_floor(e_safe/3.);
        *s_aux = positive_or_floor(pow(30.*e_safe/pi/pi/g1,3./4.)*2.*pi*pi*g1/45.);
        *t_aux = positive_or_floor(pow(30.*e_safe/pi/pi/g1,1./4.));
        *cs2_aux = 1./3.;
        *delp_de_aux = 1./3.;
        *delt_de_aux = positive_or_floor(*t_aux)/(4.0*e_safe);
    } 

    if (d == 1){
        int en;
        double e_use = e_aux;

        if (!std::isfinite(e_use)) e_use = e_min[0];
        e_use = std::min(std::max(e_use, e_min[0]), e_max[0]);

        if(e_use <= e_min[0]) en = 0;
        else {
            if(e_use >= e_max[0]) en = e_n[0] - 2;
            else en = (int)((e_use - e_min[0])/de[0]);
        }

        const double e0 = e_min[0] + en*de[0];
        const double x = clamp_value((e_use - e0)/de[0], 0.0, 1.0);

        *p_aux = positive_or_floor((1.0 - x)*p[0][en] + x*p[0][en+1]);
        *s_aux = positive_or_floor((1.0 - x)*s[0][en] + x*s[0][en+1]);
        *t_aux = positive_or_floor((1.0 - x)*t[0][en] + x*t[0][en+1]);
        *cs2_aux = clamp_value((1.0 - x)*cs2[0][en] + x*cs2[0][en+1], eos_cs2_min, eos_cs2_max);
        *delp_de_aux = clamp_value((p[0][en+1] - p[0][en])/de[0], eos_cs2_min, eos_cs2_max);
        *delt_de_aux = finite_or(*delp_de_aux / *s_aux, 0.0);
    }

    if (d == 2) {

        int en, nn;
        int ii = -1;

        auto clamp01 = [](double x) {
            if (x < 0.0) return 0.0;
            if (x > 1.0) return 1.0;
            return x;
        };

        //--------------------------------------
        //1) Escolher a tabela pela energia
        //--------------------------------------
        if (!std::isfinite(e_aux)) e_aux = e_min[0];
        if (!std::isfinite(nb_aux)) nb_aux = 0.0;

        for (int k = 6; k >= 0; --k) {
            if (e_aux >= e_min[k] && e_aux <= e_max[k]) {
                ii = k;
                break;
            }
        }

        double e_use = e_aux;
        const bool below_e_domain = (e_aux < e_min[0]);
        const bool above_e_domain = (e_aux > e_max[6]);

        if (ii == -1) {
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

        double xi_norm =
            w11 * xi[i][idx11] + w12 * xi[i][idx12]
            + w21 * xi[i][idx21] + w22 * xi[i][idx22];

        double mu_norm = 0.0;
        if (nb_eff_abs > 0.0) {
            mu_norm =
                w11 * u[i][idx11] + w12 * u[i][idx12]
                + w21 * u[i][idx21] + w22 * u[i][idx22];
            mu_norm *= sign_nb;
        }

        s_norm = (e_aux + p_norm - mu_norm*nb_aux)/(t_norm + eos_small);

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

        p_norm = positive_or_floor(p_norm);
        t_norm = positive_or_floor(t_norm);
        s_norm = positive_or_floor(s_norm);
        mu_norm = finite_or(mu_norm, 0.0);
        delp_de_norm = clamp_value(delp_de_norm, eos_cs2_min, eos_cs2_max);
        delp_dnb_norm = finite_or(delp_dnb_norm, 0.0);
        delt_de_norm = finite_or(delt_de_norm, 0.0);
        delt_dnb_norm = finite_or(delt_dnb_norm, 0.0);
        delmu_b_de_norm = finite_or(delmu_b_de_norm, 0.0);
        delmu_b_dnb_norm = finite_or(delmu_b_dnb_norm, 0.0);
        cs2_norm = clamp_value(cs2_norm , eos_cs2_min, eos_cs2_max);
        xi_norm = std::max(0.0, finite_or(xi_norm, 0.0));
        
        if (below_e_domain) {
            const double e_safe = std::max(e_aux, eos_energy_floor);
            const double ratio = clamp_value(e_safe/std::max(e_min[0], eos_energy_floor), 0.0, 1.0);
            const double ratio_t = std::pow(ratio, 0.25);
            const double ratio_s = std::pow(ratio, 0.75);

            p_norm *= ratio;
            t_norm *= ratio_t;
            s_norm *= ratio_s;
            mu_norm *= ratio_t;

            delp_de_norm = clamp_value(p_norm/e_safe, eos_cs2_min, eos_cs2_max);
            delt_de_norm = finite_or(0.25*t_norm/e_safe, 0.0);
            delmu_b_de_norm = finite_or(0.25*mu_norm/e_safe, 0.0);

            delp_dnb_norm *= ratio;
            delt_dnb_norm *= ratio_t;
            delmu_b_dnb_norm *= ratio_t;
        } else if (above_e_domain) {
            delp_de_norm = clamp_value(delp_de_norm, eos_cs2_min, eos_cs2_max);
            delt_de_norm = finite_or(delt_de_norm, 0.0);
            delmu_b_de_norm = finite_or(delmu_b_de_norm, 0.0);
        }

        *p_aux    = p_norm;
        *t_aux    = t_norm;
        *mu_b_aux = mu_norm;
        *s_aux    = s_norm;
        *cs2_aux  =  cs2_norm;
        if (xi_aux != nullptr) *xi_aux = xi_norm;
        *delp_de_aux    = delp_de_norm;
        *delt_de_aux    = delt_de_norm;
        *delmu_b_de_aux = delmu_b_de_norm;    
        *delp_dnb_aux    = delp_dnb_norm;
        *delt_dnb_aux    = delt_dnb_norm;
        *delmu_b_dnb_aux = delmu_b_dnb_norm;

        return;
    }
};

bool EOS::hasAxis(int charge) const {
    if(d != 3) return hasAllCharges() && charge != 2;
    const int axis[4] = {1, 2, 0, 3};
    return axis[charge] > 0 && table->n[axis[charge]] > 1;
}

void EOS::getState(double e, const double (&n)[4], EosState &o){
    o = EosState();

    if(d <= 2){
        getValues(e, n[0], &o.p, &o.s, &o.T, &o.mu[0], &o.dp_de, &o.dp_dn[0], &o.dT_de, &o.dT_dn[0],
                  &o.dmu_de[0], &o.dmu_dn[0][0], &o.cs2, &o.xi);
        return;
    }

    const int charge[3] = {0, 1, 3};             // B, Q and 5 in the arrays of PRAIA
    const double dens[3] = {n[0], n[1], n[3]};

    if(d == 3){
        TableQ5Point q;
        table->interpolate(e, dens, q);
        o.p = positive_or_floor(q.p);
        o.s = positive_or_floor(q.s);
        o.T = positive_or_floor(q.T);
        o.cs2 = clamp_value(q.cs2, eos_cs2_min, eos_cs2_max);
        o.fit_BQ = q.fit_BQ;
        o.fit_5 = q.fit_5;
        o.dp_de = clamp_value(q.dp_de, eos_cs2_min, 1.);
        o.dT_de = finite_or(q.dT_de, 0.);
        for(int a = 0; a < 3; a++){
            o.mu[charge[a]] = q.mu[a];
            o.dmu_de[charge[a]] = finite_or(q.dmu_de[a], 0.);
            o.dp_dn[charge[a]] = finite_or(q.dp_dn[a], 0.);
            o.dT_dn[charge[a]] = finite_or(q.dT_dn[a], 0.);
            for(int b = 0; b < 3; b++) o.dmu_dn[charge[a]][charge[b]] = finite_or(q.dmu_dn[a][b], 0.);
        }
        return;
    }

    const double e_safe = std::max(finite_or(e, eos_energy_floor), eos_energy_floor);
    double n_safe[3], x[4], J[4][4];             // x = (T, mu_B, mu_Q, mu_5), J = d x/d(e, n)
    for(int a = 0; a < 3; a++) n_safe[a] = finite_or(dens[a], 0.);
    if(!gas->invert(e_safe, n_safe, x, J)){
        std::cerr << "[EOS WARNING] eos = 4 did not converge at e = " << e << ", n_B = " << dens[0] << ", n_Q = " << dens[1]
                  << ", n_5 = " << dens[2] << std::endl;
    }
    o.p = e_safe/3.;
    o.T = x[0];
    o.s = 4.*o.p;
    for(int a = 0; a < 3; a++) o.s -= x[a+1]*n_safe[a];
    o.s /= o.T;
    o.cs2 = o.dp_de = 1./3.;
    o.dT_de = J[0][0];
    for(int a = 0; a < 3; a++){
        o.mu[charge[a]] = x[a+1];
        o.dmu_de[charge[a]] = J[a+1][0];
        o.dT_dn[charge[a]] = J[0][a+1];
        for(int b = 0; b < 3; b++) o.dmu_dn[charge[a]][charge[b]] = J[a+1][b+1];
    }
}
