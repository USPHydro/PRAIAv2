#include "vorticity.h"
#include "globals.h"

void lowerVorticity(const double (&g_cov)[4], const double (&w)[4][4], double (&w_cov)[4][4]){
    for(int mu = 0; mu < 4; mu++)
        for(int nu = 0; nu < 4; nu++) w_cov[mu][nu] = g_cov[mu]*g_cov[nu]*w[mu][nu];
}

void vorticityVector(double x0, const double (&u_cov)[4], const double (&w_cov)[4][4], double (&w_vector)[4]){
    for(int mu = 0; mu < 4; mu++) w_vector[mu] = 0.;

    for(int ii = 0; ii < 12; ii++){
        w_vector[even[ii][0]] -= 0.5*u_cov[even[ii][1]]*w_cov[even[ii][2]][even[ii][3]]/x0;
        w_vector[odd[ii][0]]  += 0.5*u_cov[odd[ii][1]]*w_cov[odd[ii][2]][odd[ii][3]]/x0;
    }
}

void thermalVorticity(double T, const double (&u_cov)[4], const double (&dT)[4], const double (&du_cov)[4][4],
                      double (&varpi)[4][4]){
    for(int mu = 0; mu < 4; mu++)
        for(int nu = 0; nu < 4; nu++)
            varpi[mu][nu] = - (du_cov[mu][nu] - du_cov[nu][mu])/(2.*T)
                            + (u_cov[nu]*dT[mu] - u_cov[mu]*dT[nu])/(2.*T*T);
}
