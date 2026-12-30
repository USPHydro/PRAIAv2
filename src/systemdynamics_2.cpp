#include "systemdynamics_2.h"
#include "kernel.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

MatrixIndex2::MatrixIndex2() {
    for (int mu = 0; mu < 4; mu++) {
        for (int nu = 0; nu < 4; nu++) {
            Dcharge_diffusion[mu][nu] = -1;
            Dshear[mu][nu] = -1;
            sigma[mu][nu] = -1;
            omega[mu][nu] = -1;
        }
    }
}

// Adiciona uma nova coluna/linha no vetor de incognitas.
static int addIndex2(int* size) {
    int id = *size;
    *size += 1;
    return id;
}

// Define quais variaveis entram na matriz de acordo com as flags.
void buildMatrixIndex2(Globals* globals, MatrixIndex2* idx) {
    *idx = MatrixIndex2();

    idx->De = addIndex2(&idx->size);

    // Incluo Du0 como variavel auxiliar para manter as equacoes limpas.
    for (int mu = 0; mu <= 3; mu++) {
        idx->Du[mu] = addIndex2(&idx->size);
    }

    if (globals->baryon_density_mode >= 1) idx->Dcharge_density[0] = addIndex2(&idx->size);
    if (globals->electric_density_mode >= 1) idx->Dcharge_density[1] = addIndex2(&idx->size);
    if (globals->strangeness_density_mode >= 1) idx->Dcharge_density[2] = addIndex2(&idx->size);
    if (globals->axial_density_mode >= 1) idx->Dcharge_density[3] = addIndex2(&idx->size);

    if (globals->baryon_diffusion_mode >= 1) {
        for (int mu = 0; mu <= 3; mu++) idx->Dcharge_diffusion[0][mu] = addIndex2(&idx->size);
    }
    if (globals->electric_diffusion_mode >= 1) {
        for (int mu = 0; mu <= 3; mu++) idx->Dcharge_diffusion[1][mu] = addIndex2(&idx->size);
    }
    if (globals->strangeness_diffusion_mode >= 1) {
        for (int mu = 0; mu <= 3; mu++) idx->Dcharge_diffusion[2][mu] = addIndex2(&idx->size);
    }
    if (globals->axial_diffusion_mode >= 1) {
        for (int mu = 0; mu <= 3; mu++) idx->Dcharge_diffusion[3][mu] = addIndex2(&idx->size);
    }

    if (globals->bulk_viscosity_mode >= 1) idx->Dbulk = addIndex2(&idx->size);

    if (globals->shear_viscosity_mode >= 1) {
        for (int nu = 1; nu <= 3; nu++) {
            for (int mu = nu; mu <= 3; mu++) {
                idx->Dshear[mu][nu] = addIndex2(&idx->size);
            }
        }
    }

    // Quantidades dinamicas auxiliares. Elas nao sao evoluidas pelo RK, mas
    // sao calculadas sempre porque podem ser usadas em analises e acoplamentos.
    idx->theta = addIndex2(&idx->size);

    for (int nu = 1; nu <= 3; nu++) {
        for (int mu = nu; mu <= 3; mu++) {
            idx->sigma[mu][nu] = addIndex2(&idx->size);
        }
    }

    // Bloqueado temporariamente para testes: mantemos theta e sigma,
    // mas nao incluimos omega^{ij} nem omega^i na matriz.
    /*
    for (int nu = 1; nu <= 3; nu++) {
        for (int mu = nu + 1; mu <= 3; mu++) {
            idx->omega[mu][nu] = addIndex2(&idx->size);
        }
    }

    for (int mu = 1; mu <= 3; mu++) {
        idx->omega_vec[mu] = addIndex2(&idx->size);
    }
    */
}

struct MatrixSystem2 {
    Globals* globals = nullptr;
    MatrixIndex2 idx;
    int n = 0;
    std::vector<double> M;
    std::vector<double> F;
    std::vector<double> a;
    std::vector<int> pivot;

    void setup(Globals* current_globals) {
        if (globals != current_globals) {
            globals = current_globals;
            buildMatrixIndex2(globals, &idx);
            n = idx.size;
            M.resize(n * n);
            F.resize(n);
            a.resize(n);
            pivot.resize(n);
        }
    }

    void clear() {
        std::fill(M.begin(), M.end(), 0.0);
        std::fill(F.begin(), F.end(), 0.0);
        std::fill(a.begin(), a.end(), 0.0);
    }

    double& at(int row, int col) {
        return M[row * n + col];
    }
};

static MatrixSystem2& matrixSystem2(Globals* globals) {
    thread_local MatrixSystem2 system;
    system.setup(globals);
    system.clear();
    return system;
}

// Soma um coeficiente na matriz M(row,col).
static void addM2(MatrixSystem2& system, int row, int col, double value) {
    if (row < 0 || col < 0) return;
    system.at(row, col) += value;
}

// Define o lado direito F(row).
static void setF2(MatrixSystem2& system, int row, double value) {
    if (row < 0) return;
    system.F[row] = value;
}

static bool factorLU2(std::vector<double>& LU, int n, std::vector<int>& pivot) {
    pivot.resize(n);

    for (int k = 0; k < n; k++) {
        int pivot_row = k;
        double best = std::fabs(LU[k * n + k]);
        for (int i = k + 1; i < n; i++) {
            if (std::fabs(LU[i * n + k]) > best) {
                best = std::fabs(LU[i * n + k]);
                pivot_row = i;
            }
        }

        if (best < 1e-14 || !std::isfinite(best)) return false;

        pivot[k] = pivot_row;
        if (pivot_row != k) {
            for (int j = 0; j < n; j++) {
                std::swap(LU[pivot_row * n + j], LU[k * n + j]);
            }
        }

        for (int i = k + 1; i < n; i++) {
            LU[i * n + k] /= LU[k * n + k];
            for (int j = k + 1; j < n; j++) {
                LU[i * n + j] -= LU[i * n + k] * LU[k * n + j];
            }
        }
    }

    return true;
}

static bool solveWithLU2(const std::vector<double>& LU, int n,
                         const std::vector<int>& pivot,
                         const std::vector<double>& b,
                         std::vector<double>& x) {
    std::vector<double> rhs = b;
    std::vector<double> y(n, 0.0);
    x.assign(n, 0.0);

    for (int k = 0; k < n; k++) {
        if (pivot[k] != k) {
            std::swap(rhs[pivot[k]], rhs[k]);
        }
    }

    // Forward substitution: L y = P b. A diagonal de L vale 1.
    for (int i = 0; i < n; i++) {
        double sum = rhs[i];
        for (int j = 0; j < i; j++) {
            sum -= LU[i * n + j] * y[j];
        }
        y[i] = sum;
    }

    // Backward substitution: U x = y.
    for (int i = n - 1; i >= 0; i--) {
        double sum = y[i];
        for (int j = i + 1; j < n; j++) {
            sum -= LU[i * n + j] * x[j];
        }
        if (std::fabs(LU[i * n + i]) < 1e-14 || !std::isfinite(LU[i * n + i])) return false;
        x[i] = sum / LU[i * n + i];
    }

    return true;
}

static bool solveLinearSystem2(MatrixSystem2& system) {
    return factorLU2(system.M, system.n, system.pivot)
        && solveWithLU2(system.M, system.n, system.pivot, system.F, system.a);
}

// Copia a solucao a para os arrays do ParticleSystem e reconstrui componentes dependentes.
static void unpackSolution2(ParticleSystem* ps, MatrixIndex2* idx,
                            std::vector<double>& a, int i) {
    double x0 = ps->x[0][i];

    for (int alpha = 0; alpha <= 3; alpha++) {
        ps->ddu[alpha][i] = a[idx->Du[alpha]];
    }

    ps->du[0][i] = (ps->ddu[0][i] - ps->u[3][i] * x0 * ps->u[3][i]) / ps->u[0][i];
    ps->du[1][i] = ps->ddu[1][i] / ps->u[0][i];
    ps->du[2][i] = ps->ddu[2][i] / ps->u[0][i];
    ps->du[3][i] = (ps->ddu[3][i] - 2.0 * ps->u[0][i] * ps->u[3][i] / x0) / ps->u[0][i];

    ps->de[i] = a[idx->De] / ps->u[0][i];

    for (int charge = 0; charge < 4; charge++) {
        if (idx->Dcharge_density[charge] >= 0) {
            ps->dcharge_density[charge][i] = a[idx->Dcharge_density[charge]] / ps->u[0][i];
        }
    }

    if (idx->Dbulk >= 0) ps->dbulk[i] = a[idx->Dbulk] / ps->u[0][i];

    if (idx->theta >= 0) ps->theta[i] = a[idx->theta];

    for (int nu = 1; nu <= 3; nu++) {
        for (int mu = nu; mu <= 3; mu++) {
            if (idx->Dshear[mu][nu] >= 0) {
                ps->dshear[mu][nu][i] = a[idx->Dshear[mu][nu]];
            }
            if (idx->sigma[mu][nu] >= 0) {
                ps->stress[mu][nu][i] = a[idx->sigma[mu][nu]];
                ps->stress[nu][mu][i] = ps->stress[mu][nu][i];
            }
        }
    }

    if (ps->globals->shear_viscosity_mode >= 1) {
        ps->dshear[3][1][i] -= ps->u[0][i] * ps->shear[3][1][i] / x0
                             + ps->u[3][i] * ps->shear[0][1][i] / x0;
        ps->dshear[3][2][i] -= ps->u[0][i] * ps->shear[3][2][i] / x0
                             + ps->u[3][i] * ps->shear[0][2][i] / x0;
        ps->dshear[3][3][i] -= 2.0 * (ps->u[0][i] * ps->shear[3][3][i] / x0
                                   +  ps->u[3][i] * ps->shear[0][3][i] / x0);

        for (int nu = 1; nu <= 3; nu++) {
            for (int mu = nu; mu <= 3; mu++) {
                ps->dshear[mu][nu][i] /= ps->u[0][i];
            }
        }
    }

    for (int mu = 1; mu <= 3; mu++) {
        for (int charge = 0; charge < 4; charge++) {
            if (idx->Dcharge_diffusion[charge][mu] >= 0) {
                ps->dcharge_diffusion[charge][mu][i] = a[idx->Dcharge_diffusion[charge][mu]] / ps->u[0][i];
            }
        }
    }

    for (int charge = 0; charge < 4; charge++) {
        if (idx->Dcharge_diffusion[charge][3] >= 0) {
            ps->dcharge_diffusion[charge][3][i] += (
                -ps->u[0][i] * ps->charge_diffusion[charge][3][i] / x0
                -ps->u[3][i] * ps->charge_diffusion[charge][0][i] / x0
            ) / ps->u[0][i];
        }
    }

    for (int nu = 1; nu <= 3; nu++) {
        for (int mu = nu + 1; mu <= 3; mu++) {
            if (idx->omega[mu][nu] >= 0) {
                ps->vorticity[mu][nu][i] = a[idx->omega[mu][nu]];
                ps->vorticity[nu][mu][i] = -ps->vorticity[mu][nu][i];
            }
        }
    }

    for (int mu = 1; mu <= 3; mu++) {
        if (idx->omega_vec[mu] >= 0) {
            ps->vorticity_vector[mu][i] = a[idx->omega_vec[mu]];
        }
    }

    for (int alpha = 1; alpha <= 3; alpha++) {
        ps->stress[0][alpha][i] = (ps->stress[1][alpha][i] * ps->u[1][i]
                             +  ps->stress[2][alpha][i] * ps->u[2][i]
                             +  ps->stress[3][alpha][i] * ps->u[3][i] * x0 * x0) / ps->u[0][i];
        ps->stress[alpha][0][i] = ps->stress[0][alpha][i];

        ps->vorticity[0][alpha][i] = (ps->vorticity[1][alpha][i] * ps->u[1][i]
                                +  ps->vorticity[2][alpha][i] * ps->u[2][i]
                                +  ps->vorticity[3][alpha][i] * ps->u[3][i] * x0 * x0) / ps->u[0][i];
        ps->vorticity[alpha][0][i] = -ps->vorticity[0][alpha][i];
    }

    ps->stress[0][0][i] = ps->stress[1][1][i] + ps->stress[2][2][i] + ps->stress[3][3][i] * x0 * x0;

    double dT = ps->delt_de[i] * ps->de[i];
    for(int charge = 0; charge < 4; charge++)
        dT += ps->delt_dcharge_density[charge][i] * ps->dcharge_density[charge][i];
    ps->deltdx[0][i] = dT
                     - ps->v[1][i] * ps->deltdx[1][i]
                     - ps->v[2][i] * ps->deltdx[2][i]
                     - ps->v[3][i] * ps->deltdx[3][i];
    ps->deledx[0][i] = ps->de[i]
                     - ps->v[1][i] * ps->deledx[1][i]
                     - ps->v[2][i] * ps->deledx[2][i]
                     - ps->v[3][i] * ps->deledx[3][i];

    ps->vorticity_vector[0][i] = -(ps->vorticity_vector[1][i] * ps->u_[1][i]
                                +  ps->vorticity_vector[2][i] * ps->u_[2][i]
                                +  ps->vorticity_vector[3][i] * ps->u_[3][i]) / ps->u_[0][i];
}

// Entrada principal da dinamica nova: monta M e F, resolve M a = F e salva a solucao.
void loadDynamics2(ParticleSystem* ps, int i) {
    double x0 = ps->x[0][i];

    MatrixSystem2& system = matrixSystem2(ps->globals);
    MatrixIndex2& idx = system.idx;
    MatrixSystem2& M = system;
    MatrixSystem2& F = system;
    std::vector<double>& a = system.a;

    ////////////////////////////////////////////////////////////////////
    // Energy Density Equation
    ////////////////////////////////////////////////////////////////////

    addM2(M, idx.De, idx.De, 1.0);
    addM2(M, idx.De, idx.theta, ps->e[i] + ps->p[i] + ps->bulk[i]);
    
    if (ps->globals->shear_viscosity_mode > 0){
        for(int beta = 1; beta <= 3; beta++){
            for(int alpha = beta; alpha <= 3; alpha++){ 
                double factor = (alpha == beta) ? 1.0 : 2.0; // componentes extradiagonal
                double C = - ps->shear[0][0][i]*ps->g_[alpha][beta] 
                           - ps->g_[alpha][alpha]*ps->shear[0][alpha][i]*ps->u_[beta][i]/ps->u_[0][i] 
                           - ps->g_[beta][beta]*ps->shear[0][beta][i]*ps->u_[alpha][i]/ps->u_[0][i] 
                           + ps->g_[alpha][alpha]*ps->g_[beta][beta]*ps->shear[alpha][beta][i];
                addM2(M, idx.De, idx.sigma[alpha][beta], -factor*C);
            }
        }
    }
    
    if(ps->globals->electromagnetic_field_mode > 0 || ps->globals->electric_diffusion_mode > 0){
        double E_cdot_V = 0.;
        for(int mu = 0; mu <= 3; mu ++) E_cdot_V -= (ps->E[mu][i] + ps->Es[mu][i])*ps->charge_diffusion_cov[1][mu][i];
        setF2(F, idx.De, E_cdot_V );
    }

    //////////////////////////////////
    // Component Du0 Equation
    //////////////////////////////////
    for (int nu = 0; nu <= 3; nu++) 
        addM2(M, idx.Du[0], idx.Du[nu], ps->u_[nu][i]);
    setF2(F, idx.Du[0], 0);

    //////////////////////////////////
    // Component Dui Equation
    //////////////////////////////////
    double DT0nu[3] = {0,0,0};
    for (int mu = 1; mu <= 3; mu++) {

        addM2(M, idx.Du[mu], idx.De, 
            ps->u[0][i]*ps->u[mu][i] - (ps->g[0][mu] - ps->u[0][i]*ps->u[mu][i])*ps->delp_de[i]
        );

        for (int charge = 0; charge < 4; charge++) {
            if (idx.Dcharge_density[charge] < 0) continue;
            addM2(M, idx.Du[mu], idx.Dcharge_density[charge],
                - (ps->g[0][mu] - ps->u[0][i]*ps->u[mu][i])*ps->delp_dcharge_density[charge][i]);
        }


        addM2(M, idx.Du[mu], idx.Du[0],  (ps->e[i] + ps->p[i] + ps->bulk[i])*ps->u[mu][i]);
        addM2(M, idx.Du[mu], idx.Du[mu], (ps->e[i] + ps->p[i] + ps->bulk[i])*ps->u[0][i]);
        
        if (idx.Dbulk >= 0)
            addM2(M, idx.Du[mu], idx.Dbulk, - (ps->g[0][mu] - ps->u[0][i]*ps->u[mu][i]));

        if (ps->globals->shear_viscosity_mode > 0){
            for(int nu = 1; nu <= 3; nu++){
                int a = std::max(mu, nu);
                int b = std::min(mu, nu);

                addM2(M, idx.Du[mu], idx.Dshear[a][b],
                    -ps->u_[nu][i]/ps->u_[0][i]
                );
            }

            for(int nu = 0; nu <= 3; nu++)
                addM2(M, idx.Du[mu], idx.Du[nu],
                    - ps->shear[nu][mu][i]*ps->g_[nu][nu]/ps->u_[0][i]
                );
        }

        DT0nu[mu - 1] = ps->u[0][i]*(ps->dd[i]/ps->d[i] - 1./x0)*ps->TT[0][mu][i]
                      + ps->u[0][i]*(ps->d[i]/x0)*ps->_T_[mu][i]
                      + ps->u[3][i]*(x0)*ps->TT[3][mu][i];
    }

    DT0nu[2] += ps->u[0][i]*(1./x0)*ps->TT[0][3][i] + ps->u[3][i]*(1./x0)*ps->TT[0][0][i];
    for (int mu = 1; mu <= 3; mu++) 
        setF2(F,idx.Du[mu],DT0nu[mu-1]);
    
    ////////////////////////////////////////////////////////////////////
    // Charge Density Equations: 0=B, 1=Q, 2=S, 3=5
    ////////////////////////////////////////////////////////////////////
    for (int charge = 0; charge < 4; charge++) {
        int row = idx.Dcharge_density[charge];
        if (row < 0) continue;

        addM2(M, row, row, ps->u[0][i]);
        addM2(M, row, idx.Du[0], ps->charge_density[charge][i]);

        if (ps->globals->baryon_diffusion_mode > 0)   addM2(M, row, idx.Dcharge_diffusion[charge][0], 1.0);

        double DN0_charge = ps->u[0][i]*(ps->dd[i]/ps->d[i] - 1./x0)*ps->charge_current[charge][0][i]
                          + ps->u[0][i]*(ps->d[i]/x0)*ps->_N_charge[charge][i]
                          + ps->u[3][i]*(x0)*ps->charge_current[charge][3][i];

        setF2(F, row, DN0_charge);
    }

    //////////////////////////////////
    // Baryon Diffusion B Equation
    //////////////////////////////////
    if (ps->globals->baryon_diffusion_mode > 0){
        for (int mu = 0; mu <= 3; mu++) {
            for (int nu = 0; nu <= 3; nu++) {
                addM2(M, idx.Dcharge_diffusion[0][mu], idx.Dcharge_diffusion[0][nu],
                    ps->tau_charge_diffusion[0][i]*(ps->delta_ij(mu,nu) - ps->u[mu][i]*ps->u_[nu][i])
                );
            }
            addM2(M, idx.Dcharge_diffusion[0][mu], idx.theta,ps->tau_charge_diffusion[0][i]*ps->charge_diffusion[0][mu][i]);

            // KAPPA TO BE IMPLEMENTED

            setF2(F, idx.Dcharge_diffusion[0][mu], 
        
                ps->electric_conductivity[0][i]*(ps->E[mu][i] + ps->Es[mu][i]) +
                ps->magnetic_conductivity[0][i]*(ps->B[mu][i] + ps->Bs[mu][i]) 
                //+ps->magnetic_conductivity[0][i]*ps->W[mu][i] TO BE IMPLEMENTED
            
            );
        }
    }

    //////////////////////////////////
    // BULK EQUATIONS 
    //////////////////////////////////
    if (idx.Dbulk >= 0) {
        addM2(M, idx.Dbulk, idx.Dbulk, ps->tau_bulk[i]);
        addM2(M, idx.Dbulk, idx.theta, ps->tau_bulk[i]*ps->bulk[i] + ps->zeta_bulk[i]);
        setF2(F, idx.Dbulk, -ps->bulk[i]);
    }

    //////////////////////////////////
    // SHEAR EQUATIONS
    //////////////////////////////////
    if (ps->globals->shear_viscosity_mode > 0){
        for (int beta = 1; beta <= 3; beta++) {
        for (int alpha = beta; alpha <= 3; alpha++) {

            addM2(M, idx.Dshear[alpha][beta], idx.Dshear[alpha][beta], 1.);
            addM2(M, idx.Dshear[alpha][beta], idx.theta, 4./3.*ps->shear[alpha][beta][i]);

            for (int gamma = 0; gamma <4;  gamma++) {
                addM2(M, idx.Dshear[alpha][beta], idx.Du[gamma],
                    ps->u[alpha][i]*ps->shear[gamma][beta][i]*ps->g_[gamma][gamma] + ps->u[beta][i]*ps->shear[gamma][alpha][i]*ps->g_[gamma][gamma]
                );
            }

                addM2(M, idx.Dshear[alpha][beta], idx.sigma[alpha][beta], -2.*ps->eta_shear[i]/ps->tau_shear[i]);
                setF2(F, idx.Dshear[alpha][beta], -ps->shear[alpha][beta][i]/ps->tau_shear[i]);
        }
        }
    }

    // Auxiliares: theta, sigma^{ij}, omega^{ij} e omega^i.
    //////////////////////////////////
    // SCALAR EXPANSION / THETA EQUATIONS
    //////////////////////////////////
    addM2(M, idx.theta, idx.theta, 1);
    addM2(M, idx.theta, idx.Du[0], -1./ps->u[0][i]);
    setF2(F, idx.theta, 
        - ps->u[0][i]*ps->dd[i]/ps->d[i]
        + ps->u[0][i]/x0
        - ps->u[3][i]*x0*ps->u[3][i]/ps->u[0][i]
    );


    /*double Ftheta = 0.0;
    addM2(M, idx.theta, idx.theta, ps->u[0][i]);
    addM2(M, idx.theta, idx.Du[0], -1.0);
    for (int k = 1; k <= 3; k++) {
        Ftheta += ps->u[0][i] * ps->d_iuj[k][k][i]
                - ps->u[k][i] * ps->d_iuj[k][0][i];
    }
    setF2(F, idx.theta, Ftheta);*/

    //////////////////////////////////
    // SHEAR TENSOR / SIGMA EQUATIONS
    //////////////////////////////////
    /*for (int nu = 1; nu <= 3; nu++) {
    for (int mu = nu; mu <= 3; mu++) {


        addM2(M, idx.sigma[mu][nu], idx.sigma[mu][nu], 1);
        addM2(M, idx.sigma[mu][nu], idx.theta, (ps->g[mu][nu] - ps->u[mu][i]*ps->u[nu][i])/3.);

        for(int alpha = 0; alpha <= 3; alpha++){

            addM2(M, idx.sigma[mu][nu], idx.Du[alpha],
                (ps->u[mu][i]*ps->delta_ij(nu, alpha) + ps->u[nu][i]*ps->delta_ij(mu, alpha))/2.
            );
        }


        setF2(F, idx.sigma[mu][nu], (ps->d_iuj[mu][nu][i]*ps->g[mu][mu] + ps->d_iuj[nu][mu][i]*ps->g[nu][nu])/2.);
    }
    }*/

    
    //////////////////////////////////
    // SHEAR TENSOR / SIGMA EQUATIONS
    //////////////////////////////////
    for (int nu = 1; nu <= 3; nu++) {
    for (int mu = nu; mu <= 3; mu++) {

        double Fsigma = 0;

        addM2(M, idx.sigma[mu][nu], idx.sigma[mu][nu], ps->u[0][i]);

        double Deltamunu = ps->g[mu][nu] - ps->u[mu][i]*ps->u[nu][i];
        double Deltamu0 = ps->g[mu][0] - ps->u[mu][i]*ps->u[0][i];
        double Deltanu0 = ps->g[nu][0] - ps->u[nu][i]*ps->u[0][i];

        for (int beta = 0; beta <= 3; beta++) {
            double Deltanu_beta = ps->delta_ij(nu, beta) - ps->u[nu][i]*ps->u_[beta][i];
            double Deltamu_beta = ps->delta_ij(mu, beta) - ps->u[mu][i]*ps->u_[beta][i];
            double Delta0_beta = ps->delta_ij(0, beta) - ps->u[0][i]*ps->u_[beta][i];
            double Deltamunu0_beta = (Deltamu0*Deltanu_beta + Deltamu_beta*Deltanu0)*0.5 -  Deltamunu*Delta0_beta/3.;
            addM2(M, idx.sigma[mu][nu], idx.Du[beta], -Deltamunu0_beta);

            for (int k = 1; k <= 3; k++) {
                Fsigma += -Deltamunu0_beta*ps->u[k][i]*ps->d_iuj[k][beta][i];
            }
        }

        for (int k = 1; k <= 3; k++) {
            double Deltamuk = ps->g[mu][k] - ps->u[mu][i]*ps->u[k][i];
            double Deltanuk = ps->g[nu][k] - ps->u[nu][i]*ps->u[k][i];

            for (int beta = 0; beta <= 3; beta++) {
                double Deltanu_beta = ps->delta_ij(nu, beta) - ps->u[nu][i]*ps->u_[beta][i];
                double Deltamu_beta = ps->delta_ij(mu, beta) - ps->u[mu][i]*ps->u_[beta][i];
                double Deltak_beta = ps->delta_ij(k, beta) - ps->u[k][i]*ps->u_[beta][i];
                double Deltamunuk_beta = (Deltamuk*Deltanu_beta + Deltamu_beta*Deltanuk)*0.5 -  Deltamunu*Deltak_beta/3.;

            
                Fsigma += Deltamunuk_beta*ps->u[0][i]*ps->d_iuj[k][beta][i];
            }
        }
        setF2(F, idx.sigma[mu][nu], Fsigma);
    }
    }
    


    /////////////////////////////////////////////////////////
    /// YOU NEED TO REWRITE THE LINES BELLOW
    /////////////////////////////////////////////////////////

    //////////////////////////////////
    // VORTICITY TENSOR / OMEGA EQUATIONS
    //////////////////////////////////
    for (int nu = 1; nu <= 3; nu++) {
        for (int mu = nu + 1; mu <= 3; mu++) {
            addM2(M, idx.omega[mu][nu], idx.omega[mu][nu], 1.0);

            for (int alpha = 0; alpha <= 3; alpha++) {
                double Delta_mu_0 = ps->g[mu][0] - ps->u[mu][i]*ps->u[0][i];
                double Delta_nu_0 = ps->g[nu][0] - ps->u[nu][i]*ps->u[0][i];

                double antisym_0_alpha = 0.5*(
                    Delta_mu_0*ps->delta_ij(nu, alpha)
                    - Delta_nu_0*ps->delta_ij(mu, alpha)
                );

                addM2(M, idx.omega[mu][nu], idx.Du[alpha], -antisym_0_alpha/ps->u[0][i]);
            }

            double Fomega = 0.0;
            for (int ii = 1; ii <= 3; ii++) {
            for (int alpha = 0; alpha <= 3; alpha++) {
                double Delta_mu_i = ps->g[mu][ii] - ps->u[mu][i]*ps->u[ii][i];
                double Delta_nu_i = ps->g[nu][ii] - ps->u[nu][i]*ps->u[ii][i];
                double Delta_mu_0 = ps->g[mu][0] - ps->u[mu][i]*ps->u[0][i];
                double Delta_nu_0 = ps->g[nu][0] - ps->u[nu][i]*ps->u[0][i];

                double antisym_i_alpha = 0.5*(
                    (Delta_mu_i*ps->u[0][i] - Delta_mu_0*ps->u[ii][i])*ps->delta_ij(nu, alpha)
                    - (Delta_nu_i*ps->u[0][i] - Delta_nu_0*ps->u[ii][i])*ps->delta_ij(mu, alpha)
                );

                Fomega += antisym_i_alpha*ps->d_iuj[ii][alpha][i]/ps->u[0][i];
            }
            }

            setF2(F, idx.omega[mu][nu], Fomega);
        }
    }

    //////////////////////////////////
    // VORTICITY VECTOR / OMEGA VECTOR EQUATIONS
    //////////////////////////////////
    for (int mu = 1; mu <= 3; mu++) {
        if (idx.omega_vec[mu] >= 0) {
            addM2(M, idx.omega_vec[mu], idx.omega_vec[mu], 1.0);

            for (int beta = 0; beta <= 3; beta++) {
                double Domega = 0.0;
                for (int alpha = 0; alpha <= 3; alpha++) {
                    Domega += levi_civita(0, mu, beta, alpha)*ps->u[alpha][i];
                }
                addM2(M, idx.omega_vec[mu], idx.Du[beta], -Domega/(2.0*ps->u[0][i]));
            }

            double Fomega_vec = 0.0;
            for (int nu = 0; nu <= 3; nu++) {
            for (int beta = 0; beta <= 3; beta++) {
            for (int ii = 1; ii <= 3; ii++) {
                Fomega_vec += ps->u[nu][i]*levi_civita(0, mu, nu, beta)
                            * ps->u[ii][i]*ps->d_iuj[ii][beta][i]/(2.0*ps->u[0][i]);
            }
            }
            }

            setF2(F, idx.omega_vec[mu], Fomega_vec);
        }
    }

    bool ok = solveLinearSystem2(system);
    if (!ok) {
        #pragma omp critical
        {
            std::cout << "[matrix2] Falha ao inverter matriz local. i = "
                      << i << ", tamanho = " << idx.size << std::endl;
        }
        return;
    }

    unpackSolution2(ps, &idx, a, i);
}
