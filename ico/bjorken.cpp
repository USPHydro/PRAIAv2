#include <iostream>// std::cout
#include <string>  // std::stoi
#include <fstream> // std::string
#include <math.h>  // std::math functions
#include <cmath>  // std::math functions
#include <iomanip> // std::setprecision
#include <sstream>

#define PI       acos(-1.)
#define RK_ORDER 2
#define NUM_SPCE 20001
#define NUM_PRTC 1001
#define ERR1 1e-6

// pi
const double pi = 3.14159265358979323846264338327950288419716939937510;
const double hbarc = 0.1973269803877310725946111142021; // GeV·fm
const double alpha = 0.0072973525643;
const double mu0 = 4.*pi*alpha;
//g++ -O3 -fopenmp -o bjorken bjorken.cpp && ./bjorken

class runge_kutta{
    public:
        float aij[RK_ORDER*RK_ORDER],bi[RK_ORDER],ci[RK_ORDER];
    
    runge_kutta(){
        aij[1*1+0] = .5;
        ci[1] = .5;
        bi[0] = 0.;
        bi[1] = 1.;
    }
};

class particle{
    public:
        float enrg,numb,numq,bulk,xmu[4],umu[4],Vbmu[4],Vqmu[4];
        float pimu_nu[16],emu[4],bmu[4],dpimu_nu[16],tWmunu[16];
    
    void initial_condition(float b, float Vba[3], float Vqa[3], float pab[5], \
        float ea[3], float ba[3], float taup0, float Wab[6]){
        float temp = 3.;
        float p0     =  (2.*(3.*3.-1) + 7.*3.*2.5/2.)*PI*PI/90.;// (16. + 10.5 * 5. / 2.)*PI*PI/90.;
        xmu[0] = taup0;
        enrg   = 8/hbarc;//3.*p0*powf(temp,4.);
        numb   = (4./3.)*enrg/temp;
        numq   = (4./3.)*enrg/temp;
        umu[0] = 1.;
        bulk   = b;
        Vbmu[1] = Vba[0];
        Vbmu[2] = Vba[1];
        Vbmu[3] = Vba[2];
        emu[1] = ea[0];
        emu[2] = ea[1];
        emu[3] = ea[2];
        bmu[1] = ba[0];
        bmu[2] = ba[1];
        bmu[3] = ba[2];
        Vqmu[1] = Vqa[0];
        Vqmu[2] = Vqa[1];
        Vqmu[3] = Vqa[2];
        tWmunu[4*0+1] = Wab[0];
        tWmunu[4*0+2] = Wab[1];
        tWmunu[4*0+3] = Wab[2]*xmu[0];
        tWmunu[4*1+2] = Wab[3];
        tWmunu[4*1+3] = Wab[4]*xmu[0];
        tWmunu[4*2+3] = Wab[5]*xmu[0];
        tWmunu[4*1+0] = - Wab[0];
        tWmunu[4*2+0] = - Wab[1];
        tWmunu[4*3+0] = - Wab[2]*xmu[0];
        tWmunu[4*2+1] = - Wab[3];
        tWmunu[4*3+1] = - Wab[4]*xmu[0];
        tWmunu[4*3+2] = - Wab[5]*xmu[0];
    }
};

class edo{
    public:
        particle yn,yi,ki[RK_ORDER];

    void calculate_yif(int ss, float dx0, runge_kutta rk){
        yi.xmu[0] += dx0 * rk.ci[ss];
        for(int i=0;i<ss;i++){
            yi.enrg += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].enrg;
            yi.numb += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].numb;
            yi.numq += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].numq;
            yi.bulk += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].bulk;
            for(int m=0;m<4;m++){
                yi.umu[m]  += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].umu[m];
                yi.Vbmu[m] += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].Vbmu[m];
                yi.Vqmu[m] += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].Vqmu[m];
                yi.emu[m]  += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].emu[m];
                yi.bmu[m]  += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].bmu[m];
                for(int n=0;n<4;n++){
                    yi.pimu_nu[4*m+n]  += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].pimu_nu[4*m+n];
                    yi.dpimu_nu[4*m+n] += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].dpimu_nu[4*m+n];
                    yi.tWmunu[4*m+n]   += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].tWmunu[4*m+n];
                }
            }
        }
    }

    void calculate_yn(float dx0, runge_kutta rk){
        yn.xmu[0] += dx0;
        for(int i=0;i<RK_ORDER;i++){
            yn.enrg += dx0 * rk.bi[i] * ki[i].enrg;
            yn.numb += dx0 * rk.bi[i] * ki[i].numb;
            yn.numq += dx0 * rk.bi[i] * ki[i].numq;
            yn.bulk += dx0 * rk.bi[i] * ki[i].bulk;
            for(int m=0;m<4;m++){
                yn.umu[m]  += dx0 * rk.bi[i] * ki[i].umu[m];
                yn.Vbmu[m] += dx0 * rk.bi[i] * ki[i].Vbmu[m];
                yn.Vqmu[m] += dx0 * rk.bi[i] * ki[i].Vqmu[m];
                yn.emu[m]  += dx0 * rk.bi[i] * ki[i].emu[m];
                yn.bmu[m]  += dx0 * rk.bi[i] * ki[i].bmu[m];
                for(int n=0;n<4;n++){
                    yn.pimu_nu[4*m+n]  += dx0 * rk.bi[i] * ki[i].pimu_nu[4*m+n];
                    yn.dpimu_nu[4*m+n] += dx0 * rk.bi[i] * ki[i].dpimu_nu[4*m+n];
                    yn.tWmunu[4*m+n]   += dx0 * rk.bi[i] * ki[i].tWmunu[4*m+n];
                }
            }
        }
    }

    //EDOS TA COMPRIDO PQ TEM ATE SPIN NESSE CU
    void calculate_kif(int ss, float zetas, float etas){
        float p0         = (2.*(3.*3.-1) + 7.*3.*2.5/2.)*PI*PI/90.;// (16. + 10.5 * 5. / 2.)*PI*PI/90.;
        float temp       = pow(yi.enrg/(3.*p0),1./4.);
        float dTde       = (1./4.)*pow(yi.enrg,-3./4.)*pow(1./(3.*p0),1./4.);
        float m_L        = 3.12;
        float eta        = etas*(4./3.)*yi.enrg/temp;
        float zeta       = zetas*(4./3.)*yi.enrg/temp;//USEI A MESMA BASE DO SHEAR
        float tau_pi,tau_V_b,delta_V_bV_b,lambda_V_bV_b;
        float tau_Pi,delta_PiPi;
        float tau = yi.xmu[0];
        float z_L,A_1,A_2,A_3,pA_1ptemp,pA_2ptemp,pA_3ptemp,dTdtau;
        z_L        = m_L/temp;
        A_1        = (temp*temp*temp/(M_PI*M_PI))*((4.+z_L*z_L/2.)*std::cyl_bessel_k(2,z_L)+z_L*std::cyl_bessel_k(1,z_L));
        A_2        = 2.*(temp*temp*temp/(M_PI*M_PI))*((12.+z_L*z_L/2.)*std::cyl_bessel_k(2,z_L)+3.*z_L*std::cyl_bessel_k(1,z_L));
        A_3        = (2.*A_1-A_2)/4.;
        pA_1ptemp  = (3.*A_1/temp) + (temp*temp*temp/(M_PI*M_PI)) \
            *(- (z_L*z_L/temp)*std::cyl_bessel_k(2,z_L) + (4.+z_L*z_L/2.)*(z_L/(2.*temp))*(std::cyl_bessel_k(1,z_L)+std::cyl_bessel_k(3,z_L)) - (z_L/temp)*std::cyl_bessel_k(1,z_L) \
            + (z_L*z_L/(2.*temp))*(std::cyl_bessel_k(0,z_L)+std::cyl_bessel_k(2,z_L)));
        pA_2ptemp  = (3.*A_2/temp) + 2.*(temp*temp*temp/(M_PI*M_PI)) \
            *(- (z_L*z_L/temp)*std::cyl_bessel_k(2,z_L) + (12.+z_L*z_L/2.)*(z_L/(2.*temp))*(std::cyl_bessel_k(1,z_L)+std::cyl_bessel_k(3,z_L)) - (3.*z_L/temp)*std::cyl_bessel_k(1,z_L) \
            + (3.*z_L*z_L/(2.*temp))*(std::cyl_bessel_k(0,z_L)+std::cyl_bessel_k(2,z_L)));
        pA_3ptemp  = (2.*pA_1ptemp-pA_2ptemp)/4.;
        if(eta<float(ERR1)){tau_pi = 1.;}
        else               {tau_pi = 5.0*eta/((4./3.)*yi.enrg);}
        if(zeta<float(ERR1)){tau_Pi = 1.;}
        else                {tau_Pi = 5.0*zeta/((4./3.)*yi.enrg);}//MESMA BASE DO SHEAR
        tau_V_b = 4./temp;
        delta_V_bV_b = tau_V_b;
        lambda_V_bV_b = (3./5.)*tau_V_b;
        delta_PiPi = (2./3.)*tau_Pi;
        float gmunu[16],g_munu[16],sigmamu_nu[16],bmu_nu[16],Gammam_ab[64];
        for(int i=0;i<16;i++){
            gmunu[i] = 0.;
            g_munu[i] = 0.;
            sigmamu_nu[i] = 0.;
            bmu_nu[i] = 0.;
        }
        for(int i=0;i<64;i++){
            Gammam_ab[i] = 0.;
        }
        g_munu[4*0+0] = +1.;
        g_munu[4*1+1] = -1.;
        g_munu[4*2+2] = -1.;
        g_munu[4*3+3] = -yi.xmu[0]*yi.xmu[0];
        gmunu[4*0+0] = +1.;
        gmunu[4*1+1] = -1.;
        gmunu[4*2+2] = -1.;
        gmunu[4*3+3] = -1./(yi.xmu[0]*yi.xmu[0]);
        sigmamu_nu[4*1+1] = -1./(3.*yi.xmu[0]);
        sigmamu_nu[4*2+2] = -1./(3.*yi.xmu[0]);
        sigmamu_nu[4*3+3] = +2./(3.*yi.xmu[0]);
        bmu_nu[4*1+3] = + yi.bmu[2]*yi.xmu[0];
        bmu_nu[4*2+3] = - yi.bmu[1]*yi.xmu[0];
        bmu_nu[4*3+1] = - yi.bmu[2]/yi.xmu[0];
        bmu_nu[4*3+2] = + yi.bmu[1]/yi.xmu[0];
        Gammam_ab[16*0+4*3+3] = yi.xmu[0];
        Gammam_ab[16*3+4*0+3] = 1./yi.xmu[0];
        Gammam_ab[16*3+4*3+0] = 1./yi.xmu[0];
        ki[ss].enrg = - (4./3.)*yi.enrg/yi.xmu[0] - yi.bulk/yi.xmu[0] + yi.pimu_nu[4*3+3]/yi.xmu[0];
        ki[ss].numb = - yi.numb/yi.xmu[0];
        ki[ss].numq = - yi.numq/yi.xmu[0];
        //ki[ss].bulk = - (yi.bulk + zeta/yi.xmu[0] + delta_PiPi*yi.bulk/yi.xmu[0])/tau_Pi;
        //ki[ss].bulk = - (yi.bulk + zeta/tau_Pi)/yi.xmu[0] - yi.bulk/tau_Pi;
        ki[ss].bulk = - (yi.bulk + zeta/tau_Pi)/yi.xmu[0] - yi.bulk/tau_Pi;
        ki[ss].bmu[1]  = - yi.bmu[1]/yi.xmu[0];
        ki[ss].bmu[2]  = - yi.bmu[2]/yi.xmu[0];
        dTdtau = dTde*ki[ss].enrg;
        ki[ss].tWmunu[4*0+1] = - (A_3+A_3/2.+tau*pA_3ptemp*dTdtau)*yi.tWmunu[4*0+1]/(tau*A_3);
        ki[ss].tWmunu[4*0+2] = - (A_3+A_3/2.+tau*pA_3ptemp*dTdtau)*yi.tWmunu[4*0+2]/(tau*A_3);
        ki[ss].tWmunu[4*0+3] = - (A_3+tau*pA_3ptemp*dTdtau)*yi.tWmunu[4*0+3]/(tau*A_3);
        ki[ss].tWmunu[4*1+2] = - (A_1+tau*pA_1ptemp*dTdtau)*yi.tWmunu[4*1+2]/(tau*A_1);
        ki[ss].tWmunu[4*1+3] = - (A_1-A_3/2.+tau*pA_1ptemp*dTdtau)*yi.tWmunu[4*1+3]/(tau*A_1);
        ki[ss].tWmunu[4*2+3] = - (A_1-A_3/2.+tau*pA_1ptemp*dTdtau)*yi.tWmunu[4*2+3]/(tau*A_1);
        ki[ss].tWmunu[4*1+0] = - ki[ss].tWmunu[4*0+1];
        ki[ss].tWmunu[4*2+0] = - ki[ss].tWmunu[4*0+2];
        ki[ss].tWmunu[4*3+0] = - ki[ss].tWmunu[4*0+3];
        ki[ss].tWmunu[4*2+1] = - ki[ss].tWmunu[4*1+2];
        ki[ss].tWmunu[4*3+1] = - ki[ss].tWmunu[4*1+3];
        ki[ss].tWmunu[4*3+2] = - ki[ss].tWmunu[4*2+3];
        for(int m=0;m<4;m++){
            ki[ss].Vbmu[m] = - (yi.Vbmu[m]/yi.xmu[0])*(tau_V_b+delta_V_bV_b \
                +(2./3.)*lambda_V_bV_b)/tau_V_b - yi.Vbmu[m]/tau_V_b;
            ki[ss].Vqmu[m] = 0.;
            ki[ss].emu[m]  = 0.;
            for(int n=0;n<4;n++){
                ki[ss].pimu_nu[4*m+n]  = 2.*eta*sigmamu_nu[4*m+n]/tau_pi 
                    - (4./3.)*yi.pimu_nu[4*m+n]/yi.xmu[0] - yi.pimu_nu[4*m+n]/tau_pi;
                //ki[ss].dpimu_nu[4*m+n] = - (4./3.)*yi.dpimu_nu[4*m+n]/yi.xmu[0] \
                    - yi.dpimu_nu[4*m+n]/((4./3.)*tau_pi);
                for(int a=0;a<4;a++){
                    ki[ss].pimu_nu[4*m+n]  += - Gammam_ab[16*m+4*0+a]*yi.pimu_nu[4*a+n] \
                        + Gammam_ab[16*a+4*0+n]*yi.pimu_nu[4*m+a] \
                        - 0.*(- bmu_nu[4*m+a]*yi.dpimu_nu[4*a+n] + bmu_nu[4*a+n]*yi.dpimu_nu[4*m+a]) \
                        /(5.*temp);
                    //ki[ss].dpimu_nu[4*m+n] += - Gammam_ab[16*m+4*0+a]*yi.dpimu_nu[4*a+n] \
                        + Gammam_ab[16*a+4*0+n]*yi.dpimu_nu[4*m+a] \
                        - 1.*(- bmu_nu[4*m+a]*yi.pimu_nu[4*a+n] + bmu_nu[4*a+n]*yi.pimu_nu[4*m+a]) \
                        /(5.*temp);
                }
            }
        }
    }
};

class sh_to_h{
    public:
        particle y;
        float    taup,etap,gpmunu[16],gp_munu[16],gmunu[16],g_munu[16],jcb[16],pimunu[16],dpimunu[16];
        float    tWmunu[16];
        int      finder;
    
    void transformation(float tau, float eta, float dtaup, float taup0, float Deltat){
        taup = sqrtf(tau*tau+2.*Deltat*tau*cosh(eta)+Deltat*Deltat);
        etap = atanh((tau*sinh(eta))/(tau*cosh(eta)+Deltat));
        gp_munu[4*0+0] = +1.;
        gp_munu[4*1+1] = -1.;
        gp_munu[4*2+2] = -1.;
        gp_munu[4*3+3] = -taup*taup;
        gpmunu[4*0+0] = +1.;
        gpmunu[4*1+1] = -1.;
        gpmunu[4*2+2] = -1.;
        gpmunu[4*3+3] = -1./(taup*taup);
        finder = int((taup-taup0)/dtaup);
        y.xmu[0] = tau;
        y.xmu[3] = eta;
        g_munu[4*0+0] = +1.;
        g_munu[4*1+1] = -1.;
        g_munu[4*2+2] = -1.;
        g_munu[4*3+3] = -tau*tau;
        gmunu[4*0+0] = +1.;
        gmunu[4*1+1] = -1.;
        gmunu[4*2+2] = -1.;
        gmunu[4*3+3] = -1./(tau*tau);
        jcb[4*0+0] = (tau+Deltat*cosh(eta))/taup;
        jcb[4*0+3] = tau*Deltat*sinh(eta)/taup;
        jcb[4*3+0] = Deltat*sinh(eta)/(taup*taup);
        jcb[4*3+3] = tau*(tau+Deltat*cosh(eta))/(taup*taup);
        jcb[4*1+1] = 1.;
        jcb[4*2+2] = 1.;
    }

    void transform(edo *prtcp){
        float multiplicador[4] = {1.,1.,1.,y.xmu[0]};
        float divisor[4]       = {1.,1.,1.,float(.5*(prtcp[finder].yn.xmu[0]+prtcp[finder+1].yn.xmu[0]))};
        y.enrg = .5*(prtcp[finder].yn.enrg+prtcp[finder+1].yn.enrg);
        y.numb = .5*(prtcp[finder].yn.numb+prtcp[finder+1].yn.numb);
        y.numq = .5*(prtcp[finder].yn.numq+prtcp[finder+1].yn.numq);
        y.bulk = .5*(prtcp[finder].yn.bulk+prtcp[finder+1].yn.bulk);
        for(int m=0;m<4;m++){
            y.umu[m]  = 0.;
            y.Vbmu[m] = 0.;
            y.Vqmu[m] = 0.;
            y.bmu[m]  = 0.;
            y.emu[m]  = 0.;
            for(int a=0;a<4;a++){
                y.umu[m] += .5*(prtcp[finder].yn.umu[a]+prtcp[finder+1].yn.umu[a]) \
                    *gmunu[4*m+m]*jcb[4*a+m]*gp_munu[4*a+a];
                y.Vbmu[m] += .5*(prtcp[finder].yn.Vbmu[a]+prtcp[finder+1].yn.Vbmu[a]) \
                    *gmunu[4*m+m]*jcb[4*a+m]*gp_munu[4*a+a];
                y.Vqmu[m] += .5*(prtcp[finder].yn.Vqmu[a]+prtcp[finder+1].yn.Vqmu[a]) \
                    *gmunu[4*m+m]*jcb[4*a+m]*gp_munu[4*a+a];
                y.emu[m] += .5*(prtcp[finder].yn.emu[a]+prtcp[finder+1].yn.emu[a]) \
                    *gmunu[4*m+m]*jcb[4*a+m]*gp_munu[4*a+a];
                y.bmu[m] += .5*(prtcp[finder].yn.bmu[a]+prtcp[finder+1].yn.bmu[a]) \
                    *gmunu[4*m+m]*jcb[4*a+m]*gp_munu[4*a+a];
            }
        }
        for(int m=0;m<4;m++){
            for(int n=0;n<4;n++){
                y.pimu_nu[4*m+n]  = 0.;
                y.dpimu_nu[4*m+n] = 0.;
                y.tWmunu[4*m+n]    = 0.;
                for(int a=0;a<4;a++){
                    for(int b=0;b<4;b++){
                        y.pimu_nu[4*m+n]  += .5*(prtcp[finder].yn.pimu_nu[4*a+b] \
                            +prtcp[finder+1].yn.pimu_nu[4*a+b])*gmunu[4*m+m] \
                            *jcb[4*a+m]*jcb[4*b+n]*gp_munu[4*a+a];
                            y.dpimu_nu[4*m+n] += .5*(prtcp[finder].yn.dpimu_nu[4*a+b] \
                                +prtcp[finder+1].yn.dpimu_nu[4*a+b])*gmunu[4*m+m] \
                                *jcb[4*a+m]*jcb[4*b+n]*gp_munu[4*a+a];
                            y.tWmunu[4*m+n]    += .5*(prtcp[finder].yn.tWmunu[4*a+b] \
                                +prtcp[finder+1].yn.tWmunu[4*a+b])*gmunu[4*m+m]*gmunu[4*n+n] \
                                *jcb[4*a+m]*jcb[4*b+n]*gp_munu[4*a+a]*gp_munu[4*b+b] \
                                *multiplicador[m]*multiplicador[n]/(divisor[a]*divisor[b]);
                    }
                }
            }
        }
    }
};

int main(int argc, char* argv[]) {

    runge_kutta rk;
    float tau_0     = 1.;//tau minimo
    float tau_f     = 9.;//tau maximo
    float intervalo = .1;//gera a cada .25 tau
    float eta_0  = -6.0;// eta minimo
    float eta_f  = +6.0;// eta maximo acho q n tem bo mudar aqui
    float Deltat = 0.01;//Delta t do bjorken (.0 pra bjorken msm), uso .1 ou 1. pra desloc
    float zetas  = 0.2;//zeta bulk acho q n funciona
    float b      = .0;//ignora
    float Vba[3] = {0.,0.,00.};//V^a_ b usa apenas em 3
    float Vqa[3] = {0.,0.,0.};//V^a_q acho q n ta com as contas
    float pab[5] = {.0,.0,.0,.0,.0};//ignora
    float ea[3]  = {0.,0.,0.};//ignora
    float etas   = 0.2;//shear: .0 ideal .2 viscoso
    float ba[3]  = {0.,0., 0.};//b^a usei +30, -30 em x,y de exemplo
    //DESLIGA O CAMPO MAGNETICO PRA SHEAR
    float Wab[6] = {00.,00.,00.,00.,-00.,00.};//omega^ab: 10 40 10 30 -20 10 
    float taup0  = tau_0;
    float taupf  = sqrtf(tau_f*tau_f+2.*Deltat*tau_f*cosh(eta_f+.1)+Deltat*Deltat)+1;
    float dtaup  = float((taupf-taup0)/float(NUM_SPCE-1));
    float deta   = float((eta_f-eta_0)/float(NUM_PRTC-1));
    float tau,eta;
    edo       *prtcp;
    sh_to_h *prtc;
    prtcp = new edo[NUM_SPCE];
    std::cout << "edo" << std::endl;
    prtcp[0].yn.initial_condition(b,Vba,Vqa,pab,ea,ba,taup0,Wab);
    for(int j=1;j<NUM_SPCE;j++){
        prtcp[j].yn = prtcp[j-1].yn;
        for(int ss=0;ss<RK_ORDER;ss++){
            prtcp[j].yi = prtcp[j].yn;
            prtcp[j].calculate_yif(ss,dtaup,rk);
            prtcp[j].calculate_kif(ss,zetas,etas);
        }
        prtcp[j].calculate_yn(dtaup,rk);
    }

    for(int i=0;i<1+(tau_f-tau_0)/intervalo;i++){
        prtc  = new sh_to_h[NUM_PRTC];
        std::cout << "sh to h" << std::endl;
        tau  = tau_0 + i*intervalo;
        for(int j=0;j<NUM_PRTC;j++){
            eta = eta_0 + j*deta;
            prtc[j].transformation(tau,eta,dtaup,taup0,Deltat);
            prtc[j].transform(prtcp);
        }
        for(int j=0;j<NUM_PRTC;j++){
            for(int k=0;k<4;k++){
                for(int l=0;l<4;l++){
                    prtc[j].pimunu[4*k+l]  = prtc[j].y.pimu_nu[4*k+l]*prtc[j].gmunu[4*l+l];
                    prtc[j].dpimunu[4*k+l] = prtc[j].y.dpimu_nu[4*k+l]*prtc[j].gmunu[4*l+l];
                }
            }
        }
        std::cout << "write" << std::endl;
        std::stringstream filename;
//        filename << "initial_conditions/saida_" << std::fixed << std::setprecision(3) 
//             << tau << ".csv";
        filename << "ico_bjorken/" //<< std::fixed << std::setprecision(3) 
             << i << ".dat";

        std::ofstream myfile(filename.str());

        double dxMDdxM[4][4];
        double E_M[4], B_M[4], E_D[4], B_D[4];

        if(myfile.is_open()){



            int k=0;
            for(int j=0;j<NUM_PRTC;j++){

                for(int ii = 0; ii < 4; ii++){
                    E_M[ii] = 0.;
                    B_M[ii] = 0.;
                    E_D[ii] = 0.;
                    B_D[ii] = 0.;
                for(int ij = 0; ij < 4; ij++){
                    dxMDdxM[ii][ij] = 0.;
                }
                }         

                
                sh_to_h p = prtc[j];

                double tau = p.y.xmu[0];
                double eta_s = p.y.xmu[3];

                double t = tau*cosh(eta_s);
                double z = tau*sinh(eta_s);
                double tprime = t + Deltat;
                double zprime = z;

                double taup = sqrt(tprime*tprime - zprime*zprime);
                double etap = atanh(zprime/tprime);

                dxMDdxM[0][0] = cosh(etap - eta_s);
                dxMDdxM[0][3] = taup*sinh(etap - eta_s);
                dxMDdxM[3][0] = sinh(etap - eta_s)/tau;
                dxMDdxM[3][3] = taup/tau*cosh(etap - eta_s);
                dxMDdxM[1][1] = 1.;
                dxMDdxM[2][2] = 1.;

                double u_b[4] = {1.,0,0,0};
                double u_sb[4] = {0,0,0,0};

                for(int mu=0; mu<4; mu++){
                    for(int nu=0; nu<4; nu++){
                        u_sb[mu] += dxMDdxM[mu][nu]*u_b[nu];
                    }
                }


                E_M[1] = 0;
                E_M[2] = 0.;//-1./taup;//p.y.xmu[0];
                E_M[3] = cosh(etap)/taup;//sinh(etap)/taup;0;//1./taup*sinh(p.y.xmu[3]);

                double ne = sinh(etap)/taup/mu0;//cosh(etap)/taup/mu0;

                /*if(p.y.xmu[3] > 0)
                    E_M[3] = 1./taup;//p.y.xmu[0];
                else 
                    E_M[3] = -1./taup;//p.y.xmu[0];*/

                B_M[1] = 1./taup;//1./taup;//p.y.xmu[0];
                B_M[2] = 1./taup;//-1./taup;//p.y.xmu[0];
                B_M[3] = 0;//1./taup;//*p.y.xmu[3];

                for(int ii = 0; ii < 4; ii++){
                for(int ij = 0; ij < 4; ij++){
                    E_D[ii] += dxMDdxM[ii][ij]*E_M[ij];
                    B_D[ii] += dxMDdxM[ii][ij]*B_M[ij];
                }
                }         

                myfile << p.y.xmu[1] << " "
                       << p.y.xmu[2] << " "
                       << p.y.xmu[3] << " "
                       << 0. << " "
                       << 0. << " "
                       << u_sb[3] << " "
                       << p.y.enrg   << " "
                       << p.y.bulk   << " "
                       << p.pimunu[4*1+1] << " "
                       << p.pimunu[4*1+2] << " "
                       << p.pimunu[4*2+2] << " "
                       << p.pimunu[4*1+3] << " "
                       << p.pimunu[4*2+3] << " "
                       << p.pimunu[4*3+3] << " "
                       << ne << " "
                       << E_D[1] << " "
                       << E_D[2] << " "
                       << E_D[3] << " "
                       << B_D[1] << " "
                       << B_D[2] << " "
                       << B_D[3] << std::endl;
                       
                       

                
                
                
                /*myfile << std::fixed << std::setprecision(11) << "0,0," << p.y.xmu[3] << ",";
                myfile << std::fixed << std::setprecision(11) << "0,0," << p.y.umu[3] << ",";
                myfile << std::fixed << std::setprecision(11) << p.y.enrg << "," << p.y.numb << ",";
                myfile << std::fixed << std::setprecision(11) << p.y.bulk << "," << p.y.Vbmu[0] << "," << p.y.Vbmu[1] << "," << p.y.Vbmu[2] << "," << p.y.Vbmu[3] << ",";
                myfile << std::fixed << std::setprecision(11) << p.pimunu[4*0+0] << "," << p.pimunu[4*0+1] << "," << p.pimunu[4*0+2] << "," << p.pimunu[4*0+3] << "," << p.pimunu[4*1+1] << ",";
                myfile << std::fixed << std::setprecision(11) << p.pimunu[4*1+2] << "," << p.pimunu[4*1+3] << "," << p.pimunu[4*2+2] << "," << p.pimunu[4*2+3] << "," << p.pimunu[4*3+3] << ",";
                myfile << std::fixed << std::setprecision(11) << p.y.emu[0] << "," << p.y.emu[1] << "," << p.y.emu[2] << "," << p.y.emu[3] << ",";
                myfile << std::fixed << std::setprecision(11) << p.y.bmu[0] << "," << p.y.bmu[1] << "," << p.y.bmu[2] << "," << p.y.bmu[3] << ",";
                myfile << std::fixed << std::setprecision(11) << p.y.tWmunu[4*0+1] << "," << p.y.tWmunu[4*0+2] << "," << p.y.tWmunu[4*0+3]/p.y.xmu[0] << ",";
                myfile << std::fixed << std::setprecision(11) << p.y.tWmunu[4*1+2] << "," << p.y.tWmunu[4*1+3]/p.y.xmu[0] << "," << p.y.tWmunu[4*2+3]/p.y.xmu[0] << ",";
                myfile << std::fixed << std::setprecision(11) << p.y.Vqmu[0] << "," << p.y.Vqmu[1] << "," << p.y.Vqmu[2] << "," << p.y.Vqmu[3] << ",";
                myfile << std::fixed << std::setprecision(11) << p.dpimunu[4*0+0] << "," << p.dpimunu[4*0+1] << "," << p.dpimunu[4*0+2] << "," << p.dpimunu[4*0+3] << "," << p.dpimunu[4*1+1] << ",";
                myfile << std::fixed << std::setprecision(11) << p.dpimunu[4*1+2] << "," << p.dpimunu[4*1+3] << "," << p.dpimunu[4*2+2] << "," << p.dpimunu[4*2+3] << "," << p.dpimunu[4*3+3];
                myfile << std::endl;*/
                k++;
            }
            std::cout << k << "\n";
        }
        myfile.close();
    }

    delete []prtcp;
    delete []prtc;

    return 0;
}
