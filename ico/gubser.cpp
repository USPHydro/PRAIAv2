#include <iostream>// std::cout
#include <string>  // std::stoi
#include <fstream> // std::string
#include <math.h>  // std::math functions
#include <cmath>  // std::math functions
#include <iomanip> // std::setprecision
#include <sstream>

#define PI       acos(-1.)
#define RK_ORDER 2
#define NUM_SPCE 2001
#define NUM_PRTC 201

// pi
const double pi = 3.14159265358979323846264338327950288419716939937510;
const double hbarc = 0.1973269803877310725946111142021; // GeV·fm
const double alpha = 0.0072973525643;
const double mu0 = 4.*pi*alpha;

//g++ -O3 -fopenmp -o gubser gubser.cpp && ./gubser

class runge_kutta{
    public:
        double aij[RK_ORDER*RK_ORDER],bi[RK_ORDER],ci[RK_ORDER];
    
    runge_kutta(){
        aij[1*1+0] = .5;
        ci[1] = .5;
        bi[0] = 0.;
        bi[1] = 1.;
    }
};

class particle{
    public:
        double temp,p0,enrg,numb,bulk,xmu[4],umu[4],qmu[4],pimu_nu[16],emu[4],bmu[4];
    
    void initial_condition(double b, double qa[3], double pab[5], double ea[3], double ba[3]){
        xmu[0] = 0.;
        p0     = (2.*(3.*3.-1) + 7.*3.*2.5/2.)*PI*PI/90.; //(16. + 10.5 * 5. / 2.)*PI*PI/90.;
        temp   = .4;
        numb   = 50.;
        enrg   = 8/hbarc;//30.;//*p0*pow(temp,4.);
        umu[0] = 1.;
        bulk   = b;
        qmu[1] = qa[0];
        qmu[2] = qa[1];
        qmu[3] = qa[2];
        pimu_nu[4*1+1] = pab[0];
        pimu_nu[4*1+2] = pab[1];
        pimu_nu[4*1+3] = pab[2];
        pimu_nu[4*2+2] = pab[3];
        pimu_nu[4*2+3] = pab[4];
        emu[1] = ea[0];
        emu[2] = ea[1];
        emu[3] = ea[2];
        bmu[1] = ba[0];
        bmu[2] = ba[1];
        bmu[3] = ba[2];
    }
};

class edo{
    public:
        particle yn,yi,ki[RK_ORDER];

    void calculate_yif(int ss, double dx0, runge_kutta rk){
        yi.xmu[0] += dx0 * rk.ci[ss];
        for(int i=0;i<ss;i++){
            yi.enrg += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].enrg;
            yi.numb += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].numb;
            yi.bulk += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].bulk;
            for(int m=0;m<4;m++){
                yi.umu[m] += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].umu[m];
                yi.qmu[m] += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].qmu[m];
                yi.emu[m] += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].emu[m];
                yi.bmu[m] += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].bmu[m];
                for(int n=0;n<4;n++){
                    yi.pimu_nu[4*m+n] += dx0 * rk.aij[RK_ORDER*ss + i] * ki[i].pimu_nu[4*m+n];
                }
            }
        }
    }

    void calculate_yn(double dx0, runge_kutta rk){
        yn.xmu[0] += dx0;
        for(int i=0;i<RK_ORDER;i++){
            yn.enrg += dx0 * rk.bi[i] * ki[i].enrg;
            yn.numb += dx0 * rk.bi[i] * ki[i].numb;
            yn.bulk += dx0 * rk.bi[i] * ki[i].bulk;
            for(int m=0;m<4;m++){
                yn.umu[m] += dx0 * rk.bi[i] * ki[i].umu[m];
                yn.qmu[m] += dx0 * rk.bi[i] * ki[i].qmu[m];
                yn.emu[m] += dx0 * rk.bi[i] * ki[i].emu[m];
                yn.bmu[m] += dx0 * rk.bi[i] * ki[i].bmu[m];
                for(int n=0;n<4;n++){
                    yn.pimu_nu[4*m+n] += dx0 * rk.bi[i] * ki[i].pimu_nu[4*m+n];
                }
            }
        }
    }

    void restrictions(){
        yn.pimu_nu[4*3+3] = - yn.pimu_nu[4*1+1] - yn.pimu_nu[4*2+2];
    }

    void calculate_kif(int ss, double zetas, double etas){
        double p0         = (2.*(3.*3.-1) + 7.*3.*2.5/2.)*PI*PI/90.; //(16. + 10.5 * 5. / 2.)*PI*PI/90.;
        double zeta       = zetas;//*(pow(p0,1./4.)*pow(yi.enrg,3./4.)*4./3.);
        double eta        = etas*(pow(3.*p0,1./4.)*pow(yi.enrg,3./4.)*4./3.);
        double tau_Pi,tau_pi;
        if(abs(zetas)>0.){tau_Pi = 1.;}//zeta/(15.*(1./9.)*(4*yi.enrg/3.));}
        else             {tau_Pi = 1.;}
        if(abs(etas)>0.) {tau_pi = eta*5./(4.*yi.enrg/3.);}
        else             {tau_pi = 1.;}
        double tau_q      = 4.0/pow(yi.enrg/(3.*p0),1./4.);
        double delta_PiPi = tau_Pi*2./3.;
        double delta_pipi = tau_pi*4./3.;
        double delta_qq   = tau_q;
        ki[ss].enrg = - 4.*yi.enrg*2.*tanh(yi.xmu[0])/3. \
            - (0*yi.bulk+yi.pimu_nu[4*3+3]/2.)*2.*tanh(yi.xmu[0]);
        ki[ss].numb = - yi.numb*2.*tanh(yi.xmu[0]);
        ki[ss].bulk = - yi.bulk/tau_Pi - (zeta/tau_Pi + delta_PiPi*yi.bulk/tau_Pi)*2.*tanh(yi.xmu[0]);
        ki[ss].qmu[1] = - yi.qmu[1]/tau_q - (delta_qq*yi.qmu[1]/tau_q)*2.*tanh(yi.xmu[0]) \
            -yi.qmu[1]*tanh(yi.xmu[0]);
        ki[ss].qmu[2] = - yi.qmu[2]/tau_q - (delta_qq*yi.qmu[2]/tau_q)*2.*tanh(yi.xmu[0]) \
            -yi.qmu[2]*tanh(yi.xmu[0]);
        ki[ss].qmu[3] = - yi.qmu[3]/tau_q - (delta_qq*yi.qmu[3]/tau_q)*2.*tanh(yi.xmu[0]);
        ki[ss].bmu[3] = - 2.*yi.bmu[3]*tanh(yi.xmu[0]);
        ki[ss].pimu_nu[4*1+1] = - yi.pimu_nu[4*1+1]/tau_pi \
            + (eta/(3.*tau_pi) - delta_pipi*yi.pimu_nu[4*1+1]/tau_pi)*2.*tanh(yi.xmu[0]);
        ki[ss].pimu_nu[4*2+2] = - yi.pimu_nu[4*2+2]/tau_pi \
            + (eta/(3.*tau_pi) - delta_pipi*yi.pimu_nu[4*2+2]/tau_pi)*2.*tanh(yi.xmu[0]);
        ki[ss].pimu_nu[4*3+3] = - yi.pimu_nu[4*3+3]/tau_pi \
            - (2.*eta/(3.*tau_pi) + delta_pipi*yi.pimu_nu[4*3+3]/tau_pi)*2.*tanh(yi.xmu[0]);
    }
};

class ads_to_ch{
    public:
        particle yt;
        double    rhoh,thth,ghmunu[16],gh_munu[16],gtmunu[16],gt_munu[16],jcb[16];
        int      finder;
    
    void transformation(double q, double tau, double rds, double dx0, double x0){
        rhoh = asinh(-(1.-q*q*tau*tau+q*q*rds*rds)/(2.*q*tau));
        thth = atan(2.*q*rds/(1.+q*q*tau*tau-q*q*rds*rds));
        gh_munu[4*0+0] = +1.;
        gh_munu[4*1+1] = -pow(cosh(rhoh),2.);
        gh_munu[4*2+2] = -pow(cosh(rhoh)*sin(thth),2.);
        gh_munu[4*3+3] = -1.;
        ghmunu[4*0+0] = +1.;
        ghmunu[4*1+1] = -1./pow(cosh(rhoh),2.);
        ghmunu[4*2+2] = -1./pow(cosh(rhoh)*sin(thth),2.);
        ghmunu[4*3+3] = -1.;
        finder = int((rhoh+x0)/dx0);
        yt.xmu[0] = tau;
        yt.xmu[1] = rds;
        gt_munu[4*0+0] = +1.;
        gt_munu[4*1+1] = -1.;
        gt_munu[4*2+2] = -rds*rds;
        gt_munu[4*3+3] = -tau*tau;
        gtmunu[4*0+0] = +1.;
        gtmunu[4*1+1] = -1.;
        gtmunu[4*2+2] = -1./(rds*rds);
        gtmunu[4*3+3] = -1./(tau*tau);
        double div = sqrt(1.+2.*q*q*(tau*tau+rds*rds)+pow(q*q*(tau*tau-rds*rds),2.));
        jcb[4*0+0] = + (1.+q*q*tau*tau+q*q*rds*rds)/(q*tau*div);
        jcb[4*0+1] = - 2.*q*rds/div;
        jcb[4*1+0] = - 4.*q*q*tau*rds/(div*div);
        jcb[4*1+1] = + (1.+q*q*tau*tau+q*q*rds*rds)*2./(div*div);
        jcb[4*2+2] = 1.;
        jcb[4*3+3] = 1.;
    }

    void transform(edo *prtch){
        yt.enrg = .5*(prtch[finder].yn.enrg+prtch[finder+1].yn.enrg)/pow(yt.xmu[0],4.);
        yt.numb = .5*(prtch[finder].yn.numb+prtch[finder+1].yn.numb)/pow(yt.xmu[0],3.);
        yt.bulk = .5*(prtch[finder].yn.bulk+prtch[finder+1].yn.bulk)/pow(yt.xmu[0],4.);
        for(int m=0;m<4;m++){
            yt.umu[m] = 0.;
            yt.qmu[m] = 0.;
            yt.bmu[m] = 0.;
            yt.emu[m] = 0.;
            for(int a=0;a<4;a++){
                yt.umu[m] += .5*(prtch[finder].yn.umu[a]+prtch[finder+1].yn.umu[a]) \
                    *gtmunu[4*m+m]*jcb[4*a+m]*gh_munu[4*a+a]*yt.xmu[0];
                yt.qmu[m] += .5*(prtch[finder].yn.qmu[a]+prtch[finder+1].yn.qmu[a]) \
                    *gtmunu[4*m+m]*jcb[4*a+m]*gh_munu[4*a+a]/pow(yt.xmu[0],2.);
                yt.emu[m] += .5*(prtch[finder].yn.emu[a]+prtch[finder+1].yn.emu[a]) \
                    *gtmunu[4*m+m]*jcb[4*a+m]*gh_munu[4*a+a]/pow(yt.xmu[0],1.);
                yt.bmu[m] += .5*(prtch[finder].yn.bmu[a]+prtch[finder+1].yn.bmu[a]) \
                    *gtmunu[4*m+m]*jcb[4*a+m]*gh_munu[4*a+a]/pow(yt.xmu[0],1.);
            }
        }
        for(int m=0;m<4;m++){
            for(int n=0;n<4;n++){
                yt.pimu_nu[4*m+n] = 0.;
                for(int a=0;a<4;a++){
                    for(int b=0;b<4;b++){
                        yt.pimu_nu[4*m+n] += .5*(prtch[finder].yn.pimu_nu[4*a+b] \
                            +prtch[finder+1].yn.pimu_nu[4*a+b])*gtmunu[4*m+m] \
                            *jcb[4*a+m]*jcb[4*b+n]*gh_munu[4*a+a]/pow(yt.xmu[0],2.);
                    }
                }
            }
        }
    }
};

class ch_to_h{
    public:
        particle y;
        double    rdst,phit,gtmunu[16],gt_munu[16],gmunu[16],g_munu[16],jcb[16],pimunu[16];
        int      finder;
    
    void transformation(double tau, double posx, double posy, double dx0){
        rdst = sqrt(posx*posx+posy*posy);
        phit = atan(posy/posx);
        gt_munu[4*0+0] = +1.;
        gt_munu[4*1+1] = -1.;
        gt_munu[4*2+2] = -rdst*rdst;
        gt_munu[4*3+3] = -tau*tau;
        gtmunu[4*0+0] = +1.;
        gtmunu[4*1+1] = -1.;
        gtmunu[4*2+2] = -1./(rdst*rdst);
        gtmunu[4*3+3] = -1./(tau*tau);
        finder = int(rdst/dx0);
        y.xmu[0] = tau;
        y.xmu[1] = posx;
        y.xmu[2] = posy;
        g_munu[4*0+0] = +1.;
        g_munu[4*1+1] = -1.;
        g_munu[4*2+2] = -1.;
        g_munu[4*3+3] = -tau*tau;
        gmunu[4*0+0] = +1.;
        gmunu[4*1+1] = -1.;
        gmunu[4*2+2] = -1.;
        gmunu[4*3+3] = -1./(tau*tau);
        jcb[4*1+1] = + posx/rdst;
        jcb[4*1+2] = + posy/rdst;
        jcb[4*2+1] = - posy/(rdst*rdst);
        jcb[4*2+2] = + posx/(rdst*rdst);
        jcb[4*0+0] = 1.;
        jcb[4*3+3] = 1.;
    }

    void transform(ads_to_ch *prtct){
        y.enrg = .5*(prtct[finder].yt.enrg+prtct[finder+1].yt.enrg);
        y.numb = .5*(prtct[finder].yt.numb+prtct[finder+1].yt.numb);
        y.bulk = .5*(prtct[finder].yt.bulk+prtct[finder+1].yt.bulk);
        for(int m=0;m<4;m++){
            y.umu[m] = 0.;
            y.qmu[m] = 0.;
            y.emu[m] = 0.;
            y.bmu[m] = 0.;
            for(int a=0;a<4;a++){
                y.umu[m] += .5*(prtct[finder].yt.umu[a]+prtct[finder+1].yt.umu[a]) \
                    *gmunu[4*m+m]*jcb[4*a+m]*gt_munu[4*a+a];
                y.qmu[m] += .5*(prtct[finder].yt.qmu[a]+prtct[finder+1].yt.qmu[a]) \
                    *gmunu[4*m+m]*jcb[4*a+m]*gt_munu[4*a+a];
                y.emu[m] += .5*(prtct[finder].yt.emu[a]+prtct[finder+1].yt.emu[a]) \
                    *gmunu[4*m+m]*jcb[4*a+m]*gt_munu[4*a+a];
                y.bmu[m] += .5*(prtct[finder].yt.bmu[a]+prtct[finder+1].yt.bmu[a]) \
                    *gmunu[4*m+m]*jcb[4*a+m]*gt_munu[4*a+a];                                        
            }
        }
        for(int m=0;m<4;m++){
            for(int n=0;n<4;n++){
                y.pimu_nu[4*m+n] = 0.;
                for(int a=0;a<4;a++){
                    for(int b=0;b<4;b++){
                        y.pimu_nu[4*m+n] += .5*(prtct[finder].yt.pimu_nu[4*a+b] \
                            +prtct[finder+1].yt.pimu_nu[4*a+b])*gmunu[4*m+m] \
                            *jcb[4*a+m]*jcb[4*b+n]*gt_munu[4*a+a];
                    }
                }
            }
        }
    }
};

int main(int argc, char* argv[]) {

    runge_kutta rk;
    double x0h    = 5.;
    double dx0h   = 10./(NUM_SPCE-1.);
    double dx0t   = 6./(NUM_SPCE-1.);
    double q      = 1.;
    double zetas  = .000;
    double etas   = .200;
    double b      = .0;
    double qa[3]  = {0.,0.,0.};
    double pab[5] = {.0,.0,.0,.0,.0};
    double ea[3]  = {0.,0.,0.};
    double ba[3]  = {0.,0.,0.};
    double tau,rds,posx,posy;
    edo       *prtch,*prtchl,*prtchr;
    ads_to_ch *prtct;
    ch_to_h   *prtc;
    for(int i=0;i<30;i++){
        prtchr = new edo[int((NUM_SPCE+1)/2)];
        prtchl = new edo[int((NUM_SPCE+1)/2)];
        prtch  = new edo[NUM_SPCE];
        prtct  = new ads_to_ch[NUM_SPCE];
        prtc   = new ch_to_h[NUM_PRTC*NUM_PRTC];
        
        std::cout << "edo" << std::endl;
        prtchr[0].yn.initial_condition(b,qa,pab,ea,ba);
        prtchr[0].restrictions();
        prtchl[0].yn.initial_condition(b,qa,pab,ea,ba);
        prtchl[0].restrictions();
        for(int j=1;j<int((NUM_SPCE+1)/2);j++){
            prtchr[j].yn = prtchr[j-1].yn;
            prtchl[j].yn = prtchl[j-1].yn;
            for(int ss=0;ss<RK_ORDER;ss++){
                prtchr[j].yi = prtchr[j].yn;
                prtchr[j].calculate_yif(ss,+dx0h,rk);
                prtchr[j].calculate_kif(ss,zetas,etas);
                prtchl[j].yi = prtchl[j].yn;
                prtchl[j].calculate_yif(ss,-dx0h,rk);
                prtchl[j].calculate_kif(ss,zetas,etas);
            }
            prtchr[j].calculate_yn(+dx0h,rk);
            prtchr[j].restrictions();
            prtchl[j].calculate_yn(-dx0h,rk);
            prtchl[j].restrictions();
        }
        for(int j=0;j<int((NUM_SPCE+1.)/2.);j++){
            prtch[j] = prtchl[int((NUM_SPCE+1.)/2.)-1-j];
        }
        for(int j=1;j<int((NUM_SPCE+1.)/2.);j++){
            prtch[j-1+int((NUM_SPCE+1.)/2.)] = prtchr[j];
        }

        std::cout << "ads to ch" << std::endl;
        tau  = 1. + i*0.1;
        for(int j=0;j<NUM_SPCE;j++){
            rds = (j+1e-5)*dx0t;
            prtct[j].transformation(q,tau,rds,dx0h,x0h);
            prtct[j].transform(prtch);
        }

        std::cout << "ch to h" << std::endl;
        for(int j=0;j<NUM_PRTC;j++){
            posx = -4. + (j+1e-5)*8./(NUM_PRTC - 1.);
            for(int k=0;k<NUM_PRTC;k++){
                posy = -4. + (k+1e-5)*8./(NUM_PRTC - 1.);
                prtc[NUM_PRTC*j + k].transformation(tau,posx,posy,dx0t);
                prtc[NUM_PRTC*j + k].transform(prtct);
            }
        }
        #pragma omp parallel for
        for(int j=0;j<NUM_PRTC*NUM_PRTC;j++){
            for(int k=0;k<4;k++){
                for(int l=k;l<4;l++){
                    prtc[j].pimunu[4*k+l] = prtc[j].gmunu[4*l+l]*prtc[j].y.pimu_nu[4*k+l];
                }
            }
        }

        std::cout << "write" << std::endl;
        std::stringstream filename;
        filename << "initial_conditions_gubser/"
             << int(i) << ".csv";
        std::ofstream myfile(filename.str());


        double delxhat_delx[4][4];
        double delxMC_delxM[4][4];
        double hatg_munu[4][4];
        double hatFmunu[4][4];
        double hatGmunu[4][4];
        double E_[4] = {0,0,0,0};
        double B_[4] = {0,0,0,0};


        if(myfile.is_open()){

            int k=0;
            for(int j=0;j<NUM_PRTC*NUM_PRTC;j++){
                ch_to_h p = prtc[j];
                //if((i==0 && (prtc[j].y.xmu[1]*prtc[j].y.xmu[1] + prtc[j].y.xmu[2]*prtc[j].y.xmu[2]) \
                    <= 16.) || i>0){

                    for(int ii = 0; ii < 4; ii++){
                        E_[ii] = 0.;//{0,0,0,0};
                        B_[ii] = 0.;//{0,0,0,0};
                        for(int ij = 0; ij < 4; ij++){
                            delxhat_delx[ii][ij] = 0.;
                            delxMC_delxM[ii][ij] = 0.;
                            hatg_munu[ii][ij] = 0.;
                            hatFmunu[ii][ij] = 0.;
                            hatGmunu[ii][ij] = 0.;
                        }
                    }

                    double tau = p.y.xmu[0],
                           rr = sqrt(p.y.xmu[1]*p.y.xmu[1] + p.y.xmu[2]*p.y.xmu[2]);

                    double phi = atan2(p.y.xmu[2], p.y.xmu[1]);

                    double rho = asinh(-(1-tau*tau + rr*rr)/(2.*tau));
                    double theta = atan2((2.*rr),(1 + tau*tau - rr*rr));
                    double a = 4.;// 1e-16;

                    double b3 = 4./(1.+2.*(tau*tau + rr*rr) + pow(tau*tau - rr*rr,2.))/tau*cos(theta);

                    //double ne = (1./tau/tau/tau)*hatFmunu[1][0]/tan(theta)/mu0;
        
                    double div = sqrt(1.+2.*(tau*tau+rr*rr)+pow((tau*tau-rr*rr),2.));
                    delxhat_delx[0][0] = + (1.+tau*tau+rr*rr)/(tau*div);
                    delxhat_delx[0][1] = - 2.*rr/div;
                    delxhat_delx[1][0] = - 4.*tau*rr/(div*div);
                    delxhat_delx[1][1] = + (1.+tau*tau+rr*rr)*2./(div*div);
                    delxhat_delx[2][2] = 1.;
                    delxhat_delx[3][3] = 1.;

                    hatg_munu[0][0] = 1.;
                    hatg_munu[1][1] = - pow(cosh(rho),2);
                    hatg_munu[2][2] = - pow(sin(theta)*cosh(rho),2);
                    hatg_munu[3][3] = - 1.;

                    hatGmunu[1][0] =  0.;//a/pow(cosh(rho),2)/sin(theta);
                    hatGmunu[2][0] =  0.;//a/pow(cosh(rho),2)*sin(theta);//*sin(theta);
                    hatGmunu[3][0] =  a/pow(cosh(rho),2);//a/pow(cosh(rho),2)*sin(theta);//*sin(theta);
                    //hatGmunu[0][1] = - hatGmunu[1][0];
                    //hatFmunu[2][3] = hatGmunu[1][0];
                    //hatFmunu[3][2] = - hatFmunu[2][3];

                    hatFmunu[1][0] = a/pow(cosh(rho),2)*sin(theta);
                    hatFmunu[2][0] = 0;//-a/pow(cosh(rho),2)*sin(theta);
                    hatFmunu[3][0] = 0.;//a/pow(cosh(rho),2);//*sin(theta);
                    //hatFmunu[0][1] =  - hatFmunu[1][0];
                    //hatGmunu[2][3] = hatFmunu[1][0];
                    //hatGmunu[3][2] = - hatGmunu[2][3];

                    double ne = (2./tau/tau/tau)/mu0*a*cos(theta)/cosh(rho)/cosh(rho);

                    if(rr == 0.){
                        delxMC_delxM[1][1] = 0.;// cos(phi);
                        delxMC_delxM[1][2] = 0.;//sin(phi); 
                        delxMC_delxM[2][1] = 0.;//-sin(phi)/rr;
                        delxMC_delxM[2][2] = 0.;//cos(phi)/rr;
                    } else {
                        delxMC_delxM[1][1] = p.y.xmu[1]/rr;
                        delxMC_delxM[1][2] = p.y.xmu[2]/rr; 
                        delxMC_delxM[2][1] = -p.y.xmu[2]/rr/rr;
                        delxMC_delxM[2][2] = p.y.xmu[1]/rr/rr;
                    }

                    delxMC_delxM[0][0] = 1.;
                    delxMC_delxM[3][3] = 1.;

                    for(int ii = 0; ii < 4; ii++){
                    for(int ij = 0; ij < 4; ij++){
                    for(int ik = 0; ik < 4; ik++){
                    for(int il = 0; il < 4; il++){
                        E_[ii] += delxMC_delxM[ij][ii]*delxhat_delx[ik][ij]*hatg_munu[ik][il]*hatFmunu[il][0]; //*E_ADS[ik]/tau;
                        B_[ii] += delxMC_delxM[ij][ii]*delxhat_delx[ik][ij]*hatg_munu[ik][il]*hatGmunu[il][0]; //*B_ADS[ik]/tau;
                    }
                    }
                    }

                    E_[ii] /= tau;
                    B_[ii] /= tau;


                    }

                    //exit(0);

                    

                    double u1 = p.y.umu[1],
                           u2 = p.y.umu[2],
                          //u3 = p.y.umu[3],
                           u0 = sqrt(1. + u1*u1 + u2*u2);

                    double test1 = E_[0]*u0 + E_[1]*u1 + E_[2]*u2;
                    double test2 = B_[0]*u0 + B_[1]*u1 + B_[2]*u2;


                    myfile  << p.y.xmu[1] << " "
                            << p.y.xmu[2] << " "
                            << p.y.xmu[3] << " "
                            << p.y.umu[1] << " "
                            << p.y.umu[2] << " "
                            << 0. << " "
                            << p.y.enrg   << " "
                            << 0.  << " "
                            << p.pimunu[4*1+1] << " "
                            << p.pimunu[4*1+2] << " "
                            << p.pimunu[4*2+2] << " "
                            << p.pimunu[4*1+3] << " "
                            << p.pimunu[4*2+3] << " "
                            << p.pimunu[4*3+3] << " "
                            << ne << " "
                            << -E_[1] << " "
                            << -E_[2] << " "
                            << -E_[3]/tau/tau << " "
                            << -B_[1] << " "
                            << -B_[2] << " "
                            << -B_[3]/tau/tau /*<< " "
                            << test1 << " "
                            << test2*/
                            << std::endl;
                            
                    
                    
                            /*<< 0 << " "
                            << 0 << " "
                            << 0 << " "
                            << 0 << " "
                            << 0 << " " 
                            << b3 << std::endl ;*/
                        
                   
                   /* myfile << p.y.xmu[1] << "," << p.y.xmu[2] << "," << p.y.xmu[3] << ",";
                    myfile << p.y.umu[1] << "," << p.y.umu[2] << "," << p.y.umu[3] << ",";
                    myfile << p.y.enrg << "," << "0,";
                    myfile << p.y.bulk << "," << p.y.qmu[0] << "," << p.y.qmu[1] << "," << p.y.qmu[2] << "," << p.y.qmu[3] << ",";
                    myfile << p.pimunu[4*0+0] << "," << p.pimunu[4*0+1] << "," << p.pimunu[4*0+2] << "," << p.pimunu[4*0+3] << "," << p.pimunu[4*1+1] << ",";
                    myfile << p.pimunu[4*1+2] << "," << p.pimunu[4*1+3] << "," << p.pimunu[4*2+2] << "," << p.pimunu[4*2+3] << "," << p.pimunu[4*3+3] << ",";
                    myfile << p.y.emu[0] << "," << p.y.emu[1] << "," << p.y.emu[2] << "," << p.y.emu[3] << ",";
                    myfile << p.y.bmu[0] << "," << p.y.bmu[1] << "," << p.y.bmu[2] << "," << p.y.bmu[3] << ",";
                    myfile << "0,0,0,0,0,0";
                    myfile << std::endl;*/
                    k++;
                //}
            }
            std::cout << k << "\n";
        }
        myfile.close();

        delete []prtchr;
        delete []prtchl;
        delete []prtch;
        delete []prtct;
        delete []prtc;
    }

    return 0;
}
