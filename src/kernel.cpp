#include "kernel.hpp"

double sgn(double k){														// Função que retorna o sinal de um número k;
    if(k>0.) return 1.;
    else if (k<0.) return -1.;
    else return 0.;
};

double theta_(double k){														// Função que retorna o sinal de um número k;
    if(k>0.) return 1.;
    else return 0.;
};

/*double kernel(double x, double y, double z, double hx, double hy, double hz) {
    double kx = kernelb(x, hx), ky = kernelb(y, hy), kz = kernelb(z, hz);
    return kx*ky*kz;
};

double grad_kernel1(double x, double y, double z, double hx, double hy, double hz) {						// Função que calcular a derivada do kernenl em r;
    double kx = grad_kernelb(x, hx), ky = kernelb(y, hy), kz = kernelb(z, hz);
    return kx*ky*kz;
};

double grad_kernel2(double x, double y, double z, double hx, double hy, double hz) {						// Função que calcular a derivada do kernenl em r;
    double kx = kernelb(x, hx), ky = grad_kernelb(y, hy), kz = kernelb(z, hz);
    return kx*ky*kz;
};

double grad_kernel3(double x, double y, double z, double hx, double hy, double hz) {						// Função que calcular a derivada do kernenl em r;
    double kx = kernelb(x, hx), ky = kernelb(y, hy), kz = grad_kernelb(z, hz);
    return kx*ky*kz; // 2D case, kz = 0
};

double kernelb(double x, double h) {
    double q = fabs(x)/h;
    double a = 1./6./h;

    return	(q < 1.0) ? a*(pow(2.-q,3.) - 4.*pow(1.-q,3.)) : 
            (q < 2.0) ? a*(pow(2.-q,3.)) : 0.;
}

double grad_kernelb(double x, double h){												// Função que calcular a derivada do kernenl em r;
    double q = fabs(x)/h;
    double a = 1./6./h;

    return	(q < 1.0) ? -3.*a*sgn(x)*((pow(2.-q,2.) - 4.*pow(1.-q,2.)))/h :
            (q < 2.0) ? -3.*a*sgn(x)*(pow(2.-q,2.))/h : 0.;
};*/


// -----------------------------
// KERNEL ESFÉRICO 3D (CUBIC SPLINE)
// -----------------------------

// kernel esférico
double kernel(double x, double y, double z, double hx) {

    double h = hx;
    double r = sqrt(x*x + y*y + z*z);

    double q = r/h;
    double sigma = 1.0 / M_PI; // normalização 3D

    double factor = sigma / (h*h*h);

    if(q < 1.0){
        return factor * (1.0 - 1.5*q*q + 0.75*q*q*q);
    }
    else if(q < 2.0){
        double t = 2.0 - q;
        return factor * (0.25 * t*t*t);
    }

    return 0.0;
}

// derivada radial
static double dW_dr(double r, double h){
    double q = r/h;
    double sigma = 1.0 / M_PI;

    double pref = sigma/(h*h*h*h);

    if(q < 1.0){
        return pref * (-3.0*q + 2.25*q*q);
    }
    else if(q < 2.0){
        double t = 2.0 - q;
        return pref * (-0.75 * t*t);
    }

    return 0.0;
}

// -----------------------------
// GRADIENTES DO KERNEL
// -----------------------------

double grad_kernel1(double x, double y, double z, double hx){
    double h = hx;//(hx + hy + hz)/3.0;
    double r = std::sqrt(x*x + y*y + z*z);
    if(r < 1e-12) return 0.0;

    double d = dW_dr(r, h);
    return d * x/r;
}

double grad_kernel2(double x, double y, double z, double hx){
    double h = hx;//(hx + hy + hz)/3.0;
    double r = std::sqrt(x*x + y*y + z*z);
    if(r < 1e-12) return 0.0;

    double d = dW_dr(r, h);
    return d * y/r;
}

double grad_kernel3(double x, double y, double z, double hx){
    double h = hx;//(hx + hy + hz)/3.0;
    double r = std::sqrt(x*x + y*y + z*z);
    if(r < 1e-12) return 0.0;

    double d = dW_dr(r, h);
    return d * z/r;
}

// -----------------------------
// Mantive kernelb e grad_kernelb,
// mas agora eles devolvem apenas W(|x|)
// -----------------------------

double kernelb(double x, double h) {
    double q = fabs(x)/h;
    double a = 1./6./h;

    return	(q < 1.0) ? a*(pow(2.-q,3.) - 4.*pow(1.-q,3.)) : 
            (q < 2.0) ? a*(pow(2.-q,3.)) : 0.;
}

double grad_kernelb(double x, double h){												// Função que calcular a derivada do kernenl em r;
    double q = fabs(x)/h;
    double a = 1./6./h;

    return	(q < 1.0) ? -3.*a*sgn(x)*((pow(2.-q,2.) - 4.*pow(1.-q,2.)))/h :
            (q < 2.0) ? -3.*a*sgn(x)*(pow(2.-q,2.))/h : 0.;
};

/*double kernelb(double x, double h){
    double r = std::fabs(x);
    double q = r/h;
    double sigma = 1.0 / M_PI;
    double factor = sigma/(h*h*h);

    if(q < 1.0){
        return factor * (1.0 - 1.5*q*q + 0.75*q*q*q);
    }
    else if(q < 2.0){
        double t = 2.0 - q;
        return factor * (0.25 * t*t*t);
    }

    return 0.0;
}

double grad_kernelb(double x, double h){
    double r = std::fabs(x);
    if(r == 0.0) return 0.0;

    double d = dW_dr(r, h);
    return d * (x/r);
}*/



double levi_civita(int mu, int nu, int alpha, int beta) {
    int perm[4] = {mu, nu, alpha, beta};
    int sign = 1;

    // Sort and count swaps (bubble sort style)
    for (int i = 0; i < 3; ++i) {
        for (int j = i + 1; j < 4; ++j) {
            if (perm[i] > perm[j]) {
                int tmp = perm[i];
                perm[i] = perm[j];
                perm[j] = tmp;
                sign *= -1;
            }
        }
    }

    // Check for duplicate indices
    for (int i = 1; i < 4; ++i) {
        if (perm[i] == perm[i - 1]) return 0.0;
    }

    return static_cast<double>(sign);
}

// Função para resolver a equação cúbica z^3 + pz + q = 0
double solveCubic(double p, double q) {
    // Calculando o discriminante
    double discriminant = pow(q / 2.0, 2) + pow(p / 3.0, 3);
    
    // Para nosso caso, o discriminante será sempre positivo
    // Se fosse negativo, teríamos 3 raízes reais (mas aqui só nos interessa a única real)
    
    double term1 = -q / 2.0;
    double term2 = sqrt(discriminant);

    double root_component1 = cbrt(term1 + term2);
    double root_component2 = cbrt(term1 - term2);
    
    return root_component1 + root_component2;
};


double gauss(double x, double h) {
    return (1.0 / (h * sqrt(M_PI))) * exp(- (x * x) / (h * h));
}
