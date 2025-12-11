#ifndef KERNEL_
#define KERNEL_

#include <math.h>
#include <cmath>

double sgn(double);
double theta_(double);
double kernelb(double, double);
double grad_kernelb(double, double);


double kernel(double, double, double, double, double, double);
double grad_kernel1(double, double, double, double, double, double);
double grad_kernel2(double, double, double, double, double, double);
double grad_kernel3(double, double, double, double, double, double);
double levi_civita(int mu, int nu, int alpha, int beta);
double solveCubic(double p, double q); 
double gauss(double x, double h);

#endif // KERNEL_