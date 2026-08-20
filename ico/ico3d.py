#take from https://arxiv.org/pdf/1803.10774
import numpy as np
hbarc = 0.19733    # hbar*c in GeV*fm



tau0 = 1
dtau = 0.01
L = 1
w1 = 0.5
w2 = 0.05

#Defining T0

# epsilon(tau0,0,0,0) = 16*L**8*T0**4/((L**2+tau0**2)**2*(1-w2**2))**2

gq = 2.*(3.*3.-1) + 7.*3.*2.5/2. #Degenecence
def epsilonT(T):
    return (np.pi**2*gq/30)*T**4


#Tfo = 0.130
T0 = 1#/# ( epsilonT(0.258/hbarc)*((L**2+tau0**2)**2*(1-w2**2))**2/(16*L**8) )**(1/4)



def epsilon(tau, x, y, eta):
    rho = np.sqrt(x**2 + y**2)
    return 16*L**8*T0**4/((L**4 + 2*(L*rho)**2 + (tau**2 - rho**2)**2)*(1-w2**2) + 2*L**2*(tau**2-2*y**2)*(w1**2-w2**2) + 2*(L*tau)**2*(1-w1**2)*np.cosh(2*eta))**2





print(epsilon(tau0,0,0,0))
#b = 16*L**8*T0**4/((L**2+tau0**2)**2*(1-w2**2))**2
#print(epsilon(tau0,0,0,0))
#print(b)




def gamma(tau, x, y, eta):
    rho = np.sqrt(x**2 + y**2)
    return ((L**2+tau**2+rho**2)*np.cosh(eta)+2*(tau*w2*x - L*w1*y*np.sinh(eta)))/(16*L**8*T0**4/epsilon(tau, x, y, eta))**(1/4)

def vx(tau, x, y, eta):
    rho = np.sqrt(x**2 + y**2)
    return (2*tau*x*np.cosh(eta) + w2*(L**2+tau**2+x**2-y**2))    /    ((L**2+tau**2+rho**2)*np.cosh(eta)+2*(tau*w2*x - L*w1*y*np.sinh(eta)))

def vy(tau, x, y, eta):
    rho = np.sqrt(x**2 + y**2)
    return (2*tau*y*np.cosh(eta) + 2*w2*x*y - 2*L*tau*w1*np.sinh(eta))    /    ((L**2+tau**2+rho**2)*np.cosh(eta)+2*(tau*w2*x - L*w1*y*np.sinh(eta)))

def veta(tau, x, y, eta):
    rho = np.sqrt(x**2 + y**2)
    return -((L**2-tau**2+rho**2)*np.sinh(eta) - 2*L*w1*y*np.cosh(eta))    /    ((L**2+tau**2+rho**2)*np.cosh(eta)+2*(tau*w2*x - L*w1*y*np.sinh(eta)))

# SPH
xgrid = 25
ygrid = 25
etagrid = 25

x0 = -4
xf = 4
y0 = -4
yf = 4
eta0 = -4
etaf = 4

nx = 100
ny = 100
neta = 100

hx = 2*(xf - x0)*0.005/np.sqrt(nx/1000.) # Smoothing Length
hy = 2*(yf - y0)*0.005/np.sqrt(ny/1000.) # Smoothing Length
heta = 2*(etaf - eta0)*0.005/np.sqrt(neta/1000.) # Smoothing Length



print(hx)
print(hy)
print(heta)


arquivo = open("ico3d.dat", "w")

for i in range(nx):
    x = x0 + (xf - x0)/(nx - 1)*i
    for j in range(ny):
        y = y0 + (yf - y0)/(ny - 1)*j
        for k in range(neta):
            eta = eta0 + (etaf - eta0)/(neta - 1)*k

            eps = epsilon(tau0, x, y, eta)
            utau_ = gamma(tau0, x, y, eta)
            ux_ = utau_*vx(tau0, x, y, eta)
            uy_ = utau_*vy(tau0, x, y, eta)
            ueta_ = utau_*veta(tau0, x, y, eta)/tau0

            #x(fm) y(fm) eta(fm) u_x(cov) u_y(cov) u_eta(cov) e(fm-4) rho_b(fm-3) trace(fm-4) rho_e(fm-3) V_1 (fm-3) V_2 (fm-3) V_3 (fm-3)
            
            #arquivo.write(str(utau_*utau_ - ux_*ux_ - uy_*uy_ - tau0*tau0*ueta_*ueta_)+"\n")

            arquivo.write(str(x)+" "+str(y)+" "+str(eta)+" "
                        +str(-ux_ )+" "+str(-uy_)+" "+str(-tau0*tau0*ueta_)+" "
                        +str(eps)+" 0 0 0 0 0 0\n")

arquivo.close()