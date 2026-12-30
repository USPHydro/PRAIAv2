#!/usr/bin/env python3
"""Tests of the equations of state with baryon, electric and axial charge (eos = 3 and 4).

Usage: charges.py gubser <PRAIA> <folder> [--dx 0.1 0.05] [--ideal]
       charges.py sound  <PRAIA> <folder> <table of EoS_Q5> [--dx 0.05 0.025]

gubser  Viscous Gubser flow with n_B, n_Q and n_5 (arXiv:2503.20021), eos = 4. The densities change T, s and
        the viscosity, but not p = e/3, so this tests the evolution of the charges, T, mu and the shear stress.
        By symmetry the diffusion currents vanish. The reference is the solution of the ordinary differential
        equations in the de Sitter time rho.
sound   Sound wave in a fluid that moves with u^x = 1, eos = 3. The wave speed depends on dp/dn_B, dp/dn_Q and
        dp/dn_5: c_s^2 = dp/de + sum_X n_X/(e + p) dp/dn_X. The script gives the measured c_s^2, that of the
        table, and the one without the derivatives in the densities.

Both write the PRAIA output in the folder and print the errors.
"""
import argparse
import os
import subprocess

import numpy as np
from scipy.integrate import solve_ivp

HBARC = 0.1973269803877310
G1 = 42.25
FLAVORS = np.array([[1/3, 2/3], [1/3, -1/3], [1/3, -1/3]])     # mu_f = B_f mu_B + Q_f mu_Q


def run(praia, folder, particles, options):
    """particles: columns x y eta u1 u2 u3 e bulk pi11 pi21 pi22 pi31 pi32 pi33 n_Q E1 E2 E3 B1 B2 B3 n_B n_5"""
    os.makedirs(folder, exist_ok=True)
    np.savetxt(os.path.join(folder, 'ic.dat'), particles, fmt='%.12g')
    cfg = dict(hydrodynamic_mode=0, system_dynamics_mode=1, integrator=1, backreaction=0, bulk_viscosity_mode=0,
               shear_viscosity_mode=0, electromagnetic_field_mode=0, nucleon_field_mode=0, baryon_density_mode=1,
               electric_density_mode=1, axial_density_mode=1, switching=0, save_evolution=1, eta_min=-2, eta_max=2,
               ic_path=os.path.join(folder, 'ic.dat'), data_path=folder, surface_path='surface.dat')
    cfg.update(options)
    path = os.path.join(folder, 'run.cfg')
    with open(path, 'w') as f:
        f.writelines(f'{k} = {v}\n' for k, v in cfg.items())
    with open(os.path.join(folder, 'log'), 'w') as log:
        subprocess.run([os.path.abspath(praia), path], check=True, stdout=log, stderr=subprocess.STDOUT)


# ----------------------------------------------------------------------------------------------------------------
# Gubser flow, q = 1/fm
# ----------------------------------------------------------------------------------------------------------------
def massless_gas(T, mu):
    """p, its gradient (s, n_B, n_Q, n_5) and its second derivatives, as in include/massless_gas.h"""
    A, mf, PI2 = mu[2], FLAVORS @ mu[:2], np.pi**2
    c, m2 = G1*PI2/90, (mf**2).sum()
    p = c*T**4 + (mf**2*T**2/2 + mf**4/(4*PI2)).sum() + 1.5*T**2*A**2 + 1.5*A**2*m2/PI2 + 0.75*A**4/PI2
    d = np.array([4*c*T**3 + m2*T + 3*T*A**2, 0, 0, 3*T**2*A + 3*A*m2/PI2 + 3*A**3/PI2])
    H = np.zeros((4, 4))
    H[0, 0], H[0, 3], H[3, 3] = 12*c*T**2 + m2 + 3*A**2, 6*T*A, 3*T**2 + 3*m2/PI2 + 9*A**2/PI2
    d[1:3] = FLAVORS.T @ (mf*T**2 + mf**3/PI2 + 3*A**2*mf/PI2)
    H[0, 1:3] = FLAVORS.T @ (2*mf*T)
    H[1:3, 3] = FLAVORS.T @ (6*A*mf/PI2)
    H[1:3, 1:3] = FLAVORS.T @ np.diag(T**2 + 3*mf**2/PI2 + 3*A**2/PI2) @ FLAVORS
    return p, d, np.triu(H) + np.triu(H, 1).T


def gubser_solution(T0, ratios, viscous):
    """T, mu_B, mu_Q, mu_5 and pibar = pi^xi_xi/(e + p) in de Sitter space, from their values at rho = 0"""
    C, eta_s = 5., 0.2

    def rhs(rho, y):
        T, mu, pibar, th = y[0], y[1:4], y[4], np.tanh(rho)
        p, d, H = massless_gas(T, mu)
        w, n = 4*p, d[1:]
        J = np.zeros((4, 4))                                    # d(e, n)/d(T, mu)
        J[0], J[1:] = 3*d, H[1:]                                # e = 3 p
        de, dn = -w*(2 - pibar)*th, -2*th*n
        out = np.zeros(5)
        out[:4] = np.linalg.solve(J, np.r_[de, dn])
        if viscous:
            out[4] = 4/(3*C)*th - pibar*w/(C*eta_s*d[0]) - 4/3*pibar**2*th
        return out

    y0 = np.r_[T0, np.array(ratios)*T0, 0.]
    sol = [solve_ivp(rhs, (0, end), y0, dense_output=True, rtol=1e-10, atol=1e-12).sol for end in (-12, 12)]
    return lambda rho: np.where(rho < 0, sol[0](np.minimum(rho, 0)), sol[1](np.maximum(rho, 0)))


def gubser_fields(solution, tau, x, y):
    r2 = x**2 + y**2
    rho = np.arcsinh(-(1 - tau**2 + r2)/(2*tau))
    T, B, Q, A, pibar = solution(rho)
    gas = [massless_gas(t, np.array(m)) for t, *m in zip(T, B, Q, A)]
    p = np.array([g[0] for g in gas])
    d = np.array([g[1] for g in gas])
    kappa = np.arctanh(2*tau*np.sqrt(r2)/(1 + tau**2 + r2))
    r = np.where(r2 > 0, np.sqrt(r2), 1)
    cos, sin, ch2 = np.where(r2 > 0, x/r, 1), y/r, np.cosh(kappa)**2
    Pi = pibar*4*p/tau**4                                       # tau^2 pi^{eta eta}
    return dict(e=3*p/tau**4, T=T/tau, mu_B=B/tau, mu_Q=Q/tau, mu_5=A/tau,
                n_B=d[:, 1]/tau**3, n_Q=d[:, 2]/tau**3, n_5=d[:, 3]/tau**3,
                ux=np.sinh(kappa)*cos, uy=np.sinh(kappa)*sin,
                pixx=-Pi/2*(ch2*cos**2 + sin**2), pixy=-Pi/2*(ch2 - 1)*sin*cos, piyy=-Pi/2*(ch2*sin**2 + cos**2),
                pinn=Pi/tau**2)


# column of the PRAIA output and its unit
OUTPUT = dict(e=(7, HBARC), T=(9, HBARC), mu_B=(71, HBARC), mu_Q=(69, 1), mu_5=(70, 1), n_B=(12, 1), n_Q=(16, 1),
              n_5=(65, 1), ux=(4, 1), pixx=(20, HBARC), pixy=(21, HBARC), piyy=(22, HBARC), pinn=(25, HBARC))


def gubser(args):
    viscous = not args.ideal
    solution = gubser_solution(1.2, (1.5, 0.6, 0.8), viscous)
    for dx in args.dx or [0.1, 0.05]:
        dt, every = 0.1*dx, round(0.2/(0.1*dx))
        axis = np.arange(-round(5/dx), round(5/dx) + 1)*dx
        x, y = (q.ravel() for q in np.meshgrid(axis, axis, indexing='ij'))
        f, ic = gubser_fields(solution, 1., x, y), np.zeros((len(x), 23))
        ic[:, 0], ic[:, 1], ic[:, 3], ic[:, 4], ic[:, 6] = x, y, f['ux'], f['uy'], f['e']
        ic[:, 8], ic[:, 9], ic[:, 10], ic[:, 13] = f['pixx'], f['pixy'], f['piyy'], f['pinn']
        ic[:, 14], ic[:, 21], ic[:, 22] = f['n_Q'], f['n_B'], f['n_5']
        folder = os.path.abspath(os.path.join(args.folder, f'gubser_{"viscous" if viscous else "ideal"}_dx{dx:g}'))
        run(args.praia, folder, ic, dict(eos=4, shear_viscosity_mode=int(viscous), time_step=dt, save_evolution_step=every,
                                         initial_time=1, final_time=2 + dt/2, hx=2*dx, x_min=-12, x_max=12, y_min=-12, y_max=12))
        print(f'\ndx = {dx:g} fm, h = {2*dx:g} fm, dt = {dt:g} fm, {len(x)} particles. Largest error for r < 2.5 fm, over the largest value')
        names = list(OUTPUT) if viscous else [k for k in OUTPUT if not k.startswith('pi')]
        print('  tau    ' + ' '.join(f'{k:>8}' for k in names))
        for k in range(1, 6):
            out = np.loadtxt(os.path.join(folder, f'{k*every}.dat'))
            out = out[np.hypot(out[:, 1], out[:, 2]) < 2.5]
            ref = gubser_fields(solution, out[0, 0], out[:, 1], out[:, 2])
            err = [np.abs(out[:, OUTPUT[n][0]]/OUTPUT[n][1] - ref[n]).max()/np.abs(ref[n]).max() for n in names]
            print(f'  {out[0, 0]:.2f}   ' + ' '.join(f'{100*e:7.3f}%' for e in err))


# ----------------------------------------------------------------------------------------------------------------
# Sound wave
# ----------------------------------------------------------------------------------------------------------------
class Table:
    """Reads a table of EoS_Q5 and interpolates it, as include/table_q5.h does, for one point with n_B, n_5 >= 0"""

    def __init__(self, path):
        with open(path, 'rb') as f:
            raw = f.read()
        i = raw.index(b'data float32\n') + len(b'data float32\n')
        head = {line.split()[0]: line.split()[1:] for line in raw[:i].decode().split('\n') if line and line[0] != '#'}
        self.n = [int(k) for k in head['points']]
        self.lo, hi = (float(k) for k in head['ln_e'])
        self.h = (hi - self.lo)/(self.n[0] - 1)
        self.Y = np.array([[float(k) for k in head[name]] for name in ('Y_B', 'Y_Q', 'Y_5')])
        self.data = np.frombuffer(raw[i:], dtype='<f4').reshape(*self.n, 8)

    def __call__(self, e, n):
        """e in fm^-4 and n = (n_B, n_Q, n_5) in fm^-3. Returns p, c_s^2 and the part of the densities that fits"""
        u = (np.log(e*HBARC) - self.lo)/self.h
        i = int(u)
        Y = self.Y[:, i]*(1 - u + i) + self.Y[:, i+1]*(u - i)
        t = np.array(n)/e**0.75/Y
        v = [u, t[0]*(self.n[1] - 1), (t[1] + 1)/2*(self.n[2] - 1), t[2]*(self.n[3] - 1)]
        out = 0.
        for corner in np.ndindex(2, 2, 2, 2):
            k = [min(int(q), m - 2) for q, m in zip(v, self.n)]
            w = np.prod([(q - j) if c else 1 - (q - j) for q, j, c in zip(v, k, corner)])
            out = out + w*self.data[tuple(j + c for j, c in zip(k, corner))]
        return e*out[0], out[2], min(out[6], out[7])


def sound(args):
    table = Table(args.table)
    # e (GeV/fm^3), n_B, n_Q, n_5 (fm^-3). T, mu_B, mu_Q, mu_5 in the comment (MeV)
    cases = {'B, Q and 5': (3.1421, 0.4788, -0.4961, 1.4260),   # 200, 300, -150, 250
             'only Q':     (0.5551, 0.0, 0.3369, 0.0),          # 160, -45, 204, 0
             'only 5':     (3.1112, 0.0, 0.0, 1.6515)}          # 200, 0, 0, 300
    amplitude, wavelength, y0, tau0, duration = 0.01, 4., np.arcsinh(1.), 1000., 3.
    k, v = 2*np.pi/wavelength, np.tanh(y0)

    for name, (e_gev, *n) in cases.items():
        e, n = e_gev/HBARC, np.array(n)
        p, cs2, inside = table(e, n)
        h = 1e-3
        dp_de = (table(e*(1 + h), n)[0] - table(e*(1 - h), n)[0])/(2*h*e)
        cs = np.sqrt(cs2)
        print(f'\n{name}: e = {e_gev} GeV/fm^3, n_B, n_Q, n_5 = {n} fm^-3' + ('' if inside > 0.999 else '  OUTSIDE OF THE TABLE'))
        for dx in args.dx or [0.05, 0.025]:
            x = np.arange(-round(12/dx), round(12/dx) + 1)*dx
            wave, ic = amplitude*np.cos(k*x), np.zeros((len(x), 23))
            ic[:, 0], ic[:, 3], ic[:, 6] = x, np.sinh(y0 + cs*wave), e + (e + p)*wave
            ic[:, 21], ic[:, 14], ic[:, 22] = (n[a]*(1 + wave) for a in range(3))
            dt, folder = 0.2*dx, os.path.abspath(os.path.join(args.folder, f'sound_{name.replace(" ", "").replace(",", "_")}_dx{dx:g}'))
            every = round(duration/dt)
            run(args.praia, folder, ic, dict(eos=3, eos_path=os.path.abspath(args.table), time_step=dt, save_evolution_step=every,
                                             initial_time=tau0, final_time=tau0 + duration + dt/2, hx=2*dx,
                                             x_min=-30, x_max=30, y_min=-2, y_max=2))
            phase = []
            for step in (0, every):
                d = np.loadtxt(os.path.join(folder, f'{step}.dat'))
                centre = v*(d[0, 0] - tau0)
                d = d[np.abs(d[:, 1] - centre) <= wavelength]
                fit = np.linalg.lstsq(np.stack([np.ones(len(d)), np.cos(k*d[:, 1]), np.sin(k*d[:, 1])], axis=1), d[:, 7], rcond=None)[0]
                phase.append(np.arctan2(fit[2], fit[1]))
            guess = k*(v + cs)/(1 + v*cs)*duration
            turns = np.round((guess - phase[1] + phase[0])/(2*np.pi))
            V = (phase[1] - phase[0] + 2*np.pi*turns)/k/duration
            measured = ((V - v)/(1 - v*V))**2
            print(f'  dx = {dx:g} fm: c_s^2 = {measured:.4f} (error {100*(measured/cs2 - 1):+.2f}%).  Table: {cs2:.4f}.  '
                  f'Without dp/dn it would be dp/de = {dp_de:.4f} ({100*(dp_de/cs2 - 1):+.0f}%)')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('test', choices=['gubser', 'sound'])
    ap.add_argument('praia')
    ap.add_argument('folder')
    ap.add_argument('table', nargs='?')
    ap.add_argument('--dx', type=float, nargs='+', help='distance between particles (fm)')
    ap.add_argument('--ideal', action='store_true', help='gubser without viscosity')
    args = ap.parse_args()
    if args.test == 'sound' and not args.table:
        ap.error('sound needs the table of EoS_Q5')
    dict(gubser=gubser, sound=sound)[args.test](args)
