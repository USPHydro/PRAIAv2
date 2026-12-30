#!/usr/bin/env python3
"""Tests of the equations of state with baryon, electric and axial charge (eos = 3 and 4).

Usage: charges.py gubser <PRAIA> <folder> [--dx 0.1 0.05] [--ideal]
       charges.py fields <PRAIA> <folder> [--dx 0.1 0.05]
       charges.py sound  <PRAIA> <folder> <table of EoS_Q5> [--dx 0.05 0.025]

gubser  Viscous Gubser flow with n_B, n_Q and n_5 (arXiv:2503.20021), eos = 4. The densities change T, s and
        the viscosity, but not p = e/3, so this tests the evolution of the charges, T, mu and the shear stress.
        By symmetry the diffusion currents vanish. The reference is the solution of the ordinary differential
        equations in the de Sitter time rho.
fields  Ideal Gubser flow with the electromagnetic fields of arXiv:2612.07631. Gauss's law gives
        mu0 n_Q = 2 a cos(theta)/cosh^2(rho). Three cases:
        exact     without the Lorentz force, with n_B and n_5, eos = 4. Exact solution. n_Q depends on theta, so
                  T and the three mu depend on r in a different way from the case without fields.
        force     with the Lorentz force, eos = 4. The reference is a finite-volume solution in (tau, r).
        article   with the Lorentz force and a = 6/5, the value of the article, with eos = 0 (p does not depend on
                  n_Q). With eos = 4 this charge does not exist: massless u, d and s quarks hold at most
                  n_Q = 0.48 e^{3/4}, which is a = 0.35 for 8 GeV/fm^3 at the center.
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
# Ideal Gubser flow with electromagnetic fields, q = 1/fm
# ----------------------------------------------------------------------------------------------------------------
MU0 = 4*np.pi*0.0072973525643
E0 = 8/HBARC                                                    # e at tau = 1 fm and r = 0, fm^-4


def fields_solution(tau, r, a, b=0., n_B=0., n_5=0.):
    """Exact solution without the Lorentz force. E is the size of the electric field in the fluid frame, radial"""
    rho, theta = np.arcsinh(-(1 - tau**2 + r**2)/(2*tau)), np.arctan2(2*r, 1 + tau**2 - r**2)
    ch = np.cosh(rho)
    return dict(e=E0*ch**(-8/3)/tau**4, ur=np.sinh(np.arctanh(2*tau*r/(1 + tau**2 + r**2))),
                n_Q=2*a*np.cos(theta)/(MU0*ch**2*tau**3), E=a*np.sin(theta)/(ch*tau**2),
                Bn=b/(ch**2*tau**3), n_B=n_B/(ch**2*tau**3), n_5=n_5/(ch**2*tau**3))


def invert_massless(e, n):
    """T, mu_B, mu_Q, mu_5 of the massless gas along a line of points, each one started from the previous"""
    out, x = np.zeros((len(e), 4)), np.r_[(E0/(3*G1*np.pi**2/90))**0.25, 0, 0, 0]
    for k in range(len(e)):
        if k == 0:
            path = [(e[0], f*n[0]) for f in np.linspace(0, 1, 41)]
        else:
            x = x*(e[k]/e[k-1])**0.25
            path = [(e[k], n[k])]
        for ek, nk in path:
            for _ in range(60):
                p, d, H = massless_gas(x[0], x[1:])
                J = np.zeros((4, 4))
                J[0], J[1:] = 3*d, H[1:]
                step = np.linalg.solve(J, np.r_[ek - 3*p, nk - d[1:]])
                x = x + step/max(1, np.abs(step).max()/(0.3*x[0]))
                if np.abs(step).max() < 1e-12*x[0]:
                    break
            else:
                raise RuntimeError('massless gas: these densities do not exist at this e')
        out[k] = x
    return out


def radial_reference(a, times, R=9., N=3000):
    """Ideal flow with p = e/3, charge n_Q and the Lorentz force, in (tau, r): MUSCL, HLLE and second-order
    Runge-Kutta. The field comes from Gauss's law, E = mu0/(tau r) int_0^r tau r' n_Q u^tau dr'"""
    dr = R/N
    r, face = (np.arange(N) + 0.5)*dr, np.arange(N + 1)*dr

    def conserved(tau, e, u, n):
        g = np.sqrt(1 + u*u)
        return tau*np.array([4/3*e*g*g - e/3, 4/3*e*g*u, n*g])

    def primitive(tau, U):
        T00, T01, D = U/tau
        e = -T00 + np.sqrt(4*T00**2 - 3*T01**2)
        v = T01/(T00 + e/3)
        g = 1/np.sqrt(1 - v*v)
        return e, g*v, D/g

    def field(tau, U):
        dN = U[2]*r*dr
        return MU0*(np.cumsum(dN) - dN/2)/(tau*r)

    def side(tau, ln_e, u, n):
        e, g, cs = np.exp(ln_e), np.sqrt(1 + u*u), 1/np.sqrt(3)
        v = u/g
        flux = tau*np.array([4/3*e*g*u, 4/3*e*u*u + e/3, n*u])
        return conserved(tau, e, u, n), flux, (v + cs)/(1 + v*cs), (v - cs)/(1 - v*cs)

    def rate(tau, U):
        e, u, n = primitive(tau, U)
        left, right = [], []
        for q, parity in ((np.log(e), 1), (u, -1), (n, 1)):
            Q = np.r_[parity*q[1], parity*q[0], q, 2*q[-1] - q[-2], 3*q[-1] - 2*q[-2]]
            A, B = Q[1:-1] - Q[:-2], Q[2:] - Q[1:-1]
            slope = np.where(A*B > 0, np.sign(A)*np.minimum(2*np.minimum(abs(A), abs(B)), abs(A + B)/2), 0)
            left.append((Q[1:-1] + slope/2)[:-1])
            right.append((Q[1:-1] - slope/2)[1:])
        UL, FL, up1, dn1 = side(tau, *left)
        UR, FR, up2, dn2 = side(tau, *right)
        up, dn = np.maximum(np.maximum(up1, up2), 0), np.minimum(np.minimum(dn1, dn2), 0)
        F = (up*FL - dn*FR + up*dn*(UR - UL))/(up - dn)
        dU = -(face[1:]*F[:, 1:] - face[:-1]*F[:, :-1])/(r*dr)
        force = tau*n*field(tau, U)
        dU[0] += force*u - e/3
        dU[1] += force*np.sqrt(1 + u*u) + tau*e/3/r
        return dU

    s, tau, out = fields_solution(1., r, a), 1., {}
    U = conserved(tau, s['e'], s['ur'], s['n_Q'])
    for end in times:
        while tau < end - 1e-12:
            dt = min(0.4*dr, end - tau)
            U1 = U + dt*rate(tau, U)
            U = (U + U1 + dt*rate(tau + dt, U1))/2
            tau += dt
        e, u, n = primitive(tau, U)
        out[end] = dict(e=e, ur=u, n_Q=n, E=field(tau, U))
    return r, out


def fields(args):
    times = [1.2, 1.4, 1.6, 1.8, 2.0]
    cases = dict(exact=dict(a=0.25, b=0.25, n_B=0.5, n_5=1.5, eos=4, backreaction=0),
                 force=dict(a=0.25, eos=4, backreaction=1), article=dict(a=1.2, eos=0, backreaction=1))
    for name, c in cases.items():
        if args.case and name not in args.case:
            continue
        par = {k: c[k] for k in ('a', 'b', 'n_B', 'n_5') if k in c}
        if name != 'exact':
            r_ref, ref_all = radial_reference(c['a'], times)
        for dx in args.dx or [0.1, 0.05]:
            dt, every = 0.1*dx, round(0.2/(0.1*dx))
            axis = np.arange(-round(5/dx), round(5/dx) + 1)*dx
            x, y = (q.ravel() for q in np.meshgrid(axis, axis, indexing='ij'))
            r = np.hypot(x, y)
            cos, sin = np.where(r > 0, x/np.where(r > 0, r, 1), 1), y/np.where(r > 0, r, 1)
            f, ic = fields_solution(1., r, **par), np.zeros((len(x), 23))
            Er = f['E']*np.sqrt(1 + f['ur']**2)                 # E^r in the laboratory components of E^mu
            ic[:, 0], ic[:, 1], ic[:, 3], ic[:, 4], ic[:, 6] = x, y, f['ur']*cos, f['ur']*sin, f['e']
            ic[:, 14], ic[:, 15], ic[:, 16], ic[:, 20], ic[:, 21], ic[:, 22] = f['n_Q'], Er*cos, Er*sin, f['Bn'], f['n_B'], f['n_5']
            folder = os.path.abspath(os.path.join(args.folder, f'fields_{name}_dx{dx:g}_h{args.h:g}'))
            run(args.praia, folder, ic, dict(eos=c['eos'], electromagnetic_field_mode=1, backreaction=c['backreaction'], sigmat=0,
                                             electric_diffusion_mode=0, field_gradient_mode=args.gradient, baryon_density_mode=int(name == 'exact'),
                                             axial_density_mode=int(name == 'exact'), time_step=dt, save_evolution_step=every,
                                             initial_time=1, final_time=2 + dt/2, hx=args.h*dx, x_min=-12, x_max=12, y_min=-12, y_max=12))
            print(f'\n{name}: a = {c["a"]}, dx = {dx:g} fm, h = {args.h*dx:g} fm. Largest error for r < 2.5 fm, over the largest value')
            names = ['e', 'ur', 'n_Q', 'E'] + (['Bn', 'n_B', 'n_5', 'T', 'mu_B', 'mu_Q', 'mu_5'] if name == 'exact' else [])
            print('  tau    ' + ' '.join(f'{k:>8}' for k in names) + ('' if name == 'exact' else '    effect of the force in the reference: e, ur, n_Q, E'))
            for k, tau in enumerate(times, 1):
                out = np.loadtxt(os.path.join(folder, f'{k*every}.dat'))
                rp = np.hypot(out[:, 1], out[:, 2])
                out, rp = out[rp < 2.5], rp[rp < 2.5]
                q = np.where(rp > 1e-9, rp, 1)
                got = dict(e=out[:, 7]/HBARC, ur=(out[:, 4]*out[:, 1] + out[:, 5]*out[:, 2])/q, n_Q=out[:, 16], Bn=out[:, 38],
                           E=(out[:, 32]*out[:, 1] + out[:, 33]*out[:, 2])/q/np.sqrt(1 + out[:, 4]**2 + out[:, 5]**2), n_B=out[:, 12],
                           n_5=out[:, 65], T=out[:, 9]/HBARC, mu_B=out[:, 71]/HBARC, mu_Q=out[:, 69], mu_5=out[:, 70])
                if name == 'exact':
                    ref = fields_solution(tau, rp, **par)
                    grid = np.linspace(0, 2.6, 261)
                    g = fields_solution(tau, grid, **par)
                    x4 = invert_massless(g['e'], np.stack([g['n_B'], g['n_Q'], g['n_5']], axis=1))
                    for i, m in enumerate(('T', 'mu_B', 'mu_Q', 'mu_5')):
                        ref[m] = np.interp(rp, grid, x4[:, i])
                    tail = ''
                else:
                    ref = {m: np.interp(rp, r_ref, v) for m, v in ref_all[tau].items()}
                    free = fields_solution(tau, rp, c['a'])
                    tail = '    ' + ' '.join(f'{100*np.abs(ref[m] - free[m]).max()/np.abs(free[m]).max():6.2f}%' for m in names)
                print(f'  {out[0, 0]:.2f}   ' + ' '.join(f'{100*np.abs(got[m] - ref[m]).max()/np.abs(ref[m]).max():7.3f}%' for m in names) + tail, flush=True)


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
    ap.add_argument('test', choices=['gubser', 'fields', 'sound'])
    ap.add_argument('praia')
    ap.add_argument('folder')
    ap.add_argument('table', nargs='?')
    ap.add_argument('--dx', type=float, nargs='+', help='distance between particles (fm)')
    ap.add_argument('--case', nargs='+', choices=['exact', 'force', 'article'], help='cases of fields, default all')
    ap.add_argument('--h', type=float, default=3, help='h/dx in fields')
    ap.add_argument('--gradient', type=int, default=1, help='field_gradient_mode in fields')
    ap.add_argument('--ideal', action='store_true', help='gubser without viscosity')
    args = ap.parse_args()
    if args.test == 'sound' and not args.table:
        ap.error('sound needs the table of EoS_Q5')
    dict(gubser=gubser, fields=fields, sound=sound)[args.test](args)
