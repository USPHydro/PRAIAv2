#!/usr/bin/env python3
"""python3 tests/check_initial_em.py ./build/PRAIA <pasta> [modos]   (rodar na raiz do projeto)
Evento sintético: 60 prótons participantes, 200 GeV, tau0 = 0.4 fm, grade regular, u^i = a x^i.
Confere J^mu = n u^mu + V^mu, a lei de Gauss e a carga total, para cada participant_field_mode."""
import os, re, shutil, subprocess, sys
import numpy as np

PRAIA, WORK = map(os.path.abspath, sys.argv[1:3])
MODES = [int(m) for m in sys.argv[3].split(',')] if len(sys.argv) > 3 else [0, 1]
T, MU0, SP, H = 0.4, 4*np.pi*0.0072973525643, 0.485, 0.8
Y0 = np.arctanh(np.sqrt(100.**2 - 0.938**2)/100.)
rng = np.random.default_rng(1)
P = np.c_[rng.normal(0, .9, 60).clip(-2.2, 2.2), rng.normal(0, 1.3, 60).clip(-2.4, 2.4)]
S = np.where(np.arange(60) % 2, 1, -1)
os.makedirs(WORK, exist_ok=True)

def axes(dx):
    return [np.arange(-round(L/dx), round(L/dx) + 1)*dx for L in (4.4, 3.)]

def event(dx, a):
    x, eta = axes(dx)
    X = np.array([q.ravel() for q in np.meshgrid(x, x, eta, indexing='ij')]).T
    M = np.zeros((len(X), 33))
    M[:, :3], M[:, 3], M[:, 4:6] = X, 10., a*X[:, :2]
    np.savetxt(f'{WORK}/ic.dat', M, fmt='%.6g', header='\n'.join(['']*7))
    with open(f'{WORK}/nuc.dat', 'w') as f:
        f.write('# x y nn status z part1 part2\n')
        f.writelines(f'{x} {y} {s} 1 0 0 2212\n' for (x, y), s in zip(P, S))
        f.writelines(f'{(-1)**k*(6 + .1*k)} {.2*k - 2} {(-1)**k} 0 0 0 2212\n' for k in range(20))

def run(mode, diff, final):
    out = f'{WORK}/out'
    shutil.rmtree(out, ignore_errors=True); os.makedirs(out)
    opt = dict(K=1, eos=0, shear_viscosity_mode=0, bulk_viscosity_mode=0, electromagnetic_field_mode=1,
               nucleon_field_mode=1, electric_density_mode=1, electric_diffusion_mode=diff, baryon_density_mode=0,
               baryon_diffusion_mode=0, backreaction=0, time_step=.02, final_time=final, initial_time=T, energy=200,
               esw=1e-9, transport_diagnostics_mode=0, participant_field_mode=mode, proton_sigma=SP,
               field_smearing_t=H, field_smearing_eta=H, ic_path=f'{WORK}/ic.dat', spec_path=f'{WORK}/nuc.dat',
               data_path=out)
    s = open('configs/ampt_em.cfg').read()
    s = re.sub(rf"(?m)^({'|'.join(opt)})\s*=.*$", '', s) + ''.join(f'\n{k} = {v}' for k, v in opt.items()) + '\n'
    open(f'{WORK}/run.cfg', 'w').write(s)
    p = subprocess.run([PRAIA, f'{WORK}/run.cfg'], capture_output=True, text=True)
    if p.returncode or not os.path.exists(out + '/0.dat'):
        sys.exit(p.stdout[-1500:] + p.stderr[-500:])
    return out

def spline(x):
    q = np.abs(x)/H
    return (np.clip(2 - q, 0, None)**3 - 4*np.clip(1 - q, 0, None)**3)/6/H

def current(x, eta, mode):
    yb = np.linspace(-Y0, Y0, 4001)
    w = np.full(4001, yb[1] - yb[0]); w[[0, -1]] /= 2
    W = spline if mode == 0 else lambda u: np.exp(-u**2/(2*SP**2))/np.sqrt(2*np.pi)/SP
    d, J0, J3 = eta[:, None] - yb, 0., 0.
    for s in (1, -1):
        f = .5*np.exp(.5*s*yb)/(2*np.sinh(.5*Y0))*w
        A = np.einsum('ip,jp->ij', W(x[:, None] - P[S == s, 0]), W(x[:, None] - P[S == s, 1]))[:, :, None]
        L = f*(W(d) if mode == 0 else W(T*np.sinh(d)))
        J0 = J0 + A*((L/T).sum(1) if mode == 0 else (L*np.cosh(d)).sum(1))
        J3 = J3 - (0. if mode == 0 else A*(L*np.sinh(d)).sum(1)/T)
    return J0, J3

def d4(f, dx, ax):
    r = lambda k: np.roll(f, -k, ax)
    return (8*(r(1) - r(-1)) - (r(2) - r(-2)))/(12*dx)

for mode in MODES:
    for dx in (.4, .2):
        event(dx, .1)
        x, eta = axes(dx)
        D = np.loadtxt(run(mode, 1, T) + '/0.dat', usecols=[4, 5, 6, 16, 17, 18, 19, 47, 48, 49]).T
        D = D.reshape(10, len(x), len(x), len(eta))
        u, n, V, F = D[:3], D[3], D[4:7], D[7:]
        g = np.array([1, 1, T*T])[:, None, None, None]
        u0 = np.sqrt(1 + (g*u*u).sum(0))
        J0, J3 = current(x, eta, mode)
        c = (slice(round(1.8/dx), -round(1.8/dx)),)*3
        G = (sum(d4(F[k], dx, k) for k in range(3)) - MU0*J0)[c]
        print(f'modo {mode} dx {dx}: erro J0 {np.abs(n*u0 + (g*u*V).sum(0)/u0 - J0).max()/J0.max():.1e}  '
              f'erro Jeta {T*np.abs(n*u[2] + V[2] - J3).max()/J0.max():.1e}  '
              f'Gauss {np.sqrt((G**2).mean()/((MU0*J0[c])**2).mean()):.1e}', flush=True)
    for a in (.1, .3):
        event(.4, a)
        for diff in (1, 0):
            Q = np.loadtxt(run(mode, diff, .6) + '/evolution.dat')[:, 3]
            print(f'modo {mode} u = {a} r difusao {diff}: carga {Q[0]:.3f}  variacao {np.abs(Q/Q[0] - 1).max():.0e}', flush=True)
