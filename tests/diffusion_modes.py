#!/usr/bin/env python3
"""Testes A e B da difusão com kappa: relaxação de um modo cos(kx) da carga Q.

Uso: diffusion_modes.py A|B|eta|mixed|uniform <binario PRAIA> <pasta de trabalho> [--hx 0.2 0.1 0.05]
         [--ratio 4] [--dt 0.005] [--kappa 0.1] [--vd2-max 0]

Com --kappa ou --vd2-max diferentes do padrão (só no caso B), a referência é a solução exata de (9.2),
com tau_V já multiplicado pelo fator do piso causal.

A: fluido em repouso, x0 = 1 fm.   n = n0/x0 + a cos(kx),  V^x = b sin(kx)          (9.1)
B: v = 0.6 em x, x0 = 1000 fm.     n = n0 + 0.1 Re[nhat(t) exp(iqx)]                (9.2)
eta: como A, com o modo em eta: n = n0/x0 + a cos(k eta), x0 V^eta = b sin(k eta). Valem as equações
   (9.1) com k -> k/x0. Verifica g^{eta eta} = -1/x0^2, que A e B não usam.
mixed: como A, com B e Q acoplados por kappa_BQ e n_B = 0 no início: a corrente e a densidade de B
   nascem só do gradiente de mu_Q/T.
uniform: e e n uniformes, fluido em repouso. V tem de ficar em zero longe da borda.

As partículas formam uma linha em x (ou eta), com as outras coordenadas nulas (d e os gradientes SPH são normalizados na
própria linha). Não há contorno periódico: as amplitudes saem de um ajuste por mínimos quadrados
numa janela que a borda não alcança. O script só relata os erros; não escolhe o melhor.
"""
import argparse
import os
import subprocess

import numpy as np

T0, G1 = 1.5, 42.25
KHAT, C, CHI = 0.1, 0.5, 2/3
VD2 = KHAT/(C*CHI)
K = 2*np.pi/4
AMP, N0 = 0.1, 1.0
ENERGY = np.pi**2/30*G1*T0**4

TABLE_2 = {1.5: (0.0626474, 0.00833920), 2.0: (0.0413412, 0.00773775),
           2.5: (0.0281535, 0.00622713), 3.0: (0.0195046, 0.00484693)}
TABLE_3 = {0.5: (0.886175, -0.391800, 0.972406, 0.973247), 1.0: (0.583794, -0.703007, 0.922866, 0.921651),
           1.5: (0.184786, -0.836913, 0.871240, 0.865425), 2.0: (-0.208715, -0.775681, 0.821794, 0.810594)}


def exact_a(x0, steps=20000, along_eta=False):
    """Integra (9.1) por RK4 de 1 até x0. Com o modo em eta, o k físico é K/x0."""
    def rhs(t, y):
        T, k = T0*t**(-1/3), K/t if along_eta else K
        return np.array([-y[0]/t - k*y[1], -(T/C + 1/t)*y[1] + VD2*k*y[0]])
    y, t, h = np.array([AMP, 0.0]), 1.0, (x0 - 1)/steps
    for _ in range(steps):
        k1 = rhs(t, y); k2 = rhs(t + h/2, y + h/2*k1); k3 = rhs(t + h/2, y + h/2*k2); k4 = rhs(t + h, y + h*k3)
        y, t = y + h/6*(k1 + 2*k2 + 2*k3 + k4), t + h
    return y


# caso "mixed": kappa_XY/T^2, C_X e chi_X/T^2 na ordem (B, Q)
MIX_KAPPA, MIX_C, MIX_CHI = np.array([[0.08, 0.05], [0.05, 0.10]]), np.array([0.6, 0.5]), np.array([1/3, 2/3])


def exact_mixed(x0, steps=20000):
    """(9.1) para duas cargas. Devolve (a_B, a_Q, b_B, b_Q)."""
    W = MIX_KAPPA/MIX_C[:, None]/MIX_CHI[None, :]

    def rhs(t, y):
        a, b, T = y[:2], y[2:], T0*t**(-1/3)
        return np.concatenate([-a/t - K*b, -(T/MIX_C + 1/t)*b + K*W @ a])
    y, t, h = np.array([0, AMP, 0, 0]), 1.0, (x0 - 1)/steps
    for _ in range(steps):
        k1 = rhs(t, y); k2 = rhs(t + h/2, y + h/2*k1); k3 = rhs(t + h/2, y + h/2*k2); k4 = rhs(t + h, y + h*k3)
        y, t = y + h/6*(k1 + 2*k2 + 2*k3 + k4), t + h
    return y


def exact_b(t, kappa=KHAT, vd2_max=0.0):
    """Modos de (9.2), combinados para V^x(0) = 0 e nhat(0) = 1."""
    bare = kappa/(C*CHI)
    factor = max(1.0, bare/vd2_max) if vd2_max > 0 else 1.0
    tau, vd2, v, gam = C/T0*factor, bare/factor, 0.6, 1.25
    iq = 1j*K
    s = np.array([gam*iq*v, gam])       # s = s[0] + s[1] lambda
    p = np.array([gam*iq, gam*v])
    lam = np.roots([tau*s[1]**2 - tau*vd2*p[1]**2,
                    2*tau*s[0]*s[1] + s[1] - 2*tau*vd2*p[0]*p[1],
                    tau*s[0]**2 + s[0] - tau*vd2*p[0]**2])
    ratio = -gam*(s[0] + s[1]*lam)/(p[0] + p[1]*lam)   # V^x/n
    w = np.linalg.solve(np.array([[1, 1], ratio]), np.array([1, 0]))
    return (w*np.exp(lam*t)).sum()


def run(case, praia, work, hx, ratio, dt, kappa=KHAT, vd2_max=0.0):
    out = os.path.abspath(os.path.join(work, f'{case}_h{hx:g}_r{ratio:g}_dt{dt:g}_k{kappa:g}' + (f'_v{vd2_max:g}' if vd2_max else '')))
    os.makedirs(out, exist_ok=True)
    dx, half = hx/ratio, 13.0
    m = int(round(half/dx))
    x = dx*np.arange(-m, m + 1)
    n = N0 + (0 if case == 'uniform' else AMP*np.cos(K*x))
    ux = 0.75 if case == 'B' else 0.0
    ic = np.zeros((len(x), 21))
    ic[:, 2 if case == 'eta' else 0], ic[:, 3], ic[:, 6], ic[:, 14] = x, ux, ENERGY, n
    np.savetxt(os.path.join(out, 'ic.dat'), ic, fmt='%.15g')
    t0 = 1000.0 if case == 'B' else 1.0
    cfg = dict(hydrodynamic_mode=0, system_dynamics_mode=1, integrator=1, eos=0, backreaction=0,
               shear_viscosity_mode=0, bulk_viscosity_mode=0, electromagnetic_field_mode=0, nucleon_field_mode=0,
               electric_density_mode=1, electric_diffusion_mode=1, charge_eos_mode=1, kappa_qq=kappa, vd2_max=vd2_max, tauvt=C,
               chi_q=repr(CHI), sigmat=0, switching=0, save_evolution=1, save_evolution_step=int(round(0.5/dt)),
               initial_time=t0, final_time=t0 + 2 + dt/2, time_step=dt, hx=hx,
               y_min=-2, y_max=2, ic_path=os.path.join(out, 'ic.dat'), data_path=out, surface_path='surface.dat')
    line, other = ('eta', 'x') if case == 'eta' else ('x', 'eta')
    cfg.update({f'{line}_min': -20, f'{line}_max': 20, f'{other}_min': -2, f'{other}_max': 2})
    if case == 'mixed':
        cfg.update(baryon_density_mode=1, baryon_diffusion_mode=1, kappa_bb=MIX_KAPPA[0, 0], kappa_bq=MIX_KAPPA[0, 1],
                   kappa_qq=MIX_KAPPA[1, 1], tauvt_b=MIX_C[0], tauvt_q=MIX_C[1], chi_b=repr(float(MIX_CHI[0])))
    path = os.path.join(out, 'run.cfg')
    with open(path, 'w') as f:
        f.writelines(f'{k} = {v}\n' for k, v in cfg.items())
    with open(os.path.join(out, 'log'), 'w') as log:
        subprocess.run([praia, path], check=True, stdout=log, stderr=subprocess.STDOUT)
    data = {}
    for i in range(5):
        d = np.loadtxt(os.path.join(out, f'{i*int(round(0.5/dt))}.dat'))
        # 26 é o diagnóstico sqrt(sigma:sigma), que pode dar raiz de negativo na última partícula da
        # borda mesmo sem difusão, e 72 divide por n_B = 0. Nenhum dos dois entra na evolução.
        state = np.delete(d, [26, 72], axis=1)
        assert np.isfinite(state).all(), 'valor não finito na saída'
        if not np.isfinite(d[:, 26]).all():
            edge = np.abs(d[~np.isfinite(d[:, 26])][:, 3 if case == 'eta' else 1])
            print(f'  (coluna 26 não finita em {len(edge)} partículas, a |x| > {edge.min():.1f}, t = {0.5*i})')
        assert abs(d[0, 0] - t0 - 0.5*i) < 6e-3, 'tempo inesperado na saída'
        data[0.5*i] = d
    return data


def fit(d, column, centre, axis=1):
    """Coeficientes de 1, cos(Kx), sin(Kx) em dois comprimentos de onda centrados em `centre`."""
    d = d[np.abs(d[:, axis] - centre) <= 4]
    A = np.stack([np.ones(len(d)), np.cos(K*d[:, axis]), np.sin(K*d[:, axis])], axis=1)
    return np.linalg.lstsq(A, d[:, column], rcond=None)[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('case', choices=['A', 'B', 'eta', 'mixed', 'uniform'])
    ap.add_argument('praia')
    ap.add_argument('work')
    ap.add_argument('--hx', type=float, nargs='+', default=[0.2, 0.1, 0.05])
    ap.add_argument('--ratio', type=float, default=4, help='hx/dx')
    ap.add_argument('--dt', type=float, default=0.005)
    ap.add_argument('--kappa', type=float, default=KHAT, help='kappa_QQ/T^2')
    ap.add_argument('--vd2-max', type=float, default=0.0, help='piso causal de tau_V')
    args = ap.parse_args()
    default = args.kappa == KHAT and args.vd2_max == 0
    if args.case not in ('B',) and args.kappa != KHAT:
        ap.error('--kappa só está disponível no caso B')
    praia = os.path.abspath(args.praia)

    if args.case == 'A':
        print('tabela 2 menos solução de (9.1), máximo:',
              '%.1e' % max(np.abs(np.array(v) - exact_a(t)).max() for t, v in TABLE_2.items()))
    if args.case == 'B':
        print('tabela 3 menos solução de (9.2), máximo:',
              '%.1e' % max(abs(complex(*v[:2]) - exact_b(t)) for t, v in TABLE_3.items()))

    for hx in args.hx:
        data = run(args.case, praia, args.work, hx, args.ratio, args.dt, args.kappa, args.vd2_max)
        print(f'\nhx = {hx:g}, dx = {hx/args.ratio:g}, dt = {args.dt:g}')
        if args.case == 'uniform':
            for t, d in data.items():
                inner = d[np.abs(d[:, 1]) < 8]
                print(f'  x0 = {1+t:.1f}   max|V| = {np.abs(inner[:, 17:20]).max():.3e}   max|n - n0/x0| x0/n0 = '
                      f'{np.abs(inner[:, 16]*(1+t)/N0 - 1).max():.2e}')
            continue
        for t, d in data.items():
            if t == 0:
                continue
            if args.case == 'mixed':
                got = np.array([fit(d, 12, 0)[1], fit(d, 16, 0)[1], fit(d, 13, 0)[2], fit(d, 17, 0)[2]])
                print(f'  x0 = {1+t:.1f}   ' + '   '.join(f'{name} = {g:+.6f} (erro {100*(g/e-1):+.3f}%)' for name, g, e in
                                                         zip(('a_B', 'a_Q', 'b_B', 'b_Q'), got, exact_mixed(1 + t))))
            elif args.case in ('A', 'eta'):
                if args.case == 'A':
                    a, b = fit(d, 16, 0)[1], fit(d, 17, 0)[2]
                    ea, eb = TABLE_2[1 + t]
                else:
                    a, b = fit(d, 16, 0, axis=3)[1], (1 + t)*fit(d, 19, 0, axis=3)[2]
                    ea, eb = exact_a(1 + t, along_eta=True)
                print(f'  x0 = {1+t:.1f}   a = {a:.7f} (erro {100*(a/ea-1):+.3f}%)   b = {b:.8f} (erro {100*(b/eb-1):+.3f}%)')
            else:
                # n também cai como 1/x0 (0,2% em t = 2): corrigido por x0/1000
                _, c, s = fit(d, 16, 0.6*t)/AMP*(1000 + t)/1000
                z = complex(c, -s)
                if not default:
                    ref = exact_b(t, args.kappa, args.vd2_max)
                    print(f'  t = {t:.1f}   nhat = {z.real:+.6f} {z.imag:+.6f}i   exato = {ref.real:+.6f} {ref.imag:+.6f}i   '
                          f'erro de |nhat| = {100*(abs(z)/abs(ref)-1):+.3f}%   erro de fase = {np.angle(z/ref):+.2e} rad')
                    continue
                ref = complex(*TABLE_3[t][:2])
                r1, r2 = TABLE_3[t][2:]
                print(f'  t = {t:.1f}   nhat = {z.real:+.6f} {z.imag:+.6f}i   |nhat| = {abs(z):.6f} (erro {100*(abs(z)/abs(ref)-1):+.3f}%; '
                      f'R=1 daria {100*(r1/abs(ref)-1):+.2f}%, sem u^i Dalpha {100*(r2/abs(ref)-1):+.2f}%)   '
                      f'erro de fase = {np.angle(z/ref):+.2e} rad')


if __name__ == '__main__':
    main()
