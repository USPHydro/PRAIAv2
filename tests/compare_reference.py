#!/usr/bin/env python3
"""Erro máximo de uma execução contra as soluções de referência de Gubser e Bjorken.

Uso: compare_reference.py gubser  <saida>/10.dat ico_gubser/1.csv
     compare_reference.py bjorken <saida>/90.dat ico_bjorken/9.dat

Os dois arquivos precisam estar no mesmo tau (coluna 0 da saída do PRAIA).
"""
import sys

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline

HBARC = 0.1973269804  # a saída tem e, bulk e shear multiplicados por hbarc


def gubser(out, ref):
    ax, ay = np.unique(ref[:, 0].round(6)), np.unique(ref[:, 1].round(6))
    ref = ref[np.lexsort((ref[:, 1], ref[:, 0]))]
    out = out[np.hypot(out[:, 1], out[:, 2]) < 3]

    def f(k):
        return RectBivariateSpline(ax, ay, ref[:, k].reshape(len(ax), len(ay))).ev(out[:, 1], out[:, 2])

    n = f(14)
    return {'e (rel)': np.abs(out[:, 7]/HBARC/f(6) - 1).max(),
            'u^x (abs)': np.abs(out[:, 4] - f(3)).max(),
            'n_Q (/pico)': np.abs(out[:, 16] - n).max()/np.abs(n).max()}


def bjorken(out, ref):
    ref = ref[np.argsort(ref[:, 2])]
    out = out[np.abs(out[:, 3]) < 4]
    cols = dict(e=(7, 6, HBARC), bulk=(11, 7, HBARC), pi11=(20, 8, HBARC), pi22=(22, 10, HBARC), pi33=(25, 13, HBARC),
                n_Q=(16, 14, 1), E1=(32, 15, 1), E2=(33, 16, 1), E3=(34, 17, 1), B1=(36, 18, 1), B2=(37, 19, 1), B3=(38, 20, 1))
    res = {}
    for name, (i, j, unit) in cols.items():
        g = CubicSpline(ref[:, 2], ref[:, j])(out[:, 3])
        peak = np.abs(g).max()
        res[name + ' (/pico)'] = np.abs(out[:, i]/unit - g).max()/(peak if peak > 1e-12 else 1)
    return res


if __name__ == '__main__':
    if len(sys.argv) != 4 or sys.argv[1] not in ('gubser', 'bjorken'):
        sys.exit(__doc__)
    out, ref = np.loadtxt(sys.argv[2]), np.loadtxt(sys.argv[3])
    print(f'tau = {out[0, 0]:g}  ' + '  '.join(f'{k} = {v:.3g}' for k, v in {'gubser': gubser, 'bjorken': bjorken}[sys.argv[1]](out, ref).items()))
