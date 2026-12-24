#!/usr/bin/env python3
"""Compara duas execuções do PRAIA, passo a passo e coluna a coluna.

Uso: compare_runs.py <antes> <depois> [--columns 4-7,11]

Os arquivos têm 6 algarismos significativos. Aceita diferença de no máximo uma unidade no último
algarismo, ou abaixo de 1e-10 do máximo da coluna. A coluna 72 (s/n_B) é ignorada: divide por n_B = 0.
"""
import argparse
import os
import sys

import numpy as np

IGNORED = {72}


def parse_columns(text):
    out = set()
    for part in text.split(','):
        lo, _, hi = part.partition('-')
        out.update(range(int(lo), int(hi or lo) + 1))
    return out


def steps(path):
    return sorted((f for f in os.listdir(path) if f[:-4].isdigit() and f.endswith('.dat')), key=lambda f: int(f[:-4]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('before')
    ap.add_argument('after')
    ap.add_argument('--columns', type=parse_columns)
    args = ap.parse_args()

    files = steps(args.before)
    if not files or files != steps(args.after):
        sys.exit('FALHOU: as execuções não têm os mesmos passos gravados')

    identical, bad = 0, 0
    worst = {}
    for f in files:
        pa, pb = os.path.join(args.before, f), os.path.join(args.after, f)
        if open(pa, 'rb').read() == open(pb, 'rb').read():
            identical += 1
            continue
        a, b = np.loadtxt(pa, ndmin=2), np.loadtxt(pb, ndmin=2)
        if a.shape != b.shape:
            sys.exit(f'FALHOU: formatos diferentes em {f}')
        for c in range(a.shape[1]):
            if c in IGNORED or (args.columns and c not in args.columns):
                continue
            x, y = a[:, c], b[:, c]
            if not (np.isfinite(x).all() and np.isfinite(y).all()):
                bad += 1
                print(f'{f} coluna {c}: valor não finito')
                continue
            peak = np.abs(x).max()
            big = np.maximum(np.abs(x), np.abs(y))
            unit = np.where(big > 0, 10.0**(np.floor(np.log10(np.where(big > 0, big, 1))) - 5), 0)
            diff = np.abs(x - y)
            fail = (diff > 1.001*unit) & (diff > 1e-10*peak)
            if fail.any():
                bad += 1
                worst[c] = max(worst.get(c, 0), diff.max()/peak if peak else np.inf)
    for c, w in sorted(worst.items()):
        print(f'coluna {c}: diferença máxima / pico = {w:.3e}')
    print(f'{len(files)} passos, {identical} idênticos byte a byte')
    print('FALHOU' if bad else 'PASSOU')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
