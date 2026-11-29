"""Stage H1c: can two active cells keep the TKlog coset structure?

For a single-parameter set (t in Z_15) entering two S-boxes from multiplicative
cosets mu1*G*, mu2*G* with relative index shift e, the output combined by field
coefficients (1, m) (any linear layer over 0x11D does this per output cell) is
  Y(t) = pi(alpha^(mu1 + 17 t)) ^ m * pi(alpha^(mu2 + 17 (t + e))).
Scaling Y by a constant does not change its affine dimension, so (1, m) covers
all coefficient pairs. We compute adim(Y) for all mu1, mu2 in Z_17, e in Z_15,
m in GF(2^8)*: 17*17*15*255 combinations. adim <= 4 is necessary for the set to
be a coset of some lam*G (the only shape pi maps to structure, H1a).

Usage (repo root): python3 experiments/streebog/h1c_two_cells.py
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "verify"))
from gf import POLY_T, mul_table, log_tables

MT = np.array(mul_table(POLY_T), dtype=np.int64)
EXP, LOG = log_tables(POLY_T)
PI = np.frombuffer(open("data/original/pi.bin", "rb").read(), dtype=np.uint8).astype(np.int64)


def adim_rows(Y):
    """Affine dimension of each row of Y (k x 15), vectorised Gaussian elimination."""
    D = Y[:, 1:] ^ Y[:, :1]
    rank = np.zeros(len(D), dtype=np.int64)
    for bit in range(7, -1, -1):
        has = (D >> bit) & 1
        piv = np.argmax(has, axis=1)
        ok = has.max(axis=1) == 1
        prow = D[np.arange(len(D)), piv]
        mask = (has == 1) & ok[:, None]
        mask[np.arange(len(D)), piv] = False
        D = np.where(mask, D ^ prow[:, None], D)
        D[np.arange(len(D))[ok], piv[ok]] = 0
        rank += ok
    return rank


def main():
    t = np.arange(15)
    V = np.array([[PI[EXP[(mu + 17 * tt) % 255]] for tt in range(15)] for mu in range(17)])
    # sanity: single cell is an affine 4-space (TKlog), adim 4 for every mu
    single = adim_rows(V)
    hist = np.zeros(9, dtype=np.int64)
    low = []
    ms = np.arange(1, 256)
    for mu1 in range(17):
        for mu2 in range(17):
            for e in range(15):
                Y2 = MT[ms[:, None], V[mu2][(t + e) % 15][None, :]]
                Y = V[mu1][None, :] ^ Y2
                d = adim_rows(Y)
                hist += np.bincount(d, minlength=9)
                for m, dd in zip(ms[d <= 5], d[d <= 5]):
                    low.append((mu1, mu2, e, int(m), int(dd)))
    print("single cell adim per coset:", single.tolist())
    print("two cells, adim histogram (0..8):", hist.tolist(), " total", int(hist.sum()))
    print("combinations with adim <= 5:", len(low), low[:20])
    # a random-function control: replace the within-coset map by random 4-spaces
    rng = np.random.default_rng(3)
    ctrl = np.zeros(9, dtype=np.int64)
    for _ in range(2000):
        basis1 = rng.integers(1, 256, 4)
        basis2 = rng.integers(1, 256, 4)
        idx1 = rng.permutation(16)[:15]
        idx2 = rng.permutation(16)[:15]
        span = lambda b: np.array([np.bitwise_xor.reduce(b[[i for i in range(4) if (x >> i) & 1]]) if x else 0
                                   for x in range(16)])
        Y = (span(basis1)[idx1] ^ span(basis2)[idx2])[None, :]
        ctrl += np.bincount(adim_rows(Y), minlength=9)
    print("control (two independent random affine 4-spaces, random pairing):", ctrl.tolist())
    os.makedirs("results/streebog", exist_ok=True)
    json.dump({"single": single.tolist(), "hist": hist.tolist(), "low": low, "control_hist": ctrl.tolist()},
              open("results/streebog/h1c_two_cells.json", "w"), indent=1)


if __name__ == "__main__":
    main()
