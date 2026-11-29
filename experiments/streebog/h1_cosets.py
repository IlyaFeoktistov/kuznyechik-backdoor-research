"""Stage H1a: how pi and pi^-1 act on the coset families that Streebog's linear
layer produces (Perrin 2019, Sec. 5.2-5.3, Open Problem 1).

Field T = GF(2^8) mod 0x11D (the TKlog field = the field of Streebog's L, per
Perrin).  G = GF(16) = {0} u <alpha^17>, alpha = 0x02.

Input set families (each set has 16 or 15 elements):
  ADD(lam, c)  = c + lam*G           17 distinct subspaces lam*G, 16 cosets each
  MUL(mu)      = mu * G*             17 multiplicative cosets (15 elements)
Why these: one active Streebog cell x in a coset maps under L to cells
m_ij * x, i.e. ADD(m_ij*lam, m_ij*c) and MUL(m_ij*mu); a known key XOR shifts
ADD sets inside their family and turns MUL sets into shifted sets.

Output metrics of an image set Y = F(X):
  adim(Y)  = dimension of the affine span of Y  (4 = Y is an affine 4-space)
  mconc(Y) = largest number of nonzero elements of Y in one multiplicative coset
             mu*G* (15 = Y \\ {0} is a whole multiplicative coset)
For every S-box F in {pi, pi^-1, controls} we report, per input family, the
number of input sets whose image has adim <= 5 and mconc >= 8, and the extremes.
Controls: random permutations (R) and affine copies A o pi o B (A); n each.

Usage (repo root): python3 experiments/streebog/h1_cosets.py --n 1000 --seed 13
"""
import argparse
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "verify"))
from gf import POLY_T, mul_table, log_tables
from control_large import rand_affine

PI = np.frombuffer(open("data/original/pi.bin", "rb").read(), dtype=np.uint8).astype(np.int64)
MT = np.array(mul_table(POLY_T), dtype=np.int64)
EXP, LOG = log_tables(POLY_T)
G = sorted({0} | {EXP[(17 * k) % 255] for k in range(15)})
assert len(G) == 16 and all(MT[a, b] in G for a in G for b in G) and all(a ^ b in G for a in G for b in G)
GSTAR = [g for g in G if g]

# coset id of a nonzero y: y = alpha^l, coset = l mod 17
CID = np.full(256, -1)
for y in range(1, 256):
    CID[y] = LOG[y] % 17


def families():
    subspaces = {}
    for lam in range(1, 256):
        key = frozenset(int(MT[lam, g]) for g in G)
        subspaces.setdefault(key, lam)
    assert len(subspaces) == 17
    add = []
    for key, lam in subspaces.items():
        seen = set()
        for c in range(256):
            s = frozenset(c ^ v for v in key)
            if s not in seen:
                seen.add(s)
                add.append(((lam, c), sorted(s)))
    mul = [((mu,), sorted(int(MT[EXP[mu], g]) for g in GSTAR)) for mu in range(17)]
    assert len(add) == 17 * 16 and len(mul) == 17
    return {"ADD": add, "MUL": mul}


FAM = families()


def adim(Y):
    y0 = Y[0]
    basis = []
    for y in Y[1:]:
        v = y ^ y0
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def mconc(Y):
    ids = [CID[y] for y in Y if y]
    return int(np.bincount(ids, minlength=17).max()) if ids else 0


def profile(F):
    out = {}
    for name, sets in FAM.items():
        ad = [adim([int(F[x]) for x in X]) for _, X in sets]
        mc = [mconc([int(F[x]) for x in X]) for _, X in sets]
        out[name] = {"min_adim": min(ad), "n_adim_le5": sum(a <= 5 for a in ad),
                     "max_mconc": max(mc), "n_mconc_ge8": sum(m >= 8 for m in mc)}
    return out


def flat(p):
    return {f"{fam}.{k}": v for fam, d in p.items() for k, v in d.items()}


def job(args):
    fam, seed = args
    rng = np.random.default_rng(seed)
    if fam == "R":
        S = rng.permutation(256).astype(np.int64)
    else:
        A, B = rand_affine(rng), rand_affine(rng)
        S = A[PI[B]]
    Sinv = np.argsort(S)
    return {"family": fam, "seed": seed, "S": flat(profile(S)), "Sinv": flat(profile(Sinv))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=13)
    ap.add_argument("--procs", type=int, default=16)
    a = ap.parse_args()
    t0 = time.time()
    PINV = np.argsort(PI)
    res_pi = {"S": flat(profile(PI)), "Sinv": flat(profile(PINV))}
    # detail for pi: which sets are structured
    detail = {}
    for which, F in (("pi", PI), ("pi_inv", PINV)):
        for name, sets in FAM.items():
            for key, X in sets:
                Y = [int(F[x]) for x in X]
                d, m = adim(Y), mconc(Y)
                if d <= 5 or m >= 8:
                    detail.setdefault(f"{which}.{name}", []).append({"key": list(key), "adim": d, "mconc": m})
    # structure not explained by the TKlog: shifted cosets c + lam*G with c not in
    # lam*G (for pi) and lam*G != G (for pi^-1)
    subs = {lam: frozenset(int(MT[lam, g]) for g in G) for lam in range(1, 256)}
    unexplained = {}
    for which in ("pi", "pi_inv"):
        u = []
        for e in detail.get(f"{which}.ADD", []):
            lam, c = e["key"]
            if c in subs[lam]:
                continue  # lam*G = multiplicative coset u {0}
            if which == "pi_inv" and subs[lam] == frozenset(G):
                continue  # inverse TKlog: cosets of G -> multiplicative cosets
            u.append(e)
        unexplained[which] = u
    print("structured images NOT explained by the TKlog:",
          {k: len(v) for k, v in unexplained.items()}, "(of", len(FAM["ADD"]), "ADD sets each)")
    print("pi    :", res_pi["S"])
    print("pi^-1 :", res_pi["Sinv"])
    for k, v in detail.items():
        print(f"  structured images {k}: {len(v)}; e.g. {v[:3]}")
    jobs = [(f, a.seed * 10 ** 6 + (0 if f == "R" else 5 * 10 ** 5) + i) for f in ("R", "A") for i in range(a.n)]
    with Pool(a.procs) as pool:
        rows = pool.map(job, jobs, chunksize=8)
    summ = {}
    for fam in ("R", "A"):
        for side in ("S", "Sinv"):
            fr = [r[side] for r in rows if r["family"] == fam]
            for k in res_pi[side]:
                v = np.array([r[k] for r in fr])
                piv = res_pi[side][k]
                lo = (1 + int(np.sum(v <= piv))) / (1 + len(v))
                hi = (1 + int(np.sum(v >= piv))) / (1 + len(v))
                summ[f"{fam}.{side}.{k}"] = {"pi": piv, "min": int(v.min()), "median": float(np.median(v)),
                                             "max": int(v.max()), "p_le": lo, "p_ge": hi}
                print(f"  {fam} {side:4s} {k:16s}: pi={piv:>3}  controls {v.min()}/{np.median(v)}/{v.max()}"
                      f"  p(<=)={lo:.4f} p(>=)={hi:.4f}")
    print(f"time {time.time() - t0:.0f}s")
    os.makedirs("results/streebog", exist_ok=True)
    json.dump({"params": vars(a), "G": G, "pi": res_pi, "detail": detail, "unexplained": unexplained, "summary": summ},
              open(f"results/streebog/h1_cosets_n{a.n}_seed{a.seed}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
