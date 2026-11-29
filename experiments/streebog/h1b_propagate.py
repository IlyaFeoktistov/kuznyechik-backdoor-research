"""Stage H1b: exact propagation of TKlog coset structure through Streebog rounds
with attacker-chosen (known) round keys -- Perrin's Open Problem 1, the case of
several active cells.

Facts used (checked here or earlier):
  * Streebog's l is an 8x8 matrix M over T = GF(2^8)/0x11D in the natural byte
    representation (checked exhaustively; equals Perrin's LF up to byte order).
  * pi maps each multiplicative coset mu*G* (G = GF(16)) into an additive coset
    of G (R2, H1a). No other coset family of the form c + lam*G is mapped to a
    structured set (H1a).

Experiment.  A set of 15 states: all bytes zero except byte q, which runs over
mu*G* (the S-box input of round 1; the attacker reaches it by choosing m ^ K1).
Each round applies S, P, L (fast byte implementation checked against the RFC
implementation), then the attacker picks the next key byte by byte:
  aligned byte   : its 15 values lie in a coset c + lam*G with 15 distinct
                   values; the key byte shifts the missing point to 0, so the
                   byte becomes exactly lam*G*, which pi maps into a coset of G.
  constant byte  : inactive.
  broken byte    : anything else.
We report per round the numbers of active / aligned / broken bytes and the
affine dimension of each active byte, maximised over the start (q, mu)
(64 x 17 starts). Comparison: the same with 200 random Cauchy 8x8 MDS matrices
over 0x11D in place of Streebog's l (is Streebog's l special?).

Usage (repo root): python3 experiments/streebog/h1b_propagate.py --n 200 --seed 17
"""
import argparse
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "verify"))
import streebog as SB
from gf import POLY_T, mul_table, log_tables

MT = np.array(mul_table(POLY_T), dtype=np.int64)
EXP, LOG = log_tables(POLY_T)
PI = np.array(SB.PI, dtype=np.int64)
TAU = np.array(SB.TAU)
G = sorted({0} | {EXP[(17 * k) % 255] for k in range(15)})
INV = np.zeros(256, dtype=np.int64)
for a_ in range(1, 256):
    INV[a_] = EXP[(255 - LOG[a_]) % 255]


def streebog_matrix():
    M = np.zeros((8, 8), dtype=np.int64)
    for k in range(8):
        for j in range(8):
            m = (SB.LT[k][1] >> (8 * j)) & 0xFF
            assert all(((SB.LT[k][v] >> (8 * j)) & 0xFF) == MT[m, v] for v in range(256))
            M[k, j] = m
    return M


def lps_bytes(X, M, sbox=PI):
    """X: (n, 64) byte states, byte i = a_i. Returns L(P(S(X)))."""
    Y = sbox[X]
    Y = Y[:, TAU]  # P(a)_i = a_Tau(i)
    out = np.zeros_like(Y)
    for w in range(8):
        for j in range(8):
            acc = np.zeros(len(Y), dtype=np.int64)
            for k in range(8):
                acc ^= MT[M[k, j], Y[:, 8 * w + k]]
            out[:, 8 * w + j] = acc
    return out


def check_against_reference(M):
    rng = np.random.default_rng(5)
    X = rng.integers(0, 256, (20, 64))
    got = lps_bytes(X, M)
    for r in range(20):
        s = int.from_bytes(bytes(X[r].tolist()), "little")
        ref = SB.LPS(s)
        assert ref == int.from_bytes(bytes(got[r].tolist()), "little")
    return True


SUBSPACES = {}
for lam in range(1, 256):
    SUBSPACES.setdefault(frozenset(int(MT[lam, g]) for g in G), lam)


def adim(vals):
    v0 = int(vals[0])
    basis = []
    for y in vals[1:]:
        v = int(y) ^ v0
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def classify_byte(vals):
    """Return ('const'|'aligned'|'broken', key_byte, adim)."""
    u = set(int(v) for v in vals)
    if len(u) == 1:
        return "const", 0, 0
    d = adim(vals)
    if len(u) == 15 and d == 4:
        # direction space must be lam*G for some lam
        v0 = int(vals[0])
        span = {0}
        for y in u:
            span.add(y ^ v0)
        # close the span (it is a 4-dim space)
        sp = {0}
        for y in span:
            sp |= {s ^ y for s in sp}
        if frozenset(sp) in SUBSPACES:
            coset = {v0 ^ s for s in sp}
            missing = (coset - u).pop()
            return "aligned", missing, d
    return "broken", 0, d


def propagate(M, q, mu, rounds=6, sbox=PI):
    X = np.zeros((15, 64), dtype=np.int64)
    X[:, q] = [MT[EXP[mu], g] for g in G if g]
    hist = []
    for r in range(rounds):
        Y = lps_bytes(X, M, sbox)
        key = np.zeros(64, dtype=np.int64)
        cnt = {"const": 0, "aligned": 0, "broken": 0}
        dims = []
        for b in range(64):
            kind, kb, d = classify_byte(Y[:, b])
            cnt[kind] += 1
            key[b] = kb
            if kind != "const":
                dims.append(d)
        hist.append({"round": r + 1, **cnt, "max_adim": max(dims) if dims else 0,
                     "min_adim": min(dims) if dims else 0})
        X = Y ^ key
        if cnt["aligned"] == 0:
            break
    return hist


def propagate_set(M, positions, mus, rounds=6, sbox=PI):
    """Start with several active bytes driven by the same parameter t:
    byte q = alpha^(mu_q + 17 t), t in Z_15."""
    X = np.zeros((15, 64), dtype=np.int64)
    for q, mu in zip(positions, mus):
        X[:, q] = [EXP[(mu + 17 * t) % 255] for t in range(15)]
    hist = []
    for r in range(rounds):
        Y = lps_bytes(X, M, sbox)
        key = np.zeros(64, dtype=np.int64)
        cnt = {"const": 0, "aligned": 0, "broken": 0}
        for b in range(64):
            kind, kb, d = classify_byte(Y[:, b])
            cnt[kind] += 1
            key[b] = kb
        hist.append({"round": r + 1, **cnt})
        X = Y ^ key
        if cnt["aligned"] == 0:
            break
    return hist


def clean_rounds(h):
    n = 0
    for x in h:
        if x["broken"] == 0 and x["aligned"] > 0:
            n += 1
        else:
            break
    return n


def best_over_starts(M, rounds=6):
    best = None
    for q in range(64):
        for mu in range(17):
            h = propagate(M, q, mu, rounds)
            score = (len([x for x in h if x["broken"] == 0]), sum(x["aligned"] for x in h))
            if best is None or score > best[0]:
                best = (score, q, mu, h)
    return best


def random_cauchy(rng):
    while True:
        pts = rng.choice(np.arange(256), 16, replace=False)
        x, y = pts[:8], pts[8:]
        M = np.array([[INV[x[i] ^ y[j]] for j in range(8)] for i in range(8)])
        return M


def job(seed):
    rng = np.random.default_rng(seed)
    M = random_cauchy(rng)
    (clean, aligned), q, mu, h = best_over_starts(M, rounds=4)
    return {"seed": seed, "clean_rounds": clean, "aligned_total": aligned,
            "round_hist": h}


def is_cauchy(M):
    """M is Cauchy iff N = 1/M has N[i][j]+N[k][j]+N[i][l]+N[k][l] = 0 for all i,k,j,l."""
    N = INV[M]
    return all((N[i, j] ^ N[k, j] ^ N[i, l] ^ N[k, l]) == 0
               for i in range(8) for k in range(8) for j in range(8) for l in range(8))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--seed", type=int, default=17)
    ap.add_argument("--procs", type=int, default=16)
    a = ap.parse_args()
    t0 = time.time()
    M = streebog_matrix()
    assert check_against_reference(M)
    print("Streebog l as 8x8 matrix over 0x11D (rows = input byte k, cols = output byte j):")
    for row in M:
        print("   " + " ".join(f"{v:02x}" for v in row))
    print("fast LPS agrees with the RFC implementation; M is Cauchy:", is_cauchy(M))
    # coset classes of the entries (log mod 17): same class <=> ratio in GF(16)*
    cls = np.array([[LOG[v] % 17 for v in row] for row in M])
    colmax = [int(np.bincount(cls[:, j], minlength=17).max()) for j in range(8)]
    print("   largest number of entries of one column in the same G*-coset:", colmax)
    (clean, aligned), q, mu, h = best_over_starts(M, rounds=6)
    print(f"best start q={q}, mu={mu}: rounds with no broken byte = {clean}")
    for x in h:
        print("   ", x)
    # richer starts: every nonempty subset of the bytes of word 0 (common t, mu = 1),
    # and random subsets of all 64 bytes with random cosets
    sub_best = 0
    sub_hist = {}
    for mask in range(1, 256):
        pos = [k for k in range(8) if (mask >> k) & 1]
        h = propagate_set(M, pos, [1] * len(pos), rounds=4)
        c = clean_rounds(h)
        sub_hist[c] = sub_hist.get(c, 0) + 1
        sub_best = max(sub_best, c)
    rng = np.random.default_rng(a.seed)
    rnd_hist = {}
    for _ in range(2000):
        k = int(rng.integers(1, 17))
        pos = sorted(rng.choice(64, k, replace=False).tolist())
        mus = rng.integers(1, 17, k).tolist()
        c = clean_rounds(propagate_set(M, pos, mus, rounds=4))
        rnd_hist[c] = rnd_hist.get(c, 0) + 1
    print(f"subset starts in one word (255): clean-round histogram {dict(sorted(sub_hist.items()))}")
    print(f"random multi-word starts (2000): clean-round histogram {dict(sorted(rnd_hist.items()))}")
    with Pool(a.procs) as pool:
        rows = pool.map(job, [a.seed * 10 ** 6 + i for i in range(a.n)], chunksize=2)
    cr = np.array([r["clean_rounds"] for r in rows])
    print(f"random Cauchy MDS over 0x11D (n={a.n}): clean rounds min/median/max = "
          f"{cr.min()}/{np.median(cr)}/{cr.max()}; share with >= {clean}: "
          f"{np.mean(cr >= clean):.3f}")
    r3 = [next((x for x in r["round_hist"] if x["round"] == 3), None) for r in rows]
    al3 = np.array([x["aligned"] if x else 0 for x in r3])
    print(f"   aligned bytes after round 3: Streebog "
          f"{next((x['aligned'] for x in h if x['round'] == 3), 0)}, controls max {al3.max()}")
    print(f"time {time.time() - t0:.0f}s")
    os.makedirs("results/streebog", exist_ok=True)
    json.dump({"params": vars(a), "M": M.tolist(), "column_class_max": colmax,
               "subset_starts_hist": sub_hist, "random_starts_hist": rnd_hist,
               "streebog": {"q": q, "mu": mu, "hist": h}, "controls": rows},
              open(f"results/streebog/h1b_n{a.n}_seed{a.seed}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
