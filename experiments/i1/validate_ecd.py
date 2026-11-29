"""Stage I1: predeclared validation of the long-round masked extended-differential
experiment (arXiv:2507.02181v4 Sec. 8 = ePrint 2025/1238, "9-round distinguisher,
no pre-whitening").

Their setup (Sec. 8): core E~_K without the initial whitening key; pair
x' = c*x ^ a (c multiplies every byte in field K = 0x1C3), a nonzero and confined
to one input byte j_in; record b = output XOR difference in byte j_out.
Cells (a, b): 255 * 256 = 65280; random-permutation reference p0 = 1/65280.
Their strongest observation: c = 04, byte 8 -> byte 8, cell (29, 8d), 130 hits in
5e6 trials (1.7x), after screening 36 configurations; fixed key from OS entropy.

PROTOCOL (fixed before any confirmatory run; do not change after seeing data)
---------------------------------------------------------------------------
Cipher variants (round keys from the RFC key schedule of a fresh random master
key, fixed within one pass):
  NW (no pre-whitening):  s = x; for i = 1..r: s = L(S(s)) ^ K_{i+1}
  STD (standard reduced): s = x ^ K_1; then the same r rounds.
Every pass records all rounds r = 1..9 on the same pairs.
Byte positions: j_in = j_out = j, j in {7, 8} (both readings of "byte 8";
state index in RFC byte order, state[0] = a_15).
Multipliers c in {01, 02, 03, 04, 91, be, e1}. a uniform in 1..255, x uniform.
Pairs per pass: N = 2^25 (expected 514 per cell).

S-box families: pi; R = random permutations (2 per config); A = affine copies of
pi (2 per config). The cipher uses the substituted S-box both in rounds and in
the key schedule.

Tests per (pass, r):
  T1 max-cell: binomial upper tail of the largest cell count, Bonferroni x65280.
  T2 chi-square uniformity of the 65280 table (Wilson-Hilferty normal approx.).
Confirmatory family H1: pi, NW, r in 5..9, all c, j in {7,8}: 70 (pass, r)
  units x 2 tests = 140 tests; Bonferroni at alpha = 0.01 (p < 7.1e-5).
Specific-cell test H2: pi, NW, r = 9, c = 04, j in {7, 8}, cell (0x29, 0x8d):
  one-sided binomial, Bonferroni x2 at alpha = 0.01.
Everything else (r = 1..4, STD, R, A) is secondary/descriptive. r = 1..3 serve as
positive controls of the pipeline (strong non-uniformity is expected).
Decision: a distinguisher is supported only if H1 or H2 rejects for pi AND the
same statistic for pi lies outside the R/A control range.
H0 calibration (no cipher): their reported scale, 36 configurations x 65280
cells x 5e6 trials, simulated 1000 times under exact uniformity; report the
distribution of the largest cell count and P[max >= 130].

Usage (repo root): python3 experiments/i1/validate_ecd.py --log2n 25 --seed 11
"""
import argparse
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "verify"))
sys.path.insert(0, "src/gost")
import kuznechik as KZ
from gf import POLY_K, mul_table
from control_large import rand_affine
from stage5_two_round import LM

PI = np.frombuffer(open("data/original/pi.bin", "rb").read(), dtype=np.uint8).astype(np.int64)
MK = np.array(mul_table(POLY_K), dtype=np.int64)
CS = [0x01, 0x02, 0x03, 0x04, 0x91, 0xBE, 0xE1]
JS = [7, 8]
RMAX = 9
NCELL = 255 * 256
CHUNK = 1 << 20


# ------------------------------------------------------------------ fast cipher
def ls_tables(S):
    """T[i, v] = L(S applied to v at byte i, zero elsewhere) as (lo, hi) uint64."""
    T = np.zeros((16, 256, 16), dtype=np.uint8)
    for i in range(16):
        col = LM[:, i]  # L e_i
        for v in range(256):
            T[i, v] = MK[col, S[v]]
    T64 = T.view("<u8").reshape(16, 256, 2)
    return np.ascontiguousarray(T64[..., 0]), np.ascontiguousarray(T64[..., 1])


def ls(lo, hi, Tlo, Thi):
    olo = np.zeros_like(lo)
    ohi = np.zeros_like(hi)
    for i in range(16):
        src = lo if i < 8 else hi
        b = ((src >> np.uint64(8 * (i % 8))) & np.uint64(0xFF)).astype(np.intp)
        olo ^= Tlo[i][b]
        ohi ^= Thi[i][b]
    return olo, ohi


def pack(x):
    v = np.ascontiguousarray(x.astype(np.uint8)).view("<u8")
    return v[:, 0].copy(), v[:, 1].copy()


def key_schedule(S, master, Tlo, Thi):
    """Round keys K_1..K_10 as (lo, hi) uint64 pairs (RFC 7801 with S-box S)."""
    C = [np.frombuffer(bytes.fromhex(KZ.c_i(i)), dtype=np.uint8) for i in range(1, 33)]
    k1, k2 = master[:16], master[16:]
    a1, a0 = pack(k1[None, :]), pack(k2[None, :])
    rk = [a1, a0]
    for i in range(4):
        for j in range(8):
            c = pack(C[8 * i + j][None, :])
            t = ls(a1[0] ^ c[0], a1[1] ^ c[1], Tlo, Thi)
            a1, a0 = (t[0] ^ a0[0], t[1] ^ a0[1]), a1
        rk += [a1, a0]
    return [(int(k[0][0]), int(k[1][0])) for k in rk]


def self_test():
    Tlo, Thi = ls_tables(PI)
    master = np.frombuffer(bytes.fromhex(
        "8899aabbccddeeff0011223344556677fedcba98765432100123456789abcdef"), dtype=np.uint8)
    rk = key_schedule(PI, master, Tlo, Thi)
    ref = KZ.key_schedule(master.tobytes().hex())
    for i in range(10):
        got = (rk[i][0].to_bytes(8, "little") + rk[i][1].to_bytes(8, "little")).hex()
        assert got == ref[i], (i, got, ref[i])
    p = np.frombuffer(bytes.fromhex("1122334455667700ffeeddccbbaa9988"), dtype=np.uint8)
    lo, hi = pack(p[None, :])
    lo ^= np.uint64(rk[0][0]); hi ^= np.uint64(rk[0][1])
    for i in range(1, 10):
        lo, hi = ls(lo, hi, Tlo, Thi)
        lo ^= np.uint64(rk[i][0]); hi ^= np.uint64(rk[i][1])
    ct = (int(lo[0]).to_bytes(8, "little") + int(hi[0]).to_bytes(8, "little")).hex()
    assert ct == "7f679d90bebc24305a468d42b9d4edcd", ct
    return True


# ------------------------------------------------------------------ one pass
def run_pass(args):
    fam, sidx, variant, c, j, log2n, seed = args
    rng = np.random.default_rng(seed)
    if fam == "pi":
        S = PI
    elif fam == "R":
        S = rng.permutation(256).astype(np.int64)
    else:
        A, B = rand_affine(rng), rand_affine(rng)
        S = A[PI[B]]
    Tlo, Thi = ls_tables(S)
    master = rng.integers(0, 256, 32).astype(np.uint8)
    rk = key_schedule(S, master, Tlo, Thi)
    counts = np.zeros((RMAX, NCELL), dtype=np.int64)
    sh = np.uint64(8 * (j % 8))
    N = 1 << log2n
    for _ in range(N // CHUNK):
        x = rng.integers(0, 256, (CHUNK, 16))
        a = rng.integers(1, 256, CHUNK)
        x2 = MK[c][x]
        x2[:, j] ^= a
        l1, h1 = pack(x)
        l2, h2 = pack(x2)
        if variant == "STD":
            for (l, h) in ((l1, h1), (l2, h2)):
                l ^= np.uint64(rk[0][0]); h ^= np.uint64(rk[0][1])
        for r in range(1, RMAX + 1):
            l1, h1 = ls(l1, h1, Thi=Thi, Tlo=Tlo)
            l2, h2 = ls(l2, h2, Thi=Thi, Tlo=Tlo)
            kl, kh = np.uint64(rk[r][0]), np.uint64(rk[r][1])  # K_{r+1}
            l1 ^= kl; h1 ^= kh; l2 ^= kl; h2 ^= kh
            d = (h1 ^ h2) if j >= 8 else (l1 ^ l2)
            b = ((d >> sh) & np.uint64(0xFF)).astype(np.int64)
            counts[r - 1] += np.bincount((a - 1) * 256 + b, minlength=NCELL)
    return {"fam": fam, "sidx": sidx, "variant": variant, "c": c, "j": j, "seed": seed,
            "master": master.tobytes().hex(), "counts": counts}


# ------------------------------------------------------------------ statistics
def log_binom_sf(k, n, p):
    """log P[X >= k], X ~ Bin(n, p), exact summation in log space (k well above mean)."""
    lp, lq = math.log(p), math.log1p(-p)
    def lpmf(i):
        return math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * lp + (n - i) * lq
    terms, i = [], k
    t0 = lpmf(k)
    while i <= n:
        t = lpmf(i)
        terms.append(t)
        if t < t0 - 50:
            break
        i += 1
    m = max(terms)
    return m + math.log(sum(math.exp(t - m) for t in terms))


def norm_sf(z):
    return 0.5 * math.erfc(z / math.sqrt(2))


def chi2_sf(x, df):
    """Wilson-Hilferty approximation (accurate for df ~ 65279)."""
    z = ((x / df) ** (1 / 3) - (1 - 2 / (9 * df))) / math.sqrt(2 / (9 * df))
    return norm_sf(z), z


def stats(cnt):
    n = int(cnt.sum())
    p0 = 1 / NCELL
    e = n * p0
    mx = int(cnt.max())
    lsf = log_binom_sf(mx, n, p0) if mx > e else 0.0
    p_max = min(1.0, math.exp(lsf) * NCELL)
    chi = float(((cnt - e) ** 2).sum() / e)
    p_chi, z = chi2_sf(chi, NCELL - 1)
    return {"n": n, "max": mx, "ratio": mx / e, "p_max_bonf": p_max, "chi2": chi, "z_chi2": z,
            "p_chi2": p_chi}


def null_calibration(seed, reps=1000, ntrial=5_000_000, nconf=36):
    rng = np.random.default_rng(seed)
    p = np.full(NCELL, 1 / NCELL)
    mx = np.array([max(int(rng.multinomial(ntrial, p).max()) for _ in range(nconf)) for _ in range(reps)])
    e = ntrial / NCELL
    out = {"reps": reps, "expected_per_cell": e, "median_max": float(np.median(mx)),
           "q05": float(np.quantile(mx, 0.05)), "q95": float(np.quantile(mx, 0.95)),
           "max": int(mx.max()), "p_ge_130": float(np.mean(mx >= 130)),
           "median_ratio": float(np.median(mx) / e)}
    print(f"H0 calibration ({nconf} configs x {NCELL} cells x {ntrial} trials, {reps} reps): "
          f"largest count median {out['median_max']:.0f} (ratio {out['median_ratio']:.2f}), "
          f"5-95% [{out['q05']:.0f}, {out['q95']:.0f}], P[max >= 130] = {out['p_ge_130']:.3f}")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--log2n", type=int, default=25)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--procs", type=int, default=16)
    a = ap.parse_args()
    t0 = time.time()
    assert self_test()
    print("self-test: key schedule and RFC test vector OK (fast implementation)")
    calib = null_calibration(a.seed)
    jobs = []
    k = 0
    for c in CS:
        for j in JS:
            specs = [("pi", 0, "NW"), ("pi", 0, "STD"), ("R", 0, "NW"), ("R", 1, "NW"),
                     ("A", 0, "NW"), ("A", 1, "NW")]
            for fam, sidx, var in specs:
                jobs.append((fam, sidx, var, c, j, a.log2n, a.seed * 10 ** 6 + k))
                k += 1
    with Pool(a.procs) as pool:
        res = pool.map(run_pass, jobs, chunksize=1)
    rows = []
    for r_ in res:
        for r in range(1, RMAX + 1):
            st = stats(r_["counts"][r - 1])
            st.update(fam=r_["fam"], sidx=r_["sidx"], variant=r_["variant"], c=r_["c"], j=r_["j"],
                      r=r, seed=r_["seed"], master=r_["master"])
            if r_["fam"] == "pi" and r_["variant"] == "NW" and r == 9 and r_["c"] == 0x04:
                cell = (0x29 - 1) * 256 + 0x8D
                h = int(r_["counts"][8][cell])
                st["H2_count"] = h
                st["H2_p_bonf2"] = min(1.0, 2 * math.exp(log_binom_sf(h, st["n"], 1 / NCELL))) \
                    if h > st["n"] / NCELL else 1.0
            rows.append(st)
    # confirmatory family H1
    h1 = [s for s in rows if s["fam"] == "pi" and s["variant"] == "NW" and 5 <= s["r"] <= 9]
    thr = 0.01 / (2 * len(h1))
    rej = [s for s in h1 if s["p_max_bonf"] < thr or s["p_chi2"] < thr]
    print(f"\nH1: {len(h1)} units x 2 tests, threshold p < {thr:.2e}; rejections: {len(rej)}")
    for s in rej:
        print("   REJECT", {k: s[k] for k in ("c", "j", "r", "max", "ratio", "p_max_bonf", "z_chi2", "p_chi2")})
    for s in rows:
        if "H2_count" in s:
            print(f"H2: c=04 j={s['j']} r=9 cell (29,8d): count {s['H2_count']} "
                  f"(expected {s['n'] / NCELL:.1f}), p (Bonferroni x2) = {s['H2_p_bonf2']:.3g}")
    # descriptive tables
    print("\nmax-cell ratio and chi-square z by round (median over c, j) per group:")
    groups = [("pi", "NW"), ("pi", "STD"), ("R", "NW"), ("A", "NW")]
    print("   r  " + "  ".join(f"{g[0]}/{g[1]:3s} ratio  zchi" for g in groups))
    for r in range(1, RMAX + 1):
        line = f"   {r}  "
        for fam, var in groups:
            sel = [s for s in rows if s["fam"] == fam and s["variant"] == var and s["r"] == r]
            line += f"{np.median([s['ratio'] for s in sel]):>12.2f} {np.median([s['z_chi2'] for s in sel]):>6.1f}  "
        print(line)
    print("\nper-round extremes over all configs (max ratio, max z_chi2, min p_max_bonf):")
    for r in range(4, RMAX + 1):
        for fam, var in groups:
            sel = [s for s in rows if s["fam"] == fam and s["variant"] == var and s["r"] == r]
            print(f"   r={r} {fam}/{var}: max ratio {max(s['ratio'] for s in sel):.3f}, "
                  f"max z {max(s['z_chi2'] for s in sel):.2f}, min p_max {min(s['p_max_bonf'] for s in sel):.3g}")
    print(f"time {time.time() - t0:.0f}s")
    os.makedirs("results/i1", exist_ok=True)
    json.dump({"params": vars(a), "h0_calibration": calib, "h1_threshold": thr, "h1_rejections": len(rej), "rows": rows},
              open(f"results/i1/validate_n{a.log2n}_seed{a.seed}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
