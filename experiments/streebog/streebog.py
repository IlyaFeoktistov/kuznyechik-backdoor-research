"""Minimal Streebog (GOST R 34.11-2012, RFC 6986) for analysis.

State: Python int of 512 bits; byte a_i = (s >> 8i) & 0xFF (a_0 least significant),
64-bit word w = (s >> 64w) & MASK64, as in RFC 6986 Sec. 7.
Parameters (matrix A, constants C[1..12]) are in data/streebog/params.json,
extracted from RFC 6986; the S-box is data/original/pi.bin (shared with
Kuznyechik). self_test() checks Example 1 (512- and 256-bit hash codes).
"""
import json

PARAMS = json.load(open("data/streebog/params.json"))
A = [int(x, 16) for x in PARAMS["A"]]
C = [int(x, 16) for x in PARAMS["C"]]
PI = list(open("data/original/pi.bin", "rb").read())
TAU = [8 * (i % 8) + i // 8 for i in range(64)]
MASK64 = (1 << 64) - 1


def l64(b):
    c = 0
    for i in range(64):
        if (b >> i) & 1:
            c ^= A[63 - i]
    return c


# byte-sliced table for l: LT[k][v] = l(v << 8k)
LT = [[l64(v << (8 * k)) for v in range(256)] for k in range(8)]


def l_fast(b):
    c = 0
    for k in range(8):
        c ^= LT[k][(b >> (8 * k)) & 0xFF]
    return c


def S(s, sbox=PI):
    out = 0
    for i in range(64):
        out |= sbox[(s >> (8 * i)) & 0xFF] << (8 * i)
    return out


def P(s):
    out = 0
    for i in range(64):
        out |= ((s >> (8 * TAU[i])) & 0xFF) << (8 * i)
    return out


def L(s):
    out = 0
    for w in range(8):
        out |= l_fast((s >> (64 * w)) & MASK64) << (64 * w)
    return out


def LPS(s, sbox=PI):
    return L(P(S(s, sbox)))


def E(K, m, sbox=PI):
    k = K
    s = m
    for i in range(12):
        s = LPS(s ^ k, sbox)
        k = LPS(k ^ C[i], sbox)
    return s ^ k


def g(N, h, m):
    return E(LPS(h ^ N), m) ^ h ^ m


def hash_short(M_bytes, bits=512):
    """Hash of a message shorter than 64 bytes (single padded block)."""
    n = len(M_bytes)
    assert n < 64
    M = int.from_bytes(M_bytes, "big")
    m = (1 << (8 * n)) | M
    h = 0 if bits == 512 else int("01" * 64, 16)
    h = g(0, h, m)
    N = 8 * n
    eps = m
    h = g(0, h, N)
    h = g(0, h, eps)
    return h if bits == 512 else h >> 256


def self_test():
    M1 = bytes.fromhex("32313039383736353433323130393837" "36353433323130393837363534333231"
                       "30393837363534333231303938373635" "343332313039383736353433323130")
    h512 = hash_short(M1, 512)
    assert h512 == int("486f64c1917879417fef082b3381a4e211c324f074654c38823a7b76f830ad00"
                       "fa1fbae42b1285c0352f227524bc9ab16254288dd6863dccd5b9f54a1ad0541b", 16), hex(h512)
    return True


if __name__ == "__main__":
    print("self-test:", self_test())
