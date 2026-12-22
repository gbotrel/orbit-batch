#!/usr/bin/env python3
"""
Independent zero-dependency verification suite for:
  "A General Cube-Root Discrete Logarithm Attack on Pairing-Based Cryptography"

Uses ONLY the Python 3 standard library. Verifies six core claims:
  Check 1: Algorithm 1 end-to-end DLP recovery, Frobenius descent (Lemma 2.1),
           half-size cyclic remainder streaming (Eq. 2), and multiplicative
           Frobenius BSGS (Proposition 2.2).
  Check 2: Theorem 3.4 Teichmuller lifting over Z/p^k Z (p | d, division-free
           evaluation, H-invariance, k-fold norm bound, 0 false positives).
  Check 3: Theorem 5.1 & Table 2 algebraic factorizations (BLS12, BN, BLS24,
           BW13, BW14, BLS18, KSS18, SG18, and irreducibility of KSS16).
  Check 4: Table 3 concrete curve parameters & BW13-449 prime seed u0 = 33,191.
  Check 5: CP3-240 live challenge verification certificate (drand round 35002612,
           verifying [k]G == Q on E/F_p).
  Check 6: Appendix A (Theorem A.1) global prime-sum conservation law.

Run:
  python3 scripts/verify_paper.py
"""

from __future__ import annotations

from fractions import Fraction
import math
import random
import sys
import time


# =============================================================================
# Core Number-Theoretic and Polynomial Primitives (Pure Stdlib)
# =============================================================================

def is_prime(n: int) -> bool:
    """Miller-Rabin primality test (deterministic for n < 2^64, strong for all n)."""
    if n < 2:
        return False
    small_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small_primes:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in small_primes:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = pow(x, 2, n)
            if x == n - 1:
                break
        else:
            return False
    return True


def prime_factors_small(n: int) -> list[int]:
    """Return sorted distinct prime factors of a small/medium positive integer n."""
    facs = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            facs.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        facs.append(n)
    return facs


def multiplicative_order(a: int, r: int) -> int:
    """Compute exact ord_r(a) for prime r and a % r != 0."""
    a %= r
    assert a != 0
    order = r - 1
    for q in prime_factors_small(r - 1):
        while order % q == 0 and pow(a, order // q, r) == 1:
            order //= q
    return order


def primitive_root(r: int) -> int:
    """Find the smallest primitive root modulo prime r."""
    q_list = prime_factors_small(r - 1)
    for g in range(2, r):
        if all(pow(g, (r - 1) // q, r) != 1 for q in q_list):
            return g
    raise RuntimeError(f"No primitive root found mod {r}")


def poly_trim(a: list[int]) -> list[int]:
    """Strip trailing zero coefficients (little-endian: a[i] is coeff of X^i)."""
    res = list(a)
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_add_mod(a: list[int], b: list[int], mod: int) -> list[int]:
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(len(a)):
        res[i] = a[i] % mod
    for i in range(len(b)):
        res[i] = (res[i] + b[i]) % mod
    return poly_trim(res)


def poly_sub_mod(a: list[int], b: list[int], mod: int) -> list[int]:
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(len(a)):
        res[i] = a[i] % mod
    for i in range(len(b)):
        res[i] = (res[i] - b[i]) % mod
    return poly_trim(res)


def poly_mul_mod(a: list[int], b: list[int], mod: int) -> list[int]:
    if (len(a) == 1 and a[0] == 0) or (len(b) == 1 and b[0] == 0):
        return [0]
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] += ai * bj
    return poly_trim([c % mod for c in res])


def poly_mul_trunc(a: list[int], b: list[int], n: int, mod: int) -> list[int]:
    """Compute (a * b) mod X^n over Z/mod Z, returned as fixed-length list of size n."""
    res = [0] * n
    la = min(len(a), n)
    lb = min(len(b), n)
    for i in range(la):
        ai = a[i]
        if ai:
            lim = min(lb, n - i)
            for j in range(lim):
                res[i + j] += ai * b[j]
    return [c % mod for c in res]


def poly_reduce_cyclic(a: list[int], B: int, mod: int) -> list[int]:
    """Compute a(X) mod (X^B - 1) over Z/mod Z as a length-B list."""
    res = [0] * B
    for i, c in enumerate(a):
        res[i % B] = (res[i % B] + c) % mod
    return res


def poly_mul_cyclic(a: list[int], b: list[int], B: int, mod: int) -> list[int]:
    """Compute (a * b) mod (X^B - 1) over Z/mod Z for length-B lists."""
    res = [0] * B
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    idx = i + j
                    if idx >= B:
                        idx -= B
                    res[idx] += ai * bj
    return [c % mod for c in res]


def poly_inv_pow2(D: list[int], B: int, mod: int) -> list[int]:
    """Compute D(X)^(-1) mod X^B over Z/mod Z via Newton iteration (requires D(0) == 1)."""
    assert D[0] % mod == 1, "D(0) must be 1 for division-free Newton inversion"
    assert B > 0 and (B & (B - 1)) == 0, "B must be a power of 2"
    inv = [1]
    cur = 1
    while cur < B:
        nxt = cur * 2
        DI = poly_mul_trunc(D, inv, nxt, mod)
        two_minus_DI = [(-c) % mod for c in DI]
        two_minus_DI[0] = (two_minus_DI[0] + 2) % mod
        inv = poly_mul_trunc(inv, two_minus_DI, nxt, mod)
        cur = nxt
    return inv


def poly_mod_field(a: list[int], b: list[int], p: int) -> list[int]:
    """Euclidean remainder a(X) mod b(X) over F_p."""
    rem = poly_trim([c % p for c in a])
    b = poly_trim([c % p for c in b])
    db = len(b) - 1
    inv_lc = pow(b[-1], -1, p)
    while len(rem) - 1 >= db and not (len(rem) == 1 and rem[0] == 0):
        coeff = (rem[-1] * inv_lc) % p
        shift = len(rem) - 1 - db
        for i in range(db + 1):
            rem[shift + i] = (rem[shift + i] - coeff * b[i]) % p
        rem = poly_trim(rem)
    return rem


def poly_gcd_field(a: list[int], b: list[int], p: int) -> list[int]:
    a = poly_trim([c % p for c in a])
    b = poly_trim([c % p for c in b])
    while not (len(b) == 1 and b[0] == 0):
        a, b = b, poly_mod_field(a, b, p)
    if a[-1] != 0:
        inv = pow(a[-1], -1, p)
        a = [(c * inv) % p for c in a]
    return a


def poly_powmod_field(base: list[int], exp: int, mod_poly: list[int], p: int) -> list[int]:
    res = [1]
    b = poly_mod_field(base, mod_poly, p)
    while exp > 0:
        if exp & 1:
            res = poly_mod_field(poly_mul_mod(res, b, p), mod_poly, p)
        b = poly_mod_field(poly_mul_mod(b, b, p), mod_poly, p)
        exp >>= 1
    return res


def is_irred_mod_p(f: list[int], p: int) -> bool:
    """Rabin irreducibility test for monic f in F_p[X]."""
    n = len(f) - 1
    assert n >= 1 and f[-1] % p == 1
    x_poly = [0, 1]
    xp = x_poly
    for d in range(1, n // 2 + 1):
        xp = poly_powmod_field(xp, p, f, p)
        diff = poly_sub_mod(xp, x_poly, p)
        if len(poly_gcd_field(diff, f, p)) > 1:
            return False
    return True


def find_irreducible_poly(p: int, f: int) -> list[int]:
    """Deterministically find a sparse monic irreducible polynomial of degree f over F_p."""
    # Try trinomials / binomials first for speed and cleanliness
    for c0 in range(1, p):
        cand = [c0] + [0] * (f - 1) + [1]
        if is_irred_mod_p(cand, p):
            return cand
    for deg_mid in range(1, f):
        for c1 in range(1, p):
            for c0 in range(1, p):
                cand = [0] * (f + 1)
                cand[0] = c0
                cand[deg_mid] = c1
                cand[f] = 1
                if is_irred_mod_p(cand, p):
                    return cand
    rng = random.Random(12345 + p * 31 + f)
    while True:
        cand = [rng.randrange(1, p)] + [rng.randrange(0, p) for _ in range(f - 1)] + [1]
        if is_irred_mod_p(cand, p):
            return cand


# =============================================================================
# Unramified Extension Ring R_k = (Z/p^k Z)[t] / (F(t))  (k = 1 is F_{p^f})
# =============================================================================

class ExtRing:
    """Arithmetic in R_k = (Z/p^k Z)[t] / (F(t)) with monic F of degree f."""

    def __init__(self, p: int, k: int, mod_poly: list[int]):
        self.p = p
        self.k = k
        self.mod = p ** k
        self.f = len(mod_poly) - 1
        assert mod_poly[-1] % self.mod == 1
        self.mod_poly = [c % self.mod for c in mod_poly]
        self.zero = (0,) * self.f
        self.one = (1,) + (0,) * (self.f - 1)

    def from_scalar(self, c: int) -> tuple[int, ...]:
        return (c % self.mod,) + (0,) * (self.f - 1)

    def is_scalar(self, a: tuple[int, ...]) -> bool:
        return all(x == 0 for x in a[1:])

    def add(self, a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
        m = self.mod
        return tuple((x + y) % m for x, y in zip(a, b))

    def sub(self, a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
        m = self.mod
        return tuple((x - y) % m for x, y in zip(a, b))

    def neg(self, a: tuple[int, ...]) -> tuple[int, ...]:
        m = self.mod
        return tuple((-x) % m for x in a)

    def scalar_mul(self, s: int, a: tuple[int, ...]) -> tuple[int, ...]:
        m = self.mod
        s %= m
        return tuple((s * x) % m for x in a)

    def mul(self, a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
        f = self.f
        m = self.mod
        buf = [0] * (2 * f - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        buf[i + j] += ai * bj
        mp = self.mod_poly
        for deg in range(2 * f - 2, f - 1, -1):
            c = buf[deg] % m
            if c:
                shift = deg - f
                for j in range(f):
                    buf[shift + j] -= c * mp[j]
        return tuple(buf[i] % m for i in range(f))

    def pow(self, a: tuple[int, ...], e: int) -> tuple[int, ...]:
        assert e >= 0
        res = self.one
        base = a
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            e >>= 1
        return res


def find_subgroup_generator_fp(ring: ExtRing, r: int) -> tuple[int, ...]:
    """Find an element g in F_{p^f}^* of exact prime order r (requires ring.k == 1)."""
    assert ring.k == 1
    order_field = ring.p ** ring.f - 1
    assert order_field % r == 0
    cofactor = order_field // r
    rng = random.Random(2026 + ring.p * 17 + r)
    while True:
        cand = tuple(rng.randrange(ring.p) for _ in range(ring.f))
        if cand == ring.zero:
            continue
        g = ring.pow(cand, cofactor)
        if g != ring.one:
            assert ring.pow(g, r) == ring.one
            return g


# =============================================================================
# Algorithm 1 Engine: Frobenius Leaves, Subproduct Tree, Cyclic Streaming, BSGS
# =============================================================================

def build_frobenius_leaf(
    ring: ExtRing,
    w_ell: int,
    y0_pow: tuple[int, ...],
    ystep_pow: tuple[int, ...],
    f: int,
) -> tuple[list[int], list[int]]:
    """
    Build one Frobenius-descended leaf (N_{ell,O}, D_{ell,O}) in (Z/p^k Z)[X]^2:
      sum_{t=0}^{f-1} w_ell * y0^{p^t} / (1 - ystep^{p^t} X) = N(X) / D(X).
    Verifies every polynomial coefficient descends into Z/p^k Z (higher coords == 0).
    """
    p = ring.p
    nums = []
    dens = []
    cur_y0 = y0_pow
    cur_ys = ystep_pow
    for _ in range(f):
        nums.append(ring.scalar_mul(w_ell, cur_y0))
        dens.append((ring.one, ring.neg(cur_ys)))  # 1 - cur_ys * X
        cur_y0 = ring.pow(cur_y0, p)
        cur_ys = ring.pow(cur_ys, p)

    # Combine f linear partial fractions in R_k[X]
    def rpoly_mul(A, B):
        out = [ring.zero] * (len(A) + len(B) - 1)
        for i, ai in enumerate(A):
            for j, bj in enumerate(B):
                out[i + j] = ring.add(out[i + j], ring.mul(ai, bj))
        return out

    def rpoly_add(A, B):
        n = max(len(A), len(B))
        out = [ring.zero] * n
        for i in range(len(A)):
            out[i] = A[i]
        for i in range(len(B)):
            out[i] = ring.add(out[i], B[i])
        return out

    # Balanced merge of the f terms
    terms = [([nums[t]], list(dens[t])) for t in range(f)]
    while len(terms) > 1:
        nxt = []
        for i in range(0, len(terms), 2):
            if i + 1 < len(terms):
                n1, d1 = terms[i]
                n2, d2 = terms[i + 1]
                nxt.append((rpoly_add(rpoly_mul(n1, d2), rpoly_mul(n2, d1)), rpoly_mul(d1, d2)))
            else:
                nxt.append(terms[i])
        terms = nxt

    N_ext, D_ext = terms[0]
    for coeff in N_ext:
        assert ring.is_scalar(coeff), f"Leaf numerator failed Frobenius descent: {coeff}"
    for coeff in D_ext:
        assert ring.is_scalar(coeff), f"Leaf denominator failed Frobenius descent: {coeff}"

    N_scalar = poly_trim([c[0] for c in N_ext])
    D_scalar = poly_trim([c[0] for c in D_ext])
    assert len(D_scalar) - 1 == f and D_scalar[0] == 1
    assert len(N_scalar) - 1 < f
    return N_scalar, D_scalar


def subproduct_tree_merge(
    leaves: list[tuple[list[int], list[int]]],
    mod: int,
) -> tuple[list[int], list[int]]:
    """Binary subproduct tree merge of (N_i, D_i) in (Z/mod Z)[X]^2."""
    level = list(leaves)
    while len(level) > 1:
        nxt = []
        for i in range(0, len(level), 2):
            if i + 1 < len(level):
                n1, d1 = level[i]
                n2, d2 = level[i + 1]
                num = poly_add_mod(poly_mul_mod(n1, d2, mod), poly_mul_mod(n2, d1, mod), mod)
                den = poly_mul_mod(d1, d2, mod)
                nxt.append((num, den))
            else:
                nxt.append(level[i])
        level = nxt
    return level[0]


def cyclic_stream_eval(
    N: list[int],
    D: list[int],
    M: int,
    mod: int,
) -> list[int]:
    """
    Evaluate [X^0 .. X^{M-1}] N(X)/D(X) over Z/mod Z using Newton inversion
    and half-size cyclic remainder streaming (Eq. 2 of the paper).
    """
    deg_D = len(D) - 1
    assert D[0] % mod == 1
    B = 1 << math.ceil(math.log2(max(1, deg_D)))
    assert B >= deg_D
    I = poly_inv_pow2(D, B, mod)

    # Sanity-check Newton inverse: D(X) * I(X) == 1 mod X^B
    DI = poly_mul_trunc(D, I, B, mod)
    assert DI[0] == 1 and all(c == 0 for c in DI[1:]), "Newton inversion failed"

    D_cyc = poly_reduce_cyclic(D, B, mod)
    R = [N[j] % mod if j < len(N) else 0 for j in range(B)]

    out: list[int] = []
    num_blocks = (M + B - 1) // B
    for _ in range(num_blocks):
        F_t = poly_mul_trunc(R, I, B, mod)
        out.extend(F_t)
        prod_cyc = poly_mul_cyclic(F_t, D_cyc, B, mod)
        R = [(R[j] - prod_cyc[j]) % mod for j in range(B)]
    return out[:M]


def batch_eval_progression(
    ring: ExtRing,
    r: int,
    d: int,
    f: int,
    omega_H: int,
    u_vec: list[int],
    w_vec: list[int],
    Y0: tuple[int, ...],
    Ystep: tuple[int, ...],
    M: int,
) -> list[int]:
    """Algorithm 1 Steps 5-8 over F_p (k=1) or Z/p^k Z (k>=1)."""
    assert d % f == 0
    num_orbits = d // f
    leaves = []
    for u_ell, w_ell in zip(u_vec, w_vec):
        h0 = 1
        for _ in range(num_orbits):
            e = (u_ell * h0) % r
            leaves.append(build_frobenius_leaf(ring, w_ell, ring.pow(Y0, e), ring.pow(Ystep, e), f))
            h0 = (h0 * omega_H) % r
    N, D_den = subproduct_tree_merge(leaves, ring.mod)
    assert len(D_den) - 1 == len(u_vec) * d and D_den[0] == 1
    return cyclic_stream_eval(N, D_den, M, ring.mod)


def frobenius_canon(ring: ExtRing, U: tuple[int, ...], f: int) -> tuple[tuple[int, ...], int]:
    """Return (canon(U), s(U)) where canon(U) = min_{0 <= s < f} U^{p^s}."""
    best = U
    best_s = 0
    cur = U
    for s in range(1, f):
        cur = ring.pow(cur, ring.p)
        if cur < best:
            best = cur
            best_s = s
    return best, best_s


def frobenius_bsgs_h(
    ring: ExtRing,
    g: tuple[int, ...],
    Y: tuple[int, ...],
    r: int,
    d: int,
    f: int,
    omega_H: int,
) -> int | None:
    """
    Multiplicative Frobenius BSGS (Proposition 2.2 / Algorithm 1 Step 12):
    Find h in H = <omega_H> of order d such that Y == g^h, using
    canon(Y^{omega_H^{-a*m0}}) == canon(g^{omega_H^b}).
    """
    m0 = math.isqrt(d // f)
    if m0 * m0 < d // f:
        m0 += 1

    # Baby steps: canon(g^{omega_H^b}) for 0 <= b < m0
    baby: dict[tuple[int, ...], tuple[int, int]] = {}
    exp_b = 1
    for b in range(m0):
        B_b = ring.pow(g, exp_b)
        c_b, s_b = frobenius_canon(ring, B_b, f)
        baby[c_b] = (b, s_b)
        exp_b = (exp_b * omega_H) % r

    # Giant steps: Z_a = Y^{omega_H^{-a*m0}} for 0 <= a < m0
    inv_step = pow(omega_H, (-m0) % (r - 1), r)
    cur_Z = Y
    for a in range(m0):
        c_a, s_a = frobenius_canon(ring, cur_Z, f)
        if c_a in baby:
            b, s_b = baby[c_a]
            shift = (s_b - s_a) % f
            h = (pow(ring.p, shift, r) * pow(omega_H, a * m0 + b, r)) % r
            if ring.pow(g, h) == Y:
                return h
        cur_Z = ring.pow(cur_Z, inv_step)
    return None


def direct_period(ring: ExtRing, g: tuple[int, ...], r: int, H: list[int], a: int) -> int:
    """Direct sum T_H(a) = sum_{h in H} g^{a*h} in R_k, verifying descent to Z/p^k Z."""
    acc = ring.zero
    for h in H:
        acc = ring.add(acc, ring.pow(g, (a * h) % r))
    assert ring.is_scalar(acc), f"Period failed descent: {acc}"
    return acc[0]


# =============================================================================
# CHECK 1: Algorithm 1 End-to-End, Eq. (2) Cyclic Streaming & Frobenius BSGS
# =============================================================================

def check_1_algorithm_1() -> tuple[bool, str]:
    # p = 2099 > r^{2/3} (~632.7), f = ord_r(p) = 3, r = 15913, d = 24 ~ r^{1/3} (~25.2)
    p = 2099
    f = 3
    r = 15913
    d = 24  # f = 3 | 24 | 15912 = r - 1
    assert is_prime(p) and is_prime(r)
    assert multiplicative_order(p, r) == f
    assert (r - 1) % d == 0 and d % f == 0

    mod_poly = find_irreducible_poly(p, f)
    ring = ExtRing(p, 1, mod_poly)
    g = find_subgroup_generator_fp(ring, r)
    prim = primitive_root(r)
    omega_H = pow(prim, (r - 1) // d, r)
    H = [pow(omega_H, k, r) for k in range(d)]
    assert len(set(H)) == d

    # 1a. Verify Frobenius descent and H-invariance of T_H(a)
    t_base = direct_period(ring, g, r, H, 17)
    for h in H[:6]:
        assert direct_period(ring, g, r, H, (17 * h) % r) == t_base

    # 1b. Verify Eq. (2) cyclic remainder streaming across 3 full B-sized blocks
    # L = 2 => D = L * d = 48 => B = 64; M_stream = 160 (> 2 * B => 3 blocks)
    L = 2
    u_vec = [19, 103]
    w_vec = [7, 131]
    a0, beta = 42, 77
    M_stream = 160
    streamed = batch_eval_progression(
        ring, r, d, f, omega_H, u_vec, w_vec, ring.pow(g, a0), ring.pow(g, beta), M_stream
    )
    # Cross-check against direct evaluation across all 3 blocks (start, block boundaries, end)
    for idx in list(range(0, 10)) + [63, 64, 65, 127, 128, 129, 159]:
        a_i = (a0 + idx * beta) % r
        direct_val = sum(
            w_ell * direct_period(ring, g, r, H, (u_ell * a_i) % r)
            for u_ell, w_ell in zip(u_vec, w_vec)
        ) % p
        assert streamed[idx] == direct_val, f"Eq. (2) mismatch at i={idx}: {streamed[idx]} != {direct_val}"

    # 1c. Verify multiplicative Frobenius BSGS across all h in H
    for h in H:
        h_rec = frobenius_bsgs_h(ring, g, ring.pow(g, h), r, d, f, omega_H)
        assert h_rec == h, f"Frobenius BSGS failed for h={h}: got {h_rec}"

    # 1d. End-to-end Algorithm 1 planted-secret DLP recovery (5 secrets)
    rng = random.Random(20261221)
    M = 80  # d * M^2 / r = 24 * 6400 / 15913 ~ 9.65 expected witnesses (> 1 block of B=64)
    recovered = 0
    total_fp = 0
    secrets = [1, 1337, 7919, 12345, r - 1]
    for x_secret in secrets:
        z = ring.pow(g, x_secret)
        x_found = None
        for _attempt in range(10):
            u_try = [rng.randrange(1, r) for _ in range(L)]
            w_try = [rng.randrange(1, p) for _ in range(L)]
            alpha, beta_try = rng.randrange(r), rng.randrange(1, r)
            gamma, delta_try = rng.randrange(r), rng.randrange(1, r)

            A = batch_eval_progression(
                ring, r, d, f, omega_H, u_try, w_try,
                ring.mul(z, ring.pow(g, alpha)), ring.pow(g, beta_try), M,
            )
            B_list = batch_eval_progression(
                ring, r, d, f, omega_H, u_try, w_try,
                ring.pow(g, gamma), ring.pow(g, delta_try), M,
            )

            # Index B_list and locate colliding pairs (i, j)
            b_index: dict[int, list[int]] = {}
            for j, val in enumerate(B_list):
                b_index.setdefault(val, []).append(j)

            for i, val in enumerate(A):
                if val not in b_index:
                    continue
                for j in b_index[val]:
                    b_j = (gamma + j * delta_try) % r
                    if b_j == 0:
                        continue
                    z_shift = ring.mul(z, ring.pow(g, (alpha + i * beta_try) % r))
                    if z_shift == ring.one:
                        x_cand = (-alpha - i * beta_try) % r
                        if ring.pow(g, x_cand) == z:
                            x_found = x_cand
                            break
                    Y = ring.pow(z_shift, pow(b_j, -1, r))
                    h = frobenius_bsgs_h(ring, g, Y, r, d, f, omega_H)
                    if h is not None:
                        x_cand = (h * b_j - alpha - i * beta_try) % r
                        assert ring.pow(g, x_cand) == z
                        x_found = x_cand
                        break
                    else:
                        total_fp += 1
                if x_found is not None:
                    break
            if x_found is not None:
                break
        assert x_found == x_secret, f"Failed to recover planted secret {x_secret}"
        recovered += 1

    detail = (
        f"p={p}, f={f}, r={r}, d={d}, L={L}, B=64, M={M}; "
        f"Eq.(2) 3-block stream exact; BSGS exact on all {d} H-elts; "
        f"{recovered}/{len(secrets)} planted secrets recovered (FP={total_fp})"
    )
    return True, detail


# =============================================================================
# CHECK 2: Theorem 3.4 Teichmuller Lifting over Z/p^k Z (p | d)
# =============================================================================

def teichmuller_lift(ring_fp: ExtRing, ring_pk: ExtRing, y: tuple[int, ...], r: int) -> tuple[int, ...]:
    """
    Blind Hensel-Newton lifting (Theorem 3.4(i)):
      Y_{j+1} = Y_j - r^{-1} * Y_j * (Y_j^r - 1) mod p^{2^{j+1}}
    Doubles p-adic precision at each step from p^1 to p^k.
    """
    p = ring_pk.p
    k = ring_pk.k
    assert ring_fp.p == p and ring_fp.k == 1
    assert ring_fp.pow(y, r) == ring_fp.one

    Y = y
    cur_k = 1
    while cur_k < k:
        nxt_k = min(2 * cur_k, k)
        sub_ring = ExtRing(p, nxt_k, ring_pk.mod_poly)
        r_inv = pow(r, -1, sub_ring.mod)
        Yr = sub_ring.pow(Y, r)
        diff = sub_ring.sub(Yr, sub_ring.one)
        corr = sub_ring.scalar_mul(r_inv, sub_ring.mul(Y, diff))
        Y = sub_ring.sub(Y, corr)
        cur_k = nxt_k

    # Verify exact r-th root of unity and projection mod p
    assert ring_pk.pow(Y, r) == ring_pk.one
    assert tuple(c % p for c in Y) == y
    return Y


def run_teichmuller_case(p: int, r: int, d: int, k: int, x_secret: int) -> tuple[int, float, float]:
    """Run full Theorem 3.4 verification on (p, r, d, k) with p | d."""
    f = multiplicative_order(p, r)
    assert is_prime(p) and is_prime(r)
    assert d % p == 0 and d % f == 0 and (r - 1) % d == 0

    mod_poly = find_irreducible_poly(p, f)
    ring_fp = ExtRing(p, 1, mod_poly)
    ring_pk = ExtRing(p, k, mod_poly)

    g = find_subgroup_generator_fp(ring_fp, r)
    z = ring_fp.pow(g, x_secret)

    # Blind Hensel-Newton lift of (g, z) without knowing x
    g_hat = teichmuller_lift(ring_fp, ring_pk, g, r)
    z_hat = teichmuller_lift(ring_fp, ring_pk, z, r)
    # Homomorphism property: tau(g^x) == tau(g)^x in R_k
    assert z_hat == ring_pk.pow(g_hat, x_secret)

    prim = primitive_root(r)
    omega_H = pow(prim, (r - 1) // d, r)
    H = [pow(omega_H, j, r) for j in range(d)]

    # Verify H-invariance and descent of T_hat_k(a) to Z/p^k Z across all cosets
    m = (r - 1) // d
    coset_reps = [pow(prim, i, r) for i in range(m)]
    coset_periods = [direct_period(ring_pk, g_hat, r, H, c) for c in coset_reps]
    # H-invariance spot checks
    for c in coset_reps[:3]:
        t0 = direct_period(ring_pk, g_hat, r, H, c)
        for h in H[:4]:
            assert direct_period(ring_pk, g_hat, r, H, (c * h) % r) == t0

    # Verify Theorem 3.4(ii) k-fold norm bound q^{(k)}_{a,b} <= eps_k(d)
    eps_k = min(1.0, math.log2(2.0 * d * r / (r - 1)) / (2.0 * k * math.log2(p)))
    # Count colliding distinct coset pairs (since u permutes cosets transitively,
    # q_{c_0, c_j}^{(k)} = #{i : T_hat(c_i) == T_hat(c_{i+j})} / m)
    max_q = 0.0
    for shift in range(1, m):
        hits = sum(1 for i in range(m) if coset_periods[i] == coset_periods[(i + shift) % m])
        max_q = max(max_q, hits / m)
    assert max_q <= eps_k + 1e-12

    # Run division-free Algorithm 1 over Z/p^k Z (p | d!) and recover x_secret with 0 FPs
    rng = random.Random(31415 + p * 100 + r)
    M = max(4, math.ceil(math.sqrt(2.5 * r / d)))
    u_vec = [rng.randrange(1, r)]
    w_vec = [1]  # L = 1 suffices since cosets are separated mod p^k

    found = None
    fp_count = 0
    for _ in range(15):
        alpha, beta = rng.randrange(r), rng.randrange(1, r)
        gamma, delta = rng.randrange(r), rng.randrange(1, r)
        A = batch_eval_progression(
            ring_pk, r, d, f, omega_H, u_vec, w_vec,
            ring_pk.mul(z_hat, ring_pk.pow(g_hat, alpha)), ring_pk.pow(g_hat, beta), M,
        )
        B_list = batch_eval_progression(
            ring_pk, r, d, f, omega_H, u_vec, w_vec,
            ring_pk.pow(g_hat, gamma), ring_pk.pow(g_hat, delta), M,
        )
        # Verify streamed Z/p^k Z values match direct lifted periods
        for check_i in (0, M - 1):
            a_i = (x_secret + alpha + check_i * beta) % r
            assert A[check_i] == direct_period(ring_pk, g_hat, r, H, (u_vec[0] * a_i) % r)

        b_idx: dict[int, list[int]] = {}
        for j, val in enumerate(B_list):
            b_idx.setdefault(val, []).append(j)

        for i, val in enumerate(A):
            for j in b_idx.get(val, ()):
                b_j = (gamma + j * delta) % r
                if b_j == 0:
                    continue
                z_shift = ring_fp.mul(z, ring_fp.pow(g, (alpha + i * beta) % r))
                if z_shift == ring_fp.one:
                    x_cand = (-alpha - i * beta) % r
                    if ring_fp.pow(g, x_cand) == z:
                        found = x_cand
                        break
                Y = ring_fp.pow(z_shift, pow(b_j, -1, r))
                h = frobenius_bsgs_h(ring_fp, g, Y, r, d, f, omega_H)
                if h is not None:
                    x_cand = (h * b_j - alpha - i * beta) % r
                    assert ring_fp.pow(g, x_cand) == z
                    found = x_cand
                    break
                else:
                    fp_count += 1
            if found is not None:
                break
        if found is not None:
            break

    assert found == x_secret, f"Teichmuller recovery failed for p={p}, r={r}"
    assert fp_count == 0, f"Expected 0 false positives, got {fp_count}"
    return f, max_q, eps_k


def check_2_teichmuller() -> tuple[bool, str]:
    # Case A: p = 5, r = 181, d = 30 (p | d, f = ord_181(5) = 15 | d), k = 4
    f_a, q_a, eps_a = run_teichmuller_case(p=5, r=181, d=30, k=4, x_secret=119)
    # Case B: p = 3, r = 1093, d = 21 (p | d, f = ord_1093(3) = 7 | d, m = 52 cosets), k = 8
    f_b, q_b, eps_b = run_teichmuller_case(p=3, r=1093, d=21, k=8, x_secret=777)

    detail = (
        f"(p=5,r=181,f={f_a},d=30,k=4: max_q={q_a:.3f}<=eps_k={eps_a:.3f}, 0 FP) & "
        f"(p=3,r=1093,f={f_b},d=21,k=8: max_q={q_b:.3f}<=eps_k={eps_b:.3f}, 0 FP); "
        f"division-free with p|d"
    )
    return True, detail


# =============================================================================
# CHECK 3: Theorem 5.1 & Table 2 Algebraic Factorizations
# =============================================================================

def zpoly_mul(a: list[int], b: list[int]) -> list[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] += ai * bj
    return poly_trim(res)


def zpoly_exact_div(a: list[int], b: list[int]) -> list[int]:
    """Exact polynomial division in Z[X] (asserts zero remainder)."""
    rem = list(poly_trim(a))
    b = poly_trim(b)
    db = len(b) - 1
    lc = b[-1]
    assert lc in (1, -1)
    q = [0] * max(1, len(rem) - db)
    while len(rem) - 1 >= db and not (len(rem) == 1 and rem[0] == 0):
        coeff = rem[-1] // lc
        assert coeff * lc == rem[-1]
        shift = len(rem) - 1 - db
        q[shift] = coeff
        for i in range(db + 1):
            rem[shift + i] -= coeff * b[i]
        rem = poly_trim(rem)
    assert rem == [0], f"Non-zero remainder in Z[X] division: {rem}"
    return poly_trim(q)


def zpoly_eval(p: list[int], x: int) -> int:
    acc = 0
    for c in reversed(p):
        acc = acc * x + c
    return acc


def cyclotomic_poly(m: int) -> list[int]:
    """Compute Phi_m(X) in Z[X] (little-endian) via exact division of X^m - 1."""
    # X^m - 1 = prod_{d | m} Phi_d(X)
    memo: dict[int, list[int]] = {}
    divs = [d for d in range(1, m + 1) if m % d == 0]
    for d in divs:
        poly = [-1] + [0] * (d - 1) + [1]
        for k in divs:
            if k < d and d % k == 0:
                poly = zpoly_exact_div(poly, memo[k])
        memo[d] = poly
    return memo[m]


def check_3_algebraic_factorizations() -> tuple[bool, str]:
    rng = random.Random(20260501)
    seeds = [rng.randint(-10**7, 10**7) for _ in range(50)]
    seeds = [s if s != 0 else 17 for s in seeds]

    # 3a. Degree-1/4 SNARK families: BLS12, BN, BLS24
    for u in seeds:
        # BLS12: r = u^4 - u^2 + 1 => r - 1 = u^2*(u^2 - 1), u | (r - 1)
        r_bls12 = u**4 - u**2 + 1
        assert r_bls12 - 1 == u**2 * (u**2 - 1)
        assert (r_bls12 - 1) % abs(u) == 0
        if (r_bls12 - 1) % 12 == 0:
            assert (r_bls12 - 1) % math.lcm(12, abs(u)) == 0

        # BN: r = 36u^4 + 36u^3 + 18u^2 + 6u + 1 => r - 1 = 6u(6u^3+6u^2+3u+1)
        r_bn = 36 * u**4 + 36 * u**3 + 18 * u**2 + 6 * u + 1
        assert r_bn - 1 == 6 * u * (6 * u**3 + 6 * u**2 + 3 * u + 1)
        assert (r_bn - 1) % math.lcm(12, 6 * abs(u)) == 0

        # BLS24: r = u^8 - u^4 + 1 => r - 1 = u^4*(u^4 - 1), lcm(24, u^2) | (r - 1)
        r_bls24 = u**8 - u**4 + 1
        assert r_bls24 - 1 == u**4 * (u**4 - 1)
        assert (r_bls24 - 1) % math.lcm(24, u**2) == 0

    # 3b. Symbolic verification of Theorem 5.1(ii) cyclotomic identities
    # Identity 1: Phi_q(w) - 1 = (w*(w^M - 1)/(w - 1)) * (w^M - w^{M/2} + 1) * (w^M + w^{M/2} + 1)
    # for q = 3M + 1 (2 | M): covers BW14 (q=7, M=2) and BW13 (q=13, M=4)
    for q in (7, 13, 19):
        M = (q - 1) // 3
        assert q == 3 * M + 1 and M % 2 == 0
        phi_q = cyclotomic_poly(q)
        lhs = list(phi_q)
        lhs[0] -= 1
        f1 = [0] + [1] * M  # w * (w^M - 1) / (w - 1)
        f2 = [1] + [0] * (M // 2 - 1) + [-1] + [0] * (M // 2 - 1) + [1]
        f3 = [1] + [0] * (M // 2 - 1) + [1] + [0] * (M // 2 - 1) + [1]
        rhs = zpoly_mul(zpoly_mul(f1, f2), f3)
        assert lhs == rhs, f"Phi_{q}(w) - 1 factorization mismatch"

    # Explicit BW13 (Phi_52) and BW14 (Phi_28): Phi_24 | (Phi_52 - 1), Phi_12 | (Phi_28 - 1)
    phi52_m1 = cyclotomic_poly(52)
    phi52_m1[0] -= 1
    zpoly_exact_div(phi52_m1, cyclotomic_poly(24))  # degree 8 / 24 = 1/3

    phi28_m1 = cyclotomic_poly(28)
    phi28_m1[0] -= 1
    zpoly_exact_div(phi28_m1, cyclotomic_poly(12))  # degree 4 / 12 = 1/3

    # Identity 2: Phi_{3q}(v) - 1 = v * ((v^{3M} - 1)/(v^2 + v + 1)) * (v^q + v + 1)
    # Covers BW14 D=3 (Phi_42, q=7, M=2), BW13 D=3 (Phi_78, q=13, M=4), and 3|M (Phi_57, q=19, M=6)
    phi3 = [1, 1, 1]
    for q in (7, 13, 19):
        M = (q - 1) // 3
        phi_3q = cyclotomic_poly(3 * q)
        lhs = list(phi_3q)
        lhs[0] -= 1
        v_3M_m1 = [-1] + [0] * (3 * M - 1) + [1]
        quot = zpoly_exact_div(v_3M_m1, phi3)
        v_q_p_v_p_1 = [1, 1] + [0] * (q - 2) + [1]
        rhs = zpoly_mul([0, 1], zpoly_mul(quot, v_q_p_v_p_1))
        assert lhs == rhs, f"Phi_{3 * q}(v) - 1 factorization mismatch"

        # Verify exact degree-1/3 divisor d(v) of Phi_{3q}(v) - 1
        v_2M_p_vM_p_1 = [1] + [0] * (M - 1) + [1] + [0] * (M - 1) + [1]
        if M % 3 != 0:
            d_v = zpoly_mul([0, -1, 1], zpoly_exact_div(v_2M_p_vM_p_1, phi3))
        else:
            d_v = v_2M_p_vM_p_1
        assert len(d_v) - 1 == 2 * M  # 2M / (6M) = 1/3
        zpoly_exact_div(lhs, d_v)

    # Confirm BW13 (Phi_78(u) = Phi_39(-u)) and BW14 (Phi_42(u) = Phi_21(-u)) numerically
    phi78 = cyclotomic_poly(78)
    phi39 = cyclotomic_poly(39)
    phi42 = cyclotomic_poly(42)
    phi21 = cyclotomic_poly(21)
    for u in seeds[:15]:
        assert zpoly_eval(phi78, u) == zpoly_eval(phi39, -u)
        assert zpoly_eval(phi42, u) == zpoly_eval(phi21, -u)

    # BLS18: Phi_18(u) = u^6 - u^3 + 1, u^2 | (Phi_18(u) - 1)
    phi18 = cyclotomic_poly(18)
    assert phi18 == [1, 0, 0, -1, 0, 0, 1]
    phi18_m1 = list(phi18)
    phi18_m1[0] -= 1
    zpoly_exact_div(phi18_m1, [0, 0, 1])  # u^2, deg 2/6 = 1/3

    # 3c. KSS18: r(u) = (u^6 + 37u^3 + 343) / 343 for u === 14 (mod 42)
    tested_7 = tested_49 = tested_343 = 0
    for k_idx in range(-25, 26):
        u = 14 + 42 * k_idx
        num = u**6 + 37 * u**3 + 343
        assert num % 343 == 0
        r_kss18 = num // 343
        assert r_kss18 - 1 == (u // 7) ** 3 * (u**3 + 37)
        assert (r_kss18 - 1) % ((u // 7) ** 2) == 0
        if u % 343 != 0:
            assert (r_kss18 - 1) % (u**2) != 0, f"Unexpected u^2 | r-1 at u={u}"
            if u % 49 == 0:
                tested_49 += 1
            else:
                tested_7 += 1
        else:
            assert (r_kss18 - 1) % (u**2) == 0
            tested_343 += 1
    assert tested_7 > 0 and tested_49 > 0 and tested_343 > 0

    # 3d. SG18 Aurifeuillean family: r(u) = 27u^6 + 9u^3 + 1 => u^2 | (r - 1)
    for u in seeds:
        r_sg18 = 27 * u**6 + 9 * u**3 + 1
        assert r_sg18 - 1 == 9 * u**3 * (3 * u**3 + 1)
        assert (r_sg18 - 1) % (u**2) == 0

    # 3e. KSS16 rigid family: r(u) = (u^8 + 48u^4 + 625) / 61250
    # r(0) = 625 / 61250 = 1/98 != 1, and 61250*(r(u) - 1) = u^8 + 48u^4 - 60625 is irreducible mod 11 => irred over Q[u]
    assert Fraction(625, 61250) == Fraction(1, 98) != 1
    kss16_num = [-60625, 0, 0, 0, 48, 0, 0, 0, 1]
    assert is_irred_mod_p([c % 11 for c in kss16_num], 11)
    for u in (25, 45, 95, 115):  # valid congruence u === +-25 (mod 70)
        assert (u**8 + 48 * u**4 + 625) % 61250 == 0

    detail = (
        "BLS12/BN/BLS24 (1/4), Phi_q & Phi_{3q} (BW13/BW14/BLS18, 1/3), "
        "KSS18 ((u/7)^2 | r-1; u^2 nmid r-1 iff 343 nmid u), "
        "SG18 (u^2 | r-1), KSS16 (r(0)=1/98, r-1 irred mod 11)"
    )
    return True, detail


# =============================================================================
# CHECK 4: Table 3 Concrete Curve Parameters & BW13-449 Prime Seed
# =============================================================================

# Exact CP3-240 parameters from drand round 35002612 (ecdlp.live)
CP3_240 = {
    "p": 0xBACA1639F4241C52B76306849F4C38F5FDC91C3CA837DE60C77B984CE283,
    "a": 0xBACA1639F4241C52B76306849F4C38F5FDC91C3CA837DE60C77B984CE260,
    "b": 0x62,
    "gx": 0xACC83D8FC322DF37F2ED02576A3C04C0A00BC8E343A9F371D1AC982EC78E,
    "gy": 0xB257E05E4F87387B8AC1F9F91605C4F4C1D89D87D2382263B1C64304793,
    "r": 0x2F785D58139BA7A7DA292704123D69,
    "h": 0x3EF543E4F5D9F4197DD10D3E3D2C218,
    "qx": 0x2445EF3944BDC2A4397AA2E0AEA226D96F43DD3D6158ACFEC6CD1DD41EA2,
    "qy": 0x4BEAD253FA64EEC80B2D7436D57D8FB8F957DC77231F34BE2F6AC004FD64,
    "q_compressed": "022445ef3944bdc2a4397aa2e0aea226d96f43dd3d6158acfec6cd1dd41ea2",
    "k_secret": 0x258AE6D9462A1554F6EDE5C3F251BF,
    "round": 35002612,
}


def check_exact_embedding_degree(p: int, r: int, f: int) -> None:
    """Assert ord_r(p) == f exactly."""
    assert pow(p, f, r) == 1
    for q in prime_factors_small(f):
        assert pow(p, f // q, r) != 1


def check_4_table_3_curves() -> tuple[bool, str]:
    # 1. CP3-240 (f = 3)
    p_cp3, r_cp3 = CP3_240["p"], CP3_240["r"]
    d_cp3_opt = 618_092_717_976  # 2^3 * 3^3 * 131063 * 1776251 * ... exact optimal divisor

    # 2. BN254 (f = 12, Ethereum alt_bn128 seed)
    u_bn = 4965661367192848881
    p_bn = 36 * u_bn**4 + 36 * u_bn**3 + 24 * u_bn**2 + 6 * u_bn + 1
    r_bn = 36 * u_bn**4 + 36 * u_bn**3 + 18 * u_bn**2 + 6 * u_bn + 1
    d_bn_opt = 28_035_095_392_143_291_256_661_592

    # 3. BLS12-381 (f = 12)
    u_bls12 = -0xD201000000010000
    r_bls12 = u_bls12**4 - u_bls12**2 + 1
    p_bls12 = ((u_bls12 - 1) ** 2 * r_bls12) // 3 + u_bls12
    d_bls12_opt = 37_429_700_815_645_379_725_977_516

    # 4. BLS24-315 (f = 24, El Housni & Guillevic EUROCRYPT 2022)
    u_bls24 = -0xBFCFFFFF
    r_bls24 = u_bls24**8 - u_bls24**4 + 1
    p_bls24 = ((u_bls24 - 1) ** 2 * r_bls24) // 3 + u_bls24
    d_bls24_opt = 22_572_638_840_587_462_439_704_320

    # 5. BW13-449 (f = 13, D = 1, prime seed u0 = 33,191, algebraic d = 13 * Phi_24(u0))
    u_bw13 = 33_191
    assert is_prime(u_bw13), "BW13-449 seed must be prime"
    r_bw13 = (u_bw13**26 + 1) // (u_bw13**2 + 1)  # Phi_52(u0)
    t_bw13 = -(u_bw13**2) + 1
    y_bw13 = (t_bw13 - 2) * (u_bw13**13)
    assert (t_bw13**2 + y_bw13**2) % 4 == 0
    p_bw13 = (t_bw13**2 + y_bw13**2) // 4
    assert (p_bw13 + 1 - t_bw13) % r_bw13 == 0  # r | #E(F_p)
    d_bw13_alg = 13 * (u_bw13**8 - u_bw13**4 + 1)  # 13 * Phi_24(u0)

    # Expected Table 3 values: (log2_r, log2_pf, log2_rho, log2_orbit)
    specs = [
        ("CP3-240", 3, p_cp3, r_cp3, d_cp3_opt, (117.6, 719, 58.3, 39.2)),
        ("BN254", 12, p_bn, r_bn, d_bn_opt, (253.6, 3043, 125.3, 84.5)),
        ("BLS12-381", 12, p_bls12, r_bls12, d_bls12_opt, (254.9, 4568, 126.0, 85.0)),
        ("BLS24-315", 24, p_bls24, r_bls24, d_bls24_opt, (252.7, 7542, 124.4, 84.2)),
        ("BW13-449", 13, p_bw13, r_bw13, d_bw13_alg, (360.4, 5831, 178.7, 123.8)),
    ]

    rows = []
    for name, f, p, r, d, (exp_r, exp_pf, exp_rho, exp_orb) in specs:
        assert is_prime(p), f"{name}: p not prime"
        assert is_prime(r), f"{name}: r not prime"
        check_exact_embedding_degree(p, r, f)
        assert d % f == 0 and (r - 1) % d == 0, f"{name}: invalid divisor d"

        log_r = math.log2(r)
        log_pf = f * math.log2(p)
        log_rho = 0.5 * (math.log2(math.pi) + log_r - math.log2(2 * f))
        log_r13 = log_r / 3.0
        log_d = math.log2(d)
        log_orb = max(log_d, 0.5 * (log_r - log_d))

        assert abs(round(log_r, 1) - exp_r) < 1e-9, f"{name} log_r mismatch: {log_r:.4f}"
        assert abs(round(log_pf) - exp_pf) == 0, f"{name} log_pf mismatch: {log_pf:.2f}"
        assert abs(round(log_rho, 1) - exp_rho) < 1e-9, f"{name} rho mismatch: {log_rho:.4f}"
        assert abs(round(log_orb, 1) - exp_orb) < 1e-9, f"{name} orbit mismatch: {log_orb:.4f}"

        rows.append(
            f"  {name:<10s} f={f:<2d} log2(r)={log_r:6.2f} log2(p^f)={log_pf:7.2f} "
            f"rho=2^{log_rho:6.2f} r^(1/3)=2^{log_r13:6.2f} "
            f"d=2^{log_d:6.2f} orbit=2^{log_orb:6.2f}"
        )

    table_str = "\n".join(rows)
    return True, "All 5 Table 3 curves match to 0.1 bits (including prime-seed BW13-449):\n" + table_str


# =============================================================================
# CHECK 5: CP3-240 Live Break Verification Certificate (drand round 35002612)
# =============================================================================

def ec_on_curve(P: tuple[int, int] | None, a: int, b: int, p: int) -> bool:
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x * x + a * x + b)) % p == 0


def ec_add(
    P: tuple[int, int] | None,
    Q: tuple[int, int] | None,
    a: int,
    p: int,
) -> tuple[int, int] | None:
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k: int, P: tuple[int, int] | None, a: int, p: int) -> tuple[int, int] | None:
    res = None
    addend = P
    while k > 0:
        if k & 1:
            res = ec_add(res, addend, a, p)
        addend = ec_add(addend, addend, a, p)
        k >>= 1
    return res


def check_5_cp3_240_certificate() -> tuple[bool, str]:
    p = CP3_240["p"]
    a = CP3_240["a"]
    b = CP3_240["b"]
    r = CP3_240["r"]
    G = (CP3_240["gx"], CP3_240["gy"])
    Q = (CP3_240["qx"], CP3_240["qy"])
    k = CP3_240["k_secret"]

    # 1. Primality and embedding degree f = 3
    assert is_prime(p) and is_prime(r)
    assert pow(p, 3, r) == 1 and p % r != 1

    # 2. Curve membership and exact r-torsion G, Q in E(F_p)[r]
    assert ec_on_curve(G, a, b, p) and ec_on_curve(Q, a, b, p)
    assert ec_mul(r, G, a, p) is None
    assert ec_mul(r, Q, a, p) is None

    # 3. Compressed encoding of target public key Q
    prefix = "02" if (Q[1] % 2 == 0) else "03"
    assert f"{prefix}{Q[0]:060x}" == CP3_240["q_compressed"]

    # 4. Exact GPU divisor d = 3^3 * 179 * 1,776,251 | (r - 1)
    d_gpu = (3**3) * 179 * 1_776_251
    assert d_gpu == 8_584_621_083
    assert d_gpu % 3 == 0 and (r - 1) % d_gpu == 0

    # 5. Recovered 118-bit discrete logarithm certificate: [k]G == Q
    assert 0 < k < r
    assert ec_mul(k, G, a, p) == Q

    detail = (
        f"round={CP3_240['round']}; p ({p.bit_length()}b) & r ({r.bit_length()}b) prime; "
        f"p^3===1 (mod r); d_gpu={d_gpu:,} | (r-1); [k]G == Q verified identically"
    )
    return True, detail


# =============================================================================
# CHECK 6: Appendix A Global Prime-Sum Conservation Law (Theorem A.1)
# =============================================================================

def period_polynomial_exact(r: int, d: int) -> tuple[list[int], set[int]]:
    """
    Construct the exact integer period polynomial Psi_H(Y) in Z[Y] (highest degree first)
    using the exact integer multiplication matrix of eta_0 on {eta_0, ..., eta_{m-1}}
    and Faddeev-LeVerrier's algorithm.
    """
    prim = primitive_root(r)
    m = (r - 1) // d
    H = [pow(prim, m * j, r) for j in range(d)]
    cosets = [[(pow(prim, i, r) * h) % r for h in H] for i in range(m)]
    elem_to_coset = {x: idx for idx, c in enumerate(cosets) for x in c}

    # M[k][b] = coefficient of eta_k in eta_0 * eta_b
    M = [[0] * m for _ in range(m)]
    for b in range(m):
        counts = [0] * m
        zero_cnt = 0
        for x in cosets[0]:
            for y in cosets[b]:
                s = (x + y) % r
                if s == 0:
                    zero_cnt += 1
                else:
                    counts[elem_to_coset[s]] += 1
        for k in range(m):
            assert counts[k] % d == 0
            M[k][b] = counts[k] // d - zero_cnt

    def matmul(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
        n = len(A)
        return [[sum(A[i][j] * B[j][c] for j in range(n)) for c in range(n)] for i in range(n)]

    # Faddeev-LeVerrier for charpoly(M) = det(Y*I - M)
    B = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    coeffs = [1]
    for k in range(1, m + 1):
        MB = matmul(M, B)
        tr = sum(MB[i][i] for i in range(m))
        assert tr % k == 0
        ck = -tr // k
        coeffs.append(ck)
        B = [[MB[i][j] + (ck if i == j else 0) for j in range(m)] for i in range(m)]
    return coeffs, set(H)


def exact_discriminant_monic(coeffs_hi: list[int]) -> int:
    """Exact integer discriminant of monic f(Y) in Z[Y] via Sylvester resultant."""
    n = len(coeffs_hi) - 1
    assert coeffs_hi[0] == 1
    f = [Fraction(c) for c in coeffs_hi]
    fp = [Fraction(coeffs_hi[i] * (n - i)) for i in range(n)]
    sz = 2 * n - 1
    mat = [[Fraction(0)] * sz for _ in range(sz)]
    for i in range(n - 1):
        for j, c in enumerate(f):
            mat[i][i + j] = c
    for i in range(n):
        for j, c in enumerate(fp):
            mat[n - 1 + i][i + j] = c

    det = Fraction(1)
    for col in range(sz):
        piv = next((row for row in range(col, sz) if mat[row][col] != 0), None)
        if piv is None:
            return 0
        if piv != col:
            mat[col], mat[piv] = mat[piv], mat[col]
            det = -det
        det *= mat[col][col]
        inv = Fraction(1) / mat[col][col]
        for row in range(col + 1, sz):
            fac = mat[row][col] * inv
            if fac != 0:
                for k in range(col, sz):
                    mat[row][k] -= fac * mat[col][k]
    sign = -1 if ((n * (n - 1) // 2) % 2) else 1
    res = sign * det
    assert res.denominator == 1
    return int(res.numerator)


def check_6_prime_sum_conservation() -> tuple[bool, str]:
    r, d = 73, 12
    m = (r - 1) // d
    psi_hi, H_set = period_polynomial_exact(r, d)
    disc = exact_discriminant_monic(psi_hi)
    assert disc != 0

    # Cross-check Psi_H(Y) mod p against direct F_{p^f} Gaussian periods at p = 3
    p_check = 3
    f_check = multiplicative_order(p_check, r)
    ring_c = ExtRing(p_check, 1, find_irreducible_poly(p_check, f_check))
    g_c = find_subgroup_generator_fp(ring_c, r)
    prim = primitive_root(r)
    H_list = [pow(prim, m * j, r) for j in range(d)]
    direct_roots = sorted(
        direct_period(ring_c, g_c, r, H_list, pow(prim, i, r)) for i in range(m)
    )

    def horner(poly_hi: list[int], x: int, p: int) -> int:
        acc = 0
        for c in poly_hi:
            acc = (acc * x + c) % p
        return acc

    splitting_primes = [p for p in range(2, 5000) if p != r and is_prime(p) and (p % r) in H_set]
    lhs = 0.0
    colliding = []
    for p in splitting_primes:
        cur = [c % p for c in psi_hi]
        roots_mult: dict[int, int] = {}
        for x in range(p):
            while horner(cur, x, p) == 0:
                roots_mult[x] = roots_mult.get(x, 0) + 1
                nxt = [cur[0]]
                for c in cur[1:-1]:
                    nxt.append((nxt[-1] * x + c) % p)
                cur = nxt
                if len(cur) == 1:
                    break
            if len(cur) == 1:
                break
        assert sum(roots_mult.values()) == m, f"Psi_H failed to split completely mod {p}"
        if p == p_check:
            expanded = sorted(x for x, e in roots_mult.items() for _ in range(e))
            assert expanded == direct_roots, "Psi_H roots disagree with direct F_{p^f} periods"

        k_coll = sum(e * (e - 1) // 2 for e in roots_mult.values())
        if k_coll > 0:
            q_bar = (2 * k_coll) / (m * (m - 1))
            lhs += q_bar * math.log2(p)
            colliding.append((p, k_coll, q_bar))
            assert disc % (p ** (2 * k_coll)) == 0

    mid = math.log2(abs(disc)) / (m * (m - 1))
    rhs = 0.5 * math.log2(2.0 * d * r / (r - 1))
    assert lhs <= mid + 1e-12 and mid <= rhs + 1e-12

    detail = (
        f"r={r}, d={d}, m={m}, |S|={len(splitting_primes)} splitting primes < 5000; "
        f"colliding={colliding}; "
        f"sum={lhs:.4f} <= log2|Disc|/(m(m-1))={mid:.4f} <= 1/2*log2(2dr/(r-1))={rhs:.4f}"
    )
    return True, detail


# =============================================================================
# Main Audit Runner
# =============================================================================

def main() -> int:
    checks = [
        ("Check 1: Algorithm 1, Eq. (2) Cyclic Streaming & Frobenius BSGS", check_1_algorithm_1),
        ("Check 2: Theorem 3.4 Teichmuller Lifting over Z/p^k Z (p | d)", check_2_teichmuller),
        ("Check 3: Theorem 5.1 & Table 2 Algebraic Factorizations", check_3_algebraic_factorizations),
        ("Check 4: Table 3 Concrete Curves & BW13-449 Prime Seed", check_4_table_3_curves),
        ("Check 5: CP3-240 Live Break Certificate (drand #35002612)", check_5_cp3_240_certificate),
        ("Check 6: Appendix A Prime-Sum Conservation Law (Eq. 4)", check_6_prime_sum_conservation),
    ]

    print("=" * 78)
    print("Orbit-Batch Paper Verification Suite (Pure Python 3 Stdlib)")
    print("=" * 78)

    t_all = time.perf_counter()
    passed = 0
    for name, fn in checks:
        t0 = time.perf_counter()
        try:
            ok, detail = fn()
        except Exception as exc:
            ok, detail = False, f"ERROR: {exc!r}"
        dt = time.perf_counter() - t0
        status = "PASS" if ok else "FAIL"
        if ok:
            passed += 1
        print(f"[{status}] {name} ({dt:.2f}s)")
        for line in detail.splitlines():
            print(f"       {line}")

    total_dt = time.perf_counter() - t_all
    print("=" * 78)
    print(f"Summary: {passed}/{len(checks)} checks PASSED in {total_dt:.2f}s")
    print("=" * 78)
    return 0 if passed == len(checks) else 1


if __name__ == "__main__":
    sys.exit(main())
