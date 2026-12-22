# Paper Verification Suite

Self-contained, zero-dependency Python 3 verification suite that independently reproduces every mathematical claim, algebraic factorization, concrete curve parameter, and the live `CP3-240` challenge certificate in *A General Cube-Root Discrete Logarithm Attack on Pairing-Based Cryptography*.

## Quick Start

Requires only **Python 3.10+** (standard library only, no third-party packages). Runs in **< 1 second**:

```bash
python3 scripts/verify_paper.py
```

Exit code is `0` if all 6 checks pass, `1` otherwise.

## What Each Check Verifies

| Check | Paper Reference | Verification Scope |
| :--- | :--- | :--- |
| **Check 1** | Algorithm 1, Lemma 2.1, Eq. (2), Prop. 2.2 | End-to-end planted-secret DLP recovery on $G \subset \mathbb{F}_{2099^3}^\times$ ($r = 15{,}913$, $d = 24$, $L = 2$). Verifies Frobenius descent of leaves to $\mathbb{F}_p[X]$, subproduct-tree merging, Newton series inversion, 3-block half-size cyclic remainder streaming (Eq. 2) against direct period evaluation, and exact multiplicative Frobenius BSGS across every $h \in H$. |
| **Check 2** | Theorem 3.4 | Blind Hensel–Newton Teichmüller lifting $Y_{j+1} \equiv Y_j - r^{-1}Y_j(Y_j^r - 1) \pmod{p^{2^{j+1}}}$ into $R_k = (\mathbb{Z}/p^k\mathbb{Z})[t]/(F(t))$ with $p \mid d$ for $(p,r,f,d,k) = (5, 181, 15, 30, 4)$ and $(3, 1093, 7, 21, 8)$. Confirms $\widehat{T}_k(a) \in \mathbb{Z}/p^k\mathbb{Z}$ is $H$-invariant, obeys $\epsilon_k(d)$, and runs division-free Algorithm 1 to recover planted secrets with `0` false positives. |
| **Check 3** | Theorem 5.1 & Table 2 | Symbolic ($\mathbb{Z}[u_0]$) and randomized numerical verification of smoothness-free divisors of $r(u_0) - 1$: `BLS12`/`BN`/`BLS24` (degree $1/4$); cyclotomic $\Phi_q(w)-1$ and twisted $\Phi_{3q}(v)-1$ identities for `BW13` ($\Phi_{52}, \Phi_{78}$), `BW14` ($\Phi_{28}, \Phi_{42}$), and `BLS18` ($\Phi_{18}$); `KSS18` ($(u_0/7)^2 \mid r - 1$ for $u_0 \equiv 14 \pmod{42}$, and $u_0^2 \nmid r - 1$ whenever $343 \nmid u_0$); `SG18` ($u_0^2 \mid r - 1$); and `KSS16` ($r(0) = 1/98 \ne 1$, with $61250(r(u_0)-1)$ proved irreducible mod $11$, hence over $\mathbb{Q}[u_0]$). |
| **Check 4** | Table 3 | Independent primality, exact embedding degree $f = \operatorname{ord}_r(p)$, $\log_2 r$, $\log_2(p^f)$, Frobenius Pollard $\rho = \sqrt{\pi r / (2f)}$, $r^{1/3}$, and explicit $d \mid (r - 1)$ checks for `CP3-240`, `BN254`, `BLS12-381`, `BLS24-315`, and `BW13-449` (prime seed $u_0 = 33{,}191$, algebraic $d = 13\Phi_{24}(u_0)$). |
| **Check 5** | Section 5.3 (`CP3-240` Certificate) | Independent elliptic-curve certificate for the live `ecdlp.live` `CP3-240` solve (drand round `35002612`). Verifies primality of $p$ and $r$, $p^3 \equiv 1 \pmod r$, $G, Q \in E(\mathbb{F}_p)[r]$, compressed key parity, $d_{\mathrm{gpu}} = 3^3 \cdot 179 \cdot 1{,}776{,}251 = 8{,}584{,}621{,}083 \mid (r - 1)$, and $[k]G = Q$ on $y^2 = x^3 + ax + b \pmod p$. |
| **Check 6** | Appendix A, Theorem A.1 (Eq. 4) | Constructs the exact integer period polynomial $\Psi_H(Y) \in \mathbb{Z}[Y]$ and Sylvester discriminant $\Delta(\Psi_H)$ for $(r, d) = (73, 12)$ ($m = 6$), cross-checks roots against direct $\mathbb{F}_{p^f}$ periods, and verifies $\sum_{p \in \mathcal{S}} \bar{q}(p)\log_2 p \le \frac{\log_2|\Delta(\Psi_H)|}{m(m-1)} \le \frac{1}{2}\log_2\bigl(\frac{2dr}{r-1}\bigr)$ across all 105 splitting primes $p < 5000$. |

## `CP3-240` Live Challenge Certificate (`drand` Round `35002612`)

Curve $E/\mathbb{F}_p : y^2 = x^3 + a x + b \pmod p$ (Cocks–Pinch, embedding degree $f = 3$):

```text
p  = 0xbaca1639f4241c52b76306849f4c38f5fdc91c3ca837de60c77b984ce283   (240-bit prime)
a  = 0xbaca1639f4241c52b76306849f4c38f5fdc91c3ca837de60c77b984ce260   (= -35 mod p)
b  = 0x62                                                             (= 98)
r  = 0x2f785d58139ba7a7da292704123d69                                 (118-bit prime)
Gx = 0xacc83d8fc322df37f2ed02576a3c04c0a00bc8e343a9f371d1ac982ec78e
Gy = 0xb257e05e4f87387b8ac1f9f91605c4f4c1d89d87d2382263b1c64304793
Qx = 0x2445ef3944bdc2a4397aa2e0aea226d96f43dd3d6158acfec6cd1dd41ea2
Qy = 0x4bead253fa64eec80b2d7436d57d8fb8f957dc77231f34be2f6ac004fd64
k  = 0x258ae6d9462a1554f6ede5c3f251bf                                 ([k]G == Q)
```
