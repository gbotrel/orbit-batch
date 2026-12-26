# A General Cube-Root Discrete Logarithm Attack on Pairing-Based Cryptography

**Author:** Gautam Botrel (`gautam.botrel@zclair.io`)<br>
**Paper:** [**IACR ePrint 2026/3546**](https://eprint.iacr.org/2026/3546) · [**`paper/orbit-batch.pdf`**](paper/orbit-batch.pdf) (15 pages) · [Plain-text abstract](paper/abstract-eprint.txt) · [Verification suite](scripts/README.md)

> [!IMPORTANT]
> **Repository Moved.** Active updates, verification suites, and companion papers (*Uniform $L[1/3]$ Reductions from Discrete Logarithms to Diffie–Hellman* and *Subexponential Subgroup Diffie–Hellman in Finite Fields*) are now maintained in the unified repository [**`github.com/gbotrel/papers`**](https://github.com/gbotrel/papers) ([`orbit-batch/`](https://github.com/gbotrel/papers/tree/main/orbit-batch)). This repository remains archived at its original URL so existing links stay valid.

---

We present an unconditional cube-root ($`\widetilde{O}(r^{1/3})`$) *orbit-batching* algorithm for the plain discrete logarithm problem in prime-order-$`r`$ finite-field subgroups, and therefore in the target group of any pairing-based cryptosystem, whenever $`r - 1`$ admits a suitable divisor. Answering an open question of Gallant (2010) on set-orbit distinguishers, we use field addition to compress multiplicative cosets into Frobenius-invariant Gaussian periods and evaluate them in amortized $`\widetilde{O}(1)`$ operations per point along arithmetic progressions via a single rational generating function.

Using cyclotomic norm bounds and Teichmüller lifting, the algorithm is unconditional across every characteristic and embedding degree, and extends to an unconditional preprocessing trade-off:

```math
P \cdot T_{\mathrm{online}}^{2} = \widetilde{O}(r), \qquad P = \widetilde{O}(S)
```

Across pairing-friendly curve families, polynomial factorizations of $`r(u_0) - 1`$ expose algebraic divisors automatically: smoothness-free $`\widetilde{O}(r^{1/4})`$ online attacks on `BLS12`, `BN`, and `BLS24` ($`\widetilde{O}(r^{3/8})`$ without preprocessing), and $`\widetilde{O}(r^{1/3})`$ attacks without preprocessing on cyclotomic families such as `BW13`, `BW14`, and `BLS18` even for prime seeds, as well as `KSS18`.

> [!NOTE]
> **Practical Security Notice.** For deployed 255-bit pairing curves such as `BLS12-381`, orbit batching places the unit-cost RAM complexity at $`\widetilde{O}(r^{1/3}) \approx 2^{85}`$ operations and storage (versus $`\sim 2^{126}`$ for Pollard's $`\rho`$ and STNFS). However, **deployed 255-bit pairing-friendly curves (`BLS12-381`, `BN254`) remain secure in practice** due to the accompanying physical storage barrier ($`S = \Omega(r^{1/3})`$ and $`T \cdot S^{2} = \widetilde{O}(r)`$). Non-pairing elliptic curves (`secp256k1`, `Curve25519`/`Ed25519`, `P-256`, `Pallas`/`Vesta`) resist rational-series batching unconditionally (Appendix B).

---

![Three-stage orbit-batching pipeline](paper/assets/fig_pipeline.png)

*Three-stage orbit-batching rational-series framework (Sections 1–2).*

![Preprocessing trade-off and scaling regimes](paper/assets/fig_preprocessing.png)

*Offline–online preprocessing trade-off and scaling vs. Pollard $\rho$ and STNFS (Sections 4–5).*

---

## Reproducing Paper Numbers & Verification

Run the standalone zero-dependency Python verification suite (checking Algorithm 1 end-to-end, Teichmüller lifting over $\mathbb{Z}/p^k\mathbb{Z}$, Theorem 5.1 algebraic divisors, Table 3 curve parameters, the verified 118-bit `CP3-240` challenge solution, and Appendix A prime-sum conservation):

```bash
python3 scripts/verify_paper.py
```

## Building the PDF

```bash
cd paper && make
```

Compiles [`paper/main.tex`](paper/main.tex) into [`paper/orbit-batch.pdf`](paper/orbit-batch.pdf) via `pdflatex` (or `tectonic`). Regenerate the vector figures with `make figures`.

## Citation

```bibtex
@misc{Botrel26OrbitBatch,
  author       = {Gautam Botrel},
  title        = {A General Cube-Root Discrete Logarithm Attack on Pairing-Based Cryptography},
  howpublished = {IACR Cryptology ePrint Archive, Report 2026/3546},
  year         = {2026},
  note         = {\url{https://eprint.iacr.org/2026/3546}}
}
```

## License

Copyright © 2026 Gautam Botrel. The manuscript, LaTeX source, and figures are licensed under [CC BY 4.0](LICENSE).
