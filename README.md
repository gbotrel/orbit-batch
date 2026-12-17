# An Unconditional Cube-Root Algorithm for Discrete Logarithms in Finite-Field Subgroups with Suitable Divisors of *r* − 1

**Author:** Gautam Botrel (`gautam.botrel@zclair.io`)<br>
**Paper:** [**`paper/orbit-batch.pdf`**](paper/orbit-batch.pdf) (30 pages) · [Plain-text abstract](paper/abstract-eprint.txt)

---

By compressing multiplicative $`H`$-orbits into Frobenius-descended Gaussian periods and evaluating them along randomized arithmetic progressions via a single rational power series over $`\mathbb{F}_{p}`$, we bypass Gallant's (2010) single-point straight-line program barrier and solve discrete logarithms in $`G \subset \mathbb{F}_{p^{n}}^{\times}`$ unconditionally in $`\tilde{O}(r^{1/3})`$ time from $`(g, g^x)`$ alone.

Decoupling the offline and online progressions yields an unconditional preprocessing trade-off:

```math
P \cdot T_{\mathrm{online}}^{2} = \tilde{O}(r), \qquad P = \tilde{O}(S)
```

which reaches $`\tilde{O}(r^{1/4})`$ worst-case online time across `BLS12`, `BN`, and `BLS24` without smoothness assumptions.

> [!NOTE]
> **Academic Research Notice.** This repository contains theoretical cryptographic research (manuscript and figures) only. **Deployed 255-bit pairing-friendly curves (`BLS12-381`, `BN254`) and standard finite-field DH/DSA subgroups (`RFC 5114` 224–256-bit, `RFC 7919`) remain secure in practice** due to the physical memory barrier ($`S = \Omega(r^{1/3})`$ and $`T \cdot S^{2} = \tilde{O}(r)`$). Standard non-pairing elliptic curves (`secp256k1`, `Curve25519`/`Ed25519`, `P-256`, `Pallas`/`Vesta`) are completely unaffected—Section 4 proves an unconditional obstruction directly on $`E(\mathbb{F}_{q})`$.

---

![Three-step batched multiplicative-orbit collision pipeline](paper/assets/fig_pipeline.png)

*Three-step rational-series $`\tilde{O}(d + M)`$ batch evaluation pipeline (Sections 1–2).*

![Offline-online preprocessing trade-off exponents](paper/assets/fig_preprocessing.png)

*Unconditional offline–online trade-off versus bounded-offline GGM and DLOG Hellman/DP tables (Section 3).*

---

## Building the PDF

```bash
cd paper && make
```

Compiles [`paper/main.tex`](paper/main.tex) into [`paper/orbit-batch.pdf`](paper/orbit-batch.pdf) via `pdflatex` (or `tectonic`). Regenerate the vector figures with `make figures`.

## Citation

```bibtex
@misc{Botrel26OrbitBatch,
  author       = {Gautam Botrel},
  title        = {An Unconditional Cube-Root Algorithm for Discrete Logarithms in Finite-Field Subgroups with Suitable Divisors of $r - 1$},
  year         = {2026},
  howpublished = {Preprint},
  note         = {\url{https://github.com/gbotrel/orbit-batch}}
}
```

## License

Copyright © 2026 Gautam Botrel. The manuscript, LaTeX source, and figures are licensed under [CC BY 4.0](LICENSE). Any source code released in this repository in the future will carry a separate open-source software license.
