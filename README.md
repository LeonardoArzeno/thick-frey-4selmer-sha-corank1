# Exact 4-Selmer Cassels–Tate Laws in Q(ζ_8), Positive-Density Non-Trivial Sha[2^∞] ≅ (Z/2Z)^2, and 75% Exact 2^∞-Selmer Corank ≤ 1 on Thickened Frey Prime Triples

**Author:** Leonardo Arzeno ([ORCID 0009-0006-0536-4673](https://orcid.org/0009-0006-0536-4673))  
**Date:** December 25, 2026 (`v1.0.0`)  
**MSC 2020:** `Primary 11G05, 11N36; Secondary 11R11, 11L40, 11N13`  
**Repository:** https://github.com/LeonardoArzeno/thick-frey-4selmer-sha-corank1  
**Zenodo DOI:** [10.5281/zenodo.25648943](https://doi.org/10.5281/zenodo.25648943) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25648943.svg)](https://doi.org/10.5281/zenodo.25648943)

## Overview

Performs the complete second (4-Selmer) descent across all ten |Sel_2| >= 16 cells of the thickened Frey elliptic curve E^{(p, q_0)} : y^2 = x(x - p)(x + 2q_0) on odd prime triples (p, q_0, r = p + 2q_0). Proves closed-form Cassels–Tate laws governed solely by quadratic and quartic symbols in Z[i], Z[sqrt(2)], and Z[sqrt(-2)] inside Q(zeta_8), including the single-prime quartic Law 1 < (q_0, r, q_0 r), (2, 1, 2) >_CT = -(2/r)_4 (-1)^{(p-7)/8} (which holds verbatim on the pure twin-prime slice q_0 = 1). Establishes unconditionally that U_4(X, Q) vanishes for all 2/15 < theta < 1 (improving Huxley's theta > 1/6 by 20% via the Guth–Maynard / Chen–Gupta–Li zero-density exponent A = 30/13, and down to logarithmic thickening under GRH) and T_{chi,4}(X, Q) enjoys power-saving cancellation for 1/2 < theta < 1 via Vaughan's identity, Cauchy–Schwarz, and Heath-Brown's quadratic large sieve. Deduces unconditionally across 1/2 < theta < 1: at least 28.125% (9/32) rank 0 (breaking the 25% 2-Selmer ceiling), an explicit 3.125% (1/32) positive-density subfamily with rank 0 and provably non-trivial Sha[2^inf] = (Z/2Z)^2, and 75.00% (24/32) exact 2^inf-Selmer corank <= 1 (68.75% down to theta > 1/3).

## Scope and Dependencies

Builds on the Lean-4 verified 32-cell 2-Selmer table of Paper 13 (doi:10.5281/zenodo.24844884) and the theta > 1/3 2-Selmer equidistribution of Artigo 5 (doi:10.5281/zenodo.25643595), using Cassels (1998), Dokchitser–Dokchitser (2010), Heath-Brown (1995), Saffari–Vaughan (1977), and Guth–Maynard / Chen–Gupta–Li (arXiv:2405.20552, arXiv:2507.08296v2). All four laws (661 prime triples + 28 twin primes, 0 mismatches), 38/38 infinite-order rational-point sign checks, and prime-triple statistics at X = 300,000 are reproduced by scripts/verify_frey_4selmer_sha.py.

## Repository Contents & MD5 Checksums

| File | Size (bytes) | MD5 |
|---|---:|---|
| `paper/Artigo7_Thick_Frey_4Selmer_Sha_Corank1_BSD.pdf` | 630,596 | `E41075808CC13B14725B109FE1AE6B8D` |
| `paper/Artigo7_Thick_Frey_4Selmer_Sha_Corank1_BSD.tex` | 62,943 | `6B2327E900369E4DDE5FD9565DB167EE` |
| `scripts/verify_frey_4selmer_sha.py` | 20,936 | `28BA464A7E095DC8B3E3AA1A8E6DE689` |

## Reproducing Verification & PDF

```bash
python scripts/verify_frey_4selmer_sha.py
pdflatex -interaction=nonstopmode paper/Artigo7_Thick_Frey_4Selmer_Sha_Corank1_BSD.tex
pdflatex -interaction=nonstopmode paper/Artigo7_Thick_Frey_4Selmer_Sha_Corank1_BSD.tex
```

## License

Preprint and accompanying documentation are released under **CC BY 4.0**; verification scripts are released under **MIT**.
