# Prime tails for special quaternary quadratic forms in leading-coefficient slices

**Authors:** Qian Peng (corresponding author, `qianpeng@student.unimelb.edu.au`, ORCID [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu (ORCID [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669))

**Version:** 1.0.0 (December 6, 2026)

## Abstract

In the leading-coefficient slicing used to bound the second moment of the size of the 2-Selmer group, we estimate the special integral orbits for which a prime $p > M$ divides the leading coefficient $a$ and its square divides the discriminant of the original binary quartic. Their normalized upper density is $O(\sum_{p>M} p^{-2})$, and primes $p \ge X^\eta$ contribute $O_\eta(X^{5/6-c_\eta})$ at elliptic-curve height $X$ (Theorem 1.1). The local input is a $p^{-1/10}$ saving at the first additional discriminant digit in boxes of side $p$, proved by averaging the shortest relations of the rank-one lines in the space of symmetric matrices.

For primes $p \nmid a$, the smooth weak-multiple locus admits a power saving up to $X^\alpha$ for each fixed $0 < \eta < \alpha < 10/81$ and $p \ge X^\eta$ (Theorem 1.2). Positive local measures at prime powers extend the average over the squarefree part of $a$, while eigenline counts for short relations, a uniform thin-set estimate, and uniform affine dimension growth control square and zero determinants (with the rank-three zero-determinant frequency alone saving a power for $\alpha < 1/7$). A self-dual lattice neighbour treats discriminant valuation at least three at all polynomially large primes $p \ge X^\eta$ on the same coprime smooth locus (Theorem 5.1), and we determine the genus-one fibre and $S$-unit multiplicity bound of the joint ruling-quartic projection (Theorem 6.1).

## Repository contents

- `paper/main.tex` - LaTeX source of the manuscript (24 pages).
- `paper/main.pdf` - Compiled PDF of Version 1.0.0.
- `scripts/check_local.py` - Finite checks for normal coordinates, local discriminant digits, CRT progressions, and numerical exponents.
- `scripts/check_weak_slice.py` - Finite checks for marked smooth weak-multiple pencils, the fixed-$A$ lattice neighbour, and local residue counts.
- `scripts/check_ruling_sieve.py` - Finite checks for the joint ruling covariant, plane identities, finite-field transforms, and annihilator residues.
- `scripts/check_prime_power_sieve.py` - Finite checks for prime-power local measures, signed odd-modulus conductors, and eigenline counts.

## Reproducibility

Compile the manuscript with Tectonic (or `pdflatex`):

```bash
tectonic -X compile paper/main.tex
```

Run the standalone standard-library Python verification scripts (Python 3.8+):

```bash
python3 scripts/check_local.py
python3 scripts/check_weak_slice.py
python3 scripts/check_ruling_sieve.py
python3 scripts/check_prime_power_sieve.py
```

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the prime-tail and ruling-fibre problems for special quaternary quadratic forms, directed the proof strategy, and take full responsibility for the mathematical content of the paper. AI assistants (Codex and Antigravity) contributed substantially to proof exploration, verification scripting, and manuscript drafting.

## License

The manuscript (`paper/main.tex`, `paper/main.pdf`) is released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The accompanying Python scripts (`scripts/`) are released under the MIT License. See `LICENSE` for details.
