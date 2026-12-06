# Prime tails for special quaternary quadratic forms in leading-coefficient slices

**Authors:** Qian Peng (corresponding author, `qianpeng@student.unimelb.edu.au`, ORCID [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu (ORCID [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669))

**Version:** 2.0.0 (December 6, 2026)

## Abstract

In the leading-coefficient slicing used to bound the second moment of the size of the 2-Selmer group, we estimate the special integral orbits for which a prime $p > M$ divides the leading coefficient $a$ and its square divides the discriminant of the original binary quartic. Their normalized upper density is $O(\sum_{p>M} p^{-2})$, and primes $p \ge X^\eta$ contribute $O_\eta(X^{5/6-c_\eta})$ at elliptic-curve height $X$ (Theorem 1.1). The local input is a $p^{-1/10}$ saving at the first additional discriminant digit in boxes of side $p$, proved by averaging the shortest relations of the rank-one lines in the space of symmetric matrices.

For primes $p \nmid a$, the smooth weak-multiple locus admits a power saving up to $X^\alpha$ for each fixed $0 < \eta < \alpha < 29809/238041$ and $p \ge X^\eta$ (Theorem 1.2), improving past $1/8$ via full nine-side rectangle thin-set estimates on square determinants ($P^{-10080/29809}$ saving) and a smoothed Poisson-dual Burgess estimate on non-principal characters (reaching $\alpha < 68/543$), while the rank-three zero-determinant frequency alone saves a power for $\alpha < 1/7$. A self-dual lattice neighbour treats discriminant valuation at least three at all polynomially large primes $p \ge X^\eta$ without upper cutoff (Theorem 5.1). At the upper end of the exact-square range ($v_p(D(B)) = 2$), an independent quartic-order ideal-fibre analysis combined with Shankar-Taniguchi's binary-quartic tail estimate gives a power saving for all $p \ge X^{\alpha_0}$ for every fixed $7/20 < \alpha_0 < 1/2$ (Theorem 6.1). Finally, we determine the genus-one fibre and $S$-unit multiplicity bound of the joint ruling-quartic projection (Theorem 7.1).

## What is new in Version 2.0.0

- **Theorem 1.2 sharpened past $1/8$**: upgraded from $\alpha < 10/81 \approx 0.123457$ to $\alpha < 29809/238041 \approx 0.125226$ via Lemma 4.5 (full nine-side rectangle Bonolis-Pierce-Woo thin-set optimization with Pila exceptional-slice control) and Lemma 4.6 (smoothed dual character sum with Burgess bound reaching $\alpha < 68/543$).
- **New Theorem 6.1 (large-prime upper end)**: unconditional power saving $O_{\alpha_0}(X^{5/6 - c_{\alpha_0}})$ simultaneously covering all coprime smooth exact-square primes $p \ge X^{\alpha_0}$ for every fixed $7/20 < \alpha_0 < 1/2$, via non-maximal quartic-order ideal-type counting ($m^{2/3}|\operatorname{Cl}(K)[2]| \ll_\epsilon (\sqrt{X}/p)^{2/3}$) and Shankar-Taniguchi Theorem 3.

## Repository contents

- `paper/main.tex` - LaTeX source of the manuscript (33 pages).
- `paper/main.pdf` - Compiled PDF of Version 2.0.0.
- `scripts/check_local.py` - Finite checks for normal coordinates, local discriminant digits, CRT progressions, and numerical exponents.
- `scripts/check_weak_slice.py` - Finite checks for marked smooth weak-multiple pencils, the fixed-$A$ lattice neighbour, and local residue counts.
- `scripts/check_ruling_sieve.py` - Finite checks for the joint ruling covariant, plane identities, finite-field transforms, and annihilator residues.
- `scripts/check_prime_power_sieve.py` - Finite checks for prime-power local measures, signed odd-modulus conductors, and eigenline counts.
- `scripts/check_upper_and_burgess.py` - Finite witnesses and exact arithmetic for the rectangle thin-set, dual Burgess, and upper-end quartic-order estimates.

## Reproducibility

Compile the manuscript with Tectonic (or `pdflatex`):

```bash
tectonic -X compile paper/main.tex
```

Run all five standalone standard-library Python verification scripts (Python 3.8+):

```bash
python3 scripts/check_local.py
python3 scripts/check_weak_slice.py
python3 scripts/check_ruling_sieve.py
python3 scripts/check_prime_power_sieve.py
python3 scripts/check_upper_and_burgess.py
```

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the prime-tail and ruling-fibre problems for special quaternary quadratic forms, directed the proof strategy, and take full responsibility for the mathematical content of the paper. AI assistants (Codex and Antigravity) contributed substantially to proof exploration, verification scripting, and manuscript drafting.

## License

The manuscript (`paper/main.tex`, `paper/main.pdf`) is released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The accompanying Python scripts (`scripts/`) are released under the MIT License. See `LICENSE` for details.
