# Prime tails for special quaternary quadratic forms in leading-coefficient slices

**Authors:** Qian Peng (corresponding author, `qianpeng@student.unimelb.edu.au`, ORCID [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu (ORCID [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669))

**Current release:** `v4.0.0` (44 pages, dated 6 December 2026)  
**PDF:** `paper/main.pdf` (SHA-256 `f547d2096b40e29ef29047b5090176a12a58e3b060b1d521a76813d6d8736a5b`)

## Main results

We establish two power-saving polynomial-prime ranges for square divisors of the discriminant in the special generic $\mathrm{PSO}_A(\mathbb{Z})$ orbit counts of the Bhargava–Shankar–Swaminathan second-moment sieve for $|\operatorname{Sel}_2(E)|$:

- **Coprime lower range (`X^\eta <= p <= X^\alpha`, `0 < \eta < \alpha < 4/31`):**
  - *Nonzero square determinants* raised from `20989/166221` to **`43/333`** via a dual square sieve on trace-zero symmetric matrices, ruling-quartic constraints on exceptional frequencies, and a discriminant sieve on rational pencils.
  - *Nonsquare determinants* raised from `12/95` to **`4/31`** via affine dimension growth (Vermeulen, IMRN 2024) on seven-dimensional determinant slices (raising fixed-level average saving from $P^{-2/3}$ to $P^{-3/4}$) together with codimension-three rank-$\le 2$ residue tails and a sixth moment from Heath-Brown's quadratic large sieve.
  - *Rank-three zero determinants* remain covered up to **`1/7`**.
- **Coprime upper range (`p >= X^{\alpha_0}`, `\alpha_0 > 1/6`) & arithmetic subfamilies:**
  - The joint weight of suborders and local ideal types at fixed `(K, p, m)` is sharpened from `m^{7/6}` to **`m / d_sf(m)`** (the largest square divisor of `m`, up to `X^\epsilon h_2(K)`), so squarefree unmarked indices contribute only `X^\epsilon`.
  - Unresolved smooth global $S_4$, $v_p(D)=2$ exponent interval narrows from `[20989/166221, 1/6]` (width `13429/332442 ≈ 0.04040`) to **`[4/31, 1/6]`** (width **`7/186 ≈ 0.03763`**, a **6.83%** reduction).
  - Unconditional subfamily overlap: if $m t_K \ge X^\mu$ the upper threshold drops to $\max(0, 1/6 - \mu/3)$ (overlapping `4/31` for $\mu > 7/62$); if $d_{\mathrm{sf}}(m) \ge X^\rho$ it drops to $\max(0, 1/6 - 13\rho/15)$ (overlapping for $\rho > 35/806$); fields with $h_2(F) \le d_F^\sigma$ ($\sigma < 17/138$) are covered on the whole polynomial range.
  - Global $S_4$ polynomial overlap follows from a discriminant-ordered cubic bound $\sum_{d_F \le Y} h_2(F)^2 \ll_\epsilon Y^{b+\epsilon}$ with **`b < 155/138`** (versus `5/4` currently used).
- **Closed strata (`p >= X^\eta`, any fixed `\eta > 0`):** primes dividing the leading coefficient (`O(\sum_{p>M} p^{-2})`), singular reductions on the discriminant hypersurface, discriminant valuation `v_p(D) >= 3`, and the entire generic $A_4$ family.
- **Open scope:** The endpoints `4/31` and `1/6` are strict; the unconditional value of the full $2$-Selmer second moment remains open.

## Standalone verification scripts

The 16 standard-library Python scripts in `scripts/` check the exact rational threshold inequalities, finite-field determinant Fourier transforms, ruling-quartic obstructions, gradient spans on coordinate seven-spaces, and Smith elementary-divisor bounds on explicit quartic orders (all uniform estimates over arbitrary primes and fields are proved analytically in `paper/main.tex`). Run serially:

```bash
for f in scripts/check_*.py; do python3 -B "$f" || exit 1; done
```

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the prime-tail and ruling-fibre problems for special quaternary quadratic forms, directed the proof strategy, and take responsibility for the content of the paper. AI assistants (Codex and Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.
