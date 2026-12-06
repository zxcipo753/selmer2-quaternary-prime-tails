# Prime tails for special quaternary quadratic forms in leading-coefficient slices

**Version 3.0.0** (December 6, 2026)

**Authors:** Qian Peng (`qianpeng@student.unimelb.edu.au`, ORCID [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu (ORCID [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669)).

## Summary of Main Results

In the Bhargava–Shankar–Swaminathan (BSS) special generic quaternary orbit integral at elliptic-curve height $X$, Version 3.0.0 narrows the remaining coprime polynomial-prime gap from $[29809/238041,\,7/20] \approx [0.12523,\,0.35]$ to **$[20989/166221,\,1/6] \approx [0.12627,\,0.16667]$** (width $13429/332442 \approx 0.04040$):

- **Dividing primes ($p \mid a$, Theorem 1.1):** Normalized tail above $M$ is $O(\sum_{p>M} p^{-2})$, with a power saving for $p \ge X^\eta$.
- **Coprime lower range (Theorem 1.2):** Power saving on $X^\eta \le p \le X^\alpha$ for $0 < \eta < \alpha < 20989/166221$ (nonzero square determinants via primal first-minimum bounds in the determinant sieve; nonsquare determinants reach $12/95$ via a tenth moment from Heath-Brown's quadratic large sieve; rank-three zero determinants reach $1/7$).
- **Coprime upper range (Theorem 6.2):** Power saving for every $p \ge X^{\alpha_0}$ with $\alpha_0 > 1/6$, via primitive cubic resolvent generators and the cubic $2$-torsion second moment $\sum_{|\operatorname{Disc} F| \le Y} |\operatorname{Cl}(F)[2]|^2 \ll_\epsilon Y^{5/4+\epsilon}$ (Lemma 6.1). An independent field-only argument yields $\alpha_0 > 557/3114 \approx 0.17887$.
- **All-range strata (Theorem 5.1, Corollaries 5.2 & 6.3):** Singular reductions, discriminant valuation $v_p(D(B)) \ge 3$, and the entire generic $A_4$ family achieve a power saving for *every* $p \ge X^\eta$. The remaining coprime interval is confined to global $S_4$ quartic fields with smooth reduction and $v_p(D(B)) = 2$.
- **Two ruling quartics fibre (Section 7):** Genus-one fibre analysis and $S$-unit finiteness bound.

## Repository Contents

- `paper/main.tex` — AMS-LaTeX source (39 pages).
- `paper/main.pdf` — Compiled preprint (`SHA-256: 7f771cb9584897815f1af1ce29f29b4b18b9d8ffcba59e909e8871371c1cedd7`).
- `scripts/check_*.py` — Ten standalone Python 3 standard-library verification scripts (`for f in scripts/check_*.py; do python3 -I "$f" || exit 1; done`).

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the prime-tail and ruling-fibre problems for special quaternary quadratic forms, directed the proof strategy, and take full responsibility for the mathematical content of the paper. AI assistants (Codex and Antigravity) contributed substantially to proof exploration, verification scripting, and manuscript drafting.
