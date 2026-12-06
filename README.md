# Prime tails for special quaternary quadratic forms in leading-coefficient slices

Qian Peng (corresponding author, [email](mailto:qianpeng@student.unimelb.edu.au), [ORCID](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu ([ORCID](https://orcid.org/0009-0008-3096-1669))

[Local candidate manuscript](paper/main.pdf) · v4.1.0 · 7 December 2026 · 48 pages

SHA-256 `7e03e1af4576cc25d60d2166ce746206dab5f27cfd7a5174c7667f36df43e764`

[Published v4.0.0](https://doi.org/10.5281/zenodo.24895356)

## Results

The paper studies square divisors of the discriminant $D(B)$ in the positive special quaternary orbit integral of Bhargava, Shankar and Swaminathan. Throughout, $X$ is elliptic-curve height and primes counted in the coprime tail satisfy $p\nmid a\kappa_0$.

- The orbit integral saves a power of $X$ for $X^\eta\le p\le X^\alpha$ with $0<\eta<\alpha<4/31$, and for $p\ge X^{\alpha_0}$ with $\alpha_0>1/6$. On the positive dyadic majorant the frequency endpoints are $3/23$ for nonzero square determinants, $4/31$ for nonsquares, and $4/27$ for rank-three zero determinants.
- Prescribing one determinant level per prime gives a content-weighted dyadic factor $O_\epsilon(X^\epsilon P^{9/4}/Q^2)$ in rational rank at least three. For $\det h=p^6s^2$ with $0\le s\le P^\rho$, the corresponding factor is $O_\epsilon(X^\epsilon P^{9/4+\rho}/Q^2)$, stronger than the unrestricted square estimate for $\rho<11/36$.
- For some fixed $\eta_*,c>0$, the coprime tail on $M<p<X^{\eta_*}$ is $O(X^{5/6}\sum_{p>M}p^{-2}+X^{5/6-c})$, uniformly above the fixed exceptional primes. The normalized limiting tail for primes dividing the leading coefficient is also $O(\sum_{p>M}p^{-2})$.
- Write $m$ for the unmarked quartic index, $F$ for the cubic resolvent field, and $|\operatorname{Disc}K|=t_K^2d_F$. If $m t_K\ge X^\mu$ with $\mu>7/62$, the upper and lower ranges overlap. If the squarefree part of $m$ is at least $X^\rho$, the upper range starts at any $\alpha_0>\max(0,1/6-\rho)$, with overlap for $\rho>7/186$. The same overlap holds for $h_2(F)=|\operatorname{Cl}(F)[2]|\le d_F^\sigma$ when $0<\sigma<209/1578$.
- Singular reductions, valuations at least three, and the generic $A_4$ family have power savings for all $p\ge X^\eta$, for every fixed $\eta>0$. For unrestricted global $S_4$ orbits with smooth reduction and valuation two, the unresolved interval of prime exponents is $[4/31,1/6]$. A discriminant-ordered bound $\sum_{d_F\le Y}h_2(F)^2\ll_\epsilon Y^{b+\epsilon}$ with $b<155/138$ would suffice for overlap. Deducing a Selmer second moment of $15$ also requires matching the positive orbit integral to the exact Selmer count.

## Verification

The 16 standalone Python scripts use the standard library. They check exact exponent balances, complete determinant transforms by rank over the fields of three and five elements, and finite examples of the ruling and order calculations. The uniform counting estimates and external theorem applications are proved in the [manuscript source](paper/main.tex). Run the scripts in sequence.

~~~sh
for f in scripts/check_*.py; do python3 -B "$f" || exit 1; done
~~~

For the PDF, use Tectonic 0.17.0 with the UTC date fixed to 7 December 2026.

~~~sh
SOURCE_DATE_EPOCH=1796601600 tectonic -Z deterministic-mode paper/main.tex
~~~

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the prime-tail and ruling-fibre problems for special quaternary quadratic forms, directed the proof strategy, and take responsibility for the content of the paper. AI assistants (Codex and Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.
