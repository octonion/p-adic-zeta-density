# Joint proof and certificate audit · 8 December 2026

## Two routes, one missing estimate

The [single-weight audit](https://github.com/octonion/p-adic-zeta-irrationality/blob/main/AUDIT.md) separates a rank saving at small auxiliary primes from a disputed assertion at large primes. Combining weights changes the rank and maximal pole depth. It does not resolve the scalar order problem.

**Genus zero.** “Multiweight torsor Cartier strictness” uses vanishing of a scalar pivot through order $n-1$ to claim divisibility of symbols in the free frame algebra through the shifted order $n+C$. The Taylor argument needs this stronger statement. Taking the frame coordinates to be independent preserves the short blocks but does not justify that transfer.

**General curves.** A divisor bound gives a short jet test for a global coefficient section. If the first nonzero block has coefficient of order at most $D+C<\ell$, later blocks cannot cancel its leading term. The proof of “General-curve $q$-jet Cartier strictness” must apply this test to the *contracted* coefficient. Exact Frobenius removes Taylor corrections. It does not show that a moving linear combination still belongs to the same short-jet space.

For example, take the constant vector $(-1,1)$ in the first block and contract against $(1,1+q^4)$. With $\ell=7$, $D=2$ and $C=0$ the result is

```math
7^{-1}q^7\bigl(-1+(1+q^4)\bigr)=7^{-1}q^{11}.
```

Both components are detected by their constant jets. The scalar pivot misses the proposed interval since no multiple of 7 lies in $[9,11]$. This example tests the inference. A modular counterexample would require realizing those data in the actual source. The lower grades also require control of carries when separately digitized products are added, as the companion audit illustrates.

Consequently neither the Hasse-improved cost nor the intrinsic large-prime cost has been justified here. The thickness refinement, finite exclusions, quantitative density and qualitative density argument all depend on one of these costs. Changing the capacitary normalization cannot supply the missing local estimate. This review does not independently validate every remaining geometric input or decide the truth of the target statements.

A possible replacement is a bound on all minors of the evaluated scalar matrix. The [subsequent scalar calculations](https://github.com/octonion/p-adic-zeta-irrationality/blob/main/SCALAR.md) give an allocation inequality and a family of Hankel primitives. Sharp local minor estimates and simultaneous rank and analytic control for the same packet remain to be supplied.

## Independent reconstruction of the finite search

The August source named `multiweight_all_primes_interval_certificate.py` and an output with hashes beginning `4f9cfbfe` and `46b3325c`. Neither file was recovered. The [replacement](packet_recheck.py) uses its own rational pairs, fixed per stage, with denominator $10^{14}$. It checks the printed strict thresholds directly. There is no claim of byte identity with that missing program.

At stage $k$ enumerate every possible odd largest argument $x$ below the next proposed bound. For each sum $T$ of earlier arguments, the margin is smallest at the largest possible square sum $Q$ including $x$. Start with the earlier lower bounds and raise entries by two from right to left until they reach their caps. At a fixed sum this construction maximizes every suffix sum, since a suffix can take at most its capacity or the entire available excess. Thus it majorizes every feasible tuple and maximizes the convex square sum. From the minimum sum to the maximum, every parity-compatible sum occurs exactly once for that $x$.

Set $m=1+T+x$ and $B=m-1-k$. The checked lower bound is for

```math
(m-1)\Lambda_p(Y)-C_p(Y)
-\frac{2}{m}\left(\xi Q-BJ_p(\xi)+xI^m_\xi(\xi)\right).
```

Arb at 192-bit precision encloses the width and collision sum, including exactly the layers $p\mid c$ with $cY<1$. At scale $10^{22}$ the script rounds the width and $J_p$ down, the collision cost and harmonic terms up, and the final margin down. Integer comparisons use the full scale before printing truncated decimals. An ambiguous ball floor stops verification.

| Prime | Aggregate states | Strict lower threshold | Worst stage | Worst largest argument |
| --- | ---: | ---: | ---: | ---: |
| 2 | 2,591,454 | 2.507569047577 | 3 | 259 |
| 3 | 4,136,947 | 2.005014256508 | 2 | 37 |
| 5 | 6,889,305 | 0.687480581811 | 6 | 125 |
| 7 | 9,493,807 | 0.388266442986 | 5 | 37 |

The first lower bound for each prime assumes the corresponding single-weight exclusions. The [joint check](joint_check.py) matches these seeds to the 22 numerical witnesses and verifies their rational costs and 60-place intervals independently. It checks the conversion of the proposed indices to counts. At level 13 the separate endpoint test uses $m\ge19881$, the decreasing ratio $H_{m-1}/m$ and the manuscript's elementary collision majorant. Its normalized analytic lower bound exceeds 2.56361 and the arithmetic upper bound is below 2.55523.

## Positive genus and reproducibility

The [initial commit](https://github.com/octonion/p-adic-zeta-density/tree/4c87bcdf4d7d62d0f1981f16e228901f02cd9f57) contained a working positive-genus script and output. Their SHA-256 prefixes were `f9877e4c` and `065eab69`. The manuscript instead printed `52e404ad` and `3e2a4104`. The historical script reproduced the committed output exactly.

The current version corrects the display of interval endpoints. Truncation had rounded the upper endpoint for $\pi$ down and negative diagnostic lower bounds toward zero. The integer tests already used the full internal endpoints. All positive decisions stand. The verifier now checks the hypotheses on the minimum rank and width and requires the immediate predecessor tests to have nonpositive lower bounds. Such a result establishes no optimality.

For each of nine levels the joint check independently recomputes both ranges and their minimizing arguments with 400-bit real balls. It holds $Y=1/(x+k^2)$ fixed for each tested $x$ as in the majorant proof. The [new manifests](README.md#reproduce-the-checks) identify the exact scripts and outputs used in this revision.
