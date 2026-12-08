# Multiweight arithmetic holonomy and $p$-adic zeta density

Christopher D. Long · Research draft · Joint audit, 8 December 2026

**This manuscript does not establish density one or the advertised finite irrationality counts.** Both versions of the large-prime argument need a bound on the order of a scalar pivot after contraction. The genus-zero proof and the general-curve proof each leave that step open.

The proposed application concerns the rational exceptions among $\zeta_p(s)$ for odd $3\le s\le X$ at a fixed prime $p$. The checks below verify numerical inequalities used in that application.

| Check | Result |
| --- | --- |
| Single-weight seeds | All 22 numerical intervals reproduced |
| Genus-zero packet search | 23,111,513 states checked using independently chosen rational witnesses |
| Level 13 | Normalized difference greater than 0.008 |
| Nine positive-genus levels through 43 | Both finite ranges checked at every level |

See the [joint audit and certificate history](AUDIT.md), [revised PDF](multiweight_arithmetic_holonomy_all_primes.pdf) and [LaTeX source](multiweight_arithmetic_holonomy_all_primes.tex). The [August version](https://github.com/octonion/p-adic-zeta-density/tree/4c87bcdf4d7d62d0f1981f16e228901f02cd9f57) is retained in Git history. The [individual-values repository](https://github.com/octonion/p-adic-zeta-irrationality) contains the original seed certificate and later scalar research.

## Reproduce the checks

Use Python 3.10 or newer, Make, `sha256sum`, `cmp` and `uv`. The scripts with inline dependencies use `python-flint==0.9.0`. Run `make verify` here to check the density manifests and compare both recomputed outputs byte for byte.

With the two repositories checked out in sibling directories, run `make joint` here. For a different location use `make joint IRR=/path/to/p-adic-zeta-irrationality`. This also runs the companion checks and the [independent comparison](joint_check.py) of the witnesses, manuscript tables, finite bounds and worst cases.

| Calculation | Verifier | Saved result | SHA-256 |
| --- | --- | --- | --- |
| Genus zero | [Reconstruction](packet_recheck.py) | [Stage minima](packet_recheck_output.txt) | [Manifest](packet_recheck_sha256.txt) |
| Positive genus | [Fixed-point verifier](allprime_capacity_finite_packet_certificate.py) | [Margins](allprime_capacity_finite_packet_certificate_output.txt) | [Manifest](allprime_capacity_finite_packet_certificate_sha256.txt) |
