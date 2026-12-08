# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Independent ball-arithmetic comparison with the two manuscripts."""

from flint import ctx, arb
from pathlib import Path
from fractions import Fraction as F
from math import gcd
import re, sys

if not __debug__:
    sys.exit("Run without -O")
root = Path(__file__).resolve().parent
i = (
    Path(sys.argv[1])
    if len(sys.argv) > 1
    else root.parent / "p-adic-zeta-irrationality"
)
ctx.prec = 400
pi = arb.pi()
h = (i / "hybrid_arithmetic_holonomy.tex").read_text()
m = (root / "multiweight_arithmetic_holonomy_all_primes.tex").read_text()


def ball(v):
    q = F(v)
    return arb(q.numerator) / q.denominator


raw = next(i.glob("hy*output*")).read_text()
count = 0
seen = set()
for line in raw.splitlines():
    if not re.match(r"^\d+\s+\d+ ", line):
        continue
    p, s, xi, tau, Y = line.split()[:5]
    p, s = int(p), int(s)
    lo, hi = line.split("[")[-1].strip("]").split(", ")
    y, t = ball(Y), F(xi)
    C = 0
    for c in range(p, 1 // F(Y) + 1, p):
        if c * F(Y) >= 1:
            break
        x = c * y
        C += (
            4
            * pi
            * sum(gcd(c, j) == 1 for j in range(1, c + 1))
            / c**2
            * (x.acos() - x * (1 - x * x).sqrt())
        )
    I = 0
    for j in range(1, s + 2):
        if j * F(xi) <= s:
            I += (s + F(1, 2)) / j - t
        elif j * F(xi) < s + 1:
            I += (s + 1 - j * t) ** 2 / (2 * j)
    calc = 2 * (s * s * t - (s - 1) * (t - (p + 1) * t * t / 24) + s * I) / (s + 1) ** 2
    assert calc == F(tau)
    calc = ball(calc)
    v = s * (12 * arb(p).log() / (p - 1) - 2 * pi * y) - (s + 1) * calc - C
    assert ball(lo) < v < ball(hi)
    for tex in (h, m):
        row = "&".join(
            map(str, (p, s, xi, tau, Y, lo.split(".")[0] + "." + lo.split(".")[1][:12]))
        )
        assert row in tex.replace(" ", "").replace("$", ""), row
    seen.add((p, s))
    count += 1
assert count == 22
assert seen == {
    (p, s)
    for p, last in [(2, 29), (3, 11), (5, 5), (7, 3)]
    for s in range(3, last + 1, 2)
}
print("22 exact witness rows in each manuscript, all 60-place margins enclosed")
c = 0
levels = set()
for line in next(root.glob("all*output*")).read_text().splitlines():
    if not re.match(r"^\d+ +\d+ ", line):
        continue
    p, g, d, cap, irr, wx, lower, cut, cap2, wx2, lower2 = line.split()
    assert "&".join((p, g, d, cap, irr, "s\\le" + cut)) in m.replace("$", "")
    assert "&".join((p, d, str(int(cap) + 1), cap, wx, ">" + lower)) in m.replace(
        "$", ""
    )
    p, degree = int(p), int(d)
    levels.add(p)
    assert int(cap) + int(irr) == 1200 and int(cap2) + 1000 == (int(cut) - 1) // 2
    for k, end, worst, threshold in [
        (int(cap) + 1, 2401, int(wx), lower),
        (int(cap2) + 1, int(cut), int(wx2), lower2),
    ]:
        harmonic = 0
        j = 0
        best = None
        for x in range(2 * k + 1, end + 1, 2):
            a = x + k * k
            while (j + 1) * p < a:
                j += 1
                harmonic += arb(1) / j
            v = (
                (1 - arb(1) / a) * (12 * arb(p).log() / (p - 1) - 2 * pi / a)
                - 2 * pi * pi * harmonic / (p * a)
                - 2 * degree * ((x - 2 + x * arb(a).log()) / a + arb(x + 2) / a**2)
            )
            assert v > ball(threshold) > 0
            if best is not None:
                assert not v.overlaps(best[0])
            if best is None or v < best[0]:
                best = (v, x)
        assert best[1] == worst
        c += 1
assert c == 18 and levels == {11, 17, 19, 23, 29, 31, 37, 41, 43}
print("18 positive-genus bounds and minimizers independently verified")


# Check the combinatorial conversion of conditional indices to counts.
from packet_recheck import bounds

for p, b in bounds.items():
    assert b[0] == max(s for q, s in seen if q == p) + 2
    assert all(u < v for u, v in zip(b, b[1:]))
    cap = sum(u <= 2401 for u in b)
    cutoff = {2: 2013, 3: 2019, 5: 2029, 7: 2039}[p]
    assert (cutoff - 1) // 2 - sum(u <= cutoff for u in b) >= 1000
    assert f"{p}&{cap}&{1200 - cap}&s\\le{cutoff}" in m.replace("$", "")
assert (2279 - 1) // 2 - 139 == 1000 and 1200 - 139 == 1061
print("Genus-zero seeds and conditional counts agree")
