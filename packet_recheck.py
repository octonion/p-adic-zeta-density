# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Independent reconstruction of the finite genus-zero inequalities only."""

from fractions import Fraction as F
from flint import arb, ctx

ctx.prec = 192
S = 10**22
U = 10**14
bounds = {
    2: [31, 105, 261, 553, 1069, 1937, 2403],
    3: [13, 39, 87, 169, 303, 513, 831, 1301, 1983, 2403],
    5: [7, 15, 29, 51, 81, 127, 189, 275, 391, 547, 751, 1019, 1365, 1809, 2373, 2403],
    7: [
        5,
        9,
        15,
        25,
        39,
        57,
        81,
        111,
        153,
        205,
        271,
        355,
        459,
        589,
        749,
        945,
        1185,
        1477,
        1829,
        2255,
        2403,
    ],
}
# Fixed rational witnesses (xi, Y), both with denominator U, indexed by (p, k).
pairs = {
    (2, 2): (120148673178301, 475059157344),
    (2, 3): (129752316892746, 161167184119),
    (2, 4): (136313885732716, 67154310226),
    (2, 5): (141284061780107, 31562862022),
    (2, 6): (145164680770404, 16100668673),
    (2, 7): (138233920041785, 10014457610),
    (3, 2): (122439660795817, 954194091947),
    (3, 3): (131732572972123, 348489774345),
    (3, 4): (138077902514215, 156045361020),
    (3, 5): (143052102096635, 78405341393),
    (3, 6): (146915880197321, 42555447123),
    (3, 7): (150027036870142, 24448006062),
    (3, 8): (152637562938753, 14673137231),
    (3, 9): (154878307065655, 9117143725),
    (3, 10): (147105890826515, 6249543790),
    (5, 2): (122173913043434, 1582864373058),
    (5, 3): (133561643835583, 647391862017),
    (5, 4): (140044742729287, 318299798578),
    (5, 5): (144114718183619, 175910843902),
    (5, 6): (148985629754816, 103353188814),
    (5, 7): (151653919228329, 64046698224),
    (5, 8): (154413290279217, 41230557243),
    (5, 9): (156598320465173, 27369120618),
    (5, 10): (158661703718781, 18614718938),
    (5, 11): (160230756740748, 12934179581),
    (5, 12): (161789676248236, 9146856937),
    (5, 13): (163086081578240, 6569890917),
    (5, 14): (164264829397280, 4783733183),
    (5, 15): (165299732399899, 3526199080),
    (5, 16): (146587828683278, 2784864813),
    (7, 2): (115936254980079, 1978993742782),
    (7, 3): (129065743944602, 882782559763),
    (7, 4): (138852097130211, 458936150247),
    (7, 5): (144829030006940, 262542395509),
    (7, 6): (147887323943632, 161262351301),
    (7, 7): (150999333777463, 104229911998),
    (7, 8): (153277130341348, 70232924223),
    (7, 9): (157016914835276, 48424828580),
    (7, 10): (158741603224325, 34201535397),
    (7, 11): (160475393288834, 24636594885),
    (7, 12): (162163446035174, 18031401234),
    (7, 13): (163474178027082, 13389250916),
    (7, 14): (164783976907029, 10064579835),
    (7, 15): (165886500305123, 7649183619),
    (7, 16): (166876289929314, 5871438372),
    (7, 17): (167843723009992, 4546426744),
    (7, 18): (168728456556073, 3548345513),
    (7, 19): (169462138332028, 2789912248),
    (7, 20): (170245540455016, 2208034523),
    (7, 21): (157998600136898, 1806526665),
}


def require(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


def ceiling(a, b):
    return -(-a // b)


def lower(x):
    # Fail closed if the ball does not determine the floor uniquely.
    return int((x * S).floor().unique_fmpz())


def analytic(p, L, R):
    # S * (Lambda lower bound, collision upper bound, J lower bound).
    pi = arb.pi()
    Y = arb(R) / U
    width = 12 * arb(p).log() / (p - 1) - 2 * pi * Y
    collision = arb(0)
    for c in range(p, (U - 1) // R + 1, p):
        v = c * Y
        collision += (v.acos() - v * (1 - v * v).sqrt()) * phi[c] / (c * c)
    t = F(L, S)
    J = t - (p + 1) * t * t / 24 if (p + 1) * t <= 12 else F(6, p + 1)
    return lower(width), -lower(-4 * pi * collision), int(S * J)


def stage(p, k, a, limit):
    X, R = pairs[p, k]
    L = X * (S // U)
    require(0 < p * R < U and S < L < (sum(a) + a[-1] + 3) * S)
    width, cost, J = analytic(p, L, R)
    # Cache the terms of m * margin that depend only on m in this stage.
    cache = {}
    count, worst = 0, None
    for x in range(a[-1] + 2, limit, 2):
        m = 1 + sum(a) + x
        Q = sum(y * y for y in a) + x * x
        # Start at all lower bounds. Raise the rightmost nonsaturated
        # entry by two at each step. A final sentinel visits the last sum.
        for j in range(k - 2, -2, -1):
            steps = range(a[j], x - 2 * (k - 1 - j), 2) if j >= 0 else (0,)
            for old in steps:
                if m not in cache:
                    K = (m - 1) * S // L
                    residual = max(0, m * S - (K + 1) * L)
                    twice_I = (
                        (2 * m - 1) * H[K]
                        - 2 * K * L
                        + ceiling(residual**2, (K + 1) * S)
                    )
                    base = m * ((m - 1) * width - cost) + 2 * (m - 1 - k) * J
                    cache[m] = base, twice_I
                base, twice_I = cache[m]
                margin = (base - 2 * Q * L - x * twice_I) // m
                if worst is None or margin < worst[0]:
                    worst = (margin, x, m)
                count += 1
                Q += 4 * (old + 1)
                m += 2
        require(m - 2 == 1 + k * x - k * (k - 1))
    value, x, m = worst
    print(p, k, limit, count, x, m, f"{value // S}.{value % S // 10**10:012d}")
    require(value > 0)
    return count, value


def check13():
    m = 19881
    require(H[m - 1] * 1000 < 10579 * S)
    require(F(4802 * 10579, 1000 * m) < F(255523, 100000))
    require(arb(13).log() > arb(25649) / 10000 and arb.pi() < arb(22) / 7)
    require(arb(m).log() < 10)
    width = (1 - F(1, m)) * (F(25649, 10000) - F(44, 7 * m))
    require(width - 2 * F(22, 7) ** 2 * 11 / (13 * m) > F(256361, 100000))
    require(256361 - 255523 > 800)
    print("13 normalized margin > 0.008")


if __name__ == "__main__":
    phi = list(range(1 + max((U - 1) // r for _, r in pairs.values())))
    for c in range(2, len(phi)):
        if phi[c] == c:
            for t in range(c, len(phi), c):
                phi[t] -= phi[t] // c
    H = [0]
    for j in range(1, 1 + 21 * 2401):
        H.append(H[-1] + ceiling(S, j))
    print("p k next_bound states worst_x worst_m lower_margin")
    total = 0
    for p, expected, threshold in [
        (2, 2591454, 2507569047577),
        (3, 4136947, 2005014256508),
        (5, 6889305, 687480581811),
        (7, 9493807, 388266442986),
    ]:
        b = bounds[p]
        require(b[-1] == 2403 and all(x % 2 == 1 for x in b))
        results = [stage(p, k, b[: k - 1], b[k - 1]) for k in range(2, len(b) + 1)]
        require(sum(n for n, _ in results) == expected)
        require(min(v for _, v in results) * 10**12 > threshold * S)
        total += expected
    require(total == 23111513)
    check13()
    print("PASS", total, "aggregate states, conditional numerical test only")
