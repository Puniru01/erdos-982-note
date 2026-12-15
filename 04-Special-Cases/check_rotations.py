"""Exact scalar comparisons in Rotations.tex. Python 3.11+ with assertions."""
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Run without -O, -OO or PYTHONOPTIMIZE.")

checks = []


def bound(name, lower, upper, strict=True):
    assert not isinstance(lower, float) and not isinstance(upper, float)
    if strict:
        assert lower < upper, (name, lower, upper)
    else:
        assert lower <= upper, (name, lower, upper)
    checks.append((name, str(lower), "<" if strict else "<=", str(upper)))


bound("average to edit", Q(1, 12500 - 1), Q(1, 10000))
bound("short L coefficient", Q(200, 10000), 1)
bound("short period", (600 + Q(1043 * 200, 10000)) / 2 - 1, 520 - 199)
bound("comparison for exact symmetry", (Q(45, 2) + Q(7, 160000)) / 598 + Q(2, 1000), Q(1, 25))
z = Q(1, 25)
for L, d in [(520, 0), (1000, Q(2003, 10000))]:
    U = ((Q(45, 4) * (1+z) + Q(29, 400) + Q(15, 2) * d)
         / (Q(3, 5) * L - 2) + (1+z)/L)
    bound("U at L=" + str(L), U, Q(1, 25))
bound("slope", Q(45, 1240) + Q(1, 520), 1)
for e in [Q(1, 20), Q(1, 3)]:
    bound("dominant lower " + str(e), Q(1, 25), e*(1-2*e))
s0 = Q(3, 5) - Q(2, 520)
s1 = Q(3, 5) - Q(2, 1000)
bound("dominant exact", 37/s0 + 4, 520*Q(9, 10))
bound("dominant perturbed", (37/s1 + 4)*Q(10, 9), 74)
bound("dominant coefficient", Q(15, 2)/s1, 13)
bound("dominant defect", Q(13*2003, 10000*(1000-74)), Q(3, 1000))
bound("dominant retained", Q(3, 1000)/Q(299, 300)**2, Q(1, 250))
q = (1-Q(64, 250))/2
bound("subgroup", Q(8, 7), Q(3, 2)**3 * q)
bound("closure", Q(1, 250), q/2*(q-Q(1, 4)))
bound("one circle edits", Q(1, 10000) + Q(1, 300) + Q(4, 250), Q(1, 50))
bound("one circle size", Q(9, 10), Q(299, 300)*(1-Q(4, 250)))
bound("one circle relative", Q(1, 50), Q(9, 200))
for b in [Q(11, 25), Q(1, 2)]:
    bound("Z " + str(b), Q(1, 25)-b*(1-2*b), b-Q(9, 20))
corners = []
for b in [Q(9, 20), Q(1, 2)]:
    for w in [b/5, 4*b/5]:
        gap = b*(1-2*b) + w*(2*b-Q(1, 2)-w)
        bound("overlap gap " + str(b) + " " + str(w), Q(1, 25), gap, False)
        corners.append(gap)
assert corners == [Q(729, 10000), Q(297, 5000), Q(1, 25), Q(1, 25)]
bound("coset exception", Q(1, 2), Q(18, 5)*Q(9, 20)-Q(11, 10))
bound("offgrid derivative", 0, 1 - 6*Q(2, 15))
bound("offgrid threshold", Q(1, 25), Q(1, 20)*(1-3*Q(1, 20)))
bound("holes derivative", 0, Q(19, 20) - 4*Q(9, 40))
bound("holes threshold", Q(1, 25), Q(1, 20)*(Q(19, 20)-Q(2, 20)))
bound("offgrid pins", (1+Q(1, 10000))/2, Q(17, 20)-Q(6, 1043)-Q(4, 1043*100))
bound("two exact", 45/s0 + 5, 520*Q(17, 20))
bound("two perturbed", Q(15, 2)/s1, 17*(Q(17, 20)-(45/s1+5)/1000))
bound("two edits", Q(17*2003, 1000*10000), Q(1, 250))
bound("two relative", Q(1, 10000)+Q(2, 250), Q(19, 800))
bound("gamma coefficient", 2*(Q(1, 20)+Q(1, 500)), Q(1, 9))
bound("gamma squared", (Q(22, 7)/9)**2, Q(1, 8))
bound("cosine", Q(99, 100), 1-(Q(22, 7)/500)**2/2)
bound("secant", Q(16, 15), Q(11, 10))
bound("radius", Q(8, 15) + Q(1, 8), Q(2, 3))
bound("cosine difference", Q(2, 3)*Q(41, 10)/(2*Q(99, 100)**2), Q(3, 2))
bound("sine", Q(3, 2), 2*(1-Q(1, 48))**2)
bound("final loss", (Q(9, 40)+Q(15, 500))/Q(19, 20), Q(1, 3))
assert len(checks) == 43
for row in checks:
    print(*row)
print("verified exact rational inequalities", len(checks))
