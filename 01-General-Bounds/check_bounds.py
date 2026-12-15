"""Independent rational checks for the affine proof. No geometric assumptions are tested."""
from fractions import Fraction as F
from itertools import combinations
if not __debug__:
    raise SystemExit("Run without -O, -OO or PYTHONOPTIMIZE.")


def rational(value):
    return str(value)


# For each composition into level sizes, check the endpoint count, indicator
# and the forward and backward weights actually used by the affine proof.
count = 0
for n in range(4, 15):
    for mask in range(1 << (n-2)):
        cuts = [0]+[j for j in range(1, n-1) if (mask >> (j-1)) & 1]+[n-1]
        row = "".join("U" if j-i == 1 else "AB"+"M"*(j-i-2)
                      for i,j in zip(cuts, cuts[1:]))
        for h in range(1, n//2+1):
            count += 1
            R = sum(i<h for i in cuts[:-1])
            N = row[:h+1].count("M")-row[:h-1].count("U")
            assert 2*R == h + row[:h].count("U") - row[:h].count("M") + (row[h-1]=="A")
            assert 2*R <= h+1-N
            weights = sum((j-i>1 and i<h) * (
                max(1, min(h,j)-i-1)+(2<=h-i<j-i)+max(0,min(h,j)-i-1))
                for i,j in zip(cuts, cuts[1:]))
            assert weights == h-row[:h].count("U")+row[:h+1].count("M")
assert count == 51880
print("decorated prefixes checked", count)

# In the finite branch the weaker quadratic inequality is already enough.
def margin(n):
    return -F(".0075")*n*n + F("1.25")*n-2
assert min(margin(n) for n in range(6,100)) > 0
print("finite endpoints",margin(6),margin(99))

# A convex ratio is bounded by its secant.
for w in (F(".24"),F(".38")):
    ratio = (F(".0075")+(w-F(".25"))**2)/(6*w)
    line = F(".0054")+F(".04")*(w-F(".24"))
    print("ratio", w, ratio, "upper",line)
    assert ratio<=line<=F(".011")
assert F(".875")-F(1,400)>F(".87")
assert 3*F(".051")**2>F(".0076")
assert 1-F(".41")-F("1.5")*F(".24")-2*F(".0054") >= F(".219")
assert (F(".18")-F(".0054"))/2 >= F(".087")
assert F(1,4)+F(".04")/2==F(".27")

# Assemble the lower envelope from all pairwise intersections including zero.
# Return areas by exact trapezoids. For x<=.021 all lines are nonnegative.
q0,q1,q2=F(0),F(".021"),F(".051")
Z=F(".138")
def lines(x):
    return [(F(".219"),F("-1.58")),
            (F(".18")-2*x,-1),
            (F(".087")-x/2,F("-.27"))]
def lower_area(x):
    rows=lines(x)
    pts={F(0),Z}
    for (a,b),(c,d) in combinations(rows+[(0,0)],2):
        z=F(c-a,b-d)
        if 0<z<Z:
            pts.add(z)
    def h(z):
        return max(0,min(a+b*z for a,b in rows))
    p=sorted(pts)
    return sum((h(u)+h(v))*(v-u)/2 for u,v in zip(p,p[1:]))

assert min(a+b*Z for a,b in lines(q1))>=0
for x in (q0,q1):
    area=lower_area(x)
    assert area>F(".0085")-F(".076")*x
    print("concave chord endpoint", x, rational(area))
lo=F(".0085")-F(".076")**2/12
print("first strict bound",rational(lo))
assert lo>F(".008")

# On the second range the signs needed to identify the pieces are affine.
def split(x):
    (a,b),(c,d),(e,f)=lines(x)
    return (c-e)/(f-d)
for x in (q1,q2):
    (a,b),(c,d),(e,f)=lines(x)
    assert a>=c and a+b*Z>=c+d*Z
    assert 0<split(x)<c<=Z and d==-1
    print("second segment",x,"split",split(x),"stop",c)

# Recover the quadratic independently using exact areas at three interior x's.
h=F(".01")
def g(x):
    return lower_area(x)+3*x*x
A=(g(q1+2*h)-2*g(q1+h)+g(q1))/(2*h*h)
B=(g(q1+h)-g(q1))/h-A*(2*q1+h)
X=-B/(2*A)
assert q1<X<q2 and A>0
print("quadratic",A,B,"minimizer",X,"value",rational(g(X)))
assert g(X)==F(41481,5050000)>F(".008")
assert 2*F(".087") < F(".87") and F(".008")>F(".0076")
# The four evaluations of 2 B_T are quadratic in q. Check three
# consecutive legal q's for each residue to fix the whole polynomial.
for r, sigma in enumerate([0,-1,4,-1]):
    for q in [2,3,4]:
        n = 4*q+r
        T = (n-1)//4
        v = n*(2*n-1-T) - 2*((n-2*T-1)**2//4)
        assert 8*v == 13*n*n-4*n+sigma
print("four residue polynomials checked")
print("rational checks passed")
