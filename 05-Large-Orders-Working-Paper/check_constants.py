"""Selected integer and rational calculations in LargeOrders.tex.

Run python -B check_constants.py with Python 3.11 or newer.
This checks numerical implications given the estimates in the paper.
It does not test their geometric or analytic hypotheses.
"""

from fractions import Fraction as Q
from math import comb
from pathlib import Path

passed = []


def check(name, cond):
    if name in passed or not cond:
        raise ArithmeticError(name)
    passed.append(name)


def power(a):
    return Q(1, 10**a)


# Match the crucial constants to the TeX file distributed with this script.
text = Path(__file__).with_name("LargeOrders.tex").read_text(encoding="utf-8")
check('inverse exponent in statement',
      r'10^{502000000}\delta^{-192018}' in text)
check('matching parameters in statement',
      r'n\ge10^{1200}' in text and r'\eta\le10^{-110}' in text)
check('choice of density', r'\delta=10^{-112}' in text)

# If g=3u+r >= 3, then u>=1 and 3u+r <= (3+r)u <= 5u.
check('mass L3 at most 5M', all(3+r <= 5 for r in range(3)))
# 2-g+(g-2)_+ equals the singleton indicator. This expression is
# affine on g>=3, so the two evaluations at 3 and 4 suffice there.
check('layer identity', all(2-g+max(g-2,0)==int(g==1) for g in (1,2,3,4)))

# Multiple layers and descent.
check('six degree cuts',2**(94*2**6)<10**2000)
check('density costs',2**(88+sum(6+188*2**j for j in range(6)))<10**4000)
check('density squared twice',4*4000==16000)
check('terminal curve exponents',10**6*(2*10**15)**6<=10**105 and 14+6*8==62)
check('family cost',105+62*2000+6*16000<=500000 and 6*4==24)
check('anchor extraction',Q(1,128*10**16)-Q(4,10**22)>power(20))
check('record exponent',6*16+1+3+12+12==124)
check('rich rotation exponent',2+192*125==24002 and 2+8*24002==192018)
check('rich rotation constant',2**100<10**31 and 704+501000*125+Q(31,100)*(125+24002)<62640000 and 6+8*62640000<502000000)

# The strict order cutoff. No integer of size 10^523506016 is constructed.
K=502000000+192018*112
check('strict exponent in final manuscript',K==523506016 and text.count(r'10^{523506016}')>=4)
check('cutoff implies inverse size',K>1200>112)
check('match defect',2*power(1200)+10*power(112)<power(110))
check('protect applies',power(110)<power(12))

# Protection constants without a floating-point evaluation of pi. Use pi < 22/7.
pi_upper=Q(22,7)
q=Q(501,10**6);tau=Q(7,1000);w=2*tau+2000*power(10);u=w+2*q
check('quantile ceiling',Q(1,2000)+power(10)<q)
check('two quantile errors',u<Q(151,10**4) and w<Q(141,10**4))
check('tail mass',(2*power(4)+power(10))/Q(99,100)<Q(21,10**5))
check('two strip masses',Q(993,1000)>4*Q(22,100)+6*u+w)
check('strip contradiction',Q(22,400)-3*Q(151,10**4)**2/(4*Q(44,100))>Q(54,1000) and 2*u+2*q+2*tau+2*power(10)/Q(44,100)<Q(46,1000))
check('remaining disk mass',1-Q(21,10**5)-Q(67,10**4)-2*q>Q(99,100))
check('suffix and integer rounding',2+60*pi_upper<191 and Q(67,10**4)/191>3*power(5) and (3*power(5))**2/4-power(20)>power(10))
check('mark choice',(Q(99,100)-Q(1,10))/4>Q(1,5))
check('annular loss',power(10)/5-5*power(12)>power(11))
check('sites in bin',1+6*pi_upper*10**4<2*10**5 and power(11)/(2*10**5)>power(17))
check('gauge margins',602*5<5000 and 5*power(6)<Q(1,120))
check('local defect',power(110)/(power(17)**2)==power(76)<power(75))
check('circle proportion',Q(48,100)*power(17)>=power(18))
check('incidence contribution',14*85<=1200 and power(110)+13*power(85)<power(76)==power(40)*power(18)**2)

# Local arrays. Independent checks of the closing margins.
T=10**61;U=10**50;A=3*power(67);R=38*A+power(68)
check('ordered windows',9<19*(Q(49,100)-5*power(75)) and 2000-(5+3+1)*18>=1500)
check('prefix dimensions',17*18//2==153 and 2*17-2==32)
W=sum(comb(350,j) for j in range(33))
check('prefix and group count',W<2*10**47 and (R+Q(4,U))*W<power(2))
check('sufficient starts',Q(498,1000)-1000*U*R-Q(153,350)>Q(5,100))
check('array stride',350**18<T and 4**18*U<=T and 400>18**2)
check('circle propagation',Q(49,100)-2*power(67)-2*T*A>Q(48,100))

# Circle projection, mixed incidences, edit inequalities.
check('rectangle constant',(137-Q(297,5))**4>(Q(103,25))**4*Q(99,2)**3)
check('last Cauchy step',16+137*6**12<144*6**12)
check('grid phase count',8*34**2*4+1<10**5)
check('template order',Q(1,2)*(1-power(6))>Q(49,100))
check('template edits',32*power(6)*12<Q(49,100))
check('one orbit angular bound',Q(3,8)/Q(86,100)<Q(9,20) and Q(9,8)*(1-Q(3,16)*Q(3,10))>1)
check('two orbit denominator',1+2*Q(24,25)-Q(25,24)>Q(15,8))
check('two orbit angles',(3+Q(16,15))*Q(6,5)/(2*Q(24,25)**2)<Q(27,10) and Q(25,8)*(1-Q(25,48)*Q(7,100))>3)
def loss(d,e,k):return d*(d+1)+e*(e-1)+k*e*(d+1)
check('maxima of small edited two-orbit cases',[max(loss(d,D-d,10) for d in range(D+1)) for D in (1,2,3)]==[10,22,44])
check('odd and even D exceptions',
      all(loss(d,D-d,10)<(12*D-d)*((D+1)//2) for D in (1,2,3) for d in range(D+1)) and
      all(loss(d,D-d,6)<(12*D-d)*(D//2) for D in (2,3) for d in range(D+1)))
check('one orbit, D>=4',2*4+5<11*Q(3,2) and 2<Q(11,2))
check('two orbits, D>=4',3*4+9<11*Q(4,2) and 3<Q(11,2))
check('strict sum margins',Q(29,8)*2>Q(9,2) and Q(43,16)>Q(5,2) and Q(21,2)>Q(17,2))
# In the formula for the two equality radii substitute c=cos(pi/h).
# The residuals at c and 1 are c^2-1 and 2(1-c) in both cases.
# Identity tests by interpolation at three arguments for quadratics.
for name,F in [('even',lambda c,r:3*r*r-2*c*r-1),('odd',lambda c,r:(1+r)**2-2-2*c)]:
    check(name+' orbit boundary polynomials',
          all(F(c,c)==c*c-1 and F(c,1)==2*(1-c) for c in (0,1,2)))
# The displayed loss bound is a polynomial identity in m,d,e of
# separate degrees at most two. Test it on an unisolvent grid.
def loss_identity(m,d,e,k,K):
    n=m-d+e; D=d+e
    from_count=Q(m*(m-1)-d*m-n*(n-1),2)+e*(m-d)-loss(d,e,K)+Q(e*(m-d),k)
    formula=m*(Q(d,2)+Q(e,k))-Q(3,2)*D**2+(3-K-Q(1,k))*d*e-Q(3,2)*d+(Q(3,2)-K)*e
    return from_count==formula
for k,K0 in ((2,6),(4,10)):
    check('loss identity k='+str(k),all(loss_identity(m,d,e,k,K0) for m in range(3) for d in range(3) for e in range(3)))

print("PASS", len(passed), "parameter and arithmetic checks")
print("Strict threshold exponent", K)
print("No verification of the mathematical deductions is implied.")
