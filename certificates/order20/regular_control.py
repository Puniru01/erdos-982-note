"""Positive control for the extended model on a regular 20-gon.

Use the support data of E776-221 and the true budget of ten.
Give a complete Boolean assignment and check all the generated clauses.
The refinements of ties are witnesses for this test. They need not
describe a particular motion of a physical circle.
"""
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys

if not __debug__ or sys.version_info < (3, 11):
    raise SystemExit('Use Python 3.11+ with assertions enabled.')
sys.path.insert(0, str(Path(__file__).resolve().parent/'Main'))
from deletion_orders import make11


def require(x,*why):
    if not x: raise ValueError(why)


def audit(n,a):
    require((n,a)==(20,7), 'expected the 776 control')
    k=n//2
    P=tuple(range(n))
    T=(0,a,2*a)
    opts=dict(partition='776', n=n,b=k,
              kids='jhwd',relays='235a',bands='d',flags='zj',laws='Rt',
              close='tpo4',vector='d',run=True,depth='arcml',six='y',
              polygons='qpf',deleted='rd',physical='s')
    opts['order']=[2,2,1]
    z=make11(**opts)
    def length(p,x):
        return min((x-p)%n,(p-x)%n)
    def angle(u,p,v):
        # Units of pi/n. The arc not passing through p subtends this angle.
        return abs((u-p)%n-(v-p)%n)
    def arm(p,x,d):
        return tuple((p+d*j)%n for j in range(1,((x-p)*d)%n))
    def incident(p,x):
        d=1 if (x-p)%n<k else -1
        return arm(p,x,d)+(x,)
    def around(t):
        i=T.index(t)
        return T[(i+1)%3],T[(i+2)%3]
    def depth(t,x):
        # On a regular polygon the perpendicular coordinate toward the
        # opposite base increases as this circular distance decreases.
        v,w=around(t)
        twice_mid=2*v+(w-v)%n
        return (-min((2*x-twice_mid)%(2*n),(twice_mid-2*x)%(2*n)),-x)
    def high(t,x):
        return length(t,x)>=min(length(t,j) for j in around(t))
    def child(t):
        # Keep the other two contacts. Choose the lowest remaining site in
        # height order, using its label to break a tie.
        others=around(t)
        pick=min((x for x in P if x not in T),key=lambda x:depth(t,x))
        tri=tuple(sorted(others+(pick,)))
        require(max((y-x)%n for x,y in zip(tri,tri[1:]+tri[:1]))<k,'acute',t,tri)
        return tri
    for p in P:
        require({length(p,x) for x in P if p!=x}==set(range(1,k+1)),'row')
    require((a,a,n-2*a)==tuple(map(int,opts['partition'])) and n-2*a<a<k,'type')
    kids={t:child(t) for t in T}
    def mc(t,x):
        return (x==t,x in kids[t],x in T,tuple(-v for v in depth(t,x)))
    def value(key):
        tag,*s=key
        if tag=='true': return True
        if tag=='ge':
            p,x,r=s
            return length(p,x)>=r
        if tag in ('gt','eq'):
            p,x,y=s
            return (length(p,x)>length(p,y) if tag=='gt'
                    else length(p,x)==length(p,y))
        if tag=='mx':
            p,d,j,r=s
            return min(k,j)>=r
        if tag=='rec':
            p,x,d,weak=s
            return (x-p)*d%n<=k
        if tag in ('prev','next'):
            p,x=s
            return (x-p)%n>k if tag=='prev' else (x-p)%n<k
        if tag in ('mid','weak','Z'): return False
        if tag=='H': return True
        if tag=='N':
            p,x=s
            return (x-p)%n in (k,k+1)
        if tag=='ct':
            (row,p),j,m=s
            require(row=='rowfar','counter',key)
            return int(j>=n-1+k)>=m
        if tag in ('obtuse','acute'):
            return angle(*s)>k if tag=='obtuse' else angle(*s)<k
        if tag=='L':
            p,x=s
            return (x-p)%n<k
        if tag=='dot':
            u,v,w,x=s
            return (v-u)%n+(x-w)%n<k
        if tag=='more':
            x,y=s
            return (x in T,x)>(y in T,y)
        if tag in ('toward','dt'):
            x,y=s[-2:]
            return (y-x)%n<=k
        if tag=='block':
            u,v,x,y=s
            return all(angle(u,j,v)>k for j in (x,)+arm(x,y,1)+(y,))
        if tag=='high': return high(*s)
        if tag in ('small','near','good'): return False
        if tag=='allrel':
            t,v,x=s
            return all(length(x,p)<length(x,q) for p,q in combinations(incident(t,v),2)
                       if high(t,p))
        if tag=='depth-order':
            t,x,y=s
            return depth(t,x)<depth(t,y)
        if tag=='shallow':
            t,x=s
            v,w=around(t)
            if (x-t)%n>(v-t)%n: v,w=w,v
            return angle(w,v,x)<k
        if tag=='F':
            q,y,w=s
            return 3*angle(q,y,w)+angle(y,q,w)<2*n
        if tag=='six':
            q,y,w,d=s
            return any(length(q,x)>=length(q,y) and length(w,x)<=length(w,q)
                       for x in arm(q,y,d))
        if tag=='pt':
            q,y,r=s
            return any(angle(r,q,x)<=k and angle(q,x,y)<=k for x in arm(q,y,1))
        if tag=='child':
            t,tri=s
            return kids[t]==tri
        if tag=='caparc':
            chain,miss=s
            return all(angle(chain[0],x,chain[-1])>k for x in chain[1:-1])
        if tag=='dc':
            t,x=s
            return x in kids[t]
        if tag=='dw': return True
        if tag=='dm':
            t,x,y=s
            return mc(t,x)>mc(t,y)
        if tag in ('above','below'):
            i,j,x,y=s
            return (length(x,y)>length(i,j) if tag=='above'
                    else length(x,y)<length(i,j))
        raise ValueError(('unhandled flag',key))
    ids=[None]*(len(z.vars)+1)
    assignment=bytearray(len(ids))
    for key,index in z.vars.items():
        ids[index]=key
        assignment[index]=value(key)
    require(all(ids[1:]),'missing variables')
    for t,tri in kids.items():
        require(('child',t,tri) in z.vars,'missing selector',t,tri)
    for j,C in enumerate(z.cl,1):
        if not any(assignment[abs(x)]==(x>0) for x in C):
            raise ValueError(('unsatisfied clause',n,j,[(x>0,ids[abs(x)]) for x in C]))
    require(sha256(z.dimacs()).hexdigest()=='e021af3862312a8768c28f8fd450de8c657761b37c23ba566306db091427ce84', 'control formula')
    require(sha256(assignment[1:]).hexdigest()=='0480aba7971b71edf99be48bf1cd5019500c6f9d4692fec1836f8a3a4b660f0e', 'control assignment')
    print('Regular',n,'budget',k,'triple',T,'children',kids)
    print('CNF SHA256',sha256(z.dimacs()).hexdigest(),'witness SHA256',sha256(assignment[1:]).hexdigest())
    print('PASS',len(z.vars),'variables',len(z.cl),'clauses',flush=True)


if __name__=='__main__':
    audit(20,7)
