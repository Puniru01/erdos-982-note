"""A smaller encoding of consequences of the height theorem, with Boolean order."""
from deep import *

def dominance(z):
    # Suppose W..V is weakly dominated at both ends. If p..q in that arc (forward)
    # fails its record at q from p, all sites p<y<=q are strictly further from W than p.
    n=z.n;add=z.add
    def cap(w,q,d):return z.var('chain',w,q,d)
    def hold(w,p,q,d):return z.var('hold',w,p,q,d)
    for w in z.P:
        for d in (1,-1):
            arm=[(w+d*k)%n for k in range(n)]
            for j in range(2,n-1):
                v=arm[j+1]
                q=arm[j]
                c=cap(w,q,d)
                add(-z.rec(w,v,d,1),-z.rec(v,w,-d,1),c)
                if j>=3:add(-c,cap(w,arm[j-1],d))
                for k in range(1,j):
                    p=arm[k]
                    g=hold(w,p,q,d)
                    add(-c,z.rec(p,q,d),g)
                    add(-g,z.gt(w,q,p))
                    if k<j-1:add(-g,hold(w,p,arm[j-1],d))
    z.end('dominance')

def prefix_peak(z):
    # All failure intervals inside the same weakly dominated chain must have a common
    # strictly interior point, because each such interval uses more than pi/2 of turn.
    # Track a possible left-side failure, then require right-side records thereafter.
    add=z.add
    n=z.n
    def some(w,q):return z.var('anyfailure',w,q)
    for a in z.P:
        arm=[(a+k)%n for k in range(n)]
        for k in range(2,n-1):
            q=arm[k]
            p=arm[k-1]
            for r in arm[:k-1]:
                add(z.rec(r,q,1),some(a,q))
                add(z.rec(q,r,-1),some(a,q))
            if k>2:add(-some(a,p),some(a,q))
            if k<=n-3:
                for v in arm[k+2:]:
                    add(-z.rec(a,v,1,1),-z.rec(v,a,-1,1),-some(a,q),-some(q,v))
    z.end('commonpeak')

def slots(z):
    # Place all unused slots at the second highest end: 1,..,d-1,b.
    add=z.add
    for i in z.P:
        def slot(j,r):return z.var('slot',i,j,r)
        def occ(r):return z.var('occ',i,r)
        for r in range(1,z.b):
            for j in z.P:
                if i==j:continue
                x=slot(j,r)
                z.equiv_and(x,[z.ge(i,j,r),-z.ge(i,j,r+1)])
                add(-x,occ(r))
            add(-occ(r),*(slot(j,r) for j in z.P if i!=j))
            if r>1:add(-occ(r),occ(r-1))
    z.end('slots')

def generate(ops='h',**args):
    z=stronger(**args)
    if 'h' in ops:dominance(z)
    if 'p' in ops:prefix_peak(z)
    if 's' in ops:slots(z)
    return z
if __name__=='__main__':
    params=json.loads(sys.argv[1]) if len(sys.argv)>1 else {}
    z=generate(**params);data=z.dimacs()
    print('REQUEST',params,'parts',z.parts,'bytes',len(data),'sha',sha(data),flush=True)
    r,t=solve(data,int(sys.argv[2]) if len(sys.argv)>2 else 10,False,sys.argv[3:])
    print('code',r.returncode,'time',round(t,3),r.stderr[:200],r.stdout[:100])
    if r.returncode==10:print('\n'.join(' '.join(map(str,line)) for line in model(z,r.stdout)))
