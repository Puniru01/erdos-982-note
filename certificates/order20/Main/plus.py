"""Optional redundant implications and extra plane tests for the ordinal model."""
from order import *

def consequences(z):
    # If z earlier than q witnesses a failure on the arm at p, it witnesses strictly at earlier pins.
    add,R=z.add,z.rec
    for x,y in permutations(z.P,2):
        for d in (1,-1):
            a=unroll(z.n,x,y) if d==1 else unroll(z.n,y,x)[::-1]
            for u in a:
                add(-R(x,y,d,1),R(u,y,d))
                add(-z.far(x,y),R(u,y,d))
    z.end('column')

def triangles(z):
    # If |ij|≥|jk|≥|ki|, then |ij|≥|ki|. A cyclic chain forces ties.
    for i,j,k in permutations(z.P,3):
        z.add(z.gt(j,k,i),z.gt(k,i,j),-z.gt(i,k,j))
    z.end('triangles')

def degree3(z):
    # For fixed p in boundary order, a subinterval xy subtends >=60 degrees if xy is longest in pxy.
    # Three internally disjoint indices of that kind cannot belong to an open fan.
    for p in z.P:
        r=[(p+j+1)%z.n for j in range(z.n-1)]
        def seen(j,k):
            if k==0:return 1
            if k==3 or k>j:return -1
            return z.var('wedge',p,j,k)
        for j in range(len(r)):
            for k in (1,2):
                if j:z.add(-seen(j-1,k),seen(j,k))
            for i in range(j):
                for k in (1,2,3):
                    z.add(-seen(i,k-1),z.gt(r[i],p,r[j]),z.gt(r[j],p,r[i]),seen(j,k))
    z.end('wedge')

def ring(z):
    # The maximal fan at any vertex has turn <pi, so at most three disjoint
    # same-chain failure intervals with mutually disjoint interior turn supports.
    # A failure in either direction spanning a subarc forces >pi/2 of turn inside it.
    # Any collection of 4 such intervals can be cut just before its first endpoint.
    for base in z.P:
        n=z.n; r=[(base+j)%n for j in range(n+1)]
        def acc(j,k):
            if k==0:return T
            if k==4 or 2*k>j:return -T
            return z.var('acc',base,j,k)
        for j in range(1,n+1):
            for k in range(1,4):z.add(-acc(j-1,k),acc(j,k))
            for i in range(j-1):
                if j==n and i==0:continue
                for k in range(1,5):
                    for u,v,d in [(r[i],r[j],1),(r[j],r[i],-1)]:
                        z.add(-acc(i,k-1),z.rec(u,v,d),acc(j,k))
    z.end('turn')

def diameter(z,j):
    # 0j is a genuine diameter. Any edge tied for this must also be a row maximum
    # at both ends. Two disjoint genuine diameters must cross.
    n=z.n
    def top(i,q):
        if i==q:return -T
        return z.var('top',*sorted((i,q)))
    z.add(top(0,j))
    for a,b in combinations(z.P,2):
        z.add(-top(a,b),z.far(a,b))
        z.add(-top(a,b),z.far(b,a))
        for p,q in ((a,b),(b,a)):
            for x in z.P:
                if x!=p and x!=q:z.add(-top(p,q),-z.far(p,x),top(p,x))
    for a,b,c,d in combinations(z.P,4):
        z.add(-top(a,b),-top(c,d))
        z.add(-top(a,d),-top(b,c))
    z.end('diameter')

def fabricate(extra='ct',diam=None,**kwargs):
    z=build(**kwargs)
    if diam is not None:diameter(z,diam)
    if 'c' in extra:consequences(z)
    if 't' in extra:triangles(z)
    if 'w' in extra:degree3(z)
    if 'r' in extra:ring(z)
    return z

if __name__=='__main__':
    params=json.loads(sys.argv[1]) if len(sys.argv)>1 else {}
    z=fabricate(**params);data=z.dimacs()
    print('REQUEST',params,'parts',z.parts,'bytes',len(data),'sha',sha(data),flush=True)
    r,t=solve(data,int(sys.argv[2]) if len(sys.argv)>2 else 10,False,sys.argv[3:])
    print('code',r.returncode,'time',round(t,3),r.stderr[:200],r.stdout[:100])
    if r.returncode==10:print('\n'.join(' '.join(map(str,line)) for line in model(z,r.stdout)))
