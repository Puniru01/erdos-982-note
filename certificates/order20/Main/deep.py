"""Independent stronger ordinal necessary conditions. Exploratory."""
from plus import *
def orientations(z,level=1):
    # True U(w,p,q,v) means theta_pq<theta_wv on this cyclic lift, or arbitrated tie.
    # Arbitrary total order breaks a tie between parallel lines.
    def U(w,p,q,v):
        if w<q:return z.var('angle',w,p,q,v)
        return -z.var('angle',q,v,w,p)
    n=z.n
    for a in combinations(z.P,4):
        for k in range(4):
            w,p,q,v=a[k:]+a[:k]
            u=U(w,p,q,v)
            # Moving w forward or q backward strictly favours this assertion.
            # Two companion implications follow by reversing a rolled comparison.
            if (w+1)%n!=p:z.add(-u,U((w+1)%n,p,q,v))
            if (q-1)%n!=p:z.add(-u,U(w,p,(q-1)%n,v))
            for r in unroll(n,p,q):
                # if pr>=pq and wr<=wv, then theta_pq<theta_wv.
                z.add(z.gt(p,q,r),z.gt(w,r,v),u)
                # mirror
                z.add(z.gt(q,p,r),z.gt(v,r,w),-u)
    z.end('slopes')

def cap(z,b,peak=(),strong=False):
    n=z.n
    # A diameter cap. The chain divides at any highest vertex into two acute subchains.
    # If either directed record fails, a highest vertex must be strictly internal.
    for side,(a,d) in enumerate([(0,b),(b,0)]):
        arc=unroll(n,a,d)
        if not arc:continue
        flag=[z.var('peak',a,i) for i in arc]
        if peak and peak[side] is not None:z.add(z.var('peak',a,peak[side]))
        z.add(*flag)
        for f,g in combinations(flag,2):z.add(-f,-g)
        for i,j in combinations((a,)+arc+(d,),2):
            if (j-i)%n<2:continue
            middle=unroll(n,i,j)
            for p in arc:
                if p not in middle:
                    z.add(-z.var('peak',a,p),z.rec(i,j,1))
                    z.add(-z.var('peak',a,p),z.rec(j,i,-1))
    z.end('caps')

def compare4(z):
    # A strict cycle of lengths is impossible, including alternating weak/strict.
    for i,j,k,l in permutations(z.P,4):
        z.add(z.gt(j,k,i),z.gt(k,l,j),z.gt(l,i,k),-z.gt(i,l,j))
    z.end('cycle4')

def distances(z):
    # Compare any two edges separated by a single interposed edge.
    def gt(i,j,k,l):
        return z.var('len',min(i,j),max(i,j),min(k,l),max(k,l))
    for i,j,k,l in permutations(z.P,4):
        # ij > jk >= kl, or ij >= jk > kl imply ij > kl.
        x=gt(i,j,k,l);y=gt(k,l,i,j)
        z.add(-z.gt(j,i,k),z.gt(k,l,j),x)
        z.add(z.gt(j,k,i),-z.gt(k,j,l),x)
        z.add(z.gt(j,k,i),z.gt(k,l,j),-y)
        if i<j and k<l and i<k:z.add(-x,-y)
    z.end('lengths')

def stronger(actions='ap',diam=None,peak=(),**params):
    z=fabricate(diam=diam,**params)
    if 'p' in actions and diam is not None:cap(z,diam,peak)
    if 'a' in actions:orientations(z)
    if '4' in actions:compare4(z)
    if 'd' in actions:distances(z)
    return z

if __name__=='__main__':
    params=json.loads(sys.argv[1]) if len(sys.argv)>1 else {}
    z=stronger(**params);data=z.dimacs()
    print('REQUEST',params,'parts',z.parts,'bytes',len(data),'sha',sha(data),flush=True)
    r,t=solve(data,int(sys.argv[2]) if len(sys.argv)>2 else 10,False,sys.argv[3:])
    print('code',r.returncode,'time',round(t,3),r.stderr[:200],r.stdout[:100])
    if r.returncode==10:print('\n'.join(' '.join(map(str,line)) for line in model(z,r.stdout)))
