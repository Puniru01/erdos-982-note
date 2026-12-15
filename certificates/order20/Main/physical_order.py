"""Anchor the common physical length order at selected rows."""
from children import *
def physical_anchor(z,p,mode=''):
    # Every length l receives two coordinates at p. Low(l)=#p-radii < l,
    # High(l)=#p-radii <= l. Empty padding slots can be inserted strictly
    # between the chosen physical radii, also below min/above max as needed.
    # Each coordinate is continuous monotone with Low<=High<=Low+1.
    # For positive distance f=pq: High(f) is its padded rank, Low=High-1.
    n=z.n;k=z.b;P=z.P;add=z.add;gt=z.gt
    def upper(i,j,h):
        if h==0:return T
        if h>k:return -T
        if i==p:return z.ge(p,j,h)
        if j==p:return z.ge(p,i,h)
        return z.var('upper',p,min(i,j),max(i,j),h)
    def lower(i,j,h):
        if h==0:return T
        if h>k:return -T
        if i==p:return z.ge(p,j,h+1)
        if j==p:return z.ge(p,i,h+1)
        return z.var('lower',p,min(i,j),max(i,j),h)
    for i,j in combinations(P,2):
        if p in (i,j):continue
        for h in range(1,k+1):
            add(-upper(i,j,h),upper(i,j,h-1))
            if 'w' not in mode:
                add(-upper(i,j,h),lower(i,j,h-1))
                add(-lower(i,j,h),upper(i,j,h))
                add(-lower(i,j,h),lower(i,j,h-1))
    for i in P:
        if i==p:continue
        for j,l in permutations(arc(n,i),2):
            g=gt(i,j,l)
            for h in range(1,k+1):
                # ij<=il and ij>=t -> il>=t. Similar strict and mixed cases.
                add(g,-upper(i,j,h),upper(i,l,h))
                if 'w' not in mode:
                    add(g,-lower(i,j,h),lower(i,l,h))
                    add(-g,-upper(i,l,h),lower(i,j,h))
    z.end('physical-%s'%p)
def physical_cuts(z,cuts,mode=''):
    n=z.n;P=z.P;add=z.add;gt=z.gt
    for a,b in cuts:
        def above(i,j):
            if set((i,j))==set((a,b)):return -T
            if i==a:return gt(a,j,b)
            if i==b:return gt(b,j,a)
            if j==a:return gt(a,i,b)
            if j==b:return gt(b,i,a)
            return z.var('above',a,b,min(i,j),max(i,j))
        def below(i,j):
            if set((i,j))==set((a,b)):return -T
            if i==a:return gt(a,b,j)
            if i==b:return gt(b,a,j)
            if j==a:return gt(a,b,i)
            if j==b:return gt(b,a,i)
            return z.var('below',a,b,min(i,j),max(i,j))
        for i,j in combinations(P,2):
            if not (set((i,j))&{a,b}):add(-above(i,j),-below(i,j))
        for i,j,l in permutations(P,3):
            if i in (a,b):continue
            g=gt(i,j,l)
            add(g,-above(i,j),above(i,l))
            add(g,-below(i,l),below(i,j))
            add(-g,below(i,l),above(i,j))
    z.end('pivots')
def make7(partition='875',physical='b',**params):
    z=make6(partition=partition,**params)
    T=[0,int(partition[0]),sum(map(int,partition[:2]))]
    for h,p in zip('abc',T):
        if h in physical:physical_anchor(z,p,physical)
    if 's' in physical:physical_cuts(z,combinations(T,2),physical)
    if 'f' in physical:physical_cuts(z,[(p,(p+z.n//2)%z.n) for p in range(z.n//2)],physical)
    return z
if __name__=='__main__':
    params=json.loads(sys.argv[1])
    print('REQUEST',params,flush=True)
    z=make7(**params)
    r=bench(z,int(sys.argv[2]),sys.argv[3:])
