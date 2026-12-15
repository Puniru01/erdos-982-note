"""Angular restrictions using four and five vertices and single-obstruction thresholds."""
from six import *
def polygon_angles(z,modes):
    n=z.n;P=z.P;add=z.add
    def obt(i,p,j):return GEO(z,i,p,j)
    def ac(i,p,j):return z.var('acute',i,p,j)
    if 'q' in modes:
        for i,j,k,l in combinations(P,4):
            angles=((l,i,j),(i,j,k),(j,k,l),(k,l,i))
            add(*(-ac(*a) for a in angles))
            for a in angles:
                add(-ac(*a),*(obt(*c) for c in angles if c!=a))
    if 'p' in modes:
        # A convex pentagon cannot have four nonobtuse corners.
        # There exist q,x,y,z,r in order with all except y nonobtuse
        # iff both sides hold at one q,y,r.
        for q in P:
            r0=arc(n,q)
            for i,y in enumerate(r0[1:-2],1):
                for r in r0[i+2:]:
                    g=z.var('pt',q,y,r)
                    for x in r0[:i]:add(obt(r,q,x),obt(q,x,y),g)
                    for p in unroll(n,y,r):add(obt(y,p,r),obt(p,r,q),-g)
    if 'f' in modes:
        # F(q,y,z)>0 if a blocking witness exists. Propagate to
        # all q' earlier from z and to all y' with both radii larger.
        def F(q,y,s):return z.var('F',q,y,s)
        for q,y,s in permutations(P,3):
            f=F(q,y,s);d=1 if (y-q)%n<(s-q)%n else -1
            def ob(a,b,c):return obt(a,b,c) if d==1 else obt(c,b,a)
            add(ob(q,y,s),f)
            add(-z.var('six',q,y,s,d),f)
            if (q-d)%n!=s:add(-f,F((q-d)%n,y,s))
            for w in P:
                if w not in (q,y,s):add(-f,z.gt(q,y,w),z.gt(s,y,w),F(q,w,s))
        for q in P:
            for y,s,r in combinations(arc(n,q),3):
                add(-F(q,y,s),-F(r,s,y),z.gt(q,s,r),z.gt(r,y,q))
    z.end('angular')
def make10(partition='875',polygons='qp',**params):
    z=make9(partition=partition,**params)
    if polygons:polygon_angles(z,polygons)
    return z
if __name__=='__main__':
    params=json.loads(sys.argv[1])
    print('REQUEST',params,flush=True)
    z=make10(**params)
    r=bench(z,int(sys.argv[2]),sys.argv[3:])
