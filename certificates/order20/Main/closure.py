"""Finite test of propagating orders and support-triangle deductions."""
from sun import *
def trans(z,t,flags):
    P=z.P;n=z.n;b=z.b;add=z.add;gt=z.gt;ge=z.ge
    if 't' in flags or 's' in flags:
        for p in (P if 't' in flags else t):
            r=arc(n,p)
            for a,c,d in permutations(r,3):
                x,y=gt(p,a,c),gt(p,c,d)
                # weak transitivity, then one mixed (two mixed rotations are identical)
                add(x,y,-gt(p,a,d))
                add(-x,-y,gt(p,a,d))
        z.end('closure')
    if 'd' in flags:
        distances(z)
    if 'e' in flags:
        def L(a,b,c,d):
            return z.var('len',min(a,b),max(a,b),min(c,d),max(c,d))
        # For a,b,c,d in order, any diagonal weakly dominated by a side forces the other diagonal greater
        # than the opposite side. They already share a vertex. Extra transitive clauses compare opposite edges.
        for a,b,c,d in combinations(P,4):
            for i,j in ((a,b),(a,c),(a,d)):
                k,l=sorted(set((a,b,c,d))-{i,j})
                x,y=L(i,j,k,l),L(k,l,i,j)
                add(-x,-y)
                for p,q in ((i,j),(j,i)):
                    for u,v in ((k,l),(l,k)):
                        # Bridge edges pq,pu,uv
                        m=gt(p,q,u);r=gt(p,u,q);s=gt(u,p,v);t0=gt(u,v,p)
                        add(-m,t0,x);add(r,-s,x);add(r,t0,-y)
                        add(-r,s,y);add(m,-t0,y);add(m,s,-x)
        z.end('global')
    if '4' in flags:compare4(z)
def pivots(z,t,flags):
    P=z.P;n=z.n;b=z.b;add=z.add;gt=z.gt;ge=z.ge
    for i,p in enumerate(t):
        a=t[(i+1)%3];c=t[(i+2)%3]
        # x in cap p,a. y in cap c,p. pa<=ac -> py>px or ay>ax.
        # x in cap p,a. y in cap a,c. pa<=pc -> py>px or ay>ax.
        for x in unroll(n,p,a):
            for y in unroll(n,c,p):
                add(gt(a,p,c),gt(p,y,x),gt(a,y,x))
            for y in unroll(n,a,c):
                add(gt(p,a,c),gt(p,y,x),gt(a,y,x))
            for y in (a,)+unroll(n,a,c)+(c,):
                for w in (c,)+unroll(n,c,p)+(p,):
                    # p..x..a..y..c..w..p, the corresponding contrapositive at the opposite contact c
                    add(gt(a,w,x),gt(p,y,x))
    z.end('contra')
    if 'o' in flags:
        for i,p in enumerate(t):
            a=t[(i+1)%3];c=t[(i+2)%3]
            seq=(p,)+unroll(n,p,a)+(a,)
            for u,x,v in combinations(seq,3):
                other=unroll(n,v,u)
                for j,y in enumerate(other):
                    for k,w in enumerate(other[j:],j):
                        # u..x..v..y..w..u. If uy<=ux and vw<=vx, then all angles at intervening y,..w obtuse
                        # and at most b-1 intervening sites.
                        until=z.var('block',u,v,y,w)
                        add(gt(u,y,x),gt(v,w,x),until)
                        if k-j>=b-1:add(-until)
                        elif j==k:add(-until,GEO(z,v,y,u))
                        else:
                            add(-until,z.var('block',u,v,other[j+1],w))
                            add(-until,z.var('block',u,v,y,other[k-1]))
        z.end('blocks')
def shorter(z,t,flags):
    # Enforce non-vacancy of all ranks differing below common top up to d-1
    P=z.P;n=z.n;b=z.b;add=z.add;gt=z.gt;ge=z.ge
    for p in P:
        r=arc(n,p)
        for h in range(1,b):
            occ=z.var('oc',p,h)
            slots=[]
            for x in r:
                s=z.var('sl',p,x,h);slots.append(s)
                z.equiv_and(s,[ge(p,x,h),-ge(p,x,h+1)])
                if h<b-1:add(-s,z.var('oc',p,h))
            add(-occ,*slots)
            if h>1:add(-occ,z.var('oc',p,h-1))
            if '1' in flags:
                # When some d_p below full b, use arbitrary strict flag from last occupied rank
                if h==1:
                    # Deleting missing first rank allowed only if d_p=1, excluded by physical considerations if support contact.
                    pass
    z.end('slots')
def make2(partition='875',close='tpo',**params):
    z=make(partition=partition,**params)
    t=[0,int(partition[0]),sum(map(int,partition[:2]))]
    trans(z,t,close)
    if 'p' in close:pivots(z,t,close)
    if 'u' in close:shorter(z,t,close)
    return z
if __name__=='__main__':
    params=json.loads(sys.argv[1]) if len(sys.argv)>1 else {}
    print('REQUEST',params,flush=True)
    z=make2(**params)
    r=bench(z,int(sys.argv[2]) if len(sys.argv)>2 else 100000,sys.argv[3:])
