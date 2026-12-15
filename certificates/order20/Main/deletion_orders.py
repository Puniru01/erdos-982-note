"""Necessary angular and radial information shared among deletion choices."""
from turns import *
from physical_order import physical_cuts, physical_anchor
def deleted_orders(z,Q,modes='rd'):
    P=z.P;n=z.n;add=z.add;gt=z.gt;R=z.rec
    lists={d:[] for d in Q}
    for key,t in tuple(z.vars.items()):
        if key[0]=='child':lists[key[1]].append((t,key[2]))
    def order(tag,x,y,*d):
        assert x!=y
        if x<y:return z.var(tag,*d,x,y)
        return -z.var(tag,*d,y,x)
    def more(x,y):return order('more',x,y)
    def toward(x,y):return order('toward',x,y)
    for h,d in enumerate(Q):
        A,B=Q[(h+1)%3],Q[(h+2)%3]
        U,V=caparm(z,Q,d,A),caparm(z,Q,d,B)
        def dm(x,y):return order('dm',x,y,d)
        def dt(x,y):return order('dt',x,y,d)
        def contact(y):return z.var('dc',d,y) if y!=d else -T
        def bef(x,y):return order('depth-order',x,y,d)
        winner=z.var('dw',d)
        z.equiv_and(winner,[contact(A),contact(B)])
        for x in P:
            if x==d:continue
            q=contact(x)
            # An absent vertex can itself serve as an observer.
            add(-q,-weak(z,d,x));add(-q,R(d,x),R(d,x,-1))
            z.equiv_and(-q,[-v for v,S in lists[d] if x in S])
        if 'r' not in modes:continue
        for v,S in lists[d]:
            for a,b in zip(S,S[1:]+S[:1]):
                add(-v,dt(a,b))
        for a,b,c in combinations(P,3):
            add(dm(a,b),dm(b,c),dm(c,a));add(dm(b,a),dm(c,b),dm(a,c))
        for x in P:
            if x==d:continue
            add(dm(d,x))
            for y in P:
                if x!=y and y!=d:add(-contact(x),contact(y),dm(x,y))
        for p in P:
            r=arc(n,p);add(dt(p,r[0]));add(-dt(p,r[-1]))
            for x,y in zip(r,r[1:]):add(-dt(p,y),dt(p,x))
            for x,y in combinations(r,2):
                add(-dt(p,y),gt(p,y,x),dm(x,y))
                add(dt(p,x),gt(p,x,y),dm(y,x))
                if x!=d:add(-contact(y),-dt(p,y),gt(p,y,x))
                if y!=d:add(-contact(x),dt(p,x),gt(p,x,y))
        if 'd' in modes:
            # If A,B are retained then the center moves toward the midpoint of AB.
            # Heights refer to the original support d,A,B.
            for arm,other in ((U,V),(V,U)):
                for x,y in combinations(arm,2):
                    if y==arm[-1]:add(-winner,-more(x,y),dm(x,y))
                    else:
                        add(-winner,z.var('shallow',d,y),-more(x,y),dm(x,y))
                        add(-winner,gt(d,arm[-1],other[-1]),-more(x,y),dm(x,y))
                for x in arm[:-1]:
                    for y in unroll(n,A,B):add(-winner,-more(x,y),dm(x,y))
            for x in U:
                for y in V:
                    add(-winner,-dt(x,y),toward(x,y))
            for x in U[:-1]:
                for y in V[:-1]:
                    t=bef(x,y)
                    add(-winner,-t,-more(x,y),dm(x,y))
                    add(-winner,t,-more(y,x),dm(y,x))
                    add(-winner,-contact(y),-t,-more(x,y))
                    add(-winner,-contact(x),t,-more(y,x))
    z.end('radial-deletions')
def make11(partition='875',deleted='rd',physical='',**params):
    z=make10(partition=partition,**params)
    Q=[0,int(partition[0]),sum(map(int,partition[:2]))]
    if deleted:deleted_orders(z,Q,deleted)
    for h,p in zip('abc',Q):
        if h in physical:physical_anchor(z,p,physical)
    if 's' in physical:physical_cuts(z,combinations(Q,2),physical)
    if 'f' in physical:physical_cuts(z,[(p,(p+z.n//2)%z.n) for p in range(z.n//2)],physical)
    return z
if __name__=='__main__':
    params=json.loads(sys.argv[1])
    print('REQUEST',params,flush=True)
    z=make11(**params)
    r=bench(z,int(sys.argv[2]),sys.argv[3:])
