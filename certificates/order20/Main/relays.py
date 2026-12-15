"""Contact-ray and opposite-arm implications. All ranks are local."""
from bands import *
def relay(z,T,mode):
    n=z.n;gt=z.gt;add=z.add;ge=z.ge
    for u,v,w in permutations(T):
        L=caparm(z,T,u,v);R=caparm(z,T,u,w);Z=caparm(z,T,v,w)[:-1]
        def H(x):return z.var('high',u,x)
        def sk(x,y):return z.var('shell',u,x,y)
        for x in L[:-1]:
            for y in R[:-1]:
                true=EQ(z,u,x,y)
                if '3' in mode:
                    # Stage III Work Prop 875-angle-relay, second item
                    for r in L:add(-true,-H(x),gt(r,y,x))
            for y in Z:
                if '3' in mode:
                    # Stage III Work Prop 875-angle-relay, first item
                    for r in L:
                        if r==x:continue
                        if L.index(x)<L.index(r):add(gt(u,y,x),gt(u,y,w),gt(r,y,x))
                        else:add(-EQ(z,u,x,y),gt(u,y,w),gt(r,y,x))
        if '2' in mode:
            # Foot disks at v,w from the same apex u.
            for x in L[:-1]:
                for y in R[:-1]:
                    for r in z.P:add(-H(x),-H(y),gt(v,r,x),gt(w,r,y))
        if '5' in mode:
            # Stage V Work geometric relay dichotomy: uv >= uw.
            for x in R[:-1]:
                sw=z.var('allrel',u,v,x)
                for p in L:
                    add(gt(u,w,v),gt(x,p,w),-H(p),sw)
                    for q in L[L.index(p)+1:]:
                        add(-sw,-H(p),gt(x,q,p))
        if 'a' in mode:
            # Any opposite pair on the same actual u-circle forms a ladder at both arms.
            for i,j in combinations(Z,2):
                for r in L:add(gt(u,i,j),gt(r,j,i))
                for r in R:add(gt(u,j,i),gt(r,i,j))
    z.end('relays')
def make5(partition='875',relays='235a',**params):
    z=make4(partition=partition,**params)
    T=[0,int(partition[0]),sum(map(int,partition[:2]))]
    if relays:relay(z,T,relays)
    return z
if __name__=='__main__':
    params=json.loads(sys.argv[1])
    print('REQUEST',params,flush=True)
    z=make5(**params)
    r=bench(z,int(sys.argv[2]),sys.argv[3:])
