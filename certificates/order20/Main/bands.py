"""Exploration of collar inequalities at support contacts.
The support altitude h_U is the distance to the line of the opposite side.
"""
from vectors import *
def caparm(z,T,u,v):
    # List after u up to and including v on the unique support arc.
    if T[(T.index(u)+1)%3]==v:return unroll(z.n,u,v)+(v,)
    return unroll(z.n,v,u)[::-1]+(v,)
def collars(z,T,mode=''):
    P=z.P;n=z.n;b=z.b;gt=z.gt;ge=z.ge;add=z.add;R=z.rec
    def hi(u,x):return z.var('high',u,x) if u!=x else -T1
    def small(u,x):return z.var('small',u,x) if u!=x else T1
    def near(u,x):return z.var('near',u,x) if u!=x else T1
    def good(u,x,w):return z.var('good',u,x,w) if u!=x else T1
    T1=1
    for u in T:
        v,w=[x for x in T if x!=u]
        opp=(v,)+caparm(z,T,v,w)
        arcs=[caparm(z,T,u,v),caparm(z,T,u,w)]
        if 'd' in mode:
            for x in arc(n,u):z.equiv_and(-hi(u,x),[gt(u,y,x) for y in opp])
        for x in opp:add(hi(u,x))
        for x,y in permutations(arc(n,u),2):
            add(-hi(u,x),gt(u,x,y),hi(u,y))
            add(-small(u,x),gt(u,y,x),small(u,y))
            add(-near(u,x),gt(u,y,x),near(u,y))
            for r in (v,w):
                add(-good(u,x,r),gt(u,y,x),good(u,y,r))
        for x in arc(n,u):
            add(-small(u,x),near(u,x));add(-near(u,x),-hi(u,x))
            for r in (v,w):
                add(-good(u,x,r),-hi(u,x))
        for x in [s for a in arcs for s in a[:-1]]:
            for y in [s for a in arcs for s in a[:-1]]:
                if x==y:continue
                for r in arc(n,u):
                    if x==r or y==r:continue
                    add(-small(u,x),-small(u,y),-hi(u,r),gt(x,r,y))
                    if any(x in a and y in a for a in arcs):
                        add(-near(u,x),-near(u,y),-hi(u,r),gt(x,r,y))
            for r in arc(n,u):
                if x==r:continue
                add(-near(u,x),-hi(u,r),gt(x,r,u))
        for v,w in ((v,w),(w,v)):
            a=caparm(z,T,u,v);o=caparm(z,T,u,w)
            for x in a[:-1]:
                # angle u >= angle w iff vw>=uv, angle u>=angle v iff vw>=uw
                gate=gt(v,u,w);other=gt(w,u,v)
                add(-hi(v,x),-hi(u,x))
                add(-hi(v,x),gate,near(u,x))
                add(-hi(v,x),gate,other,small(u,x))
                add(-hi(v,x),gate,other,good(u,x,w))
                # angle w no larger than either other angle gives cos(w)>=1/2
                add(-hi(v,x),gate,gt(u,v,w),good(u,x,v))
            for x in a[:-1]:
                d=-1 if a[0]==(u+1)%n else 1
                for r in o:
                    add(-good(u,x,w),-hi(u,r),R(x,r,d))
            if 'l' in mode:
                # Adjacent short prefix has both directed small/large tests.
                for x,y in zip(a,a[1:]):
                    add(-hi(u,x),hi(u,y))
                    add(-near(u,y),near(u,x))
                    add(-small(u,y),small(u,x))
    z.end('collars')
def make4(partition='875',bands='d',**params):
    z=make3(partition=partition,**params)
    t=[0,int(partition[0]),sum(map(int,partition[:2]))]
    if bands:collars(z,t,bands)
    return z
if __name__=='__main__':
    params=json.loads(sys.argv[1])
    print('REQUEST',params,flush=True)
    z=make4(**params)
    r=bench(z,int(sys.argv[2]),sys.argv[3:])
