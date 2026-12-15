"""Strict ordering of scalar products for crossing chords, including the right-angle boundary."""
from closure import *
def crossing_dot(z,flags):
    P=z.P;n=z.n;add=z.add;gt=z.gt
    def AC(i,p,j):return z.var('acute',i,p,j)
    # positive flag of (C-A).(D-B) in cyclic order A,B,C,D
    def D(a,b,c,d):
        if a==b:return AC(d,a,c)
        if b==c:return GEO(z,a,b,d)
        if c==d:return AC(b,c,a)
        if d==a:return GEO(z,c,d,b)
        if a<c:return z.var('dot',a,b,c,d)
        return z.var('dot',c,d,a,b)
    for p in P:
        for y,x in combinations(arc(n,p),2):
            ac=AC(x,p,y);ob=GEO(z,x,p,y)
            add(-ac,-ob)
            add(ac,gt(x,y,p));add(ac,gt(y,x,p))
            if 'a' in flags:add(-z.var('g120',p,min(x,y),max(x,y)),ob)
            # shrinking vertex fan angle preserves acuteness
            if (x-y)%n>=2:
                add(ob,AC((x-1)%n,p,y))
                add(ob,AC(x,p,(y+1)%n))
    for w,x,y,v in combinations(P,4):
        a,b,c,d=w,x,y,v
        for k in range(4):
            dp=D(a,b,c,d);dm=D(b,c,d,a)
            add(-dp,-dm)
            # 2 dp=ad^2 + cb^2 - ab^2 - cd^2
            add(gt(a,b,d),gt(c,d,b),-dm)
            add(-gt(a,d,b),gt(c,d,b),dp)
            add(gt(a,b,d),-gt(c,b,d),dp)
            # complementary static shifts in angle.
            add(dm,D(a,(b-1)%n,c,d))
            add(dm,D(a,b,c,(d-1)%n))
            add(dm,D((a+1)%n,b,c,d))
            add(dm,D(a,b,(c+1)%n,d))
            a,b,c,d=b,c,d,a
    z.end('dots')

def make3(partition='875',vector='a',**params):
    z=make2(partition=partition,**params)
    if vector:crossing_dot(z,vector)
    return z

if __name__=='__main__':
    params=json.loads(sys.argv[1]) if len(sys.argv)>1 else {}
    print('REQUEST',params,flush=True)
    z=make3(**params)
    r=bench(z,int(sys.argv[2]) if len(sys.argv)>2 else 100000,sys.argv[3:])
