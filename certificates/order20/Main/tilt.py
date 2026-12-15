"""Support-height order and opposite-arm continuation."""
from children import *
def tilt(z,T,mode=''):
    n=z.n;gt=z.gt;add=z.add;R=z.rec;ge=z.ge
    def high(u,x):return z.var('high',u,x)
    def sh(u,x):return z.var('shallow',u,x)
    def bef(u,x,y):
        if x<y:return z.var('depth-order',u,x,y)
        return -z.var('depth-order',u,y,x)
    def order(i,j,k):return (j-i)%n<(k-i)%n
    def obt(i,j,k):
        return GEO(z,i,j,k) if order(i,j,k) else GEO(z,k,j,i)
    def ac(i,j,k):
        return z.var('acute',i,j,k) if order(i,j,k) else z.var('acute',k,j,i)
    for u,v,w in permutations(T):
        X=caparm(z,T,u,v);Y=caparm(z,T,u,w)
        guard=[gt(v,u,w),gt(w,u,v)]
        d=-1 if X[0]==(u+1)%n else 1
        for i,x in enumerate(X[:-1]):
            a=sh(u,x)
            if i:add(-a,sh(u,X[i-1]))
            add(*guard,-high(v,x),a)
            # x is shallow exactly when its height is below the product threshold.
            add(-a,ac(w,v,x))
            for j,y in enumerate(Y[:-1]):
                b=sh(u,y);t=bef(u,x,y);under=ac(v,w,y)
                if i:add(-t,bef(u,X[i-1],y))
                if j:add(-bef(u,x,Y[j-1]),t)
                add(-t,-b,a)
                # Statements valid already if vw >= uv
                g=guard[0]
                add(g,-t,gt(x,y,u))
                add(g,-t,-under,obt(x,y,w))
                add(g,-t,-a,obt(x,y,w))
                add(g,a,under,gt(x,y,v))
                if 'a' in mode:
                    for s in Y[j+1:]:
                        add(g,-t,-under,gt(x,s,y))
                        add(g,-t,-a,gt(x,s,y))
                if 'r' in mode:
                    add(g,-t,-a,R(x,w,d)) if j==0 else None
                    if j==0:
                        for s in Y:add(g,-t,-a,R(x,s,d))
                if 'm' in mode:
                    for z0 in X:
                        if x!=z0:add(g,a,under,gt(x,y,z0))
            if 'l' in mode and len(Y)>=2:
                # At most one V-level above VW. Every same-level subsequence
                # on the suffix strictly increases from x.
                vtop=ge(v,w,z.b-1)
                vfull=ge(v,w,z.b)
                for j,y in enumerate(Y[:-1]):
                    t=bef(u,x,y)
                    for r0 in Y[j+1:-1]:
                        add(guard[0],-t,-vtop,gt(x,r0,y))
                    add(guard[0],-t,-vfull,gt(x,w,y))
                start=bef(u,x,Y[0])
                for j,r0 in enumerate(Y,1):
                    if r0!=w:
                        add(guard[0],-start,-vtop,R(x,r0,d))
                        add(guard[0],-start,-vtop,ge(x,r0,i+j+1))
                        add(guard[0],-start,-vtop,-ge(x,r0,z.b-(len(Y)-1-j)+1))
                    add(guard[0],-start,-vfull,R(x,r0,d))
                    add(guard[0],-start,-vfull,ge(x,r0,i+j+1))
                    add(guard[0],-start,-vfull,-ge(x,r0,z.b-(len(Y)-j)+1))
            if 'c' in mode:
                # The first shallow vertex must see a full increasing arm
                # whenever it precedes the other first vertex.
                if i==0:
                    y=Y[0];p=bef(u,x,y)
                    for j,s in enumerate(Y,1):
                        add(guard[0],-a,-p,ge(x,s,j+1))
                        add(guard[0],-a,-p,-ge(x,s,z.b-(len(Y)-j)+1))
    z.end('depth')
def make8(partition='875',depth='arcm',**params):
    z=make6(partition=partition,**params)
    T=[0,int(partition[0]),sum(map(int,partition[:2]))]
    if depth:tilt(z,T,depth)
    return z
if __name__=='__main__':
    params=json.loads(sys.argv[1])
    print('REQUEST',params,flush=True)
    z=make8(**params)
    r=bench(z,int(sys.argv[2]),sys.argv[3:])
