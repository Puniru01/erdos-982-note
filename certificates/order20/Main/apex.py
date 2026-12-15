"""Exploratory growth under an acute three-point circumdisk cover."""
from supports import *
import re
def arc(n,p,s=1):
    return [(p+s*d)%n for d in range(1,n)]
def EQ(z,p,i,j):return z.var('eq',p,min(i,j),max(i,j))
def GEO(z,i,k,j):
    # i,k,j in counterclockwise cyclic order. Greater than 90 deg at k.
    return z.var('obtuse',i,k,j)
def weak(z,p,q):return z.var('weak',p,q)
def active(z,q):return z.var('H',q)
def core_support(z,t,flags=''):
    P=z.P;n=z.n;b=z.b;add=z.add;gt=z.gt;ge=z.ge;R=z.rec
    for i in P:
        seq=arc(n,i)
        for h,k in enumerate(seq):
            for j in seq[h+1:]:
                o=GEO(z,i,k,j)
                add(-o,gt(i,j,k));add(-o,gt(j,i,k))
                if (i+1)%n!=k:add(-o,GEO(z,(i+1)%n,k,j))
                if (j-1)%n!=k:add(-o,GEO(z,i,k,(j-1)%n))
    # Valley and gap exclusion at each k
    for k in P:
        seq=arc(n,k)
        def bit(u):return z.var('L',k,u)
        for x,y in zip(seq,seq[1:]):add(-bit(y),bit(x))
        add(bit(seq[0]));add(-bit(seq[-1]))
        for j,i in combinations(seq,2):
            o=GEO(z,i,k,j);add(-o,bit(j));add(-o,-bit(i))
            for p in unroll(n,j,i):
                add(gt(p,k,i),gt(p,k,j),o)
    z.end('valleys')
    # x,p,y in cyclic order, x..y is the cap
    if t:
        for x,y in zip(t,t[1:]+t[:1]):
            for v in unroll(n,x,y):add(GEO(z,x,v,y))
    if 'q' in flags:
        for a,b,c,d in combinations(P,4):
            abc=(a,b,c,d)
            for i in range(4):
                a,b,c,d=abc[i:]+abc[:i]
                # angle a b d >90 precludes ac <= bc ? Additional 4-point.
                # dot ac,bd positive if ad>=ab and bc>cd etc. Negative angle/bd rule
                # For obtuse angle a b d, angle a c d? no. fill later.
                pass
    if 'k' in flags:
        for a in P:
            r=arc(n,a)
            for i,x in enumerate(r):
                for j,y in enumerate(r[i+2:],i+2):
                    # global farthest pair x,y in the row a -> convex minor cap x to y
                    for v in r[i+1:j]:
                        add(-z.far(a,x),-z.far(a,y),GEO(z,x,v,y))
    z.end('cap-A')

def row_theory(z,t,flags=''):
    P=z.P;n=z.n;b=z.b;add=z.add;gt=z.gt;ge=z.ge;R=z.rec
    for p in P:
        r=arc(n,p)
        for j,x in enumerate(r):
            for y in r[j+1:]:
                e=EQ(z,p,x,y)
                z.equiv_and(e,[-gt(p,x,y),-gt(p,y,x)])
            L=z.var('prev',p,x);H=z.var('next',p,x)
            z.equiv_and(-L,[-EQ(z,p,x,y) for y in r[:j]])
            z.equiv_and(-H,[-EQ(z,p,x,y) for y in r[j+1:]])
            add(-L,-R(p,x));add(-H,-R(p,x,-1))
            m=z.var('mid',p,x)
            z.equiv_and(m,[L,H])
            w=weak(z,p,x);z.equiv_and(w,[-R(p,x),-R(p,x,-1)])
            add(-m,w);add(-w,-active(z,x))
            for s in (1,-1):
                # Unique ends of farthest interval belong to H
                add(-R(p,x,s),-z.far(p,x),active(z,x))
            for y in P:
                if y not in (x,p):add(-w,-z.far(y,x))
        if 'j' in flags:
            atleast(z,('row',p),[z.var('mid',p,x) for x in r],n-2*b-1)
            atleast(z,('rowfar',p),[z.var('mid',p,x) for x in r]+[z.far(p,x) for x in r],n+1-2*b)
        if 'u' in flags:
            for x in r:
                m=z.var('mid',p,x);s=z.var('alone',p,x)
                z.equiv_and(s,[-z.var('prev',p,x),-z.var('next',p,x)])
            atleast(z,('diff',p),[z.var('mid',p,x) for x in r]+[-z.var('alone',p,x) for x in r],2*(n-1-b))
        if 'r' in flags:
            for lab,seq in [('prev',r),('next',r[::-1])]:
                atleast(z,(lab,p),[z.var(lab,p,x) for x in seq],n-1-b)
        if 'f' in flags:
            for s in (1,-1):
                seq=arc(n,p,s)
                atleast(z,('fail',p,s),[-R(p,x,s) for x in seq],n-1-b)
    if t:
        for x in t:add(active(z,x))
    z.end('weak')
    if 'z' in flags:
        for p in P:
            q=(p+1)%n
            seq=unroll(n,q,p)
            allZ=[]
            allN=[]
            for x in seq:
                zz=z.var('Z',p,x);nn=z.var('N',p,x)
                z.equiv_and(zz,[z.var('prev',q,x),z.var('next',p,x)])
                add(-zz,weak(z,p,x));add(-zz,weak(z,q,x))
                add(-zz,-z.far(p,x));add(-zz,-z.far(q,x))
                z.equiv_and(nn,[-z.var('prev',q,x),-z.var('next',p,x)])
                allZ.append(zz);allN.append(nn)
            atleast(z,('Z-demand',p),allZ,n-1-2*b)
            if 'n' in flags:
                # #Z-#N=n-2-d_p-d_q+eta >= n-2-2b+[pq singleton at p]+[pq singleton at q]
                x=allZ+[-v for v in allN]+[z.var('next',p,q),z.var('prev',q,p)]
                atleast(z,('Z-N',p),x,2*(n-1-b))
    z.end('bridges')

def dynamics(z,t,flags=''):
    P=z.P;n=z.n;b=z.b;add=z.add;gt=z.gt;ge=z.ge;R=z.rec
    # Every pair x,y with m-1 or more intermediate sites cannot be consecutive in H.
    if 'b' in flags:
        for x in P:
            add(*(active(z,v) for v in [(x+j)%n for j in range(b)]))
    if 'g' in flags:
        for i in P:
            for q in arc(n,i)[:b]:
                gap=z.var('gap',i,q)
                r=unroll(n,i,q)
                z.equiv_and(gap,[active(z,i),active(z,q)]+[-active(z,v) for v in r])
                for k in r:
                    add(-gap,GEO(z,i,k,q))  # check strict switch
                    for p in unroll(n,q,i):
                        s=(i,)+r+(q,)
                        add(-gap,-weak(z,p,k),*(-gt(p,k,w) for w in s[:s.index(k)]))
                        add(-gap,-weak(z,p,k),*(-gt(p,k,w) for w in s[s.index(k)+1:]))
            add(-active(z,i),*(z.var('gap',i,q) for q in arc(n,i)[:b]))
            add(-active(z,i),*(z.var('gap',q,i) for q in arc(n,i,-1)[:b]))
    z.end('switch')

def base(partition='',n=20,b=9,order=(),extra='ct',ops='',actions='',run=False,extended=True,flags='zjk',support=True,**kwargs):
    part=list(map(int,partition))
    z=generate(ops=ops,actions=actions,extra=extra,n=n,b=b,run=run,extended=extended,**kwargs)
    if part:
        t=[0,part[0],part[0]+part[1]]
        triples(z,part,order=order)
    else:t=[]
    row_theory(z,t,flags)
    core_support(z,t,flags)
    dynamics(z,t,flags)
    return z
def bench(z,lim=100000,options=()):
    data=z.dimacs()
    print('parts',z.parts,'bytes',len(data),'sha',sha(data),flush=True)
    cmd=[locate(),'-c',str(lim)]+list(options)+['-']
    start=time.monotonic()
    proc=subprocess.run(cmd,input=data,capture_output=True,check=False)
    print('status',proc.returncode,'seconds',round(time.monotonic()-start,2),proc.stderr[:120],flush=True)
    for x in proc.stdout.decode().splitlines():
        if re.search(r'^c (conflicts|decisions|propagations|fixed|maximum resident|process time|real time):',x): print(x)
    if proc.returncode==10:print('\n'.join(' '.join(map(str,line)) for line in model(z,proc.stdout)))
    return proc
if __name__=='__main__':
    params=json.loads(sys.argv[1]) if len(sys.argv)>1 else {}
    print('REQUEST',params,flush=True)
    z=base(**params)
    r=bench(z,int(sys.argv[2]) if len(sys.argv)>2 else 100000,sys.argv[3:])
