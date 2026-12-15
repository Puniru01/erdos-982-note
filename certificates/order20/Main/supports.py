"""Enclosing disk support caps and extra metric consequences. Exploratory."""
from physical import *
def triples(z,partition,shortest=(),order=(),opts=''):
    n=z.n;b=z.b
    a0,a1,a2=partition
    assert n==a0+a1+a2
    Z=(0,a0,a0+a1)
    def u(i):return Z[i%3]
    for i in range(3):
        a=u(i);c=u(i+1)
        r=(a,)+unroll(n,a,c)+(c,)
        for j in range(1,len(r)):
            for w,s in zip(r[:j],r[1:j]):z.add(z.gt(r[j],w,s))
        for j in range(len(r)-1):
            for w,s in zip(r[j+1:],r[j+2:]):z.add(z.gt(r[j],s,w))
        for j,p in enumerate(r):
            for k,q in enumerate(r):
                if j==k:continue
                d=1 if j<k else -1
                z.add(z.rec(p,q,d))
                z.add(z.ge(p,q,abs(k-j)))
                z.add(-z.ge(p,q,1+b-((len(r)-1-k) if j<k else k)))
        if 'n' in opts:
            # Boundary contacts cannot be middle targets.
            for x in z.P:
                if x!=a:z.add(-z.var('mid',x,a))
        if 'h' in opts:
            # Root labels with positions outside a cap bracket a weak contact comparison.
            pass
    if order:
        # Order of sides u(i)->u(i+1), equal rank denotes equal length.
        for i in range(3):
            a=u(i);c=u(i+1);w=u(i+2)
            for rank1,rank2,p,q in ((order[i],order[i-1],c,w),(order[i-1],order[i],w,c)):
                if rank1>rank2:z.add(z.gt(a,p,q))
                else:z.add(-z.gt(a,p,q))
    z.end('MEC')
def mec(partition,order=(),opts='',augment='',diam=None,**args):
    if diam is not None:z=produce(diam=diam,augment=augment,**args)
    else:
        z=generate(**args)
        if augment:middle(z,augment)
    triples(z,partition,order=order,opts=opts)
    return z
if __name__=='__main__':
    params=json.loads(sys.argv[1]) if len(sys.argv)>1 else {}
    z=mec(**params);data=z.dimacs()
    print('REQUEST',params,'parts',z.parts,'bytes',len(data),'sha',sha(data),flush=True)
    r,t=solve(data,int(sys.argv[2]) if len(sys.argv)>2 else 10,False,sys.argv[3:])
    print('code',r.returncode,'time',round(t,3),r.stderr[:200],r.stdout[:100])
    if r.returncode==10:print('\n'.join(' '.join(map(str,line)) for line in model(z,r.stdout)))
