"""Optional small-row exact ordinal constraints for exploration only."""
from power import *
def mink(z,d,unique=False):
    for i,j in combinations(z.P,2):
        if (i,j)==(0,d):continue
        if unique or min(j-i,z.n+i-j)<d:
            z.add(-z.var('top',i,j))
            if i in (0,d):z.add(-z.far(i,j))
            if j in (0,d):z.add(-z.far(j,i))
    z.end('min-gap')

def atleast(z,tag,seq,k):
    # Forward encoding of "at most n-k failures". Rotate with the pin.
    # Extra backward implications allow deductions about determined true entries.
    n=len(seq)
    if k<=0:return
    def val(i,j):
        if j<=0:return T
        if j>i:return -T
        if i==n and j<=k:return T
        return z.var('ct',tag,i,j)
    for i,x in enumerate(seq,1):
        for j in range(1,min(i,k)+1):
            m=val(i,j);a=val(i-1,j-1);b=val(i-1,j)
            z.add(-b,m);z.add(-a,-x,m);z.add(-m,a);z.add(-m,b,x)
            z.add(-m,val(i,j-1))

def middle(z,options):
    def eq(p,x,y):return z.var('eq',p,min(x,y),max(x,y))
    def start(p,x):return z.var('first',p,x)
    def end(p,x):return z.var('last',p,x)
    def mid(p,x):return z.var('mid',p,x)
    def alone(p,x):return z.var('alone',p,x)
    add=z.add;n=z.n
    for p in z.P:
        row=[(p+j)%n for j in range(1,n)]
        for x,y in combinations(row,2):
            z.equiv_and(eq(p,x,y),[-z.gt(p,x,y),-z.gt(p,y,x)])
        for j,x in enumerate(row):
            z.equiv_and(start(p,x),[-eq(p,x,y) for y in row[:j]])
            z.equiv_and(end(p,x),[-eq(p,x,y) for y in row[j+1:]])
            z.equiv_and(mid(p,x),[-start(p,x),-end(p,x)])
            z.equiv_and(alone(p,x),[start(p,x),end(p,x)])
            add(-z.rec(p,x,1),start(p,x))
            add(-z.rec(p,x,-1),end(p,x))
            for y in row:
                if y!=x:add(-mid(p,x),-z.far(y,x))
        # at most b positives in each of first, last
        if 'f' in options:
            atleast(z,('starts',p),[-start(p,x) for x in row],n-1-z.b)
            atleast(z,('ends',p),[-end(p,x) for x in row[::-1]],n-1-z.b)
        # middle count minus singleton count >= n-1-2b
        if 'u' in options:
            atleast(z,('imbalance',p),[mid(p,x) for x in row]+[-alone(p,x) for x in row],2*(n-1-z.b))
        atleast(z,('miss',p),[mid(p,x) for x in row],n-1-2*z.b)
        # If the farthest is unique, at least n-2b middle targets.
        if 'j' in options:
            atleast(z,('other',p),[mid(p,x) for x in row]+[z.far(p,x) for x in row],n+1-2*z.b)
        # A nonterminal blocked target is never any other site's farthest.
    z.end('layers')
    if 'y' in options:
        # For a given middle target, all identified companions are disjoint.
        # Given x and a companion y, only one pin can see x as a middle in their common layer.
        for x,y in permutations(z.P,2):
            pins=[p for p in z.P if p!=x and p!=y]
            def used(p):return z.var('use',x,y,p)
            for p in pins:z.equiv_and(used(p),[mid(p,x),eq(p,x,y)])
            for p,q in combinations(pins,2):add(-used(p),-used(q))
        z.end('companions')
def produce(augment='mfju',unique=False,**args):
    z=generate(**args)
    if 'm' in augment:mink(z,args['diam'],unique)
    if 'f' in augment or 'u' in augment or 'j' in augment:middle(z,augment)
    return z

if __name__=='__main__':
    params=json.loads(sys.argv[1]) if len(sys.argv)>1 else {}
    z=produce(**params);data=z.dimacs()
    print('REQUEST',params,'parts',z.parts,'bytes',len(data),'sha',sha(data),flush=True)
    r,t=solve(data,int(sys.argv[2]) if len(sys.argv)>2 else 10,False,sys.argv[3:])
    print('code',r.returncode,'time',round(t,3),r.stderr[:200],r.stdout[:100])
    if r.returncode==10:print('\n'.join(' '.join(map(str,line)) for line in model(z,r.stdout)))
