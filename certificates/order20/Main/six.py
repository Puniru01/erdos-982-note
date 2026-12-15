"""Candidate six-point obstruction from the Stage XXXIII main branch."""
from tilt import *
def six_rule(z,mode=''):
    n=z.n;gt=z.gt;add=z.add
    def gate(q,y,s,d):return z.var('six',q,y,s,d)
    for q in z.P:
        for d in (1,-1):
            r=arc(n,q,d)
            for i,y in enumerate(r[1:-2],1):
                for s in r[i+1:-2]:
                    g=gate(q,y,s,d)
                    for x in r[:i]:
                        add(gt(q,y,x),gt(s,x,q),g)
    for q in z.P:
        for y,s,r in combinations(arc(n,q),3):
            if (y-q)%n<2 or (r-s)%n<2:continue
            g=gate(q,y,s,1);h=gate(r,s,y,-1)
            add(-g,-h,gt(q,s,r),gt(r,y,q))
    z.end('six')
def make9(partition='875',six='y',**params):
    z=make8(partition=partition,**params)
    if six:six_rule(z,six)
    return z
def demo():
    for f in ('','a'):
        z=base(n=6,b=5,flags='zjkbg',run=True,extra='ct',actions=f,ops='')
        trans(z,[],'t4')
        crossing_dot(z,'d')
        if f:angles(z,[])
        q,x,y,s,p,r=z.P
        for i,j,k in [(q,y,x),(s,x,q),(r,s,p),(y,p,r),(q,s,r),(r,y,q)]:z.add(-z.gt(i,j,k))
        for use in (False,True):
            if use:six_rule(z)
            proc,t=solve(z.dimacs(),2)
            print('use-six',use,'options',f,'status',proc.returncode,'counts',len(z.vars),len(z.cl),'sha',sha(z.dimacs()))
            if proc.returncode==10:print(model(z,proc.stdout))
if __name__=='__main__':
    if sys.argv[1]=='demo':
        demo();sys.exit(0)
    params=json.loads(sys.argv[1])
    print('REQUEST',params,flush=True)
    z=make9(**params)
    r=bench(z,int(sys.argv[2]),sys.argv[3:])
