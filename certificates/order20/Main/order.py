"""Cyclic order, ordinal distances, comparison and endpoint necessary conditions.
Standard Python, generated clauses are DIMACS. This is *not* a model of realizability.
The number 1 is the literal TRUE, -1 FALSE, because clause 1 is the positive unit.
"""
from itertools import combinations,permutations
from pathlib import Path
import time,sys,subprocess,json,hashlib,lzma,os
from functools import lru_cache

T=1
def unroll(n,i,j):
    return tuple((i+t)%n for t in range(1,(j-i)%n))
class Instance:
    def __init__(self,n,budget):
        self.n=n; self.b=budget
        self.vars={('true',):1}
        self.cl=[[1]]
        self.P=list(range(n))
        self.parts={}
    def var(self,*seq):
        return self.vars.setdefault(tuple(seq),len(self.vars)+1)
    def add(self,*l):
        if T in l: return
        a=set(l); a.discard(-T)
        if any(-v in a for v in a):return
        self.cl.append(sorted(a,key=abs))
    def equiv_and(self,term,lits):
        for l in lits:self.add(-term,l)
        self.add(term,*(-l for l in lits))
    def end(self,section):
        self.parts[section]=[len(self.vars),len(self.cl)]
    def ge(self,i,j,r):
        # Distance from i to j has padded integer rank >=r.
        if r<=0:return T
        if i==j or r>self.b:return -T
        if r==1:return T
        return self.var('ge',i,j,r)
    def gt(self,i,j,k):
        # Rank from i to j is strictly greater than that to k.
        if j==k or i==j:return -T
        if i==k:return T
        return self.var('gt',i,j,k)
    def rec(self,i,j,dir=1,weak=0):
        assert i!=j and dir in [1,-1]
        if (j-i-dir)%self.n==0:return T
        return self.var('rec',i,j,dir,weak)
    def far(self,i,j):
        return self.ge(i,j,self.b)
    def ranks(self):
        add,ge,gt=self.add,self.ge,self.gt
        for i in self.P:
            a=[j for j in self.P if i!=j]
            add(*(self.far(i,j) for j in a))
            for j in a:
                for r in range(3,self.b+1): add(-ge(i,j,r),ge(i,j,r-1))
            for j,k in permutations(a,2):
                # Embed one comparison into thresholds in both directions.
                g=gt(i,j,k)
                add(-g,-gt(i,k,j))
                for r in range(1,self.b+1):add(-g,-ge(i,k,r),ge(i,j,r+1))
                for r in range(2,self.b+1):add(g,-ge(i,j,r),ge(i,k,r))
        self.end('rank')
    def crossing(self):
        for x,y in permutations(self.P,2):
            a=unroll(self.n,x,y)
            for i,j in zip(a,a[1:]):
                # x,i,j,y. |xj|+|iy|>|xi|+|jy|.
                self.add(self.gt(i,y,x),self.gt(j,x,y))
        self.end('cross')
    def records(self,running=True):
        add,ge,gt=self.add,self.ge,self.gt
        n=self.n
        for i in self.P:
            for dir in [1,-1]:
                past=[]
                for d in range(1,n):
                    j=(i+dir*d)%n
                    sr=self.rec(i,j,dir)
                    wr=self.rec(i,j,dir,1)
                    self.equiv_and(sr,[gt(i,j,z) for z in past])
                    self.equiv_and(wr,[-gt(i,z,j) for z in past])
                    add(-sr,wr)
                    add(-self.far(i,j),wr)
                    if running:
                        def mx(t,r):
                            if r<=0:return T
                            if t==0 or r>self.b:return -T
                            if r==1:return T
                            if t==n-1:return T
                            return self.var('mx',i,dir,t,r)
                        for r in range(1,self.b+1):
                            x=mx(d-1,r);y=ge(i,j,r);m=mx(d,r)
                            add(-x,m);add(-y,m);add(-m,x,y)
                            add(-sr,-x,ge(i,j,r+1))
                            add(sr,-y,x)
                            add(-wr,-x,y)
                            add(wr,-y,mx(d-1,r+1))
                    past.append(j)
        self.end('records')
    def endpoints(self,extended=True):
        # Condition at either end of an arbitrary oriented arc, including possible wraps.
        for a,b in permutations(self.P,2):
            if extended: gates=[-self.rec(a,b,1,1),-self.rec(b,a,-1,1)]
            else:gates=[-self.far(a,b),-self.far(b,a)]
            for p,q in combinations(unroll(self.n,a,b),2):
                self.add(*gates,self.rec(p,q,1),self.rec(q,p,-1))
        self.end('endpoints')
    def core(self,h,gap=-1,fixed=None):
        n=self.n
        # C(i,2a) means core site a, C(i,2a+1) a gap site following a.
        assert 3<=h<=n and h%2==1
        r=h//2
        def C(i,t):return self.var('C',i,t%(2*h))
        for i in self.P:
            lits=[C(i,t) for t in range(2*h)]
            self.add(*lits)
            for x,y in combinations(lits,2):self.add(-x,-y)
        self.add(C(0,0))
        for i in range(1,n):self.add(-C(i,0))
        self.add(C(n-1,2*h-1),C(n-1,2*h-2))
        for i in range(n-1):
            for a in range(h):
                for t in (2*a,2*a+1):
                    self.add(-C(i,t),C(i+1,2*a+1),C(i+1,2*a+2))
        if gap>=0:
            for i in range(1,gap+1):self.add(C(i,1))
            self.add(C(gap+1,2))
            for i in self.P:
                for a in range(h):
                    self.add(*(-C((i+t)%n,2*a+1) for t in range(gap+1)))
        if fixed is not None:
            assert len(fixed)==h and sum(fixed)+h==n
            j=0
            for a,g in enumerate(fixed):
                self.add(C(j,2*a));j+=1
                for t in range(g):
                    self.add(C(j,2*a+1));j+=1
        for i,j in permutations(self.P,2):
            for a in range(h):
                f=self.far(i,j)
                # A gap site sees a unique opposite core site. A core site may have leaves.
                self.add(-C(i,2*a+1),-C(j,2*(a+r+1)),f)
                self.add(-C(i,2*a+1),C(j,2*(a+r+1)),-f)
                for b in (a+r,a+r+1):
                    self.add(-C(i,2*a),-C(j,2*b),f)
        self.end('core')
    def dimacs(self):
        return ('p cnf %d %d\n'%(len(self.vars),len(self.cl))+''.join(' '.join(map(str,c))+' 0\n' for c in self.cl)).encode('ascii')

def build(n=20,b=9,h=0,gap=-1,fixed=None,run=True,extended=True):
    z=Instance(n,b)
    z.ranks();z.crossing();z.records(run);z.endpoints(extended)
    if h:z.core(h,gap,fixed)
    return z

def locate():
    p=Path.home()/'.elan/toolchains/leanprover--lean4---v4.36.0/bin/cadical.exe'
    return os.getenv('CADICAL',str(p) if p.exists() else 'cadical')
def sha(a):
    return hashlib.sha256(a).hexdigest()
def solve(data,secs=30,proof=False,opts=None):
    cmd=[locate(),'-q']
    if secs:cmd+=['-c',str(secs*10000)]
    if opts:cmd+=list(opts)
    if proof:cmd+=['--lrat','--no-binary','-','-']
    else:cmd+=['-']
    t=time.monotonic()
    proc=subprocess.run(cmd,input=data,capture_output=True,check=False)
    return proc,time.monotonic()-t
def model(z,out):
    sat=set(int(k) for line in out.splitlines() if line.startswith(b'v ') for k in line[2:].split())
    assert all(sat.intersection(cl) for cl in z.cl)
    def value(i,j):return sum(z.ge(i,j,r) in sat for r in range(1,z.b+1))
    return [[value(i,j) for j in z.P] for i in z.P]

if __name__=='__main__':
    params=json.loads(sys.argv[1]) if len(sys.argv)>1 else {}
    z=build(**params)
    data=z.dimacs()
    print('REQUEST',params,'parts',z.parts,'bytes',len(data),'sha',sha(data),flush=True)
    r,t=solve(data,int(sys.argv[2]) if len(sys.argv)>2 else 15,False,sys.argv[3:])
    print('code',r.returncode,'time',round(t,3),r.stderr[:200],r.stdout[:100])
    if r.returncode==10:
        print('\n'.join(' '.join(map(str,line)) for line in model(z,r.stdout)))
