"""Necessary consequences for the three support deletions."""
from relays import *
def chainrules(z,Q,miss=None):
    n=z.n;k=z.b;add=z.add;gt=z.gt;ge=z.ge;R=z.rec
    v=z.var('caparc',Q,miss)
    q=(Q[0],)+unroll(n,Q[0],Q[-1])+(Q[-1],)
    assert tuple(i for i in q if i!=miss)==Q
    if len(Q)>k+1:add(-v)
    for x in q[1:-1]:
        if x!=miss:add(-v,GEO(z,q[0],x,q[-1]))
    for i,j in combinations(range(len(q)),2):
        a,b=q[i],q[j]
        n1=j-i-(miss in q[i+1:j])
        add(-v,ge(a,b,n1));add(-v,ge(b,a,n1))
        if miss not in q[i+1:j]:
            add(-v,R(a,b));add(-v,R(b,a,-1))
        if b!=miss:
            after=len(q)-1-j-(miss in q[j+1:-1])
            add(-v,-ge(a,b,k-after+1))
        if a!=miss:
            bef=i-(miss in q[1:i])
            add(-v,-ge(b,a,k-bef+1))
    return v
def antichain(n,U,V):
    for x,y in combinations(sorted(U),2):
        inside=set(unroll(n,x,y));out=V-{x,y}
        if out&inside and out-inside:return False
    return True
def childrules(z,T,mode):
    n=z.n;k=z.b;add=z.add;gt=z.gt;ge=z.ge;R=z.rec
    # The counting proof guarantees acute deletion supports when n=2k+2.
    # Larger k is for positive tests with separately exhibited acute supports.
    assert n<=2*k+2
    rules={};kids={};winners=[]
    def capcond(a,b,d):
        Q=tuple(r for r in ((a,)+unroll(n,a,b)+(b,)) if r!=d)
        if Q not in rules:
            rules[Q]=chainrules(z,Q,d if d in unroll(n,a,b) else None)
        return rules[Q]
    for i,u in enumerate(T):
        v,w=T[(i+1)%3],T[(i+2)%3]
        pool=sorted(set(z.P)-{u}-set(unroll(n,v,w)))
        kids[u]=[]
        for S in combinations(pool,3):
            if 'j' not in mode and (v not in S or w not in S):continue
            if any(len(set(unroll(n,a,b))-{u})>=k for a,b in zip(S,S[1:]+S[:1])):continue
            var=z.var('child',u,S)
            kids[u].append((var,S))
            if v in S and w in S:winners.append(var)
            for t,a in enumerate(S):
                b,c=S[(t+1)%3],S[(t+2)%3]
                add(-var,capcond(a,b,u))
                add(-var,-GEO(z,b,c,a))
                if 'd' in mode:add(-var,z.var('acute',b,c,a))
                if 'h' in mode:
                    for p in z.P:
                        if p in (u,c):continue
                        # a child contact is never weak on the retained set
                        left=unroll(n,p,c);right=unroll(n,c,p)
                        if u in left:
                            for q in left:
                                if q!=u:add(-var,R(p,c,-1),gt(p,c,q))
                        elif u in right:
                            for q in right:
                                if q!=u:add(-var,R(p,c),gt(p,c,q))
                if 'w' in mode:
                    # Cap comparison and opposite blocks for the child
                    for x in unroll(n,a,b):
                        if x==u:continue
                        for y in unroll(n,c,a):
                            if y!=u:add(-var,gt(b,a,c),gt(a,y,x),gt(b,y,x))
                        for y in unroll(n,b,c):
                            if y!=u:add(-var,gt(a,b,c),gt(a,y,x),gt(b,y,x))
        if 'j' in mode:add(*(v for v,S in kids[u]))
    add(*winners)
    if 'j' in mode:
        for u,v in combinations(T,2):
            for a,A in kids[u]:
                for b,B in kids[v]:
                    if (u not in B and v not in A) or not antichain(n,({u}|set(A))-{v},({v}|set(B))-{u}):add(-a,-b)
    z.end('deletions')
def make6(partition='875',kids='jh',**params):
    z=make5(partition=partition,**params)
    T=[0,int(partition[0]),sum(map(int,partition[:2]))]
    if kids:childrules(z,T,kids)
    return z
if __name__=='__main__':
    params=json.loads(sys.argv[1])
    print('REQUEST',params,flush=True)
    z=make6(**params)
    r=bench(z,int(sys.argv[2]),sys.argv[3:])
