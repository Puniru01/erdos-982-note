"""Additional radial constraints at a minimum-circle centre and angular mesh tests."""
from apex import *

def rad(z,t,flags):
    n=z.n;P=z.P;gt=z.gt;R=z.rec;add=z.add
    # Select an arbitrary order when the squared radii of two sites are equal.
    # Contacts occupy the largest slots. Also direct antipodal ties arbitrarily.
    def more(x,y):
        if x==y:return -T
        if x<y:return z.var('more',x,y)
        return -z.var('more',y,x)
    def toward(x,y):
        if x==y:return T
        if x<y:return z.var('toward',x,y)
        return -z.var('toward',y,x)
    for a,b,c in combinations(P,3):
        add(more(a,b),more(b,c),more(c,a));add(more(b,a),more(c,b),more(a,c))
    for x in t:
        for y in P:
            if y not in t:add(more(x,y))
        add(toward(x,t[(t.index(x)+1)%3]))
    for p in P:
        r=arc(n,p);add(toward(p,r[0]));add(-toward(p,r[-1]))
        for x,y in zip(r,r[1:]):add(-toward(p,y),toward(p,x))
        for x,y in combinations(r,2):
            add(-toward(p,y),gt(p,y,x),more(x,y))
            add(toward(p,x),gt(p,x,y),more(y,x))
            if y in t:add(-toward(p,y),gt(p,y,x))
            if x in t:add(toward(p,x),gt(p,x,y))
            if 'h' in flags:
                # If p is fixed in a half-plane and a x,y compare, then all cuts before and after apply.
                if y in t:add(-toward(p,y),R(p,y))
                if x in t:add(toward(p,x),R(p,x,-1))
        if 't' in flags:
            for x in r:
                if p not in t and x not in t:continue
                # a contact at x is farther than every preceding y if on its own half.
                # If px is not a record, earlier targets must have larger radius relative to O.
                if x in t:
                    add(-toward(p,x),R(p,x));add(toward(p,x),R(p,x,-1))
    # A barycentre at the MEC centre recovers all radial order comparisons.
    for x,y in permutations(P,2):
        add(*(gt(k,y,x) for k in t),more(x,y),*([] if x in t or y in t else [])) if (x in t or y in t) else None
        for w in t:
            add(*(gt(k,y,x) for k in t),-gt(w,x,y),more(x,y))
    z.end('radial')

def fan(z,t,flags=''):
    P=z.P;n=z.n;b=z.b;add=z.add;gt=z.gt;ge=z.ge;R=z.rec
    # Compare bisector directions of pairs in distinct shells.
    for p in (P if 'A' in flags else t):
        for a,b,c,d in combinations(arc(n,p),4):
            for i,j,k,l in ((a,c,b,d),(a,b,c,d)):
                e=EQ(z,p,i,j);f=EQ(z,p,k,l)
                for q in unroll(n,k,j) if (k==b and j==c) else ():
                    # q nearer to i than j (incl tie) means direction q <= bisector of ij
                    add(-e,-f,gt(q,i,j),gt(q,l,k))
    z.end('fan')

def fat(z,t,flags=''):
    P=z.P;n=z.n;b=z.b;add=z.add;gt=z.gt;ge=z.ge;R=z.rec
    # For an obtuse angle at k, i,j are farther apart. Conversely, equal-or-longer adjacent sides...
    for p in P:
        for i,k,j in combinations(arc(n,p),3):
            # angle i,k,j + angle j,p,i <= or >= pi, encoded by circledisk relation only if equalities expose arcs.
            # From two equal radii at p and pk near the circle, subgap has strong records
            if 'o' in flags:
                add(gt(p,i,j),gt(p,j,i),gt(p,k,j),GEO(z,i,k,j))
            if 'm' in flags:
                # Compare distances in the opposite angle at k when both nonlarger
                # as already encoded.
                pass
    z.end('fat')

def angles(z,t,flags=''):
    P=z.P;n=z.n;b=z.b;add=z.add;gt=z.gt;ge=z.ge;R=z.rec
    # thresholds >=60 and >60. >120 flags optional.
    def ge60(x,y,u):return z.var('g60',x,min(y,u),max(y,u))
    def gt60(x,y,u):return z.var('s60',x,min(y,u),max(y,u))
    def ge120(x,y,u):return z.var('g120',x,min(y,u),max(y,u))
    def gt120(x,y,u):return z.var('s120',x,min(y,u),max(y,u))
    def tr(a,b,c):
        for ge,gs in ((ge60,gt60),(ge120,gt120)):
            # a,b,c angles. if a is bigger than b, side opposite a is bigger
            add(-gs(*a),ge(*a))
            p=b[0];q=a[0];i=c[0]
            add(gt(i,q,p),-ge(*b),ge(*a));add(gt(i,q,p),-gs(*b),gs(*a))
            add(-gt(i,p,q),-ge(*b),gs(*a))
            add(gt(i,p,q),-ge(*a),ge(*b));add(gt(i,p,q),-gs(*a),gs(*b))
            add(-gt(i,q,p),-ge(*a),gs(*b))
        # thresholds from the angle sum pi
        add(-ge120(*a),gt60(*a))
        add(-ge120(*a),-ge60(*b));add(-ge120(*a),-ge60(*c))
        add(-ge60(*a),-ge60(*b),-gt60(*c))
        add(gt60(*a),gt60(*b),ge60(*c))
        add(-GEO(z,a[2],a[0],a[1]),gt60(*a))
        add(-ge120(*a),GEO(z,a[2],a[0],a[1]))
    for i,j,k in combinations(P,3):
        u,v,w=(i,j,k),(j,k,i),(k,i,j)
        tr(u,v,w);tr(v,w,u);tr(w,u,v)
    for i in P:
        seq=arc(n,i)
        for x,y in combinations(seq,2):
            if (y-x)%n>=2:
                for func in (ge60,ge120,gt60,gt120):
                    weak=ge60 if func in (ge60,gt60) else ge120
                    strong=gt60 if weak==ge60 else gt120
                    if func==weak:
                        add(-weak(i,(x+1)%n,y),strong(i,x,y))
                        add(-weak(i,x,(y-1)%n),strong(i,x,y))
        for x,y,w in combinations(seq,3):
            a=(i,x,y);br=(i,y,w);c=(i,x,w)
            add(-ge60(*a),-ge60(*br),ge120(*c))
            add(-ge60(*a),-gt60(*br),gt120(*c))
            add(-gt60(*a),-ge60(*br),gt120(*c))
            add(gt60(*a),gt60(*br),-gt120(*c))
            add(ge60(*a),gt60(*br),-ge120(*c))
            add(gt60(*a),ge60(*br),-ge120(*c))
            add(-ge120(*a),-ge60(*br));add(-ge60(*a),-ge120(*br))
    for x,y in zip(t,t[1:]+t[:1]):
        p=next(w for w in t if w not in (x,y))
        for k in unroll(n,x,y):
            add(gt60(p,x,y),ge120(k,x,y))
            add(ge60(p,x,y),gt120(k,x,y))
        for k in unroll(n,y,x):
            add(-gt60(p,x,y),gt60(k,x,y))
            add(-ge60(p,x,y),ge60(k,x,y))
    z.end('60deg')
def make(partition='875',laws='Ra',**args):
    z=base(partition=partition,**args)
    t=[0,int(partition[0]),int(partition[0])+int(partition[1])]
    if 'R' in laws:rad(z,t,laws)
    if 'A' in laws or 'F' in laws:fan(z,t,laws)
    if 'o' in laws:fat(z,t,laws)
    if 'a' in laws:angles(z,t,laws)
    return z
if __name__=='__main__':
    params=json.loads(sys.argv[1]) if len(sys.argv)>1 else {}
    print('REQUEST',params,flush=True)
    z=make(**params)
    r=bench(z,int(sys.argv[2]) if len(sys.argv)>2 else 100000,sys.argv[3:])
