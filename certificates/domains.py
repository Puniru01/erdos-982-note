"""Coverage of all triangle data, and reconstruction of order-20 formulas.

The two lists of parameters below are intentionally derived separately:
coverage checks them against the domain table, and formula() checks them
again when selecting a generator. Both generators share the geometric code.
"""
from collections import Counter,defaultdict
from itertools import permutations,product
from pathlib import Path
from hashlib import sha256
import re,sys

MODELS=Path(__file__).resolve().parent/'order20'
sys.path.insert(0,str(MODELS/'Main'))

IDS = ('992 983 974 965 884-p 875-out 875-221 875-321 866-out 866-211 '
       '866-312 776-out 776-111 776-121 776-122 776-132 776-221 776-231').split()


def require(test, *msg):
    if not test:
        raise ValueError(msg)


def side_types():
    return [s for s in product((1,2,3), repeat=3)
            if set(s) == set(range(1,max(s)+1))]


def profile(label):
    """Encode the prescribed generator settings independently of the replay logic."""
    tag=label[1:]
    require(label.startswith('E') and tag in IDS,'unexpected domain',label)
    arm,_,suffix=tag.partition('-')
    p=dict(partition=arm,kids='jhwd',relays='235a',bands='d',flags='zj',
           laws='Rt',close='tpo4',vector='d',run=True)
    if suffix.isdecimal():
        p['order']=list(map(int,suffix))
    elif suffix:
        p['domain']={'p':'paired','out':'outside'}[suffix]
    if arm in ('866','776') or tag=='875-321':
        p.update(depth='arcml',six='y',polygons='qpf',deleted='rd',physical='s')
    return p


def included(tag, arms, lengths):
    a, _, code = tag.partition('-')
    if tuple(map(int,a)) != arms:
        return False
    u,v,w = lengths
    if not code:
        return True
    if code.isdigit():
        return tuple(map(int,code)) == lengths
    if tag == '884-p':
        return u <= v
    if tag == '875-out':
        return v > u or v <= w
    if tag == '866-out':
        return v <= w and u <= w
    if tag == '776-out':
        return u <= v < w
    raise ValueError(tag)


def coverage(cases):
    # Reindex the three arcs along with their physical lengths. Every
    # permutation is induced by a rotation or reflection of the contacts.
    arms = [s for s in product(range(1,10), repeat=3) if sum(s)==20]
    orders = side_types()
    require(len(arms)==36 and len(orders)==13, 'sizes')
    canonical = defaultdict(set)
    normalized = defaultdict(set)
    raw = Counter()
    for arcs,order in product(arms,orders):
        accepted = set()
        representatives = set()
        for p in permutations(range(3)):
            a = tuple(arcs[i] for i in p)
            b = tuple(order[i] for i in p)
            if all(a[j] > a[j+1] or a[j] == a[j+1] and b[j] <= b[j+1]
                   for j in (0,1)):
                representatives.add((a,b))
            for tag in IDS:
                if included(tag,a,b):
                    accepted.add(tag)
                    canonical[tag].add(b)
        require(len(accepted)==1,'coverage or overlap',arcs,order,accepted)
        require(len(representatives)==1,'normalization',arcs,order)
        a,b = representatives.pop()
        tag = accepted.pop()
        require(included(tag,a,b),'normalized instance not covered',a,b,tag)
        normalized[tag].add((a,b))
        raw[tag] += 1
    require(set(raw)==set(IDS), 'missing cases', raw)
    require(len(set().union(*normalized.values()))==sum(map(len,normalized.values()))==84,
            'normal form count')
    require(set(cases)=={'E'+s for s in IDS},'wrong domain list')
    for tag in IDS:
        c=cases['E'+tag]
        require(c['input']['settings']==profile('E'+tag),'options',tag)
        require(c['raw_types']==raw[tag] and c['normalized_types']==len(normalized[tag]),'counts',tag)
    print('PASS order 20 coverage: 468 ordered types, 84 canonical types, 18 proof domains.',flush=True)

def formula(label,case):
    from children import make6
    m=re.fullmatch(r"E(992|983|974|965|884|875|866|776)(?:-([123]{3}|p|out))?",label)
    require(m is not None,"unrecognized domain")
    part,order=m.groups()
    params=dict(partition=part,kids="jhwd",relays="235a",bands="d",
                flags="zj",laws="Rt",close="tpo4",vector="d",run=True)
    if order=="p":
        require(part=="884","unregistered reflection")
        params["domain"]="paired"
    elif order=="out":
        require(part in ("875","866","776"),"unregistered complementary domain")
        params["domain"]="outside"
    elif order: params["order"]=list(map(int,order))
    gen=make6
    if label in ("E875-321","E866-out","E776-out","E866-211","E776-111","E776-121","E866-312","E776-122","E776-132","E776-221","E776-231"):
        from deletion_orders import make11
        params.update(depth="arcml",six="y",polygons="qpf",deleted="rd",physical="s")
        gen=make11
    record=case
    require(record["input"]["settings"]==params,"wrong model")
    z=gen(**{k:v for k,v in params.items() if k!="domain"})
    if order=="p":
        z.add(-z.gt(8,0,16))  # AB <= BC after a reflection
    if order=="out" and part=="776":
        z.add(-z.gt(7,0,14))   # AB <= BC
        z.add(z.gt(14,0,7))    # CA > BC
    if order=="out" and part=="866":
        z.add(-z.gt(14,8,0))    # BC <= CA
        z.add(-z.gt(0,8,14))    # AB <= CA
    if order=="out" and part=="875":
        z.add(z.gt(8,15,0),-z.gt(15,8,0))  # BC > AB or BC <= CA
    cnf=z.dimacs()
    require(record["input"]["sha256"]==sha256(cnf).hexdigest(),"CNF changed")
    info=case['input']
    require(len(cnf)==info['bytes'],'formula size')
    require(cnf.split(b'\n',1)[0]==f"p cnf {info['vars']} {info['clauses']}".encode('ascii'),'header')
    return cnf
