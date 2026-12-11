"""Exact rank-four fibre replay with an integer ellipsoid counter and an independent extension search."""
from pathlib import Path
from collections import Counter
from functools import lru_cache
from itertools import product, combinations
from math import gcd, isqrt, lcm
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EDITION = ROOT / 'fable/r180/nonsquare_fibres/census_clone'
sys.path.insert(0, str(EDITION))
from verify_fibres import lll_reduce_gram  # only for faster coordinates; we verify the unimodular map

def read(p):
    return json.loads(p.read_bytes())

def dump(p, data):
    p.write_bytes((json.dumps(data, separators=(',', ':'))+'\n').encode())

def frozen(m):
    return tuple(map(tuple,m))

def minor(m,i,j):
    return tuple(tuple(v for b,v in enumerate(row) if b!=j) for a,row in enumerate(m) if a!=i)

@lru_cache(32000)
def det(m):
    return sum((-1)**j * v * det(minor(m,0,j)) for j,v in enumerate(m[0])) if m else 1

def bil(g,u,v):
    return sum(ui * sum(a*b for a,b in zip(r,v)) for ui,r in zip(u,g))

def adj(g):
    return tuple(tuple((-1)**(i+j)*det(minor(g,j,i)) for j in range(len(g))) for i in range(len(g)))

def transpose(m):
    return tuple(zip(*m))

def reduce_gram(g):
    h,u=lll_reduce_gram([list(r) for r in g])
    h,u=frozen(h),frozen(u)
    cols=transpose(u)
    assert abs(det(u))==1 and h==tuple(tuple(bil(g,a,b) for b in cols) for a in cols)
    return h,u

def vectors(g, bound):
    """Fix the tail using coordinate bounds and solve the quadratic for the first coordinate exactly."""
    if not g:
        yield 0,()
        return
    d=det(g)
    assert d>0
    a=g[0][0]
    limits=[isqrt(bound*det(minor(g,i,i))//d) for i in range(1,len(g))]
    h=minor(g,0,0)
    for tail in product(*(range(-j,j+1) for j in limits)):
        c=bil(h,tail,tail)
        b=sum(x*y for x,y in zip(g[0][1:],tail))
        disc=b*b+a*(bound-c)
        if disc<0:
            continue
        v=isqrt(disc)
        for x in range(-((b+v)//a),(-b+v)//a+1):
            yield a*x*x+2*b*x+c,(x,)+tail

@lru_cache(3000)
def hist(g, bound):
    counts=[0]*(bound+1)
    for n,_ in vectors(g,bound):
        counts[n]+=1
    return tuple(counts)

def iso(g,h):
    """Columns realizing h in g, searched from their exact individual norm lists."""
    if det(g)!=det(h):return None
    norms=[h[i][i] for i in range(4)]
    buckets={n:[] for n in norms}
    for n,u in vectors(g,max(norms)):
        if n in buckets:buckets[n].append(u)
    order=sorted(range(4),key=lambda i:len(buckets[norms[i]]))
    slots={}
    def visit(k):
        if k==4:
            u=transpose([slots[i] for i in range(4)])
            assert abs(det(u))==1
            return u
        i=order[k]
        for v in buckets[norms[i]]:
            if all(bil(g,v,w)==h[i][j] for j,w in slots.items()):
                slots[i]=v
                u=visit(k+1)
                if u:return u
                del slots[i]
        return None
    return visit(0)

def inverse(g):
    bound=max(64,max(row[i] for i,row in enumerate(g))*2+8)
    d=det(g)
    reached=Counter();leaves=set()
    def grow(P):
        nonlocal bound
        reached[len(P)]+=1
        while True:
            base=hist(P,bound); target=hist(g,bound)
            if any(a>b for a,b in zip(base,target)):return
            first=next((n for n,(a,b) in enumerate(zip(base,target)) if a<b),None)
            if first is not None:break
            bound*=2
        k=len(P)
        if k and first<P[-1][-1]:return
        diag=[P[i][i] for i in range(k)]
        cols=[range(0 if i==0 else -(m//2),m//2+1) for i,m in enumerate(diag)]
        A=adj(P)
        def extensions():
            if k<3:
                yield from product(*cols)
                return
            for y in product(*cols[:2]):
                a=A[2][2]
                b=sum(A[2][j]*y[j] for j in range(2))
                c=bil(minor(A,2,2),y,y)+d-det(P)*first
                ds=b*b-a*c
                if ds<0 or (s:=isqrt(ds))**2!=ds:continue
                for num in sorted({-b-s,-b+s}):
                    z,r=divmod(num,a)
                    if not r and z in cols[2]:yield y+(z,)
        for x in extensions():
            Q=tuple(r+(v,) for r,v in zip(P,x))+(x+(first,),)
            if k and any((n:=first+bil(P,w,w)+2*sum(i*j for i,j in zip(x,w))) < first or
                         (n<=bound and not target[n]) for w in product((-1,0,1),repeat=k) if any(w)):
                continue
            if k==3:
                assert det(Q)==d
                leaves.add(Q)
            elif det(Q)>0:
                grow(Q)
    grow(())
    return sorted(leaves),bound,dict(sorted(reached.items()))

def sturm(g):
    d=det(g); a=adj(g)
    den=d//gcd(d,*(x for r in a for x in r))
    N=den*(2 if any((den*a[i][i]//d)%2 for i in range(4)) else 1)
    return N,raw_bound(N)

def raw_bound(N):
    index=N; n=N; p=2
    while p*p<=n:
        if n%p==0:
            index=index//p*(p+1)
            while n%p==0:n//=p
        p+=1
    if n>1:index=index//n*(n+1)
    return 2*(index//6)

def register():
    grams=[]
    data=EDITION/'data'
    for seg in read(data/'source_manifest.json')['register_delta_chain']:
        payload=read(EDITION/seg['file'])
        assert payload['first_id']==len(grams)
        grams.extend(payload['grams'])
    return [tuple(tuple(v//gcd(*(a for row in G for a in row)) for v in r) for r in G) for G in grams]

def requested():
    panel=read(ROOT/'bot_work/round180/astra/NEXT_PANEL.json')
    control=panel['concealed_member_control']
    rows=[(control['ids'],'triple control')]+[(r['ids'],'R180') for r in panel['cases']]
    for s in read(ROOT/'fable/r180/nonsquare_fibres/NEXT_TARGETS.json'):
        if s['labels'][0] in {'R289','P5.R135.1','P5.R135.2','R329','P5.R329.1','DUAL.R329','R262'}:
            rows.append((s['ids'],s['labels'][0]))
    return rows

def run(stage):
    rows=requested();gr=register()
    cand=HERE/'ANCHOR_LEAVES.json'
    if stage=='generate':
        evidence=[]
        for ids,label in rows:
            g=gr[ids[0]]
            assert all(g[j][j]%2==0 for j in range(4))
            h,u=reduce_gram(g)
            leaves,bound,nodes=inverse(h)
            evidence.append(dict(id=ids[0],change=u,leaves=leaves,window=bound,nodes=nodes))
            print(label,ids[0],len(leaves),nodes,flush=True)
        dump(cand,evidence)
        return
    source=read(cand);results=[]
    for (ids,label),f in zip(rows,source,strict=True):
        assert f['id']==ids[0]
        raw=[gr[i] for i in ids]
        gs=[reduce_gram(g)[0] for g in raw]
        lv,b=sturm(gs[0])
        assert all(sturm(x)==(lv,b) for x in gs)
        theta=hist(gs[0],b)
        assert all(hist(x,b)==theta for x in gs[1:])
        assert all(iso(x,y) is None for x,y in combinations(gs,2))
        evidence=[]; seen=set();new=[]
        for n,q in enumerate(map(frozen,f['leaves'])):
            also=hist(q,f['window'])
            orig=hist(gs[0],f['window'])
            gap=next((j for j,(s,t) in enumerate(zip(orig,also)) if s!=t),None)
            if gap is not None:
                evidence.append(dict(leaf=n,gap=[gap,orig[gap],also[gap]]))
                continue
            for member,gg in zip(ids,gs):
                u=iso(gg,q)
                if u:
                    evidence.append(dict(leaf=n,member=member,map=u));seen.add(member);break
            else:
                level=lcm(lv,sturm(q)[0])
                bound=raw_bound(level)
                ref,other=hist(gs[0],bound),hist(q,bound)
                j=next((i for i,(x,y) in enumerate(zip(ref,other)) if x!=y),None)
                if j is None:
                    new.append(dict(leaf=n,gram=q,common_level=level,raw_sturm=bound))
                else:
                    evidence.append(dict(leaf=n,gap=[j,ref[j],other[j]]))
        assert seen==set(ids)
        results.append(dict(ids=ids,label=label,det=det(gs[0]),level=lv,raw_sturm=b,leaves=len(f['leaves']),
                       changes=[reduce_gram(z)[1] for z in raw],witnesses=evidence,candidates=new,
                       theta_sha256=hashlib.sha256(json.dumps(theta,separators=(',',':')).encode()).hexdigest(),
                       automorphism_scope='pairwise nonisometry by exhaustive native columns'))
        print(label,len(seen),'known',len(new),'new candidates',flush=True)
        dump(HERE/'FIBRES.json',dict(anchor_sha256=hashlib.sha256(cand.read_bytes()).hexdigest(),rows=results))
if __name__=='__main__':
    run(sys.argv[1])

