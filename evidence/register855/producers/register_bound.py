"""Sparse exhaustive inverse cover of the nonsquare two-member components, at a fixed common scale."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import gcd,isqrt
from pathlib import Path
import hashlib,json,sys,time
sys.path.insert(0,str(Path(__file__).resolve().parent))
import fibres as f

HERE=f.HERE
def freeze():
    gs=[];nbr={};labels={};pins={}
    for seg in f.read(f.EDITION/'data/source_manifest.json')['register_delta_chain']:
        path=f.EDITION/seg['file'];d=f.read(path)
        pins[seg['file']]=hashlib.sha256(path.read_bytes()).hexdigest()
        assert d['first_id']==len(gs)
        gs.extend(d['grams'])
        for i,j,tag in d['edges']:
            nbr.setdefault(i,set()).add(j);nbr.setdefault(j,set()).add(i)
            labels.setdefault(tuple(sorted((i,j))),set()).add(tag)
    def primitive(g):
        c=gcd(*(x for row in g for x in row))
        return tuple(tuple(x//c for x in row) for row in g)
    components=[];remaining=set(range(len(gs)))
    while remaining:
        to_visit=[min(remaining)]; comp=set(to_visit)
        while to_visit:
            for j in nbr.get(to_visit.pop(),()):
                if j not in comp:
                    comp.add(j);to_visit.append(j)
        remaining-=comp
        members=sorted(comp);G=[primitive(gs[i]) for i in members]
        d=f.det(G[0]);assert all(f.det(g)==d for g in G)
        components.append((d,members,G))
    subset=[(d,m,g) for d,m,g in sorted(components) if len(m)==2 and isqrt(d)**2!=d]
    assert len(subset)==855
    panel={i*(len(subset)-1)//12 for i in range(13)}
    panel.add(max(range(len(subset)),key=lambda i:max(subset[i][2][0][j][j] for j in range(4))))
    rows=[dict(det=d,ids=m,grams=g,labels=sorted(labels[tuple(m)])) for d,m,g in subset]
    ctrl=next(dict(det=d,ids=m,grams=g) for d,m,g in components if m==[208,209,750])
    f.dump(HERE/'REGISTER_INPUT.json',dict(input_pins=pins,components=len(components),
           nonsquare_component_sizes=dict(Counter(len(m) for d,m,g in components if isqrt(d)**2!=d)),
           pilot=sorted(panel),rows=rows,control=ctrl))
    print('frozen',len(rows),'pilot',len(panel),flush=True)

def explore(anchor):
    start=max(64,3*max(r[i] for i,r in enumerate(anchor)))
    cap=start;target=Counter(n for n,_ in f.vectors(anchor,cap));leaves=set();nodes=Counter()
    def grow(P):
        nonlocal target,cap
        k=len(P);nodes[k]+=1
        while True:
            prefix=Counter(n for n,_ in f.vectors(P,cap))
            if any(v>target[n] for n,v in prefix.items()):return
            m=min((n for n,v in target.items() if v>prefix[n]),default=None)
            if m is not None and (not k or 3*m<=cap):break
            cap=max(cap*2,3*m if m is not None else 0)
            target=Counter(n for n,_ in f.vectors(anchor,cap))
        if k and m<P[-1][-1]:return
        options=[]
        for i in range(k):
            a=P[i][i];s=m+a
            opts=sorted({(n-s)//2 for n in target if abs(n-s)<=a and (n-s)%2==0 and (i or n>=s) and 2*s-n in target})
            if not opts:return
            options.append(opts)
        shifts=[(w,f.bil(P,w,w)) for w in product((-1,0,1),repeat=k) if any(w)]
        if k==3:
            A=f.adj(P);d=f.det(P)*m-f.det(anchor)
        for x in product(*options):
            if k==3 and f.bil(A,x,x)!=d:continue
            if any((z:=m+b+2*sum(a*c for a,c in zip(x,w)))<m or (z<=cap and z not in target) for w,b in shifts):continue
            Q=tuple(r+(v,) for r,v in zip(P,x))+(x+(m,),)
            if k==3:leaves.add(Q)
            elif f.det(Q)>0:grow(Q)
    grow(())
    return sorted(leaves),cap,dict(nodes)

def test(item):
    row,accepted=item
    f.hist.cache_clear();f.det.cache_clear()
    t=time.perf_counter()
    native=[f.frozen(g) for g in row['grams']]
    scale=1+int(any(r[i]%2 for i,r in enumerate(native[0])))
    rescale=lambda g:tuple(tuple(scale*a for a in r) for r in g)
    anchor,amap=f.reduce_gram(rescale(native[0]))
    candidates,window,nodes=explore(anchor)
    maps=[f.reduce_gram(rescale(native[k])) for k in accepted]
    owner={row['ids'][k]:z[0] for k,z in zip(accepted,maps)}
    ref=Counter(n for n,_ in f.vectors(anchor,window))
    wit=[];exceptions=[]
    for g in candidates:
        h=Counter(n for n,_ in f.vectors(g,window))
        gap=min((n for n in h.keys()|ref.keys() if h[n]!=ref[n]),default=None)
        if gap is not None:
            wit.append(dict(gram=g,gap=[gap,ref[gap],h[gap]]));continue
        for i,c in owner.items():
            u=f.iso(c,g)
            if u:
                wit.append(dict(gram=g,member=i,map=u));break
        else:exceptions.append(g)
    result=dict(ids=row['ids'],det=row['det'],scale=scale,anchor_map=amap,accepts=list(owner),
        changes=[z[1] for z in maps],window=window,nodes=nodes,leaves=len(candidates),
        witnesses=wit,exceptions=exceptions,seconds=round(time.perf_counter()-t,3))
    assert len(wit)+len(exceptions)==len(candidates)
    return result

if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='freeze':freeze();sys.exit()
    inputs=f.read(HERE/'REGISTER_INPUT.json')
    if mode=='pilot':
        items=[(inputs['control'],[0,1])]+[(inputs['rows'][j],[0,1]) for j in inputs['pilot']]
    elif mode=='full':
        prior=f.read(HERE/'REGISTER_PILOT.json')
        assert prior[0]['exceptions'] and not any(r['exceptions'] for r in prior[1:])
        items=[(r,[0,1]) for r in inputs['rows']]
    else:raise ValueError(mode)
    out=HERE/('REGISTER_'+mode.upper()+'.json')
    start=time.time()
    with ProcessPoolExecutor(max_workers=int(sys.argv[2])) as ex:
        data=[]
        for i,r in enumerate(ex.map(test,items,chunksize=1)):
            data.append(r)
            if mode=='pilot' or (i+1)%50==0 or r['exceptions']:
                print(i+1,r['ids'],r['leaves'],'exceptions',len(r['exceptions']),'sec',r['seconds'],'wall',round(time.time()-start,1),flush=True)
                f.dump(out,data)
    f.dump(out,data)

