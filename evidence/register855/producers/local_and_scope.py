"""Separate the registered spectra and certify full local shell rank wherever ten witnesses suffice."""
from collections import defaultdict, Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import fibres as f

def moment(x):
    return [x[i]*x[j]*(1 if i==j else 2) for i in range(4) for j in range(i,4)]

def basis(rows,prime=1000003):
    piv={};sel=[]
    for n,r in sorted(rows.items()):
        v=[x%prime for x in r]
        for k,w in sorted(piv.items()):
            c=v[k]
            if c:v=[(x-c*y)%prime for x,y in zip(v,w)]
        pivot=next((i for i,t in enumerate(v) if t),None)
        if pivot is None:continue
        inv=pow(v[pivot],-1,prime);piv[pivot]=[x*inv%prime for x in v];sel.append(n)
        if len(piv)==10:break
    return sel

def audit(arg):
    idx,g=arg;g,U=f.reduce_gram(f.frozen(g))
    for mult in [2,5,12]:
        cap=mult*max(g[i][i] for i in range(4))
        shell=defaultdict(lambda:[0]*10)
        for n,x in f.vectors(g,cap):
            if n and next(y for y in x if y)>0:
                v=moment(x);a=shell[n]
                for i in range(10):a[i]+=v[i]
        k=basis(shell)
        if len(k)==10:break
    return dict(id=idx,rank_witness=len(k),gram=g,basis_map=U,cap=cap,shells=k,sums=[shell[n] for n in k])

def distinct(rows):
    groups=defaultdict(list)
    for r in rows:groups[r['det']].append(r)
    witnesses=[]
    for d,rs in groups.items():
        if len(rs)<2:continue
        gs=[f.reduce_gram(f.frozen(r['grams'][0]))[0] for r in rs]
        cap=max(3*g[i][i] for g in gs for i in range(4))
        remains=set(combinations(range(len(rs)),2))
        while remains:
            h=[Counter(n for n,_ in f.vectors(g,cap)) for g in gs]
            before=len(remains)
            for i,j in list(remains):
                a,b=h[i],h[j]
                n=min((n for n in a.keys()|b.keys() if a[n]!=b[n]),default=None)
                if n is not None:
                    witnesses.append([rs[i]['ids'][0],rs[j]['ids'][0],n,a[n],b[n]])
                    remains.remove((i,j))
            if remains and before==len(remains) and cap>1000000:
                raise RuntimeError(('ambiguous same-determinant spectra',d,remains))
            cap*=2
    return sorted(witnesses)

if __name__=='__main__':
    rows=f.read(f.HERE/'REGISTER_INPUT.json')['rows']
    separates=distinct(rows);f.dump(f.HERE/'DISTINCT.json',separates)
    members=[i for r in rows for i in zip(r['ids'],r['grams'])]
    with ProcessPoolExecutor(max_workers=int(sys.argv[1])) as ex:
        result=list(ex.map(audit,members,chunksize=3))
    f.dump(f.HERE/'LOCAL_RANK.json',result)
    print('Distinctness',len(separates),'certificates. Local linear ranks',dict(Counter(r['rank_witness'] for r in result)))

