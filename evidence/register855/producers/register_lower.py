"""Independent all-degree lower bounds using native Gram matrices, PARI and the common modular level."""
from array import array
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import lcm
from pathlib import Path
import hashlib,json,sys,time

HERE=Path(__file__).resolve().parent

def level(g):
    n=len(g);a=[[Fraction(v) for v in row]+[Fraction(i==j) for j in range(n)] for i,row in enumerate(g)]
    for k in range(n):
        p=a[k][k]
        assert p>0
        a[k]=[x/p for x in a[k]]
        for i in range(n):
            if i!=k:
                q=a[i][k];a[i]=[x-q*y for x,y in zip(a[i],a[k])]
    return lcm(*[(a[i][n+j]/(2 if i==j else 1)).denominator for i in range(n) for j in range(n)])

@lru_cache
def pari():
    from cypari2 import Pari
    p=Pari()
    p.allocatemem(128*1024**2,384*1024**2,silent=True)
    return p

def check(row):
    start=time.monotonic();p=pari()
    raw=row['grams'];s=1+int(any(g[i][i]%2 for g in raw for i in range(4)))
    values=[[[s*x for x in r] for r in g] for g in raw]
    levels=[level(g) for g in values];N=lcm(*levels)
    index=N
    for prime in p.factorint(N)[0]:index=index//int(prime)*(int(prime)+1)
    bound=2*(index//6)
    forms=[p.matrix(4,4,[x for r in g for x in r]) for g in values]
    noniso=[p.qfisom(a,b)==0 for a,b in combinations(forms,2)]
    assert all(noniso) and all(int(p.matdet(g))==row['det']*s**4 for g in forms)
    hs=[p.qfrep(g,bound,0) for g in forms]
    assert all(h==hs[0] for h in hs) and len(hs[0])==bound
    buf=array('I',hs[0].python())
    if sys.byteorder!='little':buf.byteswap()
    return dict(ids=row['ids'],scale=s,levels=levels,raw_sturm=bound,nonisometric_pairs=len(noniso),
        half_coefficients_sha256=hashlib.sha256(buf.tobytes()).hexdigest(),half_vectors=sum(buf),
        seconds=round(time.monotonic()-start,3),pari_version=str(p.version()))

def save(path,data):path.write_bytes((json.dumps(data,separators=(',',':'))+'\n').encode())

if __name__=='__main__':
    d=json.loads((HERE/'REGISTER_INPUT.json').read_bytes())
    if sys.argv[1]=='pilot':
        rows=[d['control'],next(r for r in d['rows'] if r['ids'][0]==4496),d['rows'][0]]
    elif sys.argv[1]=='full':
        assert len(json.loads((HERE/'STURM_PILOT.json').read_bytes()))==3
        rows=d['rows']
    else:raise ValueError('use pilot or full')
    target=HERE/('STURM_'+sys.argv[1].upper()+'.json')
    data=[];start=time.time()
    with ProcessPoolExecutor(max_workers=int(sys.argv[2])) as ex:
        for i,r in enumerate(ex.map(check,rows,chunksize=1)):
            data.append(r)
            if len(rows)<20 or (i+1)%60==0:
                print(i+1,r['ids'],r['half_vectors'],r['seconds'],'s, wall',round(time.time()-start,1),flush=True)
                save(target,data)
    save(target,data)

