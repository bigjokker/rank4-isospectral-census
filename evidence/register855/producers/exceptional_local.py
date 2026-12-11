"""Antipodal two-point shell measurements at the six exceptional members."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import fibres as f
from local_and_scope import moment,basis

def noncentral(g):
    norms=[r[i] for i,r in enumerate(g)]
    cand=defaultdict(list)
    for n,x in f.vectors(g,max(norms)):
        if n in norms:cand[n].append(x)
    by=[]
    def build(cols):
        j=len(cols)
        if j==4:
            u=f.transpose(cols)
            assert abs(f.det(u))==1
            by.append(u);return
        for x in cand[norms[j]]:
            if all(f.bil(g,y,x)==g[i][j] for i,y in enumerate(cols)):
                build(cols+[x])
    build([])
    identity=lambda u,sign:all(u[i][j]==sign*(i==j) for i in range(4) for j in range(4))
    assert len(by)==4
    U=next(u for u in by if not identity(u,1) and not identity(u,-1))
    U2=tuple(tuple(sum(U[i][k]*U[k][j] for k in range(4)) for j in range(4)) for i in range(4))
    assert identity(U2,1)
    return U

def antipode(x):
    return tuple(x) if next(y for y in x if y)>0 else tuple(-i for i in x)

def run(r):
    g=f.frozen(r['gram']);U=noncentral(g)
    for scale in [8,16,35,70,140]:
        cap=max(row[i] for i,row in enumerate(g))*scale
        shells=defaultdict(list)
        for n,x in f.vectors(g,cap):
            if n and x==antipode(x):shells[n].append(x)
        meas={}
        for n,sh in sorted(shells.items()):
            if len(sh)!=2:continue
            x,y=sh
            t=tuple(sum(a*b for a,b in zip(z,x)) for z in U)
            if antipode(t)==y:
                meas[n]=[a-b for a,b in zip(moment(x),moment(y))]
        # Rank-3 antisymmetric subspace. Five full-spark rows recover any vector up to sign.
        # Try deterministic rotations to allow many repeated projective directions.
        for offset in [0,1,5,12,24,50]:
            pick=[]
            keys=list(meas)
            for n in keys[offset:]+keys[:offset]:
                if all(len(basis({i:meas[i] for i in (*ss,n)}))==len(ss)+1 for ss in combinations(pick,min(2,len(pick)))):
                    pick.append(n)
                    if len(pick)==5:
                        assert all(len(basis({i:meas[i] for i in ss}))==3 for ss in combinations(pick,3))
                        return dict(id=r['id'],gram=g,U=U,aut_order=4,trace=sum(U[i][i] for i in range(4)),
                            cap=cap,norms=pick,shells=[shells[n] for n in pick],rows=[meas[n] for n in pick])
    return dict(id=r['id'],unresolved=True)

if __name__=='__main__':
    local=f.read(f.HERE/'LOCAL_RANK.json')
    out=[run(r) for r in local if r['rank_witness']!=10]
    f.dump(f.HERE/'PHASE.json',out)
    print([(r['id'],r.get('trace'),r.get('norms')) for r in out])

