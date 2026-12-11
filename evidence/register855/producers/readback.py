"""Join the independent covers to native data; verify each stored terminal decision and shell measurement."""
from collections import Counter,defaultdict
from itertools import combinations
from math import gcd,isqrt
from pathlib import Path
from fractions import Fraction
import hashlib,json,sys
here=Path(__file__).resolve().parent;base=here.parents[2]
edition=base/'fable/r180/nonsquare_fibres/census_clone'
sys.path.insert(0,str(edition))
import verify_fibres as v
read=lambda n:json.loads((here/(n+'.json')).read_bytes())
def rank(a,prime=1000033):
    rows=[[t%prime for t in r] for r in a]
    place=0
    for j in range(len(a[0])):
        who=next((k for k in range(place,len(rows)) if rows[k][j]),None)
        if who is None:continue
        rows[place],rows[who]=rows[who],rows[place]
        inv=pow(rows[place][j],-1,prime)
        for k in range(place+1,len(rows)):
            c=rows[k][j]*inv
            rows[k]=[(x-c*y)%prime for x,y in zip(rows[k],rows[place])]
        place+=1
    return place
def moment(x):
    return [x[i]*x[j]*(1+(i!=j)) for i in range(4) for j in range(i,4)]
def key(G):return tuple(map(tuple,G))
def add_native_scale(g,s):return [[s*t for t in row] for row in g]
def counts(G,n):
    return 2*v.half_histogram(G,n)[n]
def main():
    bank=read('REGISTER_INPUT');fw=read('REGISTER_FULL');rv=read('REVERSE_REGISTER')
    lower=read('STURM_FULL'); distinct=read('DISTINCT'); extras=read('RESIDUAL_GAPS')
    seals=read('SOURCE_AUDIT')
    for rel,digest in bank['input_pins'].items():assert hashlib.sha256((edition/rel).read_bytes()).hexdigest()==digest
    source=bank['rows'];assert len(source)==855 and bank['nonsquare_component_sizes']=={'2':855}
    assert len(rv)==858 and all(r['additional'] for r in rv[:3])
    cc=bank['control']
    for r,missing in zip(rv[:3],(2,0,1)):
        for g in r['additional']:assert v.find_isometry(cc['grams'][missing],g) is not None
    byid={j:g for rec in source for j,g in zip(rec['ids'],rec['grams'])}
    assert len(byid)==1710
    prior=json.loads((edition/'data/census75.json').read_bytes())['rows']
    registered={tuple(r['ids']) for r in source}
    published={tuple(r['register_ids']) for r in prior}
    overlap=registered & published
    assert overlap=={tuple(r['register_ids']) for r in prior if not r['square_det']}
    assert (len(overlap),len(registered-published),len(registered|published))==(21,834,909)
    extra={key(r['gram']):r for r in extras}
    tall=Counter(); g0_byid={}
    for row,left,right,s in zip(source,fw,rv[3:],lower,strict=True):
        ids=row['ids'];assert ids==left['ids']==right['ids']==s['ids']
        d=row['det'];assert isqrt(d)**2!=d and all(v.det_small(g)==d for g in row['grams'])
        assert all(gcd(*(x for r in g for x in r))==1 for g in row['grams'])
        scale=1+int(any(g[i][i]%2 for g in row['grams'] for i in range(4)))
        assert scale==s['scale']==left['scale']
        natives=[add_native_scale(G,scale) for G in row['grams']]
        red=[v.congr(G,U) for G,U in zip(natives,left['changes'],strict=True)]
        assert all(abs(v.det_small(U))==1 for U in left['changes'])
        assert v.sturm_raw(*natives)[1]==s['raw_sturm'] and s['nonisometric_pairs']==1
        assert not right['additional'] and len(left['witnesses'])+len(left['exceptions'])==left['leaves']
        assert len(right['witnesses'])==right['leaves']
        assert len({key(i['gram']) for i in left['witnesses']}|set(map(key,left['exceptions'])))==left['leaves']
        assert len({key(i['gram']) for i in right['witnesses']})==right['leaves']
        for tag,results,Glist,anchor in [('forward',left,red,red[0]),('reverse',right,natives,natives[1])]:
            members=set()
            for w in results['witnesses']:
                if 'gap' in w:
                    n,a,b=w['gap']
                    assert a!=b and (counts(anchor,n),counts(w['gram'],n))==(a,b)
                    tall[tag+'_gap']+=1
                else:
                    j=w['member'] if tag=='forward' else w['register_id']
                    assert abs(v.det_small(w['map']))==1 and v.congr(Glist[ids.index(j)],w['map'])==w['gram']
                    members.add(j);tall[tag+'_maps']+=1
            assert members==set(ids)
        for g in left['exceptions']:
            e=extra.pop(key(g));assert e['ids']==ids
            n,a,b=e['gap'];assert a!=b and (counts(red[0],n),counts(g,n))==(a,b)
            tall['resolved_gaps']+=1
        g0_byid[ids[0]]=row['grams'][0]
    assert not extra
    groups=defaultdict(list)
    for r in source:groups[r['det']].append(r['ids'][0])
    expected={tuple(sorted(pair)) for members in groups.values() for pair in combinations(members,2)}
    req=defaultdict(int)
    for i,j,n,_,_ in distinct:
        req[i]=max(req[i],n);req[j]=max(req[j],n)
    coeff={i:v.half_histogram(g0_byid[i],n) for i,n in req.items()}
    for i,j,n,a,b in distinct:
        expected.remove(tuple(sorted((i,j))))
        assert a!=b and (2*coeff[i][n],2*coeff[j][n])==(a,b)
    assert not expected
    ph={r['id']:r for r in read('PHASE')};local=read('LOCAL_RANK')
    assert set(r['id'] for r in local)==set(byid)
    ranks=Counter()
    for row in local:
        i,g=row['id'],row['gram'];U=row['basis_map']
        assert abs(v.det_small(U))==1 and v.congr(byid[i],U)==g
        exc=ph.get(i)
        levels=set(row['shells'])|set(exc['norms'] if exc else [])
        allvec=v.short_vectors_targets(g,max(levels),levels)
        halves={n:sorted(x for x in sh if next(y for y in x if y)>0) for n,sh in allvec.items()}
        moments=[[sum(m) for m in zip(*(moment(x) for x in halves[n]))] for n in row['shells']]
        assert moments==row['sums'] and rank(moments)==row['rank_witness']
        ranks[len(moments)]+=1
        if exc:
            T=exc['U']
            assert v.mat_mul(T,T)==v.eye(4) and abs(sum(T[i][i] for i in range(4)))==2 and v.congr(g,T)==g
            diffs=[]
            for n,sh,row_ in zip(exc['norms'],exc['shells'],exc['rows'],strict=True):
                x,y=sh;assert sorted([tuple(x),tuple(y)])==halves[n]
                tx=[sum(z*t for z,t in zip(r,x)) for r in T]
                assert tx==y or tx==[-t for t in y]
                diff=[t-z for t,z in zip(moment(x),moment(y))];assert diff==row_
                diffs.append(diff)
            assert all(rank(triple)==3 for triple in combinations(diffs,3))
    assert ranks=={10:1704,7:6} and len(extra)==0
    out=dict(spectra=len(source),determinants=len(groups),members=len(byid),smallest_det=min(groups),largest_det=max(groups),
        overlap_public_75=len(overlap),beyond_public_75=len(registered-published),union_with_public_75=len(registered|published),
        forward_leaves=sum(r['leaves'] for r in fw),reverse_leaves=sum(r['leaves'] for r in rv[3:]),terminals=dict(tall),
        distinct_same_determinant_witnesses=len(distinct),linear_ranks=ranks,exceptional_ids=sorted(ph),
        all_coefficient_and_map_witnesses_recomputed=True,levels_recomputed=len(lower),max_raw_sturm=max(r['raw_sturm'] for r in lower),
        max_level=max(max(r['levels']) for r in lower),half_vectors=sum(r['half_vectors'] for r in lower),source_pins=len(bank['input_pins']),
        prime_for_independent_rank_test=1000033,control_withheld_orders=3,manuscript_sha256=hashlib.sha256((here/'manuscript/DISCRIMINANT_61_R181.pdf').read_bytes()).hexdigest(),
        manuscript_commit='f67168f64c2e6ba075afc2476be13cde64ea1b09')
    (here/'READBACK.json').write_bytes((json.dumps(out,indent=2)+'\n').encode())
    print('PASS',out)
if __name__=='__main__':main()

