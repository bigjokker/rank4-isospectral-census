"""Replay every component from its opposite member in the unchanged public v2026-12-10 reader."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import hashlib,json,sys
here=Path(__file__).resolve().parent;root=here.parents[2]
repo=root/'fable/r180/nonsquare_fibres/census_clone'
sys.path.insert(0,str(repo))
import verify_fibres as v

def cover(arg):
    row,selected=arg
    ids=row['ids'];gs=row['grams']
    s=1+int(any(g[i][i]%2 for g in gs for i in range(4)))
    native=[[[s*x for x in r] for r in g] for g in gs]
    anchor,U=v.lll_reduce_gram(native[-1])
    leaves,w,nodes=v.blind_inverse_candidates(anchor);ref=v.half_histogram(anchor,w)
    seen=set();items=[];pending=[]
    for q in leaves:
        h=v.half_histogram(q,w)
        n=min((i for i in set(ref)|set(h) if ref[i]!=h[i]),default=None)
        if n is not None:
            items.append(dict(gram=q,gap=[n,2*ref[n],2*h[n]]));continue
        for i in selected:
            A=v.find_isometry(native[i],q)
            if A is not None:
                assert abs(v.det_small(A))==1 and v.congr(native[i],A)==q
                seen.add(ids[i]);items.append(dict(gram=q,register_id=ids[i],map=A));break
        else:
            _,B=v.sturm_raw(q,anchor);a,b=v.half_histogram(anchor,B),v.half_histogram(q,B)
            n=min((j for j in set(a)|set(b) if a[j]!=b[j]),default=None)
            if n is None:pending.append(q)
            else:items.append(dict(gram=q,gap=[n,2*a[n],2*b[n]]))
    assert seen=={ids[i] for i in selected}
    return dict(ids=ids,anchor_id=ids[-1],window=w,leaves=len(leaves),nodes=nodes,witnesses=items,additional=pending)

if __name__=='__main__':
    d=json.loads((here/'REGISTER_INPUT.json').read_bytes());ctrl=d['control']
    items=[(ctrl,s) for s in [[0,1],[1,2],[0,2]]]+[(r,[0,1]) for r in d['rows']]
    with ProcessPoolExecutor(max_workers=int(sys.argv[1])) as ex:
        rows=list(ex.map(cover,items,chunksize=2))
    for i,r in enumerate(rows[:3]):
        missing=next(k for k in range(3) if k not in items[i][1])
        assert r['additional'] and all(v.find_isometry(ctrl['grams'][missing],g) is not None for g in r['additional'])
    (here/'REVERSE_REGISTER.json').write_bytes((json.dumps(rows,separators=(',',':'))+'\n').encode())
    print('Reverse covers',len(rows)-3,'leaves',sum(r['leaves'] for r in rows[3:]),'unbound',[(r['ids'], len(r['additional'])) for r in rows[3:] if r['additional']])

