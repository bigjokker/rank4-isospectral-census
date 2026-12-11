"""Decide all residual near-matches in the first inverse traversal using exact joint-level tests."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import fibres as f
scans=f.read(f.HERE/'REGISTER_FULL.json')
catalog=f.read(f.HERE/'REGISTER_INPUT.json')['rows']
out=[]
for row,inp in zip(scans,catalog,strict=True):
    assert row['ids']==inp['ids'] and len(row['witnesses'])+len(row['exceptions'])==row['leaves']
    if row['exceptions']:
        a=f.frozen([[row['scale']*x for x in r] for r in inp['grams'][0]])
        for q in map(f.frozen,row['exceptions']):
            bound=f.raw_bound(f.lcm(f.sturm(a)[0],f.sturm(q)[0]))
            aa,bb=f.hist(a,bound),f.hist(q,bound)
            j=next((i for i,(x,y) in enumerate(zip(aa,bb)) if x!=y),None)
            out.append(dict(ids=inp['ids'],gram=q,common_raw_bound=bound,
                gap=[j,aa[j],bb[j]] if j is not None else None))
f.dump(f.HERE/'RESIDUAL_GAPS.json',out)
print([(x['ids'],x['gap']) for x in out])

