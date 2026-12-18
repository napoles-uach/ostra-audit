"""Check the independent 120-case matrix, including the exact gradient directions."""
import csv
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Run without -O")
folder = Path(sys.argv[1])
inputs = Path(__file__).resolve().parent.parent / 'verification/explorer1-2026-12-17'
geo = json.loads((inputs/'inputs.json').read_text())
with (inputs/'translation_matrix_raw.csv').open() as stream:
    rows = list(csv.DictReader(stream))
keys = [(r['mask'],r['centre'],r['path']) for r in rows]
assert len(rows) == 120
assert set(keys) == set(itertools.product(geo['masks'],geo['centres'],['new','update']))
# Values reported by Explorer 1 for the isolated pair, from mpmath.
ref = -0.00057602503015701183
grad = [s*1.6106020781384856e-6*u for s in (-1,1) for u in geo['bond_unit_vector']]
lines = []
expected = []
for mask,name,path in keys:
    periodic = geo['masks'][mask]
    values = [*periodic, int(path == 'update')]
    centre = geo['centres'][name]
    coords = [[c+v for c,v in zip(centre,site)] for site in geo['pair_centred_at_origin']]
    for site,target in zip(geo['pair_centred_at_origin'],coords):
        for v,t in zip(site,target):
            values.extend((60+v,t))
    lines.append(' '.join(map(str,values)))
    expected.append(any(periodic) and any(not p and math.floor(x/120)!=math.floor(y/120)
                                         for p,x,y in zip(periodic,*coords)))
assert sum(expected) == 22
results = []
for tag in ['stock','wrap']:
    proc = subprocess.run([folder/('replay-'+tag)],input='\n'.join(lines)+'\n',
                          text=True,stdout=subprocess.PIPE,check=True)
    out = proc.stdout.splitlines()
    assert len(out) == len(rows)
    for r,key,cross,line in zip(rows,keys,expected,out):
        e,*g = map(float,line.split())
        assert len(g)==6 and all(map(math.isfinite,[e,*g]))
        dg = max(abs(a-b) for a,b in zip(g,grad))
        assert not r['error'] and (r['ok']=='False') == cross
        if tag=='stock':
            assert abs(e-float(r['E'])) < 1e-15
            assert abs(dg-float(r['max_dg_vs_ref'])) < 1e-15
        if tag=='stock' and cross:
            assert max(map(abs,[e,*g])) < 1e-15
        else:
            assert max(abs(e-ref),dg) < 1e-15
        results.append([tag,*key,e,dg,e-float(r['E'])])
with (folder/'replay.csv').open('w',newline='') as f:
    writer = csv.writer(f,lineterminator='\n')
    writer.writerow('build mask centre path E max_dg_vs_ref E_minus_linux_stock'.split())
    writer.writerows(results)
print('Stock vs Linux max absolute energy difference',max(abs(r[-1]) for r in results[:120]))
print('Selective wrap vs reference max absolute energy and gradient differences',
      max(abs(r[4]-ref) for r in results[120:]),max(r[5] for r in results[120:]))
