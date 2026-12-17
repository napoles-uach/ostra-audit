"""Optional high-precision check for the two isolated C pairs. Requires mpmath."""
import csv
from pathlib import Path
import mpmath as mp

if not __debug__:
    raise RuntimeError("Run without -O")
mp.mp.dps = 50
here = Path(__file__).resolve().parent
table = (here.parent/'verification/explorer1-2026-12-17/carbon_model.txt').read_text().splitlines()

def entries(label):
    return [[mp.mpf(v) for v in row[len(label):].split()]
            for row in table if row.startswith(label+' ')]

rcov, = entries('rcov')[0]
r4r2, = entries('r4r2')[0]
wf, = entries('wf')[0]
refs, = entries('cnref')
c6 = mp.matrix(entries('c6row'))
s6,s8,a1,a2 = entries('s6 s8 a1 a2')[0]
q = 3*r4r2**2
bj = a1*mp.sqrt(q)+a2

def energy(r):
    cn = mp.sigmoid(16*(2*rcov/r-1))
    weights = mp.matrix([mp.exp(-wf*(cn-c)**2) for c in refs])
    weights /= mp.fsum(weights)
    coeff = (weights.T*c6*weights)[0]
    return -coeff*(s6/(r**6+bj**6)+s8*q/(r**8+bj**8))

for distance in ['2.9','5']:
    r = mp.mpf(distance)
    e = energy(r)
    slope = mp.diff(energy,r)
    print(distance,mp.nstr(e,22),mp.nstr(slope,22))
    if distance=='2.9':
        assert abs(e-mp.mpf('-0.00057602503015701183')) < mp.mpf('1e-18')
        assert abs(slope-mp.mpf('1.6106020781384856e-6')) < mp.mpf('1e-18')
    else:
        with (here.parent/'evidence/pairs/stock.csv').open() as stream:
            isolated = [row for row in csv.DictReader(stream) if row['mask']=='000']
        assert len(isolated)==18
        for row in isolated:
            for name,expected in [('E_Eh',e),('g1_axis',-slope),('g2_axis',slope)]:
                assert abs(mp.mpf(row[name])-expected)<mp.mpf('1e-15')
