"""Run the CLI example and an AB graphene bilayer against two local builds."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

if not __debug__:
    raise RuntimeError("Do not use -O")
here = Path(__file__).resolve().parent
out = Path(sys.argv[1]).resolve()
out.mkdir(exist_ok=True)
builds = {"stock": (sys.argv[2],sys.argv[3]), "wrap": (sys.argv[4],sys.argv[5])}

def write(name, fields, rows):
    with (out/name).open('w', newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)

# The CLI writes working files. Keep them outside the source and evidence folders.
cli_rows = []
for tag,(cli,_) in builds.items():
    for placement in ('centered','crossing'):
        for nowrap in (False,True):
            args = [Path(cli).resolve(),here/f'pair-{placement}.xyz','--bj','pbe0','--grad','--json','out.json']
            if nowrap:
                args.append('--nowrap')
            with tempfile.TemporaryDirectory() as work:
                subprocess.run(args,cwd=work,stdout=subprocess.PIPE,check=True)
                d = json.loads((Path(work)/'out.json').read_text())
            e,g = d['energy'],d['gradient']
            if not cli_rows:
                base = np.array([e,*g])
                assert e < -1e-4 and abs(g[2])>1e-5
            split = tag=='stock' and placement=='crossing' and not nowrap
            np.testing.assert_allclose([e,*g],0 if split else base,atol=1e-12,rtol=0)
            cli_rows.append([tag,placement,int(nowrap),e,g[2],g[5]])
write('cli.csv','build placement nowrap energy_Eh g1z g2z',cli_rows)

# Two lower sites at (0,0),(1/3,1/3) and two upper sites shifted by (1/3,1/3).
d = 2.68
a = np.sqrt(3)*d
lat = np.array([[a,0,0],[a/2,1.5*d,0],[0,0,100.]])
def positions(separation, height):
    site = np.array([0,1,1,2])/3
    z = np.repeat([-0.5,0.5],2)*separation+height
    return np.column_stack((site*1.5*a,site*1.5*d,z))

# Independent 2D enumeration with the blind export of the carbon parameters.
lines = (here.parent/'verification/explorer1-2026-12-17/carbon_model.txt').read_text().splitlines()
def table(k):
    return np.array([row[len(k):].split() for row in lines if row.startswith(k+' ')],float)
rcov,r4r2,wf = [table(k).item() for k in ('rcov','r4r2','wf')]
cnref = table('cnref')[0]
C6 = table('c6row')
s6,s8,a1,a2 = table('s6 s8 a1 a2')[0]
q = 3*r4r2**2
bj = a1*np.sqrt(q)+a2

def direct(xyz,extent=24):
    xy = lat[:2,:2]
    diameter = np.linalg.norm(xyz[:,None]-xyz,axis=-1).max()
    assert np.linalg.svd(xy,compute_uv=False).min()*(extent+1)-diameter > 60
    m = np.arange(-extent,extent+1)
    shifts = np.stack(np.meshgrid(m,m),axis=-1).reshape(-1,2) @ lat[:2]
    r = np.linalg.norm(xyz[:,None,None]-xyz[None,:,None]-shifts,axis=-1)
    valid = (r>0)&(r<=40)
    counts = np.zeros_like(r)
    counts[valid] = 1/(1+np.exp(16*(1-2*rcov/r[valid])))
    weights = np.exp(-wf*(counts.sum(axis=(1,2))[:,None]-cnref)**2)
    weights /= weights.sum(axis=1,keepdims=True)
    valid = (r>0)&(r<=60)
    pair = np.zeros_like(r)
    pair[valid] = s6/(r[valid]**6+bj**6)+s8*q/(r[valid]**8+bj**8)
    return -0.5*np.sum((weights@C6@weights.T)*pair.sum(axis=2))

def evaluate(probe,xyz):
    text = f'{len(xyz)} 110 ' + ' '.join(map(str,lat.ravel()))+'\n'
    text += ''.join(f'6 {x} {y} {z}\n' for x,y,z in xyz)
    vals = np.fromstring(subprocess.check_output([probe],input=text,text=True),sep=' ')
    assert len(vals)==1+xyz.size and np.isfinite(vals).all()
    return vals[0],vals[1:].reshape(-1,3)

gap = 6.35
mono = positions(gap,50)[:2]
em = direct(mono)
ref = direct(positions(gap,0))
assert abs(ref-direct(positions(gap,0),40))<1e-14
assert abs(ref-2*em)>1e-4
rows,fd = [],[]
for tag,(_,probe) in builds.items():
    for place,h in [('centered',50),('crossing',0)]:
        xyz = positions(gap,h)
        e,g = evaluate(probe,xyz)
        lower = evaluate(probe,xyz[:2])[0]
        upper = evaluate(probe,xyz[2:])[0]
        binding = e-lower-upper
        split = tag=='stock' and h==0
        assert abs(lower-em)<1e-13 and abs(upper-em)<1e-13
        assert abs(e-(2*em if split else ref))<1e-13
        assert abs(g[:,2].sum())<1e-12
        slope = 0.5*(g[2:,2].sum()-g[:2,2].sum())
        rows.append([tag,place,e,lower,upper,binding,ref-2*em,slope])
        for step in (1e-3,3e-4,1e-4):
            def stencil(fun):
                a,b,c,d = [fun(positions(gap+k*step,h)) for k in (-2,-1,1,2)]
                return (a-8*b+8*c-d)/(12*step)
            numeric = stencil(lambda x:evaluate(probe,x)[0])
            oracle = stencil(direct)
            fd.append([tag,place,step,slope,numeric,oracle])
            assert abs(slope-numeric)<1e-9
            assert abs(slope-(0 if split else oracle))<1e-9
write('bilayer.csv','build placement E E_lower E_upper E_interaction reference_interaction dE_dgap',rows)
write('derivatives.csv','build placement step_bohr dE_dgap fd_library fd_direct',fd)
