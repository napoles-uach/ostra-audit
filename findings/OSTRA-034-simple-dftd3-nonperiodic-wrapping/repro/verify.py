"""Check all masks, Cartesian directions and API paths on the pinned version."""
from pathlib import Path
from itertools import product
import csv
import sys
if not __debug__:
    raise RuntimeError('Run without -O')

folder = Path(sys.argv[1])
paths = ['new', 'update', 'update_lattice']
cases = set(product([f'{i:03b}' for i in range(8)], 'xyz', paths, [0,50]))
for tag in ['stock', 'rebuilt', 'wrap']:
    with (folder / (tag + '.csv')).open() as stream:
        rows = list(csv.DictReader(stream))
    data = {(row['mask'], row['axis'], row['path'], int(row['center_bohr'])):
            tuple(float(row[k]) for k in ('E_Eh', 'g1_axis', 'g2_axis')) for row in rows}
    assert len(rows) == len(cases) and data.keys() == cases
    isolated = data['000','z','new',50]
    assert isolated[0] < -1e-4 and abs(isolated[1]) > 1e-5
    assert abs(isolated[1]+isolated[2]) < 1e-12
    failures = 0
    for key, values in data.items():
        mask, axis, method, center = key
        affected = center == 0 and '1' in mask and mask['xyz'.index(axis)] == '0'
        expected = (0.,0.,0.) if affected and tag != 'wrap' else isolated
        assert all(abs(x-y) < 1e-12 for x,y in zip(values,expected)), (tag,key,values)
        if center == 0 and abs(values[0]-data[mask,axis,method,50][0]) > 1e-12:
            failures += 1
    print(tag, failures, 'of 72 translations change the energy')
