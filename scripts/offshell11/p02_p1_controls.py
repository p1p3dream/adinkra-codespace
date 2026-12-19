#!/usr/bin/env python3
"""Independent exact selected-cell controls for the p=1 GPU import."""
import hashlib
import json
import struct
import sys
from pathlib import Path

PACK = Path(sys.argv[1])
RECEIPT = json.loads(Path(str(PACK)+'.json').read_text())
assert RECEIPT['schema'] == 'offshell11-p02-p1-pack-v1'
data = PACK.read_bytes()
assert hashlib.sha256(data).hexdigest() == RECEIPT['packed_sha256']
blocks = {}
for row in RECEIPT['blocks']:
    buf = data[row['packed_offset']:row['packed_offset']+row['bytes']]
    assert hashlib.sha256(buf).hexdigest() == row['sha256']
    blocks[row['array']] = buf

def v(name, fmt, index):
    return struct.unpack_from('<'+fmt, blocks[name], index*struct.calcsize(fmt))[0]

def bp(row, col):
    return sum(v('BF','i',row*352+k)*v('six_FB','i',k*231+col) for k in range(352))

def fp(row, col):
    return sum(v('six_FB','i',row*231+k)*v('BF','i',k*352+col) for k in range(231))

def ep(row, col):
    return sum(v('J9','h',row*352+k)*v('KF','h',k*352+col) for k in range(352))

tr = v('translation','i',0)
assert tr == 1
bg10 = 12*(2*bp(1,0))-v('boson_gauge_lift','q',0*231+0)
fe331 = 9*(2*fp(33,1))-ep(33,1)-v('H9','i',1*352+1)
prod00 = 12*(2*bp(0,0)-12*tr)
assert (bg10,fe331,prod00) == (0,0,0)
controls = {
    'omit_boson_gauge_bg10': 12*(2*bp(1,0)),
    'omit_fermion_euler_fe331': 9*(2*fp(33,1))-v('H9','i',1*352+1),
    'BF_plus_one_prod00': prod00+24*v('six_FB','i',0),
    'six_FB_plus_one_prod00': prod00+24*v('BF','i',0),
    'six_FB_plus_one_bg10': bg10+24*v('BF','i',1*352+0),
}
assert controls == {
    'omit_boson_gauge_bg10': -72,
    'omit_fermion_euler_fe331': 108,
    'BF_plus_one_prod00': -72,
    'six_FB_plus_one_prod00': -48,
    'six_FB_plus_one_bg10': 24,
}
print(json.dumps({'schema':'offshell11-p02-p1-independent-controls-v1',
                  'pack_sha256':RECEIPT['packed_sha256'],
                  'baseline_cells':{'bg10':bg10,'fe331':fe331,'prod00':prod00},
                  'controls':controls},sort_keys=True))
