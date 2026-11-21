#!/usr/bin/env python3
"""Independent exact source-index and selected-cell controls for mixed P02."""
import hashlib
import json
import struct
import sys
from pathlib import Path

pack=Path(sys.argv[1]); receipt=json.loads(Path(str(pack)+'.json').read_text())
assert receipt['schema']=='offshell11-p02-mixed01-pack-v1'
blob=pack.read_bytes(); assert hashlib.sha256(blob).hexdigest()==receipt['packed_sha256']
blocks={}
for row in receipt['blocks']:
    buf=blob[row['packed_offset']:row['packed_offset']+row['bytes']]
    assert hashlib.sha256(buf).hexdigest()==row['sha256']
    blocks[row['label']]=(row,buf)

def val(label,fmt,index):
    return struct.unpack_from('<'+fmt,blocks[label][1],index*struct.calcsize(fmt))[0]

def source(label,fmt,index):
    row=blocks[label][0]
    return {'array':label,'element_index':index,
            'source_byte_offset':row['source_offset']+index*struct.calcsize(fmt),
            'value':val(label,fmt,index)}

def boson_order(row,col,bf,fb):
    return sum(val(bf,'i',row*352+k)*val(fb,'i',k*231+col) for k in range(352))

def fermion_product(row,col):
    return sum(val('six_FB0','i',row*231+k)*val('BF1','i',k*352+col)
               +val('six_FB1','i',row*231+k)*val('BF0','i',k*352+col)
               for k in range(231))

def euler(row,col):
    return sum(val('J9pair1','h',row*352+k)*val('KF0','h',k*352+col)
               for k in range(352))

assert val('translation_p0_pair1','i',0)==0
assert all(v==0 for v in struct.unpack('<'+str(66*231)+'q',blocks['boson_lift_pair1'][1]))
left=boson_order(0,153,'BF0','six_FB1')
right=boson_order(0,153,'BF1','six_FB0')
assert (left,right)==(-4,4)
assert 12*(left+right)==0
assert 9*fermion_product(0,33)-euler(0,33)-val('H9pair1','i',33)==0
assert 9*fermion_product(0,1)-euler(0,1)-val('H9pair1','i',1)==0

indices=[source('BF0','i',0),source('BF1','i',1),
         source('six_FB1','i',153),source('six_FB0','i',1*231+153),
         source('J9pair1','h',0),source('H9pair1','i',1)]
assert [r['value'] for r in indices[:4]]==[-2,-2,2,-2]
controls={
    'omit_fermion_euler_fe033': euler(0,33),
    'omit_fermion_gauge_fg01': val('H9pair1','i',1),
    'BF0_plus_one_b0153': 12*val('six_FB1','i',153),
    'BF1_plus_one_b0153': 12*val('six_FB0','i',1*231+153),
    'six_FB1_plus_one_b0153': 12*val('BF0','i',0),
    'six_FB0_plus_one_b0153': 12*val('BF1','i',1),
}
assert controls=={
    'omit_fermion_euler_fe033':-54,'omit_fermion_gauge_fg01':27,
    'BF0_plus_one_b0153':24,'BF1_plus_one_b0153':-24,
    'six_FB1_plus_one_b0153':-24,'six_FB0_plus_one_b0153':-24,
}
print(json.dumps({'schema':'offshell11-p02-mixed01-independent-controls-v1',
                  'pack_sha256':receipt['packed_sha256'],'source_indices':indices,
                  'boson_order_values':[left,right],
                  'fermion_euler_fe033':euler(0,33),
                  'fermion_gauge_fg01':val('H9pair1','i',1),
                  'controls':controls},sort_keys=True))
