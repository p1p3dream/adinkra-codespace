#!/usr/bin/env python3
"""B5 multiplicities for first-order exterior gauge parameters entering a three-form."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import count_p04_invariant_channels as chars

SOURCE=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/form3_copy1_old_gauge_quotient_v1.json'
OUT=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/form3_gauge_character_v1.json'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
 assert json.loads(SOURCE.read_text())['passed']
 v=chars.exterior(1);target=chars.exterior(3)
 mult=[chars.invariant_dimension(chars.convolve(chars.convolve(v,chars.exterior(k)),target)) for k in range(6)]
 assert mult==[0,0,1,0,1,0]
 result={'schema':'direct-splitting-p04-form3-gauge-character-v1','passed':True,
  'script_sha256':sha(Path(__file__)),'character_script_sha256':sha(Path(chars.__file__)),
  'copy1_quotient_sha256':sha(SOURCE),'group':'complexified Spin(11), B5',
  'hom':'Hom_Spin11(V_momentum tensor Lambda^k V_parameter, Lambda^3 V_target)',
  'multiplicities_k0_to_k5':mult,
  'consequence':'Among exterior gauge parameter types through degree5, only Lambda2 (wedge) and Lambda4 (contraction) can produce a first-order three-form gauge image. The old parameter module V plus Lambda2 contains only the wedge channel, whose e0 image misses the 120 spatial copy1 rows.',
  'boundary':'This excludes only first-order maps from the specified old exterior-parameter types. An enlarged Lambda4 or non-exterior gauge parameter module and full gauge chain remain open.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'path':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'multiplicities':mult}))


if __name__=='__main__':main()
