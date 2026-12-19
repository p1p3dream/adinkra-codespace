#!/usr/bin/env python3
"""Reconcile the cheap N32 B-prefix representations in the literal signed quotient."""
from hashlib import sha256
from pathlib import Path
import argparse,json,subprocess,tempfile
import numpy as np
import p05_full32_nonminimal_metric_n32_preflight as R

P=R.P
PREVIOUS_AXIS1_HASH='7dacf4509b6e333ed3e9cbe9786aefa2864429e7bf35c2d68e53f2f02ec6a62e'
PREVIOUS_A1_HASH='ca5b5a3f5abbfafa629e2842225d4770da4537574b37fe7c2365416ef2d69496'


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--old',type=Path,required=True)
    a=ap.parse_args()
    b=a.old/'axis-1.bin';c=a.old/'power-0-1.bin'
    assert sha256(b.read_bytes()).hexdigest()==PREVIOUS_AXIS1_HASH
    assert sha256(c.read_bytes()).hexdigest()==PREVIOUS_A1_HASH
    B=R.A
    pathname='h_spinor_1760_physical_join_v1'
    fn='device_report.json.basis.bin'
    assert sha256((B.R/pathname/fn).read_bytes()).hexdigest()==B.BINDS[f'{pathname}/{fn}']
    G=B.load(pathname,16392,(11,32,32),'i1',b'H1760MJ1',fn).astype(np.int64)
    raw,_=R.build(G)
    source=Path(R.__file__).with_suffix('.cpp').read_text()
    source='#include <fstream>\n'+source
    marker='        std::cout<<"axis_done "<<axis<<" "<<old.size()<<"\\n";'
    assert source.count(marker)==1
    source=source.replace(marker,marker+r'''
        if(axis==1 && argc==4){
            Map external, canonical;
            std::ifstream f(argv[2],std::ios::binary);
            U k;uint32_t c;
            while(f.read(reinterpret_cast<char*>(&k),8)){
                if(!f.read(reinterpret_cast<char*>(&c),4)) return 7;
                if(!external.emplace(k,c).second)return 8;
            }
            const size_t before=external.size();
            fold(external,canonical);
            std::cout<<"external "<<before<<" "<<canonical.size()<<"\n";
            if(canonical!=old)return 9;
            std::vector<std::pair<U,int>> items(old.begin(),old.end());
            std::sort(items.begin(),items.end());
            std::ofstream out(argv[3],std::ios::binary);
            for(auto[a,b]:items){
                uint32_t t=b;
                out.write(reinterpret_cast<char*>(&a),8);
                out.write(reinterpret_cast<char*>(&t),4);
            }
            return out?0:10;
        }
''')
    with tempfile.TemporaryDirectory(prefix='p05_b_equivalence_') as d:
        base=Path(d);s=base/'p.cpp';exe=base/'exe';out=base/'canonical.bin'
        s.write_text(source)
        subprocess.run(['clang++','-O3','-std=c++17',str(s),'-o',str(exe)],check=True)
        lab=subprocess.run([str(exe),'450000',str(b),str(out)],input=raw,text=True,
                           capture_output=True,check=True)
        lines=lab.stdout.strip().splitlines()
        assert lines[-2:]==['axis_done 1 122994','external 122996 122994']
        print(json.dumps({
          'schema':'p05-full32-nonminimal-metric-n32-prefix-check-v1',
          'external_axis1_sha256':PREVIOUS_AXIS1_HASH,'saved_A1_sha256':PREVIOUS_A1_HASH,
          'canonical_axis1_sha256':sha256(out.read_bytes()).hexdigest(),
          'exact_termwise_canonical_equality':True,'trace':lines,
          'scope':'Cheap B-prefix signed-orbit equality only; no A1 action or overlap replay.',
        },indent=2))

if __name__=='__main__':main()
