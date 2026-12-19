"""Close the one-pure two-full-readout profile without assuming any graph or normal pivot."""
import json
import subprocess
from p05_six_rank_four_tn_free_one_pure_outer_divisor import compute,export,read


def check(side, residual):
    for bu,bv in [(False,False),(True,False),(False,True),(True,True)]:
        f,a,*_=compute(side,infinity=(bu,bv))
        _,b,*_=compute(side,infinity=(bu,bv),normal_column=2,middle=1)
        if bu and bv:
            assert f and f.degrees()==(0,0)
            continue
        code='ring S=(0,ii),(u,v),dp; minpoly=ii^2+1; short=0;\n'
        for name,x in [('f',f),('a',a),('b',b)]:
            code+='poly '+name+'='+(export(x) or '0')+';\n'
        if bu or bv:
            command='print(deg(gcd(f,gcd(a,b))));'
            expected=['0']
        else:
            command=('poly e=gcd(resultant(f,a,v),resultant(f,b,v));print(deg(e));'
                     'poly q=e/leadcoef(e)-('+residual+');print(q);')
            expected=['28','0']
        r=subprocess.run(['Singular','-q'],input=code+command+'quit;',text=True,capture_output=True,check=True)
        assert not r.stderr.strip() and r.stdout.splitlines()==expected,r.stdout
    return dict(pure_side=side,normal_columns_zero_based=[0,2],middle_coordinates_zero_based=[0,1],
                exact_gcd_is_archived_degree_28=True,single_infinity_gcd_degrees=[0,0],
                double_infinity_on_profile=False)


if __name__=='__main__':
    a,ah=read('six-rank-four-tn-free-one-pure-outer-divisor-20261202.json',
              'ad98ea0202021c173bd7e26aebb4dd4e60dae0c0f47448793d30628512b7ba8a')
    _,mh=read('six-rank-four-tn-free-transverse28-no-20261202.json',
              'cac1e564ecdf26dd7679bdc0894ebc39bc22543b42b5e7c99c95a05beff11689')
    print(json.dumps(dict(source=ah,transverse_obstruction=mh,
                          cases=[check(i,c['monic_u_polynomials']['residual_degree_28']) for i,c in enumerate(a['cases'])],
                          scope='TN-free one pure with both pure-slot reads of E rank two, both orientations'),indent=2))
