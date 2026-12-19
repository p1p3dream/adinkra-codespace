"""Test reciprocal outer shifts and the first transverse middle condition on the degree-28 locus."""
import json
import subprocess
import sympy as s
from p05_six_rank_four_tn_free_one_pure_outer_divisor import compute,read

P,I=1009,469


def emit(poly):
    def red(c):
        def rat(q):
            return int(q.numerator)*pow(int(q.denominator),-1,P)
        return (rat(c.x)+I*rat(c.y))%P
    return '+'.join(f'{red(c)}*u^{k[0]}*v^{k[1]}' for k,c in poly.to_dict().items()) or '0'


def test(i,eliminants):
    f,C,g,z,extra,slots=compute(i,transverse=True)
    def flat(matrix):
        return ','.join(emit(w) for row in matrix.to_list() for w in row)
    e=eliminants['residual_degree_28']
    cmd=[f'ring S={P},(v,u),lp; short=0; option(redSB);',
         'poly f='+emit(f)+';','poly zu='+emit(z)+';','poly g='+emit(g)+';',
         'poly e='+e+';','poly cofactor='+eliminants['normal_pivot_norm']+';','matrix C[4][4]='+flat(C)+';',
         'poly a=diff(diff(f,v),v) div 2; poly b=subst(diff(f,v),v,0); poly c=subst(f,v,0);',
         'print(deg(e));print(gcd(e,cofactor*a*(b^2-4*a*c)*diff(e,u)));',
         'ideal T=std(ideal(e,f,det(C)));T;print(vdim(T));print(std(T+ideal(zu*g)));']
    for col in (2,3):
        entries=[f'C[{r+1},{k+1}]' for r in range(4) for k in range(4) if k!=col]
        cmd.extend([f'matrix K{col}[4][3]='+','.join(entries)+';',f'print(std(T+minor(K{col},3)));'])
    for w in slots:
        cmd.append('print(std(T+ideal('+emit(w)+')));')
    augmented=[f'C[{r+1},{k+1}]' for r in range(4) for k in range(4)]
    for x,y in extra:
        augmented.extend(['0','0',emit(x),emit(y)])
    cmd.extend(['matrix W[6][4]='+','.join(augmented)+';','print(std(T+minor(W,4)));quit;'])
    r=subprocess.run(['Singular','-q'],input='\n'.join(cmd),text=True,capture_output=True,check=True)
    lines=r.stdout.splitlines()
    assert not r.stderr.strip() and len(lines)==13 and lines[:2]==['28','1']
    assert lines[2].startswith('T[1]=u^28') and lines[3].startswith('T[2]=v')
    assert lines[4:]==['28']+['1']*8,lines
    return dict(pure_side=i,coordinate_ideal_mod_p=lines[2:4],coordinate_degree=28,
                outer_nullity=1,both_scale_coordinates_nonzero=True,normalized_outer_signs=2,
                transverse_table_shape=[6,4],transverse_rank_floor=4)


if __name__=='__main__':
    assert s.isprime(P) and (I*I+1)%P==0
    b,h=read('six-rank-four-tn-free-one-pure-outer-divisor-20261202.json',
             'ad98ea0202021c173bd7e26aebb4dd4e60dae0c0f47448793d30628512b7ba8a')
    print(json.dumps(dict(source=h,prime=P,i_image=I,
                          cases=[test(i,c['monic_u_polynomials']) for i,c in enumerate(b['cases'])],
                          scope='degree-28 factor only, both pure-slot reads rank two, fixed c=0'),indent=2))
