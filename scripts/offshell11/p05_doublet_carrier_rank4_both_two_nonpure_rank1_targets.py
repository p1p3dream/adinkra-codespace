"""The literal 16 paired-target and 4 TN-kernel conditions on U1234-R5-L1."""
import argparse
import json
import re
import subprocess

import sympy as s

from p05_doublet_carrier_rank4_both_two_nonpure_rank1_quadratic import quadratic
from p05_doublet_carrier_rank4_both_two_nonpure_rank1_sparse import replace_one as rep
from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Hn, Dlt, mu
from p05_six_rank_four_tn_free_one_pure_curve import J, frames


def em(e):
    return re.sub(r'\*\*(\d+)', r'^(\1)', str(s.expand(e))).replace(' ', '').replace('I', 'ii')


def targets():
    q=quadratic()
    variables=[]
    lines=[]
    eq=[]
    def _vars(prefix,n):
        v=[f'{prefix}{j}'for j in range(1,n+1)]
        variables.extend(v);return v
    def mat(name, nr, nc, entries):
        lines.append(f'matrix {name}[{nr}][{nc}]='+','.join(map(str,entries))+';')
    def matvar(name,nr,nc,prefix):
        mat(name,nr,nc,_vars(prefix,nr*nc))
    def em(e):
        return re.sub(r'\*\*(\d+)',r'^(\1)',str(e)).replace(' ','').replace('I','ii')
    def lit(name,m):
        mat(name,m.rows,m.cols,map(em,m))
    matvar('ownL',2,1,'ownLq')
    matvar('ownR',2,1,'ownRq')
    eq += ['ideal(ownL-HL*a0)','ideal(ownR-HR*a1)']
    matvar('wLL',2,1,'wLLq'); matvar('wRR',2,1,'wRRq')
    matvar('wLR',2,1,'wLRq'); matvar('wRL',2,1,'wRLq')
    mat('alm',2,1,['al1','al2']); mat('arm',2,1,['ar1','ar2'])
    eq += ['ideal(wLL-sv*ownL)','ideal(wRR-om*ownR)','ideal(wLR-om*arm)','ideal(wRL-sv*alm)']
    # Gamma_R, not the signed q block, is used in the right target.
    matvar('GLfull',2,4,'gamL');matvar('GRfull',2,4,'gamR')
    eq += ['ideal(GLfull-GL0-rho*GL1+wLL*h0-wLR*h1)',
           'ideal(GRfull-GR0-rho*GR1-wRL*h0+wRR*h1)']
    mat('outs',2,8,[f'GLfull[{i},{j}]' if k==0 else f'-GRfull[{i},{j}]'
                     for i in (1,2) for k in (0,1) for j in range(1,5)])
    lines.append('matrix pinOut=outs*J;')
    for j in (0,1):
        mat(f'pinOut{j}',2,4,(f'pinOut[{i},{jj}]'for i in (1,2)for jj in range(1+4*j,5+4*j)))
    for i in (0,1):
        z=f'zp{i}'; sg='' if i==0 else '-'
        # d_i has first column zero. z_i d_i[:,2] = gm_i n_g.
        dl=_vars(f'di{i}v',2); wl=_vars(f'pdi{i}v',2)
        mat(f'di{i}',2,1,dl); mat(f'pdi{i}',2,1,wl)
        mat(f'gn{i}',2,1,[f'{sg}n{i}[1,1]',f'{sg}n{i}[2,1]'])
        eq += [f'ideal({z}*di{i}-gn{i})',f'ideal(pdi{i}-sv*di{i})']
        mat(f'dd{i}',2,2,['0',wl[0],'0',wl[1]])
        for j in (0,1):
            lines.append(f'matrix zt{i}{j}=pinOut{j}*P{i}{j};')
            mat(f'ztG{i}{j}',2,2,(f'zt{i}{j}[{k},{l}]'for k in (1,2)for l in (1,2)))
            mat(f'ztA{i}{j}',2,1,(f'zt{i}{j}[{k},3]'for k in (1,2)))
            matvar(f'wztA{i}{j}',2,1,f'wa{i}{j}q')
            eq.append(f'ideal(wztA{i}{j}-'+('sv' if i==0 else 'om')+f'*ztA{i}{j})')
            lit(f'ba{i}{j}',Hn[i][j][4:6,:]);lit(f'ct{i}{j}',Dlt[i][j])
            g='GLfull' if i==0 else 'GRfull'
            lines.append(f'matrix test{i}{j}=ztG{i}{j}*{g}+wztA{i}{j}*h{i}-sv*ba{i}{j}-dd{i}*ct{i}{j};')
        order=(0,1) if i==0 else (1,0)
        mat(f'tab{i}',2,8,(f'test{i}{j}[{k},{l}]'for k in (1,2)for j in order for l in range(1,5)))
    lines+=['matrix pairRows=tab0-tab1;',
            'matrix tnRows=tab0*N;',
            'ideal target_rows=ideal(pairRows),ideal(tnRows);',
            'ideal target_links='+','.join(eq)+';',
            'print("target rows");print(size(ideal(pairRows)));print(size(ideal(tnRows)));']
    head=q.splitlines()[0]
    q=rep(q,head,head.replace('),dp;',','+','.join(variables)+'),dp;'))
    k=q.index('ideal all=')
    q=q[:k]+'\n'.join(lines)+'\n'+q[k:]
    q=rep(q,'ideal(restrictions),ideal(hLeft),amps;','ideal(restrictions),ideal(hLeft),amps,target_links,target_rows;')
    return q


def coefficient_control(code):
    """Synthetic off-profile input; keep both scales as formal indeterminates."""
    rho, om = s.symbols("rho om")
    p = rho*om
    normal = (s.Matrix([1,2,3,4]), s.Matrix([1,-2,4,5]))
    h = (s.Matrix([[1,2,s.I,3]]), s.Matrix([[2,-s.I,3,-1]]))
    orders = ((0,1),(1,0))
    E = s.diag(*h)*J
    reads = [s.Matrix.vstack(*[E[:,4*j:4*j+4]*frames[i][j] for j in order])
             for i,order in enumerate(orders)]
    T = reads[0][:,:2].row_join(reads[1][:,:2])
    Ti = T.inv()
    a = [reads[i][:,2]*h[i] for i in (0,1)]
    correction = []
    for i,order in enumerate(orders):
        d = s.zeros(2)
        d[i,0],d[i,1] = 1,-normal[i][2]/normal[i][3]
        correction.append(s.Matrix.vstack(*[d*Dlt[i][j] for j in order]))
    # Archive row signs: q=Ti(-s_L a_L + t_L C_L + s_R a_R - t_R C_R).
    solved = Ti*(-p*a[0]+correction[0]+om*a[1]-rho*correction[1])
    gamma = [solved[:2,:],-solved[2:,:]]
    u = gamma[0].row_join(mu*gamma[1])*J

    values = {"sv":p}
    tables = []
    for i,order in enumerate(orders):
        n = normal[i]
        gm = s.eye(2) if i==0 else mu
        dh = (-gm*n[:2,0])/n[3]
        d = s.zeros(2)
        d[:,1] = dh
        scales = [p,om]
        rows = []
        leg = "L" if i==0 else "R"
        values.update({f"h{leg.lower()}{j}":v for j,v in enumerate(h[i],1)})
        values.update({f"gam{leg}{j}":v for j,v in enumerate(gamma[i],1)})
        values.update({f"pdi{i}v{k}":p*dh[k-1] for k in (1,2)})
        for j in order:
            z = u[:,4*j:4*j+4]*frames[i][j]
            weighted = scales[i]*z[:,2]
            values.update({f"wa{i}{j}q{k}":weighted[k-1] for k in (1,2)})
            rows.append(z[:,:2]*gamma[i]+weighted*h[i]-p*(Hn[i][j][4:6,:]+d*Dlt[i][j]))
        tables.append(s.Matrix.hstack(*rows))
    tn = Hn[0][0][6:12,:].row_join(Hn[0][1][6:12,:])
    N = s.Matrix.hstack(*tn.nullspace())
    out = [tables[0]-tables[1], tables[0]*N]
    control = []
    for k,(name,expected) in enumerate(zip(("pairRows","tnRows"),out)):
        control.append(f"matrix control{k}={name};")
        for variable,value in values.items():
            control.append(f"control{k}=subst(control{k},{variable},({em(value)}));")
        control.append(f"matrix expected{k}[{expected.rows}][{expected.cols}]="+
                       ",".join(em(v) for v in expected)+";")
        control.append(f"print(control{k}==expected{k});")
    q=rep(code,"quit;\n","\n".join(control)+"\nquit;\n")
    return q


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--emit",action="store_true")
    p.add_argument("--solve",action="store_true")
    args=p.parse_args()
    q=targets()
    if args.emit:
        if args.solve:
            q=rep(q,"quit;\n",'option(prot);ideal g=slimgb(all);print("basis ready");'
                               'print(dim(g));print(g[1]==1);quit;\n')
        print(q,end="")
        return
    assert not args.solve
    out=subprocess.run(["Singular","-q"],input=coefficient_control(q),text=True,capture_output=True,check=True)
    assert not out.stderr.strip(), out.stderr
    expected=["target rows","16","4","sparse full ideal ready","243","217","2","67","3094","1","1"]
    assert out.stdout.splitlines()==expected,out.stdout
    print(json.dumps(dict(
        chart="U1234-R5-L1",field="Q(i)",paired_targets=16,tn_kernel_targets=4,
        formal_scale_coefficient_control="all 20 rows equal the literal reference on synthetic off-profile data",
        generators=243,variables=217,max_degree=2,largest_term_count=67,total_terms=3094,
        scope="Fully targeted saturated incidence, stronger than the 7+3 normal-base system. No dimension or unit claimed.",
    ),indent=2))


if __name__=="__main__":
    main()
