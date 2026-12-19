"""Exact quadratic incidence for U1234-R5-L1, with r and omega retained."""
import argparse
import json
import re
import sympy as s
from p05_doublet_carrier_rank4_both_two_nonpure_rank1_fixed_u import fixed_u, stats
from p05_doublet_carrier_rank4_both_two_nonpure_rank1_sparse import replace_one as rep
from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Dlt


def quadratic():
    txt=fixed_u(inverse_u=True,block=True)
    names_all=[]
    def named(root,n):
        names=[root+str(k) for k in range(1,n+1)]
        names_all.extend(names)
        return names
    def mdecl(n,rows,cols,ents):
        return f'matrix {n}[{rows}][{cols}]='+','.join(map(str,ents))+';\n'
    def em(x):
        return re.sub(r'\*\*(\d+)',r'^(\1)',str(s.expand(x))).replace(' ','').replace('I','ii')
    # Normalize each of the two deviation vectors at its already-unit first entry.
    names_all.extend(['middL','middR'])
    profile='ideal dev_norm=zp0*middL-x2,zp1*middR-y2;\n'
    corr=[]
    for i in (0,1):
        mi=s.Symbol('middL' if i==0 else 'middR')
        z=s.zeros(2); z[i,0]=1; z[i,1]=mi
        order=(0,1) if i==0 else (1,0)
        c=s.Matrix.vstack(*(z*Dlt[i][j] for j in order))
        txt,n=re.subn(rf'^matrix C{i}\[4\]\[4\]=[^\n]+',mdecl(f'C{i}',4,4,[em(y) for y in c]).rstrip(),txt,flags=re.M)
        assert n==1
        for tag,H in [('GL','HL'),('GR','HR')]:
            sign='-' if ((tag=='GL' and i==1) or (tag=='GR'and i==0)) else ''
            old=f'matrix {tag}{i}=nf({sign}{H}*C{i}*zp{1-i});'
            txt=rep(txt,old,mdecl(f'{tag}{i}',2,4,named(f'{tag.lower()}{i}q',8)).rstrip())
            corr.append(f'ideal({tag}{i}-({sign}{H}*C{i}))')
    txt=rep(txt,'-C0*zp1','-C0')
    txt=rep(txt,'HR*a0*zp1','HR*a0')
    txt=rep(txt,'HL*a1*zp0','HL*a1')
    # Materialize just the nonzero independent entries of B.
    txt=rep(txt,'matrix B[12][4]','matrix Blit[12][4]')
    u=named('bTop',16)
    n=named('bN',8)
    rows=u[:]
    binds=[]
    for i in range(1,5):
        for j in range(1,5):
            binds.append(f'{u[4*(i-1)+j-1]}-Blit[{i},{j}]')
    patterns=[]
    for q in range(4):
        l,r=n[2*q:2*q+2]
        rows.extend([l,'0',r,'0','0',l,'0',r])
        a=5+2*q
        binds.extend([f'{l}-Blit[{a},1]',f'{r}-Blit[{a},3]'])
        patterns.append(f'Blit[{a},2]==0 and Blit[{a},4]==0 and Blit[{a+1},1]==0 and Blit[{a+1},3]==0 and Blit[{a+1},2]==Blit[{a},1] and Blit[{a+1},4]==Blit[{a},3]')
    k=txt.index('matrix GL0[2]')
    txt=txt[:k]+mdecl('B',12,4,rows)+'ideal B_link='+','.join(binds)+';\nif(not ('+' and '.join(patterns)+')){print("B pattern failed");quit;}\n'+txt[k:]
    # D is quadratic in the normalized deviation graph offsets and actual normals.
    txt=rep(txt,'matrix D[12][2]','matrix Dlit[12][2]')
    k=txt.index('matrix U[4]')
    txt=txt[:k]+mdecl('D',12,2,named('dCoef',24))+'ideal D_link=ideal(D-Dlit);\n'+txt[k:]
    # Keep both literal amplitude directions, r and omega, with a single product variable.
    names_all+=['al1','al2','ar1','ar2','sv']
    a=txt.index('matrix direction[4]')
    b=txt.index('matrix vRight',a)
    txt=txt[:a]+txt[b:]
    start=txt.index('poly pivotY=')
    end=txt.index('matrix pm0[4]',start)
    ee=named('eProj',16)
    new=mdecl('proj',8,2,ee)+'''
    matrix left=B*value; matrix right=B*vRight;
    matrix restrictions[8][2];
    matrix hLeft[4][1];
    matrix incidence[8][1];
    int j;
    for(j=1;j<=4;j++){hLeft[j,1]=left[j,1]+D[j,1];}
    for(j=1;j<=8;j++){
      restrictions[j,1]=proj[j,1]-left[j+4,1]-D[j+4,1];
      restrictions[j,2]=proj[j,2]-right[j+4,1]-D[j+4,2];
      incidence[j,1]=proj[j,1]+rho*proj[j,2];
    }
    matrix absorption[4][1]=value[1,1]+rho*vRight[1,1]-sv*al1,
                            value[2,1]+rho*vRight[2,1]-sv*al2,
                            value[3,1]+rho*vRight[3,1]-om*ar1,
                            value[4,1]+rho*vRight[4,1]-om*ar2;
    ideal amps=al1-La[1,1],al2-La[2,1],ar1-Ra[1,1],ar2-Ra[2,1],sv-rho*om;
    '''
    txt=txt[:start]+new+txt[end:]
    # Cofactor anchor uses a three-term expansion in 2x2 minors.
    k=txt.index('ideal links=')
    end=txt.index('ideal loc=',k)
    anc=[]
    for i in (0,1):
        p='pm'+str(i)
        cs=named('cof'+str(i),3)
        for j,(a,b) in enumerate([(3,4),(2,4),(2,3)]):
            anc.append(f'{cs[j]}-({p}[3,{a}]*{p}[4,{b}]-{p}[3,{b}]*{p}[4,{a}])')
        a=f'{p}[2,2]*{cs[0]}-{p}[2,3]*{cs[1]}+{p}[2,4]*{cs[2]}'
        anc.append(f'h{i}[1,1]-({a})')
    txt=txt[:k]+'ideal links=ideal(link0),ideal(link1),'+','.join(anc)+';\n'+txt[end:]
    txt=rep(txt,'pivotY*z6-1,La[1,1]*z7-1','proj[1,2]*z6-1,al1*z7-1')
    txt=rep(txt,'ideal all=links,eq,loc;','ideal all=links,eq,loc,dev_norm,graph_link,B_link,D_link,ideal(restrictions),ideal(hLeft),amps;')
    k=txt.index('ideal loc=')
    txt=txt[:k]+profile+'ideal graph_link='+','.join(corr)+';\n'+txt[k:]
    head=txt.splitlines()[0]
    txt=rep(txt,head,head.replace('),dp;',','+','.join(names_all)+'),dp;'))
    return txt


def generator_degrees():
    import subprocess
    from collections import Counter
    text=rep(quadratic(),"quit;\n",
             'for(j=1;j<=size(all);j++){print(deg(all[j]));}quit;\n')
    p=subprocess.run(["Singular","-q"],input=text,text=True,capture_output=True,check=True)
    header,*vals=p.stdout.splitlines()
    assert header=="sparse full ideal ready" and not p.stderr.strip(), (p.stdout,p.stderr)
    return dict(sorted(Counter(map(int,vals[5:])).items()))


def corrected_scale_free():
    """A common zL*zR multiplies both deviation and amplitude columns."""
    from p05_doublet_carrier_rank4_both_two_nonpure_rank1_scale_free import scale_free
    text=scale_free()
    text=rep(text,"HR*a0*zp1","HR*a0*zp0*zp1")
    return rep(text,"HL*a1*zp0","HL*a1*zp0*zp1")


def normalization_audit():
    zL,zR,qL,qR=s.symbols("zL zR qL qR",nonzero=True)
    scaleL,tL,scaleR,tR=s.symbols("sL tL sR tR")
    # The literal, archived normalized C uses (1,n2/z), but a_i is undivided.
    for i,(z,q) in enumerate(((zL,qL),(zR,qR))):
        raw=s.zeros(2)
        raw[i,0],raw[i,1]=z,q
        norm=raw/z
        order=(0,1) if i==0 else (1,0)
        for j in order:
            assert (raw*Dlt[i][j]-z*norm*Dlt[i][j]).applyfunc(s.cancel).is_zero_matrix
    # With the older separate lambda scalars, proportionality would instead
    # require weighted reciprocity after changing the amplitudes.
    old_ampL,old_ampR=zL*scaleL,zR*scaleR
    assert s.expand(zR*old_ampL*tL-zL*old_ampR*tR-zL*zR*(scaleL*tL-scaleR*tR)) == 0


def scale_free_row_degrees():
    import subprocess
    text=rep(corrected_scale_free(),"quit;\n",
             'for(j=5;j<=11;j++){print(deg(incidence[j,1]));}'
             'for(j=1;j<=3;j++){print(deg(absorption[j,1]));}quit;\n')
    p=subprocess.run(["Singular","-q"],input=text,text=True,capture_output=True,check=True)
    header,*vals=p.stdout.splitlines()
    assert header=="sparse full ideal ready" and not p.stderr.strip(), (p.stdout,p.stderr)
    return list(map(int,vals[5:]))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--emit",action="store_true")
    p.add_argument("--corrected-scale-free",action="store_true")
    p.add_argument("--solve",action="store_true")
    p.add_argument("--split-prime",action="store_true")
    args=p.parse_args()
    if args.emit:
        text=corrected_scale_free() if args.corrected_scale_free else quadratic()
        if args.split_prime:
            text=rep(text,"ring r=(0,ii),","ring r=1009,")
            text=rep(text,"minpoly=ii^2+1;","number ii=469;")
        if args.solve:
            text=rep(text,"quit;\n", 'option(prot);ideal g=slimgb(all);print("basis ready");'
                                     'print(dim(g));print(g[1]==1);quit;\n')
        print(text,end="")
        return
    assert not args.solve and not args.split_prime and not args.corrected_scale_free
    normalization_audit()
    det, profile=stats(quadratic())
    assert det is None and profile == [179,173,2,35,2046], profile
    hist=generator_degrees()
    assert sum(hist.values())==179 and max(hist)==2
    degrees=scale_free_row_degrees()
    assert len(degrees)==10
    print(json.dumps(dict(
        chart="U1234-R5-L1", field="Q(i)", retained_scales=["rho","omega"],
        normal_coordinates=6, fixed_U_rows=[1,2,3,4], ratio_row=5,
        amplitude_pivot="first literal left coordinate",
        generators=179, variables=173, max_degree=2, largest_term_count=35, total_terms=2046,
        generator_degree_histogram=hist,
        corrected_scale_free_projection_row_degrees=degrees[:7],
        corrected_scale_free_amplitude_row_degrees=degrees[7:],
        normalization="Archive-normalized deviations; undivided amplitude directions",
        scope="Exact quadratic localized incidence on named chart. Zero-amplitude fibre separate. No dimension computed.",
    ),indent=2))


if __name__=="__main__":
    main()
