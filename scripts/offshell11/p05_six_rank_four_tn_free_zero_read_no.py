"""Check every zero canonical response-row / pure-slot read over the Gaussian rationals."""
import json
import sympy as s
from p05_six_rank_four_tn_free_one_pure_curve import J, OUT, frames, read
from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Hn,Dlt
from itertools import product
import subprocess

var=s.symbols('a b c d')
def emit(m):
 def expr(x):
  p=s.Poly(x,*var,domain=s.QQ_I)
  def coeff(c):
   a,b=c.as_real_imag()
   return '('+str(a)+'+ii*('+str(b)+'))'
  return '+'.join(coeff(cc)+''.join('*'+str(v)+'^'+str(t) for v,t in zip(var,m) if t) for m,cc in p.terms())
 return ','.join(map(expr,m))
def prep(i,slot,k):
 j=1-i
 h=[None,None]
 readmap=J[4*k:4*k+4,4*slot:4*slot+4]*frames[i][slot]
 othermap=J[4*(1-k):4*(1-k)+4,4*slot:4*slot+4]*frames[i][slot]
 assert othermap.rank()==readmap.rank()==readmap.col_join(-othermap).rank()==3
 h[k]=readmap.T.nullspace()[0].T
 h[1-k]=s.Matrix([var])
 E=s.diag(*h)*J
 tab=lambda side:s.Matrix.vstack(*[E[:,4*a:4*a+4]*frames[side][a] for a in (0,1)])
 matrix=lambda name,M:f'matrix {name}[{M.rows}][{M.cols}]='+emit(M)+';\n'
 c='ring R=(0,ii),('+','.join(map(str,var))+'),dp; minpoly=ii^2+1; option(redSB);\n'
 c+=matrix('Pure',tab(i))+matrix('Other',tab(j))
 c+='ideal Eq=minor(Pure,3),det(Other);\n'
 return c,h,E,tab,matrix
def script(i,slot,k,patch):
 j=1-i
 c,h,E,tab,matrix=prep(i,slot,k)
 m=tab(j)[[2,3,0,1],:]; p=tab(i)[:,:2]; g=m[:,:2]; t=p.row_join(g)
 tn=Hn[i][0][6:12,:].row_join(Hn[i][1][6:12,:])
 assert tn.rank()==6 and all(Hn[i][l][OUT,:].is_zero_matrix and Hn[i][l]==Hn[j][1-l] for l in (0,1))
 N=s.Matrix.hstack(*tn.nullspace())
 c+='LIB "linalg.lib";\n'+matrix('HP',h[i])+matrix('HQ',h[j])+matrix('G',g)+matrix('T',t)+matrix('Q',m)+matrix('N',N)+matrix('U',Dlt[j][1])+matrix('V',Dlt[j][0])
 c+='ideal chart=std(Eq+ideal('+','.join([str(x) for x in var[:patch]]+[str(var[patch])+'-1'])+'));'
 c+='if(size(chart)==1 && chart[1]==1){print("empty");quit;}\nprint(vdim(chart));\nqring K=chart;\n'
 for name in ('Other','T','Q','N','U','V','G','HP','HQ'):c+=f'matrix {name}=imap(R,{name});\n'
 # Emit explicit matrices rather than using a submatrix procedure.
 c+='matrix aT=adjoint(T);matrix aM=adjoint(Other);\n'
 c+='matrix bot[2][4]='+','.join(f'aT[{r},{k}]' for r in [3,4] for k in range(1,5))+';\n'
 c+='matrix Proj=det(T)*unitmat(4)-G*bot;ideal Dets;\n'
 def C(name,obj,rr,cc):return f'matrix {name}[{len(rr)}][{len(cc)}]='+','.join(f'{obj}[{r},{l}]' for r in rr for l in cc)+';\n'
 for l in (0,1):c+=C('colG'+str(l),'G',[1,2,3,4],[l+1])+f'matrix O{l}=colG{l}*HP;\n'
 def packed(name,obj):
  return f'matrix {name}[2][8]='+','.join(f'{obj}[{r+off},{l}]' for r in (1,2) for off in (0,2) for l in range(1,5))+';\n'
 for l in (0,1):c+=packed(f'J{l}',f'O{l}')+f'matrix C{l}=J{l}*N;\n'
 idx=0
 for nc,coord in ((1,1),(3,2),(2,1),(4,2)):
  key='a'+str(idx); idx+=1
  c+=f'matrix z{key}[1][2]=-aM[4,{nc}],aM[3,{nc}];\n'
  c+=f'matrix Y{key}=z{key}*U;matrix Z{key}=z{key}*V;\n'
  c+=f'matrix B{key}[4][4]='+','.join(f'{obj}[1,{l}]' if r==j else '0' for obj in [f'Y{key}',f'Z{key}'] for r in (0,1) for l in range(1,5))+';\n'
  c+=C('alpha'+key,'Q',[1,2,3,4],[2+coord])+f'matrix W{key}=Proj*alpha{key}*HQ;matrix X{key}=Proj*B{key};\n'
  for src in ['W','X']:c+=packed(src+'p'+key,src+key)+f'matrix {src}n{key}={src}p{key}*N;\n'
  c+=f'matrix Final{key}[4][4]='+','.join(f'{src}[{r},{l}]' for r in (1,2) for l in (1,2) for src in ['C0','C1','Wn'+key,'Xn'+key])+';\n'
  c+=f'Dets=Dets,det(Final{key});\n'
 c+='ideal done=std(Dets);print(done);print(vdim(done));quit;'
 return c

def main():
 _,source=read('six-rank-four-tn-free-one-pure-two-full-no-20261202.json',
               '23e8b0ae361c7ddf679cf3b9ab71dad34f1f203c7e0c58df0600db95e2eb5d42')
 cases=[]
 for i,slot,k in product(range(2),repeat=3):
    results=[]
    for patch in range(4):
        code=script(i,slot,k,patch)
        r=subprocess.run(['Singular','-q'],input=code,text=True,capture_output=True,check=True)
        got=r.stdout.splitlines()
        assert not r.stderr.strip() and got==(['6','1','0'] if patch==0 else ['empty']),got
        results.append(dict(profile_length=6 if patch==0 else 0,common_outer_length=0))
    cases.append(dict(pure_tensor=i,physical_slot=slot,response_row=k,first_nonzero_charts=results))
 print(json.dumps(dict(paired_outer_gate=source,field='Q(i)',cases=cases,
                       scope='TN-free fixed c=0 one-pure (2,2); at least one zero canonical response row in a pure outer-slot graph-plus-middle read'),
                  indent=2))

if __name__=='__main__':
 main()
