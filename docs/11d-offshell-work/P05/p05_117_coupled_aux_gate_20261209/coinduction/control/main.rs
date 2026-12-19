type M=[[i32;4];4];
fn m(f:impl Fn(usize,usize)->i32)->M{
 std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))
}
fn id()->M{m(|i,j|i32::from(i==j))}
fn mul(a:M,b:M)->M{m(|i,j|(0..4).map(|k|a[i][k]*b[k][j]).sum())}
fn add(a:M,b:M)->M{m(|i,j|a[i][j]+b[i][j])}
fn tr(a:M)->M{m(|i,j|a[j][i])}
fn sc(q:i32,a:M)->M{m(|i,j|q*a[i][j])}
// Affine matrix c + δd. Quadratic polynomial identity checked coefficientwise.
#[derive(Clone,Copy,PartialEq,Eq,Debug)] struct P(M,M);
const Z:M=[[0;4];4];
fn eqmul(u:P,v:P,w:P,x:P){
 assert_eq!(mul(u.0,v.0),mul(w.0,x.0));
 assert_eq!(add(mul(u.0,v.1),mul(u.1,v.0)),add(mul(w.0,x.1),mul(w.1,x.0)));
 assert_eq!(mul(u.1,v.1),mul(w.1,x.1));
}
fn p(f:impl Fn(i32)->M)->P{P(f(0),add(f(1),sc(-1,f(0))))}
fn unit()->P{P(id(),Z)}
// Enlarge the dual PBW degree-zero coordinate by δ^{-1}.
fn alt(a:P)->P{
 for i in 1..4{assert_eq!(a.0[i][0],0);}
 for j in 1..4{assert_eq!(a.1[0][j],0);}
 P(m(|i,j| if i==0 && j!=0{0}else if i!=0 && j==0{a.1[i][j]}else{a.0[i][j]}),
   m(|i,j| if i==0 && j!=0{a.0[i][j]}else if i!=0 && j==0{0}else{a.1[i][j]}))
}
fn r1(a:M)->bool{a!=Z && (0..4).all(|i|(0..4).all(|j|(0..4).all(|k|(0..4).all(|l|a[i][k]*a[j][l]==a[i][l]*a[j][k]))))}
fn graded(a:P,deg:[i32;4],shift:i32){
 for (pow,b) in [a.0,a.1].into_iter().enumerate(){for i in 0..4{for j in 0..4{
  if b[i][j]!=0{assert_eq!(2*pow as i32+deg[i],deg[j]+shift);}
 }}}
}
fn main(){
 // Left PBW actions on 1,a,b,ab; transpose gives Hom_O of the regular module
 // with the order-reversing ungraded Clifford anti-involution fixing a,b.
 let a=p(|_|tr([[0,0,0,0],[1,0,0,0],[0,0,0,0],[0,0,1,0]]));
 let b=p(|d|tr([[0,d,0,0],[0,0,0,0],[1,0,0,d],[0,-1,0,0]]));
 let s=p(|d|tr([[1,0,0,d],[0,0,1,0],[0,1,0,0],[0,0,0,-1]]));
 let (aa,bb,ss)=(alt(a),alt(b),alt(s));
 let d=p(|q|[[q,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]]);
 for (u,v) in [(a,aa),(b,bb),(s,ss)]{eqmul(d,u,v,d);}
 for (u,v,w,deg) in [(a,b,s,[0,-1,-1,-2]),(aa,bb,ss,[-2,-1,-1,-2])]{
  graded(u,deg,1);graded(v,deg,1);graded(w,deg,0);
  for q in [u,v]{eqmul(q,q,P(Z,Z),unit());}
  assert_eq!(add(mul(u.0,v.0),mul(v.0,u.0)),Z);
  assert_eq!(add(add(mul(u.0,v.1),mul(u.1,v.0)),add(mul(v.0,u.1),mul(v.1,u.0))),id());
  assert_eq!(add(mul(u.1,v.1),mul(v.1,u.1)),Z);
  eqmul(w,w,unit(),unit());eqmul(w,u,v,w);eqmul(w,v,u,w);
 }
 assert!(r1(mul(a.0,b.0)));assert_eq!(mul(aa.0,bb.0),Z);
 for q in [a,b]{assert!((0..4).all(|i|q.0[i][0]==0));}
 for q in [aa,bb]{assert!((0..4).all(|j|q.0[0][j]==0));}
 assert_eq!(d.0,m(|i,j|i32::from(i==j && i!=0)));
 assert_eq!(d.1,m(|i,j|i32::from(i==0 && j==0)));
 // T matrices affine (with no δ² coefficient).
 let ab=|u:P,v:P|{assert_eq!(mul(u.1,v.1),Z);P(mul(u.0,v.0),add(mul(u.0,v.1),mul(u.1,v.0)))};
 // PBW generators for E eigenlattices. Columns: j=0 then j=1.
 let n=p(|_|[[0,1,1,0],[1,0,0,0],[0,0,0,1],[0,1,0,0]]);
 // Field bases are same formal eigen-coordinates except second j=0 and first j=1 carry δ.
 let f=p(|q|[[0,1,1,0],[1,0,0,0],[0,0,0,1],[0,q,0,0]]);
 let j=p(|q|[[0,0,0,0],[0,0,0,0],[0,0,q,0],[0,0,0,q]]);
 eqmul(ab(a,b),f,f,j);eqmul(ab(aa,bb),n,n,j);
 let idx=p(|q|[[1,0,0,0],[0,q,0,0],[0,0,q,0],[0,0,0,1]]);
 eqmul(d,f,n,idx);
 // Saturation of each pair of eigenbasis columns: a unit 2×2 minor at null.
 for b in [f.0,n.0]{for k in [0,2]{assert!((0..4).any(|i|(i+1..4).any(|l|(b[i][k]*b[l][k+1]-b[l][k]*b[i][k+1]).abs()==1)));}}
 println!("PASS PBW coinduced dual / socle enlargement: rank(T_F0)=1, rank(T_E0)=0; l0=l1=1; length=1");
 println!("PASS both full Clifford laws, grading, compact signed swap, physical kernel/cokernel 1, first normal +1");
}
