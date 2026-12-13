type M=[[i64;32];32];type V=[i64;32];
fn mat(f:impl Fn(usize,usize)->i64)->M{std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))}
fn mul(a:&M,b:&M)->M{mat(|i,j|(0..32).map(|k|a[i][k]*b[k][j]).sum())}
fn mv(a:&M,v:&V)->V{std::array::from_fn(|i|(0..32).map(|j|a[i][j]*v[j]).sum())}
fn sc(a:&M,x:i64)->M{mat(|i,j|x*a[i][j])}
fn add(a:&M,b:&M)->M{mat(|i,j|a[i][j]+b[i][j])}
fn main(){
let b=std::fs::read(std::env::args().nth(1).unwrap()).unwrap();assert_eq!(&b[..8],b"SQPGATE1");
let g:Vec<_>=(0..11).map(|a|mat(|i,j|{let k=72+2*(1024*a+32*i+j);i16::from_le_bytes([b[k],b[k+1]]) as i64})).collect();
let z=[[0;32];32];let id=mat(|i,j|i64::from(i==j));
let [l,u,m,n]=[(7,8),(2,3),(3,7),(2,8)].map(|(i,j)|mul(&g[i],&g[j]));
for p in [&l,&u,&m,&n]{
 assert_eq!(mul(p,p),z);
 for q in [&g[1],&g[6]]{assert_eq!(mul(p,q),mul(q,p));}
}
for p in [&l,&u]{for q in [&m,&n]{assert_eq!(mul(p,q),z);assert_eq!(mul(q,p),z);}}
for (i,j,p,e) in [(12,0,&l,1),(19,31,&u,-1),(11,7,&m,-1),(20,24,&n,-1)]{
 for k in 0..32{assert_eq!(p[k][j],if k==i{e}else{0});}
}
let r:V=std::array::from_fn(|i|i64::from(i==0||i==7));let a:V=std::array::from_fn(|i|i64::from(i==24||i==31));
let lr=add(&l,&m); let ua=add(&u,&sc(&n,-2));
let v_r=mv(&add(&sc(&l,2),&m),&r);
let v_a=mv(&ua,&a);
assert_eq!(v_r,std::array::from_fn(|i|if i==11{-1}else if i==12{2}else{0}));
assert_eq!(v_a,std::array::from_fn(|i|if i==19{-1}else if i==20{2}else{0}));
assert_eq!(mv(&ua,&r),[0;32]); assert_eq!(mv(&lr,&a),[0;32]);
assert_eq!(mv(&add(&sc(&l,2),&m),&v_a),a.map(|x|-2*x));
// Evaluate polynomial t*g(s), t=1+2δ, coefficientwise using δ=0,1.
// After cancellation this matrix is affine in δ: L factors constant,
// upper product tI+εδ(U−2N), since UN=0.
for eps in [-1,1]{
 let left=mul(&add(&id,&sc(&l,2*eps)),&add(&id,&sc(&m,eps)));
 for delta in [0,1]{
  let t=1+2*delta;
  let numerator=mul(&left,&add(&sc(&id,t),&sc(&ua,eps*delta)));
  assert_eq!(mv(&numerator,&r),std::array::from_fn(|i|t*(r[i]+eps*v_r[i])));
  assert_eq!(mv(&numerator,&a),std::array::from_fn(|i|a[i]+eps*delta*v_a[i]));
 }
}
println!("PASS signed roots Γ7Γ8, Γ2Γ3, Γ3Γ7, Γ2Γ8 on all 32 input labels; both signs, parameter identity coefficientwise");
}
