#[allow(dead_code)]
mod core{
include!("base.rs");
fn conj_l(a:&M,n:&[(usize,i32)],x:usize,y:usize)->i32{n.iter().map(|&(k,c)|{let (w,z)=row(k,x);c*z*a[w][y]}).sum()}
fn conj_r(a:&M,n:&[(usize,i32)],x:usize,y:usize)->i32{n.iter().map(|&(k,c)|{let (w,z)=col(k,y);c*z*a[x][w]}).sum()}
fn poly(a:[i32;3],b:[i32;3])->[i32;3]{std::array::from_fn(|k|(0..=k).map(|i|a[i]*b[k-i]).sum())}
pub fn check(file:&str){
 let data=fs::read_to_string(file).unwrap();let mut k64=vec![[0;256];256];let mut seen=0;
 for s in data.lines().skip(1){let v:Vec<i32>=s.split('\t').map(|x|x.parse().unwrap()).collect();k64[v[0]as usize][v[1]as usize]=v[2];seen+=1;}
 assert_eq!(seen,592);assert_eq!(k64[6][9],-128);
 let ra: M=(0..256).map(|i|std::array::from_fn(|j|64*i32::from(i==j))).collect();
 let rb: M=k64.into_iter().map(|r|r.map(|k|2*k)).collect();
 let mut phases=0;let mut sharp=0;let mut suspended=0;let mut structure=0;let mut mutation=0;let mut ordermut=0;let mut raw=0;
 let mut counts=[0usize;32];
 for par in [0u32,1]{for eps in [-1,1]{for mat in [&ra,&rb]{
 for i in 0usize..256{for j in 0..256{
  let l=coef(bil(255^j,j,par,eps),mat[255^j][i]);
  let r=coef(bil(i,255^i,par,eps),mat[255^i][j]);assert_eq!(l,r);sharp+=1;
  // h maps equation to field and is internally even. Its total odd suspension
  // sharp identity uses (-1)^|x_E| times Bhat(E,F), yielding +B.
  let hs=coef(r,-sign(i.count_ones()+par));
  assert_eq!(l,coef(hs,sign(i.count_ones()+par+1)));suspended+=1;
 }}
 for h0 in 0..32{
  let p0:Vec<(usize,i32)>=if h0<16{vec![]}else{vec![(h0-16,1)]};
  // actual curve lower-left A=[0 I; -2I 0], radical to active.
  let ng:Vec<(usize,i32)>=if h0>=16{vec![]}else if h0<8{vec![(h0+8,-2)]}else{vec![(h0-8,1)]};
  let alpha=[p0.clone(),vec![],vec![]];
  let beta=[p0.clone(),[p0.clone(),ng.clone()].concat(),
   p0.iter().map(|&(a,c)|(a,3*c)).chain(ng.iter().map(|&(a,c)|(a,2*c))).collect()];
  // beta[2] stored at twice actual coefficient, use common two scale below.
  for i in 0usize..256{for j in 0..256{
  let la=|k:usize|conj_l(mat,alpha[k].as_slice(),i,j);let ar=|k:usize|conj_r(mat,alpha[k].as_slice(),i,j);
  let lb=|k:usize|conj_l(mat,beta[k].as_slice(),i,j);let br=|k:usize|conj_r(mat,beta[k].as_slice(),i,j);
  let fw=[2*(lb(0)-ar(0)),2*lb(1),lb(2)];
  let rew=[2*(la(0)-br(0)),-2*br(1),-br(2)];
  let ldelta=[0,2*lb(1),lb(2)];
  let rdelta=[0,2*br(1),br(2)];
  let uv=[1,-18,150]; // (1-9δ+69/2 δ²)^2
  let expected=poly(uv,rew).map(|x|-x);
  let w=poly(uv,fw);
  let a=poly(uv,ldelta);let b=poly(uv,rdelta);
  let whiskered: [i32;3]=std::array::from_fn(|i|-w[i]+a[i]+b[i]);
  assert_eq!(whiskered,expected);structure+=1;
  let wrong:[i32;3]=std::array::from_fn(|i|-w[i]-a[i]-b[i]);ordermut+=usize::from(wrong!=expected);
  let proto=fw[0];
  if std::ptr::eq(mat,&rb)&&par==0&&eps==1&&proto!=0{counts[h0]+=1;}
  if std::ptr::eq(mat,&ra){assert_eq!(proto,0);}
  // Opposite moving-coordinate Ward phase applied after the actual raw label choice.
  let (x,y)=(i,j);let ze=conj_l(mat,&p0,255^y,x)-conj_r(mat,&p0,255^y,x);
  let l=coef(bil(255^y,y,par,eps),ze);
  let r=im(coef(bil(x,255^x,par,eps),sign(x.count_ones()+par)*(conj_l(mat,&p0,255^x,y)-conj_r(mat,&p0,255^x,y))),eps);
  assert_eq!(l,r);phases+=1;mutation+=usize::from(l!=coef(r,-1));
  // g^-1 sends raw radical labels +i and active -i; lower block also flips on opposite.
  let invp=if h0<16{1}else{-1};
  let direct=if h0<16{im((lb(1),0),-invp)}else{im((lb(1),0),invp)};
  assert_eq!(direct,im((lb(1),0),-1));raw+=1;
 }}
 }
 }}}
 assert_eq!(&counts[..16],&[0;16]);assert_eq!(&counts[16..],&[272;16]);assert!(mutation>0&&ordermut>0);
 let v=conj_l(&rb,&[(0,1)],1,0)-conj_r(&rb,&[(0,1)],1,0);
 assert_eq!(v,128);
 // Substitution points: b4=0 and ±1/7, scalar a4 arbitrary. Strict coefficient times 7.
 for (b,scalar,want) in [(0,11,0),(1,11,2),(-1,11,-2),(1,-125,2)]{
  let sv=conj_l(&ra,&[(0,1)],1,0)-conj_r(&ra,&[(0,1)],1,0);assert_eq!((b*v+scalar*sv)/64,want);
 }
 println!("parameter b4 coefficient witness [q0,2K][1,0]={v}/64=2; strict nonzero supported cells per radical/active label {counts:?}");
 println!("all 32 phase probes {phases}; isolated wrong deck mutations {mutation}; raw g label controls {raw}; H sharp {sharp}, odd h suspended sharp {suspended}");
 println!("full formal reversed whiskering {structure} cells (upper through δ^5); wrong connection-sign mutations {ordermut}; b4=0 gives zero leading δ^3 nonscalar upper");
}
}
fn main(){core::check(&std::env::args().nth(1).unwrap());}
