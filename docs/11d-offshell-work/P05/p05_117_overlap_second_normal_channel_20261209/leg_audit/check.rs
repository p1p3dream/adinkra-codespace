type M=[[i64;16];16];
fn m(f:impl Fn(usize,usize)->i64)->M{std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))}
fn mul(a:&M,b:&M)->M{m(|i,j|(0..16).map(|k|a[i][k]*b[k][j]).sum())}
fn h(i:usize)->i64{if (i.min(15-i)&5).count_ones()%2==0{1}else{-1}}
fn main(){
 let raw=std::fs::read(std::env::args().nth(1).unwrap()).unwrap();assert_eq!(&raw[..8],b"SQPGATE1");
 let g=|v:usize,i:usize,j:usize|{let p=72+2*(v*1024+i*32+j);i16::from_le_bytes([raw[p],raw[p+1]]) as i64};
 let v=std::iter::once((0,0,0)).chain((2..6).flat_map(|i|[(i,i+5,-2),(i,i+5,2)])).collect::<Vec<_>>();
 let ax:Vec<M>=v.iter().map(|&(p,q,c)|m(|i,j|{
 let z=g(p,i,j)+c*g(q,i,j);
 assert_eq!(z,-g(p,i+16,j+16)-c*g(q,i+16,j+16));
 assert_eq!(g(p,i+16,j)+c*g(q,i+16,j),0);assert_eq!(g(p,i,j+16)+c*g(q,i,j+16),0);z
 })).collect();
 let q=[1,-2,2,-2,2,-2,2,-2,2];
 let(mut signs,mut mutant,mut pairs)=(0,0,0);
 for a in &ax{for i in 0..16{for j in 0..16{
  let d=h(j)*a[i][15-j];let u=h(i)*a[j][15-i];
  assert_eq!(d,u);if d!=0{signs+=1;if d != -u {mutant+=1;}}
 }}}
 for p in 0..9{for r in p+1..9{
  let b=mul(&ax[p],&ax[r]);
  for a in &ax{
   let l=mul(&b,a);let t=mul(a,&b);let d=m(|i,j|l[i][j]-t[i][j]);
   let w:Vec<i64>=ax.iter().enumerate().map(|(k,c)|{
    let e=mul(&d,c);let n=(0..16).map(|i|e[i][i]).sum::<i64>();assert_eq!(n%(16*q[k]),0);n/(16*q[k])
   }).collect();
   assert_eq!(d,m(|i,j|(0..9).map(|k|ax[k][i][j]*w[k]).sum()));
   pairs+=1;
  }
 }}
 println!("PASS H up/down alignment 9×256 entries, {signs} nonzero, reverse-sign mutant fails {mutant}; {pairs} compact commutator closure checks");
}
