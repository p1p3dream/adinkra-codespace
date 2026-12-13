type M=[[i64;16];16];
fn m(f:impl Fn(usize,usize)->i64)->M{std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))}
fn mul(a:&M,b:&M)->M{m(|i,j|(0..16).map(|k|a[i][k]*b[k][j]).sum())}
fn tr(a:&M)->M{m(|i,j|a[j][i])}
fn pm(a:&M,b:&M,c:i64)->M{m(|i,j|a[i][j]+c*b[i][j])}
fn main(){
 let d=std::fs::read(std::env::args().nth(1).unwrap()).unwrap();assert_eq!(&d[..8],b"SQPGATE1");
 let g=|k|m(|i,j|{let b=72+2*(1024*k+32*i+j);i16::from_le_bytes([d[b],d[b+1]])as i64});
 let h=m(|i,j|if i+j==15{if (i.min(j)&5).count_ones()%2==0{1}else{-1}}else{0});
 let ax=std::iter::once(g(0usize)).chain((2..6).flat_map(|i|[pm(&g(i),&g(i+5),-2),pm(&g(i),&g(i+5),2)])).collect::<Vec<_>>();
 let q=[1,-2,2,-2,2,-2,2,-2,2];
 for (i,a) in ax.iter().enumerate(){
  assert_eq!(mul(&tr(a),&h),mul(&h,a));
  assert_eq!(mul(&mul(&tr(a),&h),a),m(|x,y|q[i]*h[x][y]));
  for (j,b) in ax.iter().enumerate(){
   let v=mul(&mul(&tr(a),&h),b);let w=mul(&mul(&tr(b),&h),a);
   assert_eq!(pm(&v,&w,1),m(|x,y|if i==j{2*q[i]*h[x][y]}else{0}));
  }
 }
 println!("PASS signed 16-label metric H: A^T H=HA; A(v)^T H A(v)=q(v)H by all 81 polarizations");
}
