type M=[[i64;32];32];
type V=[i64;32];
fn mat(f:impl Fn(usize,usize)->i64)->M{std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))}
fn mul(a:M,b:M)->M{mat(|i,j|(0..32).map(|k|a[i][k]*b[k][j]).sum())}
fn ax(a:M,b:M,c:i64)->M{mat(|i,j|a[i][j]+c*b[i][j])}
fn mv(a:M,x:V)->V{std::array::from_fn(|i|(0..32).map(|j|a[i][j]*x[j]).sum())}
fn sparse(x:V)->Vec<(usize,i64)>{x.into_iter().enumerate().filter(|&(_,a)|a!=0).collect()}
fn main() {
 let b=std::fs::read(std::env::args().nth(1).unwrap()).unwrap();assert_eq!(&b[..8],b"SQPGATE1");
 let g=|w:usize|mat(|i,j|{let k=72+2*(1024*w+32*i+j);i16::from_le_bytes([b[k],b[k+1]]) as i64});
 let id=mat(|i,j|i64::from(i==j));let zero=mat(|_,_|0);
 let v=ax(g(2),g(7),-2);let w=ax(g(3),g(8),-2);
 assert_eq!(ax(mul(v,v),id,2),zero);assert_eq!(ax(mul(w,w),id,2),zero);
 assert_eq!(ax(mul(v,w),mul(w,v),1),zero);
 let j2=mul(v,w);
 for l in [g(1),g(6)] { assert_eq!(mul(l,j2),mul(j2,l)); }
 assert_eq!(ax(mul(j2,j2),id,4),zero);
 let cnum=ax(ax(id,id,1),j2,1); let cinum=ax(ax(id,id,1),j2,-1);
 assert_eq!(mul(cnum,cinum),ax(id,id,7)); // c=(2I+j2)/(2 sqrt 2).
 let cv8=mul(mul(cnum,v),cinum);
 assert_eq!(cv8,ax(w,w,7)); // rotation by +pi/2 in the v,w plane.
 let r:V=std::array::from_fn(|i|i64::from(i==0||i==7));
 let a:V=std::array::from_fn(|i|i64::from(i==24||i==31));
 let print=|name,sl:M|{
    let u=mat(|i,j|if i<16&&j>=16{sl[i][j-16]}else{0});
    let l=mat(|i,j|if i>=16&&j<16{sl[i-16][j]}else{0});
    let ar=mv(u,a);let ra=mv(l,r);
    println!("{name}: upper A a={:?}; lower A r={:?}",sparse(ar),sparse(ra));
    (ar,ra)
 };
 let (ar,ra)=print("original",v);assert_eq!(ar,r);assert_eq!(ra,a.map(|x|-2*x));
 let (ar,ra)=print("conjugate",w);assert!(ar.iter().enumerate().any(|(i,&x)|x!=0&&r[i]==0));assert!(ra.iter().enumerate().any(|(i,&x)|x!=0&&a[i]==0));
}
