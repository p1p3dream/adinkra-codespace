// Exact characteristic-zero certificate via a unit minor of integral generator actions.
// Input is the transverse block of the signed compact gamma archive (SQPGATE1).
use std::array::from_fn;
type M=[[i64;16];16];
const P:i64=65521;
fn pow(mut x:i64,mut n:u32)->i64{let mut y=1;while n>0{if n&1!=0{y=y*x%P}x=x*x%P;n>>=1}y}
fn comm(a:&M,b:&M)->M{from_fn(|i|from_fn(|j|(0..16).map(|k|a[i][k]*b[k][j]-b[i][k]*a[k][j]).sum()))}
fn masks(k:u32)->Vec<u16>{(0..=u16::MAX).filter(|m|m.count_ones()==k).collect()}
fn main(){
 let f=std::fs::read(std::env::args().nth(1).unwrap()).unwrap();assert_eq!(&f[..8],b"SQPGATE1");
 let sg=|i:usize|if (i&5).count_ones()%2==0{1i64}else{-1};
 let sl=[0,2,3,4,5,7,8,9,10];let ax:Vec<M>=sl.iter().map(|s|from_fn(|i|from_fn(|j|{let k=72+2*(1024*s+i*32+j);i16::from_le_bytes([f[k],f[k+1]]) as i64}))).collect();
 for a in &ax {for i in 0..16 {for j in 0..16 {assert_eq!(a[j][i],sg(i)*sg(j)*a[15-i][15-j]);}}}
 let cart:Vec<_>=(1..=4).map(|k|comm(&ax[k],&ax[k+4])).collect();
 for a in &cart{for i in 0..16{for j in 0..16{if i!=j{assert_eq!(a[i][j],0)}}}}
 // Positive control: same generators preserve the symmetric spin metric, not every tensor is discarded.
 let mut gen=vec![];
 for i in 0..9{for j in i+1..9{let g=comm(&ax[i],&ax[j]);
 for k in 0..16{for l in 0..16{assert_eq!(sg(k)*g[15-k][l]+sg(l)*g[15-l][k],0);}}gen.push(g)}}
 let all=masks(4); let z:Vec<_>=all.iter().copied().filter(|m|cart.iter().all(|a|(0..16).filter(|i|m&(1u16<<i)!=0).map(|i|a[i][i]).sum::<i64>()==0)).collect();
 let mut piv=vec![None::<Vec<i64>>;z.len()];let mut diag=1;let mut selected=vec![];
 for (gi,g) in gen.iter().enumerate(){let mut rows=std::collections::BTreeMap::<u16,Vec<i64>>::new();
 for (j,&m) in z.iter().enumerate(){for t in 0..16{if m&(1<<t)==0{continue}let s=m^(1<<t);for o in 0..16{if s&(1<<o)!=0||g[o][t]==0{continue}
 let p=((m&((1<<t)-1)).count_ones()+(s&((1<<o)-1)).count_ones())%2;
 rows.entry(s|(1<<o)).or_insert_with(||vec![0;z.len()])[j]+=if p==0{g[o][t]}else{-g[o][t]};}}}
 for (m,mut r) in rows{for j in 0..z.len(){let a=r[j].rem_euclid(P);if a==0{continue}if let Some(v)=&piv[j] {for l in j..r.len(){r[l]=(r[l]-a*v[l]).rem_euclid(P)}}else{let inv=pow(a,65519);for l in j..r.len(){r[l]=(r[l]*inv).rem_euclid(P);}piv[j]=Some(r);selected.push((gi,m,j));diag=diag*a%P;break}}}
 }
 assert!(piv.iter().all(Option::is_some));println!("field=Q integer commutators=36, exterior4={} cartan-zero={} pivot_count={} pivot_product={} mod {}",all.len(),z.len(),selected.len(),diag,P);
 println!("rows (generator, output mask, pivot column in ascending zero-weight masks): {:?}", selected);
 println!("symmetric metric survives all generators; invariant alternating four-form kernel = 0");
}
