use std::{collections::BTreeMap,fs};
#[allow(dead_code)]
mod act{
 include!("active.rs");
 pub fn decode(mask:u32)->Option<((u8,u16),i64)>{
    let raw=(mask>>16) as u16;let rad=mask as u16;
    let mut u=0u8;
    for i in 0..8{let l=raw>>i&1;let r=raw>>(15-i)&1;if l==0&&r==1{return None;}if l==1&&r==0{u|=1<<i;}}
    let mut o=V::from([(0,1)]);
    for i in 0..8{for (m,c) in o.clone(){add(&mut o,m|(1<<i)|(1<<(15-i)),h(i)*c);}}
    let m=!rad;let (v,sg)=dual(m);assert_eq!(rad,v);
    let v=fock(0,u,&o);let val=v.get(&raw).unwrap()*sg*s(u.count_ones()*rad.count_ones());
    Some(((u,m),val))
 }
}
type M=[[i64;32];32];
fn mat(f:impl Fn(usize,usize)->i64)->M{std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))}
fn mul(a:M,b:M)->M{mat(|i,j|(0..32).map(|k|a[i][k]*b[k][j]).sum())}
fn det(m:&M,rr:u32,cc:u32)->i128{
 let rows:Vec<_>=(0..32).filter(|i|rr>>i&1!=0).collect();
 let cols:Vec<_>=(0..32).filter(|i|cc>>i&1!=0).collect();
 let n=rows.len();let mut a:Vec<Vec<i128>>=rows.iter().map(|&i|cols.iter().map(|&j|m[i][j] as i128).collect()).collect();
 let(mut prev,mut sign)=(1,1);
 for k in 0..n-1{let p=match(k..n).find(|&i|a[i][k]!=0){Some(i)=>i,None=>return 0};if p!=k{a.swap(p,k);sign=-sign;}
 let x=a[k][k];
 for i in k+1..n{for j in k+1..n{let b=a[i][j]*x-a[i][k]*a[k][j];assert_eq!(b%prev,0);a[i][j]=b/prev;}}
 prev=x;}
 sign*a[n-1][n-1]
}
fn trans(m:&M,target:u32)->BTreeMap<u32,i128>{
 let mut old=BTreeMap::from([(0,1i128)]);
 for j in 0..32{if target>>j&1==0{continue;}
 let mut next=BTreeMap::new();
 for (mask,v) in old{for i in 0..32{
 let bit=1u32<<i;if mask&bit!=0||m[i][j]==0{continue;}
 let sign=if (mask as u64>>(i+1)).count_ones()%2==0{1}else{-1};
 *next.entry(mask|bit).or_insert(0)+=v*i128::from(m[i][j])*sign;
 }}
 next.retain(|_,v|*v!=0);assert!(next.len()<=4096);old=next;
 }old
}
fn main(){
 let b=fs::read(std::env::args().nth(1).unwrap()).unwrap();assert_eq!(&b[..8],b"SQPGATE1");
 let out=std::env::args().nth(2).unwrap();
 let gamma=|w:usize,i:usize,j:usize|{let k=72+2*(1024*w+32*i+j);i16::from_le_bytes([b[k],b[k+1]]) as i64};
 let a=mat(|i,j|gamma(3,i,j)-2*gamma(8,i,j)); // archived compact-conjugate W
 let target:u32=0x00bf48e0;
 let den=4i128.pow(target.count_ones());
 let n=|sg:i64|mat(|i,j|if i==j{2}else if i<16&&j>=16{2*sg*a[i][j-16]}else if i>=16&&j<16{3*sg*a[i-16][j]}else{0});
 let plus=n(1);let minus=n(-1);
 assert_eq!(mul(plus,minus),mat(|i,j|if i==j{16}else{0}));
 let untouched=trans(&mat(|i,j|i64::from(i==j)),target);
 assert_eq!(untouched,BTreeMap::from([(target,1)]));assert_eq!(act::decode(target),Some(((191,46879),128)));
 for (sheet,c) in [("plus",plus),("minus",minus)] {
 let raw=trans(&c,target);let mut bank=BTreeMap::new();let mut accepted=0usize;let mut taps=vec![];
 for (&r,&v) in &raw{
   assert_eq!(det(&c,r,target),v);
   if let Some((addr,z))=act::decode(r){*bank.entry(addr).or_insert(0i128)+=v*i128::from(z);accepted+=1;}
   if taps.len()<5{taps.push((r,v));}
 }
 // Adjacent in-degree wrong minor: exchange target bit 5 with bit 0.
 assert_eq!(det(&c,target,target^33),0);
 bank.retain(|_,v|*v!=0);
 let rows=bank.iter().map(|((u,m),v)|format!("[{u},{m},{v}]")).collect::<Vec<_>>().join(",");
 let path=format!("{out}/transpose-{sheet}.json");
 let body=format!("{{\"schema\":\"p05-offray-theta-transpose-v1\",\"sheet\":\"{sheet}\",\"s\":2,\"b\":0,\"target\":{target},\"denominator\":{den},\"raw_minors\":{},\"raw_embedded\":{accepted},\"rows\":[{rows}]}}\n",raw.len());
 fs::write(path,body).unwrap();
 println!("{sheet}: raw minors {}, embedded {}, reduced rows {}, denominator {den}; initial signed minor taps {:?}",raw.len(),accepted,bank.len(),taps);
 }
}
