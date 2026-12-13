use std::{fs,fmt::Write};
type V=[i64;256];type G=[[i64;16];16];
mod pure{
 #![allow(dead_code)]
 include!("form.rs");
 pub fn k(gg:&[M])->W{
 let slots=[2,3,4,5,7,8,9,10];let bar=|p|if p<6{p+5}else{p-5};
 let cc=|p,q| a(&mm(&gg[p],&gg[q]),&mm(&gg[q],&gg[p]),-1);
 let mut z=W::new();for (i,&p) in slots.iter().enumerate(){for &q in &slots[i+1..]{wedge(&mut z,&biv(&cc(p,q)),&biv(&cc(bar(p),bar(q))),-1);}}
 z.retain(|_,v|*v!=0);z
 }
}
fn s(n:u32)->i64{if n%2==0{1}else{-1}}
fn h(i:usize)->i64{s((i&5).count_ones())}
fn q(i:usize,u:u8)->Option<(usize,i64)>{
 let j=i.min(15-i);let b=1<<j;
 if (u&b!=0)==(i<8){return None;}
 Some(((u^b)as usize,s((u&(b-1)).count_ones())*if i<8{1}else{2*h(i)}))
}
fn mul(a:&G,b:&G)->G{std::array::from_fn(|i|std::array::from_fn(|j|(0..16).map(|k|a[i][k]*b[k][j]).sum()))}
fn com(a:&G,b:&G)->G{let p=mul(a,b);let q=mul(b,a);std::array::from_fn(|i|std::array::from_fn(|j|p[i][j]-q[i][j]))}
fn lift(a:&G,x:u8)->V{
 let mut z=[0;256];for i in 0..16{if let Some((u,b))=q(15-i,x){
 for j in 0..16{if a[j][i]!=0{if let Some((v,c))=q(j,u as u8){z[v]+=a[j][i]*h(i)*b*c;}}}
 }}z
}
fn perms(l:&[usize],path:&mut Vec<usize>,sign:i64,out:&mut Vec<(Vec<usize>,i64)>){
 if l.is_empty(){out.push((path.clone(),sign));}for j in 0..l.len(){let mut b=l.to_vec();path.push(b.remove(j));perms(&b,path,sign*s(j as u32),out);path.pop();}
}
fn phase(x:i64,p:i64)->(i64,i64){match p.rem_euclid(4){0=>(x,0),1=>(0,x),2=>(-x,0),_=>(0,-x)}}
fn bil(x:u8,y:u8,t:i64)->(i64,i64){
 if x^y!=255{return (0,0);}
 let n=(0..8).filter(|i|x>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum::<u32>();
 phase(s(n),(3+2*t)*x.count_ones()as i64+2*t)
}
fn times((x,y):(i64,i64),n:i64)->(i64,i64){(x*n,y*n)}
fn gcd(mut a:i64,mut b:i64)->i64{a=a.abs();while b!=0{let x=a%b;a=b;b=x;}a}
fn rat(n:i64,d:i64)->(i64,i64){let x=gcd(n,d);(n/x,d/x)}
fn main(){
 let ar:Vec<_>=std::env::args().collect();let raw=fs::read(&ar[1]).unwrap();assert_eq!(&raw[..8],b"SQPGATE1");
 let g:Vec<G>=(0..11).map(|w|std::array::from_fn(|i|std::array::from_fn(|j|{let k=72+2*(w*1024+32*(16+i)+16+j);i16::from_le_bytes([raw[k],raw[k+1]])as i64}))).collect();
 let slots=[2,3,4,5,7,8,9,10];let bar=|s|if s<6{s+5}else{s-5};
 let mut cs=vec![];for (i,&a) in slots.iter().enumerate(){for &b in &slots[i+1..]{cs.push((com(&g[a],&g[b]),com(&g[bar(a)],&g[bar(b)])));}}
 let mut cas=vec![[0;256];256];
 for input in 0..=255u8{for (a,b) in &cs{
 for (u,c) in lift(b,input).into_iter().enumerate().filter(|(_,x)|*x!=0){
  for (v,d) in lift(a,u as u8).into_iter().enumerate().filter(|(_,x)|*x!=0){cas[v][input as usize]-=c*d;}
 }}}
 let tr:i64=(0..256).map(|i|cas[i][i]).sum();assert_eq!(tr,14*64*256);
 for i in 0..256{cas[i][i]-=tr/256;}
 let form=pure::k(&g);assert_eq!(form.len(),40);let mut kn=vec![[0;256];256];
 for (w,c) in form{let l:Vec<_>=(0..16).filter(|i|w>>i&1!=0).collect();let mut ps=vec![];perms(&l,&mut vec![],1,&mut ps);
 for input in 0..=255u8{let mut z=[0;256];for (l,s) in &ps{
  let(mut x,mut a)=(input,*s);for &i in l.iter().rev(){match q(i,x){Some((v,b))=>{x=v as u8;a*=b;}None=>{a=0;break;}}}z[x as usize]+=a;
 }for (out,v)in z.into_iter().enumerate().filter(|(_,x)|*x!=0){assert_eq!(v%24,0);kn[out][input as usize]+=c*(v/24);}}
 }
 assert_eq!(kn,cas);assert_eq!(kn[6][9],-128);
 let trace2:i64=(0..256).flat_map(|i|(0..256).map(move|j|(i,j))).map(|(i,j)|kn[i][j]*kn[j][i]).sum();
 let norm=rat(trace2,64*64*256);let b=rat(norm.1,norm.0);let c=rat(2*norm.1,64*norm.0); // normalized coefficient 2bK
 println!("Tr_norm(K^2)={}/{}; b3={}/{}; centered correction[6,9]={:?}",norm.0,norm.1,b.0,b.1,rat(-128*c.0,c.1));
 let mut cnt=0;for t in 0..2{for i in 0..256{for j in 0..256{
 let bk=times(bil(i as u8,(255-i)as u8,t),kn[255-i][j]);
 let kb=times(bil((255-j)as u8,j as u8,t),kn[255-j][i]);
 assert_eq!(bk,kb);cnt+=usize::from(bk!=(0,0));
 }}}
 println!("full pure PBW = Casimir matrix; marked sharp equality, {cnt} nonzero B-correction cells across two parity shifts");
 let mut all=0usize;let mut witness=None;let mut counts=[0usize;16];
 for label in 0..16{for input in 0..=255u8{for out in 0..256{
  let a=q(label,input).map(|(v,z)|kn[out][v]*z).unwrap_or(0);
  let b=q(label,(out as u8)^(1<<label.min(15-label))).map(|(v,z)|{assert_eq!(v,out);kn[(out as usize)^(1<<label.min(15-label))][input as usize]*z}).unwrap_or(0);
  let d=a-b;if d!=0 {all+=1;counts[label]+=1;if witness.is_none(){witness=Some((label,out,input,rat(d*c.0,c.1)));}}
 }}}
 assert!(all>0);assert!(counts.iter().all(|v|*v>0));
 println!("fixed-charge commutator support {all}, per label {counts:?}; first [label,out,in,value] {witness:?}");
 // Opposite sign mutated as sharp-odd, and scalar-only mutation cannot cancel the raw STF row.
 assert_ne!(kn[6][9],-kn[6][9]);assert_ne!(rat(-128*c.0,c.1),(0,1));
 let mut csv=String::from("out\tin\tnum\tden\n");for i in 0..256{for j in 0..256{
 if kn[i][j]!=0{let (n,d)=rat(kn[i][j]*c.0,c.1);writeln!(csv,"{i}\t{j}\t{n}\t{d}").unwrap();}
 }}
 fs::write(&ar[2],csv).unwrap();
 let mut ks=String::from("out\tin\t64K\n");
 let mut gram=String::from("shift\trow\tcol\treal_num\timag_num\tden\n");
 for i in 0..256{for j in 0..256{if kn[i][j]!=0{writeln!(ks,"{i}\t{j}\t{}",kn[i][j]).unwrap();}
 for t in 0..2{let (r,z)=times(bil(i as u8,(255-i)as u8,t),kn[255-i][j]*c.0);if r!=0||z!=0{writeln!(gram,"{t}\t{i}\t{j}\t{r}\t{z}\t{}",c.1).unwrap();}}
 }}
 fs::write(format!("{}.K64.tsv",ar[2]),ks).unwrap();fs::write(format!("{}.Bgram.tsv",ar[2]),gram).unwrap();
 let x=254u8;let y=0u8;let (qx,vx)=q(0,x).unwrap();let(qy,vy)=q(0,y).unwrap();
 let b_corr=|x:u8,y:u8|times(bil(x,255^x,0),kn[(255^x)as usize][y as usize]*c.0);
 let l=times(b_corr(qx as u8,y),vx);let r=times(b_corr(x,qy as u8),vy*s(x.count_ones()));
 let raw=(l.0-r.1,l.1+r.0);assert_eq!(rat(raw.0,c.1),(2,7));assert_eq!(raw.1,0);
 println!("direct signed Gram Ward witness Bc(Q0 e254,e0)+i(-1)^7 Bc(e254,Q0 e0) = +2/7");
 assert_eq!(rat(2*kn[6][9]*c.0,c.1),(-8,7));
 println!("mutations: absent STF leaves -4/7 at [6,9], reversed endpoint correction leaves -8/7, wrong sharp sign contradicts nonzero Bc");
}
