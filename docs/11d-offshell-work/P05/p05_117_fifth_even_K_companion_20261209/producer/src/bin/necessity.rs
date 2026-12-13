include!("../primitives.rs");
include!("../series.rs");
use std::collections::BTreeSet;
fn polys(i:usize,n:u8,v:&mut [u8;9],out:&mut Vec<[u8;9]>){
 if i==8{v[8]=n;let d=|j:usize|v[j] as i16-v[j+1] as i16;if d(1)==0&&d(3)==d(5)&&d(5)==d(7){out.push(*v);}return}
 for k in 0..=n{v[i]=k;polys(i+1,n-k,v,out);}
}
fn feature(w:&[i64],v:&[u8;9])->Q{
 let mut x=[0;9];x[0]=w[0];
 for i in [1,3,5,7]{x[i]=w[i]+w[i+1];x[i+1]=2*(w[i+1]-w[i]);}
 rat(v.iter().zip(x).map(|(&e,w)|w.pow(e.into())).product(),1)
}
fn mean(v:&[u8;9])->Q{
 if v[0]%2!=0||[1,3,5,7].into_iter().any(|i|v[i]!=v[i+1]){return Q::zero()}
 let odd=(1..v[0] as i64).step_by(2).product::<i64>();
 let pairs=[1,3,5,7].into_iter().map(|i|(1..=v[i] as i64).product::<i64>()*2i64.pow(v[i].into())).product::<i64>();
 rat(16*odd*pairs,9*11*13*15)
}
const P:i64=65521;
fn iv(x:i64)->i64{assert_ne!(x,0);(0..16).fold((1,x),|(a,z),i|(if 65519>>i&1!=0{a*z%P}else{a},z*z%P)).0}
fn red(x:Q)->i64{(x.numer().rem_euclid(P)*iv(x.denom().rem_euclid(P))).rem_euclid(P)}
fn put(b:&mut std::collections::BTreeMap<usize,Vec<i64>>,mut v:Vec<i64>)->bool{
 for (&i,w) in b.iter(){let c=v[i];for j in i..v.len(){v[j]=(v[j]-c*w[j]).rem_euclid(P);}}
 if let Some(i)=v.iter().position(|&x|x!=0){let c=iv(v[i]);for x in &mut v[i..]{*x=*x*c%P;}assert!(b.insert(i,v).is_none());true}else{false}
}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let g=pin(&a[1],"c2f24bd00b1381c6af2a76cb71ce495f530f92a31bf7360eb196260f5cb7e612");
 let grid=std::str::from_utf8(&g).unwrap().lines().map(|l|l.split('\t').take(9).map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>()).collect::<Vec<_>>();
 let r=pin(&a[2],"1407aa335bee131bd938efbfe7fbda12b33c7bd340d1409195da9224a5220499");
 let mut mon=vec![];polys(0,8,&mut [0;9],&mut mon);
 let mut b=std::collections::BTreeMap::new();let mut missing=None;
 for l in std::str::from_utf8(&r).unwrap().lines(){let v=l.split('\t').map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>();
  let row=mon.iter().map(|p|red(feature(&grid[v[0]as usize],p))).collect::<Vec<_>>();
  if v[0]==1289{missing=Some(row)}else{assert!(put(&mut b,row));}
 }
 let rank=b.len();
 let mut full=b.clone();assert!(put(&mut full,missing.unwrap()));assert_eq!(full.len(),rank+1);
 let m=mon.iter().map(|p|red(mean(p))).collect::<Vec<_>>();
 assert!(put(&mut b,m.clone()));assert!(!put(&mut full,m));
 println!("mod {P}: selected rank {}, rank without 1289 {}, adding desired moment to 76 rows increases rank by 1",full.len(),rank);
}
