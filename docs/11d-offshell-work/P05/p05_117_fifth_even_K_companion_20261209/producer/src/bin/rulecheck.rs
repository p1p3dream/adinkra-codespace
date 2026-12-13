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
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let rows=pin(&a[1],"1407aa335bee131bd938efbfe7fbda12b33c7bd340d1409195da9224a5220499");
 let g=pin(&a[2],"c2f24bd00b1381c6af2a76cb71ce495f530f92a31bf7360eb196260f5cb7e612");
 let grid=std::str::from_utf8(&g).unwrap().lines().map(|l|l.split("\t").map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>()).collect::<Vec<_>>();
 let rows=std::str::from_utf8(&rows).unwrap().lines().map(|l|{let v=l.split("\t").map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>();let mut w=grid[v[0] as usize][..9].to_vec();w.extend_from_slice(&v[1..]);w}).collect::<Vec<_>>();
 let mut distinct=BTreeSet::new();let mut support=[0;9];
 for r in &rows{assert_eq!(r.len(),11);assert!(r[10]>0);assert!(distinct.insert(&r[..9]));support[r[..9].iter().filter(|&&x|x!=0).count()-1]+=1;}
 assert_eq!(rows.len(),77);let mut mon=vec![];polys(0,8,&mut [0;9],&mut mon);assert_eq!(mon.len(),110);
 for p in &mon{assert_eq!(rows.iter().map(|x|rat(x[9],x[10])*feature(x,p)).sum::<Q>(),mean(p));}
 let s=series(1,4,0);assert_eq!(s[1]/s[0],rat(-5,1));assert_eq!(s[2]/s[0],rat(121,8));assert_eq!(s[3]/s[0],rat(-143,4));
 for l in 0..=6{let a=series(1,4,l);assert_eq!(a[0],rat(1,pw(2,4+l)*fac(l)));if l<=4{assert_eq!(a[1]/a[0],rat(-15-l as i64,3));}}
 println!("PASS 77 exact nodes; all 110 torus moments; nonzero-axis-width counts {support:?}; checked grade4 count prefactors through 6 right spectators");
}
