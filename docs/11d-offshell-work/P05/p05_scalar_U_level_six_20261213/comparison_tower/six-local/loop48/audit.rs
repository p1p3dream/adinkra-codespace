use std::{collections::BTreeMap as M,env,fs,path::Path};
type W=[i128;4];
fn cas(w:W)->i128{
 let n=(0..4).map(|i|w[i]*(w[i]+14-4*i as i128)).sum::<i128>();assert_eq!(n%4,0);n/4
}
fn dim(w:W)->i128{
 let d=|w:W|{
  let x:[i128;4]=std::array::from_fn(|i|w[i]+7-2*i as i128);
  (0..4).map(|i|x[i]*(0..i).map(|j|x[j]*x[j]-x[i]*x[i]).product::<i128>()).product::<i128>()
 };
 assert_eq!(d(w)%d([0;4]),0);d(w)/d([0;4])
}
fn spin(t:W)->Vec<W>{
 let mut z:Vec<W>=(0..16).map(|m|std::array::from_fn(|j|t[j]+if m>>j&1==1{1}else{-1}))
 .filter(|w|w[3]>=0&&w.windows(2).all(|r|r[0]>=r[1])).collect();z.sort();z
}
fn wname(w:W)->i128{w.iter().fold(0,|a,b|a*10+b)}
// Racah-Speiser from the nine explicit weights of the vector.
fn tensor_v(w:W)->M<W,i128>{
 let rho=[7,5,3,1];let mut out=M::new();
 for b in 0..9usize{
  let mut v:W=std::array::from_fn(|j|w[j]+rho[j]);
  if b<8{v[b/2]+=if b%2==0{2}else{-2};}
  if v.contains(&0){continue;}
  let mut s=1;for u in &mut v{if *u<0{*u=-*u;s=-s;}}
  for i in 0..4{for j in i+1..4{if v[i]<v[j]{v.swap(i,j);s=-s;}}}
  if v.windows(2).any(|r|r[0]==r[1]){continue;}
  for i in 0..4{v[i]-=rho[i];}
  assert!(v[3]>=0&&v.windows(2).all(|r|r[0]>=r[1]));
  *out.entry(v).or_insert(0)+=s;
 }
 out.retain(|_,v|*v!=0);
 assert_eq!(out.iter().map(|(&w,&n)|n*dim(w)).sum::<i128>(),9*dim(w));
 out
}
fn nums(s:&str)->Vec<i128>{
 s.split(|c:char|c!='-'&&!c.is_ascii_digit()).filter(|s|!s.is_empty()).map(|s|s.parse().unwrap()).collect()
}
fn row(s:&str,k:i128)->Vec<i128>{
 s.trim().split_once(' ').unwrap().1.split(']').filter(|s|!s.trim().is_empty()).map(|s|{
  let (key,row)=s.trim().split_once('[').unwrap();(key.parse::<i128>().unwrap(),nums(row))
 }).find(|(j,_)|*j==k).unwrap().1
}
fn main(){
 let arg=env::args().nth(1).unwrap();let p=Path::new(&arg);
 let layers=fs::read_to_string(p.join("ten_six_layers.log")).unwrap();
 let sum=fs::read_to_string(p.join("ten_sum23.log")).unwrap();
 let j=[3,1,1,1];
 assert_eq!(tensor_v(j)[&j],1);
 let tops=[[4,2,0,0],[4,0,0,0],[2,2,0,0],[2,0,0,0],[0,0,0,0]];
 for (i,(ids,cut)) in [
  ([48,47,44,43,32,8],5),([48,47,44,43,42,32],6)
 ].into_iter().enumerate(){
  let key=format!("list {:?} m 14",&ids[..cut]);
  assert!(sum.lines().any(|l|l==format!("pending {ids:?}")));
  let z:Vec<_>=layers.split_once(&key).unwrap().1.lines().skip(1).take(3).collect();
  assert!(z[1].starts_with("  1 ")&&z[2].starts_with("  0 "));
  let t:Vec<Vec<i128>>=tops.iter().map(|&w|row(z[2],wname(w))).collect();
  let p:Vec<_>=(0..cut).map(|s|(0..tops.len()).filter(|&q|spin(tops[q]).contains(&j)).map(|q|t[q][s]).sum::<i128>()).collect();
  let u=row(z[1],3111);
  let deficit:Vec<_>=u.iter().zip(&p).map(|(u,p)|u-p).collect();
  let mut e=vec![0;cut];e[4+i]=-1;
  assert_eq!(deficit,e);
  println!("support {ids:?}, J=3111 domain {p:?}, next capacity {u:?}, signed surplus {deficit:?}");
 }
 for (t,jix,edges,expected) in [
  (tops[0],0,vec![(0,1),(0,2),(1,3),(2,3)],(384,7)),
  (tops[1],0,vec![(0,1)],(8064,11)),
  (tops[2],1,vec![(0,1),(1,2)],(35200,63)),
  (tops[3],1,vec![(0,1)],(9856,9))
 ]{
  let g=spin(t);
  assert_eq!(g[jix],j);
  assert_eq!(g.iter().map(|&v|dim(v)).sum::<i128>(),16*dim(t));
  let actual:Vec<_>=g.iter().enumerate().flat_map(|(i,&v)|{
   let ten=tensor_v(v);
   g.iter().enumerate().skip(i+1).filter_map(move |(k,w)|ten.get(w).map(|&n|{assert_eq!(n,1);(i,k)}))
  }).collect();
  assert_eq!(edges,actual);
  let ds:Vec<_>=g.iter().map(|&w|dim(w)).collect();
  let cs:Vec<_>=g.iter().map(|&w|cas(w)).collect();
  let s:Vec<_>=(0..g.len()).map(|i|4*ds[i]*(9+cas(t)-cs[i])).collect();
  assert_eq!(s.iter().sum::<i128>(),0);
  // Edge flow equals norm-squared times the positive Casimir difference.
  // For a path, the partial divergence determines the flow exactly.
  // The square 4200 uses the nonnegative edge lower bound for its single free parameter.
  let (num,den)=if g.len()==4{
   assert_eq!(cs,[18,25,29,36]);assert_eq!(s,[7680,13824,9216,-30720]);
   // f23 is parameter a times 7. Then b01=16896/7-a, b02=(7a-9216)/11.
   // a>=9216/7, loop 9d0-16896/7+9216/11+(4/11)a.
   (9*ds[0]*77-16896*11+9216*7+4*9216,77)
  }else{
   let den=if jix>0{cs[jix]-cs[jix-1]}else{1};
   let e=if jix>0{s[..jix].iter().sum()}else{0};
   let den2=if jix+1<g.len(){cs[jix+1]-cs[jix]}else{1};
   let e2=if jix+1<g.len(){s[..=jix].iter().sum()}else{0};
   (9*ds[jix]*den*den2-e*den2-e2*den,den*den2)
  };
  assert!(num>0&&den>0&&num*expected.1==den*expected.0);
  println!("top {} dim {}; spin channels {:?}; J loop lower bound {}/{}",wname(t),dim(t),g.iter().map(|&w|wname(w)).collect::<Vec<_>>(),expected.0,expected.1);
 }
 assert!(!spin(tops[4]).contains(&j));
 println!("J occurs once in V tensor J and singlet spectator does not contribute to J");
}
