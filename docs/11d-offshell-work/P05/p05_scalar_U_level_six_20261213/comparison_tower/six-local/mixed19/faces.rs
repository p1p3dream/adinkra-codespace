use std::{collections::{BTreeMap as M,BTreeSet as Set},env,fs,path::Path};
type W=[i128;5];
type C=M<W,[i128;3]>; // t,y,z with y=x19 and z=x28
fn ns(s:&str)->Vec<i128>{s.split(|c:char|!c.is_ascii_digit()&&c!='-').filter(|s|!s.is_empty()).map(|s|s.parse().unwrap()).collect()}
fn term(s:&[i128])->Vec<(W,i128)>{assert_eq!(s.len()%6,0);s.chunks(6).map(|x|(x[..5].try_into().unwrap(),x[5])).collect()}
fn face(log:&str,n:i128,h:i128,ids:&[i128])->C{
 let mut o=C::new();
 for l in log.lines(){
  let s=ns(l);if s.len()<3||s[0]!=n||s[1]!=h||!ids.contains(&s[2]){continue;}
  let j=match s[2]{45=>0,19=>1,28=>2,_=>panic!()};
  for (w,a) in term(&s[3..]){o.entry(w).or_insert([0;3])[j]+=a;}
 }o
}
fn d3(w:W)->[i128;3]{let [a,b,c,e,_]=w;[(a+b-c-e)/4,(a+c-b-e)/4,(a+e-b-c)/4]}
fn good(w:W,p:i128,q:i128)->bool{let [x,y,z]=d3(w);x>=p&&p>=y&&y>=q&&q>=z.abs()}
fn step(a:W,b:W)->bool{a.iter().zip(b).all(|(x,y)|(x-y).abs()==1)}
fn add(a:[i128;3],b:[i128;3])->[i128;3]{std::array::from_fn(|i|a[i]+b[i])}
fn main(){
 let arg=env::args().nth(1).unwrap();let b=Path::new(&arg);
 let rd=|p|fs::read_to_string(b.join(p)).unwrap();
 let ids=[45,44,28,27,19,18];
 let cone=rd("ten_six_hook.log");let rays=ns(cone.lines().find(|s|s.starts_with(&format!("open {ids:?} "))).unwrap());
 assert_eq!(&rays[..6],&ids);assert_eq!((rays.len()-6)%6,0);
 let rays:Vec<_>=rays[6..].chunks(6).collect();
 for &r in &rays{assert_eq!(r[0],r[1]);assert!(r[0]>=r[4]);}
 let unchanged:Vec<_>=rays.iter().filter(|r|r[0]==r[4]).copied().collect();
 assert!(unchanged.iter().all(|r|r[5]==r[0]));
 println!("t=y face generators {unchanged:?}; hence x18=t as well");
 let h3=rd("ten_facemap.log");
 for (i,h) in [(45,22),(44,22),(28,21),(27,19),(19,22),(18,22)]{
  let r=h3.lines().find(|s|s.starts_with(&format!("{i} h "))).unwrap();
  assert_eq!(ns(r)[1],h);
  assert!(r.ends_with("diff {}"));
  println!("three-coordinate {r}");
 }
 let log=rd("ten_crowns.log");
 let c=face(&log,4,24,&ids);
 assert_eq!(c.len(),18);
 let w35=[12,4,4,4,0];let w70=[11,5,5,3,1];let w84=[10,6,6,2,0];let w64=[9,7,5,3,1];
 let nb:Vec<_>=c.keys().copied().filter(|&w|step(w,w35)).collect();
 assert_eq!(nb,[w70]);
 for w in [w35,w70,w84]{assert_eq!(c[&w],[1,0,0]);}
 assert_eq!(c[&w64],[1,1,0]);
 for (p,q) in [(2,2),(2,0),(0,0)]{
  let rows:Vec<_>=c.iter().filter(|(&w,_)|good(w,p,q)).map(|(&w,&k)|(w,k)).collect();
  println!("four-coordinate B2({p},{q}) {rows:?}");
  if (p,q)==(2,2){assert_eq!(rows,vec![(w84,[1,0,0]),(w70,[1,0,0]),(w35,[1,0,0])]);}
  if (p,q)==(2,0){
   let expected=vec![
    ([8,8,4,4,0],[1,-1,0]),([8,8,4,4,2],[0,1,0]),(w64,[1,1,0]),(w84,[1,0,0])
   ];
   assert_eq!(rows,expected);
  }
  if (p,q)==(0,0){
   let mut spin=M::new();
   for (w,k) in rows{let r=spin.entry(w[4]).or_insert([0;3]);*r=add(*r,k);}
   assert_eq!(spin,M::from([(0,[2,-2,0]),(1,[1,0,0]),(2,[0,2,0]),(3,[0,1,0])]));
   // Exterior of doublet times the proposed head (t-y)[0] + y[2].
   let mut calc=M::new();
   for (j,m) in [(0i128,[1,-1,0]),(2,[0,1,0])]{
    let r=calc.entry(j).or_insert([0;3]);*r=add(*r,add(m,m));
    for k in Set::from([(j-1).abs(),j+1]){let r=calc.entry(k).or_insert([0;3]);*r=add(*r,m);}
   }
   assert_eq!(spin,calc);
   println!("fixed-vector Spin3 row {spin:?}; free exterior doublet head (t-y)[0]+y[2]");
  }
 }
 let w20=[8,8,4,4,0];
 let nb:Vec<_>=c.keys().copied().filter(|&w|step(w,w20)).collect();
 assert_eq!(nb,[[7,7,5,5,1],w64]);
 let five=face(&log,5,27,&ids);
 let mut source=M::<W,[i128;3]>::new();
 for (&w,&r) in &five{if w.iter().sum::<i128>()!=27{continue;}
  println!("five-coordinate top {w:?} {r:?}");
  for mask in 0..32u32{if mask.count_ones()!=2{continue;}
   let v:W=std::array::from_fn(|j|w[j]+if mask>>j&1!=0{1}else{-1});
   if v.windows(2).any(|p|p[0]<p[1]){continue;}
   let o=source.entry(v).or_insert([0;3]);*o=add(*o,r);
  }
 }
 assert_eq!(source.len(),7);
 for (w,p) in source{
  let u=five[&w];let z:[i128;3]=std::array::from_fn(|i|u[i]-p[i]);
  assert_eq!(z,if w==[8,6,4,4,4]{[0,0,1]}else{[0;3]});
  println!("five-coordinate next {w:?}: source {p:?}, capacity {u:?}, surplus {z:?}");
 }
 let heads=rd("ten_face_heads.log");
 assert!(heads.contains("[12, 4, 4, 4, 0] : 0"));
 assert!(rd("ten_corner_det.log").contains("determinant -62208"));
}
