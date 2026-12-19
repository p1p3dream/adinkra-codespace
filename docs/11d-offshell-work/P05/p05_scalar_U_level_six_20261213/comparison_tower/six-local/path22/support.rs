use std::{env,fs,path::Path,collections::BTreeMap as M};
fn nums(s:&str)->Vec<i128>{
 s.split(|c:char|c!='-'&&!c.is_ascii_digit()).filter(|s|!s.is_empty()).map(|s|s.parse().unwrap()).collect()
}
fn layer(s:&str)->M<i128,Vec<i128>>{
 s.trim().split_once(' ').unwrap().1.split(']').filter(|s|!s.trim().is_empty()).map(|s|{
  let (key,row)=s.trim().split_once('[').unwrap();
  (key.parse().unwrap(),nums(row))
 }).collect()
}
fn main(){
 let a=env::args().nth(1).unwrap();let p=Path::new(&a);
 let read=|name|fs::read_to_string(p.join(name)).unwrap();
 let grid=read("ten_grid.log");let hook=read("ten_six_hook.log");let layers=read("ten_six_layers.log");
 let n=[3311,3331,5311,5331,5511,5531];
 for (j,(ids,hi)) in [
  ([22,21,19,18,7,1],vec![22,21,19,18,7]),
  ([22,21,19,18,9,8],vec![22,21,19,18,9,8]),
  ([22,21,19,18,11,8],vec![22,21,19,18,11,8]),
 ].into_iter().enumerate(){
  assert!(grid.lines().any(|l|l==format!("pending {ids:?}")));
  let row=hook.lines().find(|l|l.starts_with(&format!("open {ids:?} "))).unwrap();
  let nums=nums(row);assert_eq!(&nums[..6],&ids);
  let rays:Vec<_>=nums[6..].chunks_exact(6).collect();
  assert_eq!(rays.len(),[6,2,2][j]);
  let key=format!("list {hi:?} m 12");
  let l:Vec<_>=layers.split_once(&key).unwrap().1.lines().skip(1).take(3).collect();
  let u=layer(l[1]);let top=layer(l[2]);
  let mut seen=vec![];
  for r in &rays{
   let a=r[0];let z=r[4];let f=|v:&Vec<i128>|v.iter().zip(*r).map(|(x,y)|x*y).sum::<i128>();
   assert!(r[..4].iter().all(|&v|v==a));
   if j!=0{assert_eq!(r[4],r[5]);}
   assert_eq!(f(&top[&4420]),a);
   assert!(top.iter().all(|(&k,v)|k==4420||f(v)==0));
   let surplus=n.map(|k|f(&u[&k])-a);
   assert_eq!(surplus,match j{0=>[0;6],1=>[z,0,0,0,0,0],_=>[z,-z,0,0,0,0]});
   seen.push(surplus);
  }
  println!("support {ids:?}, {} archived rays: pure 4420, all four leading coefficients equal, surplus rows {seen:?}",rays.len());
 }
 let f=[1,1,0,0];let face=|w:[i128;4]| w.into_iter().zip(f).map(|(a,b)|a*b).sum::<i128>();
 assert_eq!(face([4,4,2,0]),8);assert_eq!(face([3,3,1,1]),6);
 assert_eq!(face([1,-1,1,1]),0);assert_eq!(face([-1,1,-1,-1]),0);
 println!("unit-label torus (1,1,0,0): top 4420 maximum 8, residual 3311 maximum 6, opposite spin weights both 0");
}
