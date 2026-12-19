use std::{env,fs,path::Path};
fn nums(s:&str)->Vec<i128>{
 s.split(|c:char|!c.is_ascii_digit()&&c!='-').filter(|s|!s.is_empty()).map(|s|s.parse().unwrap()).collect()
}
fn row(s:&str,k:i128)->Vec<i128>{
 s.trim().split_once(' ').unwrap().1.split(']').filter(|s|!s.trim().is_empty()).map(|s|{
  let (key,row)=s.trim().split_once('[').unwrap();(key.parse::<i128>().unwrap(),nums(row))
 }).find(|(j,_)|*j==k).unwrap().1
}
fn main(){
 let arg=env::args().nth(1).unwrap();let b=Path::new(&arg);
 let read=|p|fs::read_to_string(b.join(p)).unwrap();
 let grid=read("ten_sum23.log");let layers=read("ten_six_layers.log");
 for (last,n) in [(8,5),(18,6)]{
  let ids=[45,44,43,28,27,last];
  assert!(grid.lines().any(|l|l==format!("pending {ids:?}")));
  let l:Vec<_>=layers.split_once(&format!("list {:?} m 14",&ids[0..n])).unwrap().1.lines().skip(1).take(3).collect();
  assert!(l[1].starts_with("  1 ")&&l[2].starts_with("  0 "));
  let a=row(l[2],0);let b=row(l[2],2000);
  assert!(a.iter().zip(&b).all(|(a,b)|a+b==0));
  let mut g2=vec![0;n];g2[..3].copy_from_slice(&[-1,1,0]);
  let mut g3=vec![0;n];g3[0]=1;
  assert_eq!(row(l[2],2200),g2);assert_eq!(row(l[2],2220),g3);
  assert!(a.iter().enumerate().all(|(i,&x)|x==[-1,1,-1,0,0,0][i]));
  let v2:Vec<_>=g2.iter().zip(&g3).map(|(a,b)|a+b).collect();
  assert_eq!(row(l[1],3311),v2);
  assert_eq!(row(l[1],3331),g3);
  println!("support {ids:?}: top singlet + vector = 0, positivity forces x44=x45+x43, so G2=x43>0 and G3=x45>0; zero surplus on V2 and V3");
 }
 let grid=read("ten_grid.log");
 for (tag,names,edges) in [
  ("2200",vec![1111,3111,3311],vec![(2,2)]),
  ("2220",vec![1111,3111,3311,3331],vec![(2,2),(3,3),(2,3)]),
 ]{
  let a=nums(grid.lines().find(|s|s.starts_with(&format!("graph {tag} "))).unwrap());
  let n=names.len();
  assert_eq!(&a[1..=n],&names);
  let d=a[n+1];assert_eq!(d,3628800);
  for (i,j) in edges{
   let x=a[n+2+i*n+j];assert!(x>0);
   println!("archive: top {tag}, channel {} -> {}, positive squared norm {x}/{d}",names[j],names[i]);
  }
 }
 let l=read("ten_form_cube.log");
 assert!(l.contains("2880"));assert!(l.contains("864"));
 assert!(read("ten_form_control.log").contains("144 spin-vector weights miss (2,2,-2,-2)"));
}
