use std::{env,fs,path::Path};
fn product(a:u16,b:u16)->(u16,i64){
 let n=(0..9).filter(|&i|a>>i&1!=0).map(|i|(b&((1<<i)-1)).count_ones()).sum::<u32>();
 (a^b,if n%2==0{1}else{-1})
}
type Row=[i64;512];
type VecRow=[Row;9];
fn gamma_trace(a:&VecRow)->Row{
 let mut t=[0;512];
 for (i,r) in a.iter().enumerate(){ for (m,&x) in r.iter().enumerate(){
  let (j,s)=product(m as u16,1<<i);t[j as usize]+=x*s;
 }}
 t
}
fn trace_free_form(m:u16)->VecRow{
 let a:VecRow=std::array::from_fn(|i|{
  let mut r=[0;512];let p=1<<i;
  if m&p!=0{let (j,s)=product(p,m);r[j as usize]=s;}
  r
 });
 let t=gamma_trace(&a);
 let z=std::array::from_fn(|i|{
  let mut r=a[i].map(|x|9*x);
  for (m,&x) in t.iter().enumerate(){let (j,s)=product(m as u16,1<<i);r[j as usize]-=x*s;}
  r
 });
 assert_eq!(gamma_trace(&z),[0;512]);z
}
fn left_gamma(z:&VecRow,p:u16)->VecRow{
 std::array::from_fn(|i|{
 let mut r=[0;512];for (m,&x) in z[i].iter().enumerate(){let (j,s)=product(p,m as u16);r[j as usize]+=x*s;}
 r
 })
}
fn dot(a:&VecRow,b:&VecRow)->i64{a.iter().flatten().zip(b.iter().flatten()).map(|(x,y)|x*y).sum()}
fn coeff(line:&str,tag:&str)->Vec<i32>{
 line.split_once(&format!("{tag}[")).unwrap().1.split_once(']').unwrap().0.split(',').map(|x|x.trim().parse().unwrap()).collect()
}
fn main(){
 let arg=env::args().nth(1).unwrap();
 let b=Path::new(&arg);
 let read=|p|fs::read_to_string(b.join(p)).unwrap();
 let grid=read("comparison_tower/ten_grid.log");
 for line in ["pending [104, 77, 45, 29, 20, 9]","pending [104, 78, 77, 48, 32, 14]"]{assert!(grid.lines().any(|l|l==line));}
 let layers=read("comparison_tower/ten_six_layers.log");
 for (prefix,r1,r1h,r2,r3) in [
  ("list [104, 77, 45] m 16",vec![1,1,0],None,vec![1,1,-1],vec![1,1,1]),
  ("list [104, 78, 77, 48] m 16",vec![1,-1,1,0],Some(vec![0,1,0,0]),vec![1,0,1,-1],vec![1,0,1,0]),
 ]{
  let z=layers.split_once(prefix).unwrap().1.lines().skip(1).take(3).collect::<Vec<_>>();
  assert!(z[0].starts_with("  2 "));assert!(z[1].starts_with("  1 "));assert!(z[2].starts_with("  0 "));
  assert_eq!(coeff(z[0],"2200"),r2);assert_eq!(coeff(z[0],"2220"),r3);
  assert_eq!(coeff(z[1],"1111"),r1);
  if let Some(h)=r1h{assert_eq!(coeff(z[1],"3111"),h);}
  let m=r1.len();let a:Vec<i32>=(0..m).map(|j|r2[j]+r3[j]).collect();
  let h:Vec<_>=(0..m).map(|j|r1[j]+i32::from(m==4&&j==1)).collect();
  let need:Vec<_>=(0..m).map(|j|2*h[j]+i32::from(j==0)).collect();
  let gap:Vec<_>=(0..m).map(|j|a[j]-need[j]).collect();
  assert_eq!(gap,if m==3{vec![-1,0,0]}else{vec![-1,0,0,-1]});
  println!("{prefix}: capacity(G2+G3) {a:?}; minimal requirement {need:?}; signed excess {gap:?}");
 }
 let cube=read("minimal_tower/edge641/cubes.log");
 for line in ["grade 2, 576 rows rank 560/560","grade 3, 1344 rows rank 560/560"]{
  assert!(cube.lines().any(|l|l==line));println!("archive only: {line}");
 }
 let m=3;let axis=4;let n=m|axis;
 assert_eq!(product(axis,m),(n,1));
 let u=trace_free_form(m);let v=trace_free_form(n);
 let u2=dot(&u,&u);let v2=dot(&v,&v);let signed=dot(&left_gamma(&u,axis),&v);
 assert_eq!((u2,v2,signed),(126,162,-108));
 assert_eq!(7*signed*signed,4*u2*v2);
 println!("S spare m=0x03,left 0x04,n=0x07: signed coefficient +1");
 println!("128 spare signed trace-free G2->G3 dot={signed}, squared norms {u2},{v2}, normalized square 4/7");
 assert_eq!(36*7*4/7*1920,276480);
 assert!(read("comparison_tower/ten_topfour.log").lines().any(|l|l=="1920 times norms T [3, 1, 1, 1] grade 2: back 60480 forward/self 276480 hook 285120"));
}
