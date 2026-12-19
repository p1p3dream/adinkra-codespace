fn gcd(mut a:i128,mut b:i128)->i128 { a=a.abs();b=b.abs();while b!=0{ (a,b)=(b,a%b); }a }
fn qrank(mut a:Vec<Vec<i128>>)->usize{
 let cols=a[0].len();let mut r=0;for j in 0..cols{
  let Some(i)=(r..a.len()).find(|&i|a[i][j]!=0) else{continue;};
  a.swap(r,i);
  for i in (r+1)..a.len(){
   let s=a[i][j];if s==0{continue;}
   let p=a[r][j];
   for k in j..cols{a[i][k]=p*a[i][k]-s*a[r][k];}
   let g=a[i].iter().copied().fold(0,gcd);if g>1{for x in &mut a[i]{*x/=g;}}
  }
  r+=1;
 }r
}
fn main(){
 let slots=[vec![(0,0),(2,1),(3,1),(4,0),(4,2)],
            vec![(0,0),(2,1),(3,0),(3,2),(4,0),(4,2)],
            vec![(2,0),(2,2),(3,0),(3,2),(4,1),(4,3)]];
 for (i,r) in [2,3,4].into_iter().enumerate(){
  let mask=(1u32<<r)-1;
  let a:Vec<Vec<i128>>=(0..512u32).filter(|u|[0,1,4].contains(&u.count_ones())).map(|w|{
    slots[i].iter().map(|&(s,k)|(0..512u32).filter(|&j|j.count_ones()==s&&(j&mask).count_ones()==k).map(|j|{
     let m=j^mask;
     (-1_i128).pow(m.count_ones()*w.count_ones()-(m&w).count_ones())
    }).sum()).collect()
  }).collect();
  assert_eq!(a.len(),136);
  let rank=qrank(a);
  assert_eq!(rank,[4,5,5][i]);
  println!("grade {r}: exact sign matrix rank {rank}/{}", slots[i].len());
 }
}
