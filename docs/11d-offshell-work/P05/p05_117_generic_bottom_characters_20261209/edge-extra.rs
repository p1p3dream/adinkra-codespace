use std::collections::BTreeMap;
type V=Vec<i32>;
fn perms(x:&mut[usize],i:usize,z:&mut Vec<(Vec<usize>,i64)>){
 if i==x.len(){let n=(0..x.len()).flat_map(|i|(i+1..x.len()).map(move|j|(i,j))).filter(|&(i,j)|x[i]>x[j]).count();z.push((x.to_vec(),if n%2==0{1}else{-1}));return;}
 for j in i..x.len(){x.swap(i,j);perms(x,i+1,z);x.swap(i,j);}
}
fn weights(n:usize)->Vec<V>{(0..1usize<<n).map(|i|(0..n).map(|j|if i>>j&1==0{1}else{-1}).collect()).collect()}
fn add(x:&V,y:&V)->V{x.iter().zip(y).map(|(x,y)|x+y).collect()}
fn sym(w:&[V],d:usize)->BTreeMap<V,i64>{
 fn go(w:&[V],first:usize,n:usize,x:&V,a:&mut BTreeMap<V,i64>){
  if n==0{*a.entry(x.clone()).or_default()+=1;return;}
  for i in first..w.len(){go(w,i,n-1,&add(x,&w[i]),a);}
 }
 let mut a=BTreeMap::new();go(w,0,d,&vec![0;w[0].len()],&mut a);a
}
fn m(nu:&[i32],lambda:&[i32],f:&BTreeMap<V,i64>)->i64 {
 let n=nu.len();let mut p=vec![];perms(&mut(0..n).collect::<Vec<_>>(),0,&mut p);let mut out=0;
 let rho=(0..n).map(|i|2*(n-i) as i32-1).collect::<Vec<_>>();
 for (perm,s) in p{for bits in 0usize..(1<<n){
 let v=(0..n).map(|i|{let j=perm[i];(if bits>>i&1==0{1}else{-1})*(nu[j]+rho[j])-lambda[i]-rho[i]}).collect::<V>();
 out+=s*(if bits.count_ones()%2==0{1}else{-1})*f.get(&v).copied().unwrap_or(0);
 }}out
}
fn main(){
 let s=weights(4);let quart=sym(&s,4);assert_eq!(quart.values().sum::<i64>(),3876);
 let mut mul=BTreeMap::new();for (x,n) in &quart{for y in &s{*mul.entry(add(x,y)).or_default()+=n;}}
 for (name,w) in [("scalar",[0,0,0,0]),("9",[2,0,0,0]),("44",[4,0,0,0]),("84",[2,2,2,0]),("128",[3,1,1,1])]{println!("B4 {name}: Sym4(16) {}, Sym4(16)*16 {}",m(&w,&[0;4],&quart),m(&w,&[0;4],&mul));}
 let spin4=weights(4).into_iter().map(|x|(x,1)).collect();println!("B4 44*16 -> 128: {}",m(&[3,1,1,1],&[4,0,0,0],&spin4));
 let spin=weights(5).into_iter().map(|x|(x,1)).collect();
 let four=[2,2,2,2,0];let four_up=[4,2,2,2,0];let odd=[3,3,1,1,1];let odd_up=[5,3,1,1,1];let grav=[4,4,0,0,0];
 for (name,lb) in [("330",four),("1408",odd),("1144",grav)]{
  for (n,w) in [("330",four),("330-next",four_up),("1408",odd),("1408-next",odd_up),("1144",grav)]{println!("B5 Spin*{name} -> {n}: {}",m(&w,&lb,&spin));}
 }
}
