use num_rational::Ratio as Q;use std::{fs,array::from_fn};
fn main(){
let a=fs::read(std::env::args().nth(1).unwrap()).unwrap();assert_eq!(&a[..8],b"SQPGATE1");
let g=|d:usize,i:usize,j:usize|{let b=72+2*(1024*d+32*i+j);i64::from(i16::from_le_bytes([a[b],a[b+1]]))};
let e=[0,3,4,5,8,9,10];
let legs=(0..7).flat_map(|p|(p+1..7).map(move|j|(e[p],e[j]))).collect::<Vec<_>>();
let act=|p:usize,q:usize|{let f=|i,j|(0..32).map(|k|g(p,i,k)*g(q,k,j)-g(q,i,k)*g(p,k,j)).sum::<i64>();let o:[i64;64]=from_fn(|i|if i<32{f(i,0)+f(i,7)}else{f(i-32,24)+f(i-32,31)});o};
let mut ak:Vec<Vec<_>>=(0..64).map(|r|legs.iter().map(|&(p,q)|Q::<i64>::from_integer(act(p,q)[r])).collect()).collect();
let mut p=vec![];let mut rank=0;
for i in 0..21{if let Some(j)=(rank..64).find(|&j|*ak[j][i].numer()!=0){ak.swap(j,rank);let x=ak[rank][i];for z in &mut ak[rank][i..]{*z/=x;}let b=ak[rank].clone();for j in 0..64{if j!=rank{let x=ak[j][i];for k in i..21{ak[j][k]-=x*b[k];}}}p.push(i);rank+=1;}}
eprintln!("joint stabilizer exact rank {rank}, dimension {}",21-rank);
for j in 0..21{if p.contains(&j){continue;}let mut a=vec![Q::from_integer(0);21];a[j]=Q::from_integer(1);for(k,&i)in p.iter().enumerate(){ a[i]=-ak[k][j];}
for r in 0..64{assert_eq!(legs.iter().zip(&a).map(|(&(p,q),a)|a*act(p,q)[r]).sum::<Q<i64>>(),Q::from_integer(0));}
println!("{}",legs.iter().zip(a).filter(|(_,x)|*x.numer()!=0).map(|((p,q),x)|format!("{p},{q},{x}")).collect::<Vec<_>>().join("\t"));
}
}
