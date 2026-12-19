use std::io::{BufRead,BufReader};
fn eg(a:i128,b:i128)->(i128,i128,i128){if b==0{(a,1,0)}else{let(g,x,y)=eg(b,a%b);(g,y,x-(a/b)*y)}}
fn main(){
 let ps=[65521i128,65537,65539];let m=ps.iter().product::<i128>();let coef=ps.map(|p|m/p*eg(m/p,p).1);
 let mut ls:Vec<_>=std::env::args().skip(1).map(|x|BufReader::new(std::fs::File::open(x).unwrap()).lines()).collect();assert_eq!(ls.len(),3);
 let mut n=0;
 loop{
 let read:Vec<_>=ls.iter_mut().map(|l|l.next().map(|x|x.unwrap().split_whitespace().map(|y|y.parse::<i128>().unwrap()).collect::<Vec<_>>())).collect();
 if read[0].is_none(){assert!(read.iter().all(|x|x.is_none()));break}
 let u:Vec<_>=read.into_iter().map(Option::unwrap).collect();assert_eq!(u[0][..4],u[1][..4]);assert_eq!(u[0][..4],u[2][..4]);
 let v=(0..3).map(|i|coef[i]*u[i][4]).sum::<i128>().rem_euclid(m);
 let(mut r,mut s,mut b,mut d)=(m,v,0,1);
 while s.abs()>11_000_000{let q=r/s;(r,s)=(s,r-q*s);(b,d)=(d,b-q*d);}
 if d<0{s=-s;d=-d;}assert!(d>0&&d<=11_000_000);assert_eq!(eg(s.abs(),d).0,1);
 for i in 0..3{assert_eq!((s-u[i][4]*d).rem_euclid(ps[i]),0);}
 let a=&u[0];
 println!("{}\t{}\t{}\t{}\t{s}\t{d}",a[0],a[1],a[2],a[3]);n+=1;
 }
 eprintln!("reconstructed {n} signed rational entries");
}
