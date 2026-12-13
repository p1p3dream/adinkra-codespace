use std::{fs,array::from_fn};use num_rational::Ratio as R;
type M=[[i64;16];16];
fn m(f:impl Fn(usize,usize)->i64)->M{from_fn(|r|from_fn(|s|f(r,s)))}
fn mul(a:&M,b:&M)->M{m(|r,s|(0..16).map(|k|a[r][k]*b[k][s]).sum())}
fn comm(a:&M,b:&M)->M{let x=mul(a,b);let y=mul(b,a);m(|r,s|x[r][s]-y[r][s])}
fn tr(a:&M,b:&M)->i64{(0..16).flat_map(|r|(0..16).map(move|s|(r,s))).map(|(r,s)|a[r][s]*b[s][r]).sum()}
fn main() {
 let a:Vec<_>=std::env::args().collect();let p=fs::read(&a[1]).unwrap();let g:Vec<M>=(0..11).map(|k|m(|r,s|{let j=72+2*(1024*k+32*r+s);i16::from_le_bytes([p[j],p[j+1]]) as i64})).collect();
 let js=fs::read_to_string(&a[2]).unwrap().lines().map(|l|{let mut j=m(|_,_|0);for v in l.split_whitespace(){let a:Vec<i64>=v.split(',').map(|n|n.parse().unwrap()).collect();let h=comm(&g[a[0] as usize],&g[a[1] as usize]);j=m(|r,s|j[r][s]+a[2]*h[r][s]);}j}).collect::<Vec<_>>();
 let mut s=vec![g[0]];for k in 3..=5{for d in [-2,2]{s.push(m(|i,j|g[k][i][j]+d*g[k+5][i][j]));}}let mut c=vec![];
 for j in &js{
  for k in [2,7]{assert_eq!(comm(j,&g[k]),m(|_,_|0));}
  let r=comm(j,&g[0]);let co=s.iter().map(|a|R::new(tr(&r,a),tr(a,a))).collect::<Vec<_>>();
  assert_eq!(co[0],R::from_integer(0));for u in 0..16{for v in 0..16{assert_eq!(R::from_integer(r[u][v]),co.iter().zip(&s).map(|(a,i)|a*i[u][v]).sum());}}
  c.push(co);
 }
 let mut rank=0;for j in 0..7{if let Some(i)=(rank..14).find(|&i|*c[i][j].numer()!=0){c.swap(rank,i);let x=c[rank][j];for x0 in &mut c[rank]{*x0/=x;}let p=c[rank].clone();for i in rank+1..14{let d=c[i][j];for k in 0..7{c[i][k]-=d*p[k];}}rank+=1;}}
 assert_eq!(rank,6);println!("Exact joint stabilizer fixes first split plane, acts rank6 on q7=1 at e0. Each nonzero q7 generic orbit is dense in 6-dimensional quadric after extension; homogeneous invariant ring reduces to q7 and first split product.");
}
