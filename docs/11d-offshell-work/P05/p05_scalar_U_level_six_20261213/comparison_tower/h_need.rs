include!("h_sieve.rs");
fn main(){
let (_,rows)=prices();
for s in include_str!("h_sparse.log").lines(){
let v=nums(s);let x=w(&v);let y=w(&v[5..]);
let mut c=vec![];
for k in [[0;5],[1;5],[2,0,0,0,0],[2,2,0,0,0],[2,2,2,0,0],[3,1,1,1,1],[4,0,0,0,0]]{
let a=*rows[&k].get(&x).unwrap_or(&0);let b=*rows[&k].get(&y).unwrap_or(&0);
c.push((a+b,a+2*b));
}
println!("{x:?} {c:?}");
}}
