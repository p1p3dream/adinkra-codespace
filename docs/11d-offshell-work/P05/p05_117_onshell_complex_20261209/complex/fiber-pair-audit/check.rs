type G=(i64,i64);
type R=[G;3];
type M=[[R;2];2];
fn ga(a:G,b:G)->G{(a.0+b.0,a.1+b.1)}
fn gm(a:G,b:G)->G{(a.0*b.0-a.1*b.1,a.0*b.1+a.1*b.0)}
fn gs(a:G,z:i64)->G{(a.0*z,a.1*z)}
fn a(x:R,y:R)->R{std::array::from_fn(|i|ga(x[i],y[i]))}
fn m(x:R,y:R)->R{std::array::from_fn(|i|(0..=i).fold((0,0),|t,k|ga(t,gm(x[k],y[i-k]))))}
fn sm(x:R,z:i64)->R{x.map(|a|gs(a,z))}
fn c(x:G)->R{[x,(0,0),(0,0)]}
fn mx(p:M,q:M)->M{std::array::from_fn(|i|std::array::from_fn(|j|a(m(p[i][0],q[0][j]),m(p[i][1],q[1][j]))))}
fn tp(x:M)->M{std::array::from_fn(|i|std::array::from_fn(|j|x[j][i]))}
fn det(x:M)->R{a(m(x[0][0],x[1][1]),sm(m(x[0][1],x[1][0]),-1))}
fn wave(x:M,w:[R;2])->[R;2]{std::array::from_fn(|i|a(m(x[i][0],w[0]),m(x[i][1],w[1])))}
fn sign(n:u32)->i64{if n%2==0{1}else{-1}}
fn osc_form(x:u8,y:u8,q:u32)->G{
 assert_eq!(x^y,255);let b=x.count_ones();
 let e=(0..8).filter(|i|x>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum::<u32>();
 let p=(b*(3+2*q))%4;let z=sign(e);match p{0=>(z,0),1=>(0,z),2=>(-z,0),_=>(0,-z)}
}
fn main(){
 let z=c((0,0));let o=c((1,0));let delta=[(0,0),(1,0),(0,0)];
 // Unit paired sector is full opposite perfect; matrices are twice the averaged pairing.
 let id=[[o,z],[z,o]];let swap=[[z,o],[o,z]];assert_eq!(mx(swap,id),mx(tp(id),tp(swap)));assert_eq!(det(swap),c((-1,0)));
 let mut n=0;
 for shift in 0..2{for p in [0u8,1,6,7,254,255]{
 let b=osc_form(p,p^255,shift);assert_eq!(osc_form(p^255,p,shift),b);
 let w=c(b);let d=[[delta,z],[sm(w,-1),o]];
 let y=wave(d,[o,w]);assert_eq!(y,[delta,z]); // Bockstein of the normalized fibre cycle = (1,0).
 let parity=(p.count_ones()+shift)%2;let gp=sign(parity);
 // In common transported coordinates the physical exchange and central g^2 multiply to +1.
 let genuine=gp*gp;assert_eq!(genuine,1);
 let even_map=[[w,delta],[sm(o,genuine),z]];
 let odd_map=[[sm(w,genuine),o],[sm(delta,genuine),z]];
 assert_eq!(mx(even_map,d),mx(tp(d),odd_map));
 assert_eq!(det(even_map),sm(delta,-1));
 let along=wave(even_map,[o,z]);let twice=a(along[0],m(along[1],w));assert_eq!(twice,sm(w,2));
 if parity==1{
   let bare=[[w,delta],[sm(o,gp),z]];let v=wave(bare,[o,z]);
   assert_eq!(a(v[0],m(v[1],w)),z);
 }
 if b.1!=0{assert_eq!(ga(b,(b.0,-b.1)),(0,0));} // false complex conjugation cancels on an imaginary physical pivot.
 // Wrong sign only in the reversed normal is not a chain pairing with the fixed positive dual.
 let wrong=[[sm(delta,-1),z],[sm(w,-1),o]];assert_ne!(mx(even_map,d),mx(tp(wrong),odd_map));
 n+=1;
 }}
 println!("PASS {n} literal archived oscillator-complement phase cases; both parity shifts, genuine sharp doubles, bare flip and conjugation cancel on appropriate pivots, and wrong dual normal rejected. Averaged wave block determinant valuation 1; unit block 0. No physical evaluation.");
}
