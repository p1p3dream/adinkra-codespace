type M = [[i32; 32];32];
fn mat(f: impl Fn(usize,usize)->i32)->M { std::array::from_fn(|i|std::array::from_fn(|j|f(i,j))) }
fn prod(a:&M,b:&M)->M {mat(|i,j|(0..32).map(|k|a[i][k]*b[k][j]).sum())}
fn main(){
 let x=std::fs::read(std::env::args().nth(1).unwrap()).unwrap();
 assert_eq!(&x[..8],b"SQPGATE1");
 let g=|k|mat(|i,j|{let z=72+2*(1024*k+32*i+j);i16::from_le_bytes([x[z],x[z+1]]) as i32});
 let e=mat(|i,j|i32::from(i==j));let z=[[0;32];32];
 let a=g(1usize); let b=g(6usize);
 assert_eq!(prod(&a,&a),z);assert_eq!(prod(&b,&b),z);
 let ab=prod(&a,&b); let ba=prod(&b,&a);
 let k=ab[0][0]+ba[0][0]; assert_ne!(k,0);
 assert_eq!(mat(|i,j|ab[i][j]+ba[i][j]),mat(|i,j|k*e[i][j]));
 let t=mat(|i,j|(ab[i][j]-ba[i][j])/k);
 assert_eq!(mat(|i,j|k*t[i][j]),mat(|i,j|ab[i][j]-ba[i][j]));
 assert_eq!(prod(&t,&t),e);
 assert_eq!(prod(&t,&a),mat(|i,j| -prod(&a,&t)[i][j]));
 assert_eq!(prod(&t,&b),mat(|i,j| -prod(&b,&t)[i][j]));
 for j in [0,15] {let s=t[j][j];assert_eq!(s.abs(),1);for i in 0..32{if i!=j{assert_eq!(t[i][j],0);}}}
 let f:Vec<_>=(2..=5).map(|j|{let u=g(j);let v=g(j+5);mat(|i,j|u[i][j]+v[i][j])}).collect();
 let mut w=e;
 for(i,q)in f.iter().enumerate(){assert_eq!(prod(q,q),e);for p in &f[..i]{let qp=prod(q,p);let pq=prod(p,q);assert_eq!(qp,mat(|i,j| -pq[i][j]));}w=prod(&w,q);}
 for q in [&a,&b]{assert_eq!(prod(&w,q),prod(q,&w));}
 for j in [0,15]{for i in 0..32{assert_eq!(w[i][j],i32::from(i==(15^j)));}}
 println!("PASS null Clifford pair anti-bracket {k}, reversal label multipliers i*({},{}), compact 0<->15 both +1",t[0][0],t[15][15]);
}
