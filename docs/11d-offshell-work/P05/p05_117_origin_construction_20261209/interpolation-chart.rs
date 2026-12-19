const P:i64=65521;
type Mat=[i64;256];
fn w(i:usize,a:usize)->i8{1-2*((i>>(3-a)&1)as i8)}
fn mult(a:&Mat,b:&Mat)->Mat {std::array::from_fn(|ij|{let (i,j)=(ij/16,ij%16);(0..16).map(|k|a[16*i+k]*b[16*k+j]).sum()})}
fn bracket(a:&Mat,b:&Mat)->Mat {let x=mult(a,b);let y=mult(b,a);std::array::from_fn(|i|x[i]-y[i])}
fn inv(mut x:i64)->i64{assert_ne!(x,0);let(mut y,mut n)=(1,P-2);while n>0{if n&1==1{y=y*x%P} x=x*x%P;n>>=1;}y}
fn insert<const N:usize>(a:[i64;N], piv:&mut Vec<(usize,[i64;N])>)->bool{
 let mut a=a.map(|x|x.rem_euclid(P));for (j,b) in piv.iter(){let x=a[*j];for i in 0..N{a[i]=(a[i]-x*b[i]).rem_euclid(P)}}
 if let Some(j)=a.iter().position(|&x|x!=0){let q=inv(a[j]);a=a.map(|x|q*x%P);piv.push((j,a));true}else{false}
}
fn det(mut a:Vec<Vec<i128>>)->i128{
 let(mut q,mut s)=(1,1);let n=a.len();
 for k in 0..n-1{let i=(k..n).find(|&i|a[i][k]!=0).unwrap();if i!=k{a.swap(i,k);s=-s;}
 let p=a[k][k];for i in k+1..n{for j in k+1..n{let x=p*a[i][j]-a[i][k]*a[k][j];assert_eq!(x%q,0);a[i][j]=x/q;}a[i][k]=0;}
 q=p;
 }s*a[n-1][n-1]
}
fn main(){
 let mut simple=vec![];
 for k in 0..4{let x=std::array::from_fn(|ij|{let (i,j)=(ij/16,ij%16);i64::from((0..4).all(|z|w(i,z)-w(j,z)==if z==k{2}else if k<3&&z==k+1{-2}else{0}))});simple.push(x);simple.push(std::array::from_fn(|ij|x[16*(ij%16)+ij/16]));}
 let mut g=vec![];let mut pv=vec![];for &x in &simple{if insert(x,&mut pv){g.push(x);}}
 let mut i=0;while i<g.len(){for x in &simple{let y=bracket(x,&g[i]);if insert(y,&mut pv){g.push(y);}}i+=1;}
 assert_eq!(g.len(),36);
 let pt=[vec![0,7],vec![8,15]];
 let mut tangents=Vec::new();
 for x in &g{tangents.push(std::array::from_fn::<i64,32,_>(|i|pt[i/16].iter().map(|&j|x[16*(i%16)+j]).sum()));}
 for k in 0..2{tangents.push(std::array::from_fn(|i|i64::from(i/16==k&&pt[k].contains(&(i%16)))));}
 let mut chosen=vec![];let mut piv=vec![];
 for (i,&v)in tangents.iter().enumerate(){if insert(v,&mut piv){chosen.push(i);}}
 assert_eq!(chosen.len(),23);
 let mut rows=vec![];let mut piv=vec![];
 for j in 0..32{if insert(std::array::from_fn::<i64,23,_>(|i|tangents[chosen[i]][j]),&mut piv){rows.push(j);}}
 assert_eq!(rows.len(),23);
 let determinant=det(rows.iter().map(|&i|chosen.iter().map(|&j|tangents[j][i] as i128).collect()).collect());
 assert_ne!(determinant%P as i128,0);
 println!(r#"{{"schema":"p05-gravity-orbit-explicit-interpolation-chart-v1","point":[0,7,24,31],"ambient_tangent_rows":{:?},"tangent_minor_exact":{determinant},"first_basis_order":"Chevalley raises and lowers in positive-first B4 binary spin order, then compact commutators in BFS, then radical and active scales","columns":["#,rows);
 for (j,&i)in chosen.iter().enumerate(){
  if j>0{println!(",");}
  if i>=36{print!(r#"{{"kind":"{}-scale","index":{i}}}"#,if i==36{"radical"}else{"active"});continue}
  let x=&g[i];let diagonal=(0..256).all(|ij|ij/16==ij%16||x[ij]==0);
  if !diagonal{assert!(mult(x,x).iter().all(|&z|z==0));}
  let e:Vec<_>=x.iter().enumerate().filter(|(_,x)|**x!=0).map(|(ij,&v)|[ij as i64/16,ij as i64%16,v]).collect();
  let kind=if diagonal{"torus"}else{"unipotent"};
  print!(r#"{{"kind":"{kind}","index":{i},"spin16":[{}]}}"#,e.iter().map(|v|format!("{v:?}")).collect::<Vec<_>>().join(","));
 }
 println!(r#"],"coverage":"dense on literal irreducible gravitational cone; unipotent I+zN or diagonal t^h; acts in both 16-label blocks","max_each_unipotent_degree_for_quartics":4,"max_absolute_each_torus_exponent_for_quartics":8,"physical_reads":0}}"#);
}
