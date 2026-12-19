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
fn rank(pt:[Vec<usize>;2],g:&[Mat])->usize{
 let mut a=vec![]; for x in g {let v=std::array::from_fn(|i|pt[i/16].iter().map(|&j|x[16*(i%16)+j]).sum());insert::<32>(v,&mut a);}
 for z in 0..2{insert::<32>(std::array::from_fn(|i|i64::from(i/16==z&&pt[z].contains(&(i%16)))),&mut a);}
 a.len()
}
fn main(){
 let mut simple=vec![];
 for k in 0..4{let x=std::array::from_fn(|ij|{let (i,j)=(ij/16,ij%16);i64::from((0..4).all(|z|w(i,z)-w(j,z)==if z==k{2}else if k<3&&z==k+1{-2}else{0}))});simple.push(x);simple.push(std::array::from_fn(|ij|x[16*(ij%16)+ij/16]));}
 let mut g=vec![];let mut pv=vec![];
 for &x in &simple {if insert(x,&mut pv){g.push(x);}}
 let mut i=0; while i<g.len(){for x in &simple{let y=bracket(x,&g[i]);if insert(y,&mut pv){g.push(y);}}i+=1;}
 assert_eq!(g.len(),36);
 let cartan=rank([vec![0],vec![8]],&g);assert_eq!(cartan,16);
 let actual=rank([vec![0,7],vec![8,15]],&g);
 let mut eig=std::collections::BTreeSet::new();let mut weights=0;
 for a in 0..=8{for b in 0..=a{for c in 0..=b{for d in 0..=c{for e in 0..=d{let x=a*(a+9)+b*(b+7)+c*(c+5)+d*(d+3)+e*(e+1);weights+=1;if x!=0{eig.insert(x);}}}}}}
 assert_eq!(eig.last(),Some(&520));
 println!("{{\"prime\":{P},\"compact_lie_dimension\":36,\"cartan_control_rank\":{cartan},\"gravitational_point_tangent_rank\":{actual},\"dominant_weights\":{weights},\"casimir_factors\":{},\"eigenvalues\":{:?}}}",eig.len(),eig.into_iter().collect::<Vec<_>>());
}
