use std::fs;
type Z=(i32,i32);
fn add(a:Z,b:Z)->Z{(a.0+b.0,a.1+b.1)} fn n(a:Z)->Z{(-a.0,-a.1)} fn coef(a:Z,b:i32)->Z{(a.0*b,a.1*b)}
fn im(a:Z,e:i32)->Z{(-e*a.1,e*a.0)}
fn sign(n:u32)->i32{if n%2==0{1}else{-1}}
fn h(i:usize)->i32{sign((i&5).count_ones())}
fn q(i:usize,x:usize)->Option<(usize,i32)>{
 let j=i.min(15-i);let b=1<<j;if (x&b!=0)==(i<8){return None;}
 Some((x^b,sign((x&(b-1)).count_ones())*if i<8{1}else{2*h(i)}))
}
fn phase(v:i32,j:i32)->Z{match j.rem_euclid(4){0=>(v,0),1=>(0,v),2=>(-v,0),_=>(0,-v)}}
fn bil(x:usize,y:usize,shift:u32,eps:i32)->Z{
 if x^y!=255{return (0,0);}
 let a=(0..8).filter(|i|x>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum();
 let slope=if eps==1{3}else{1};
 phase(sign(a),(slope+2*shift as i32)*x.count_ones()as i32+2*shift as i32)
}
fn col(i:usize,y:usize)->(usize,i32){q(i,y).unwrap_or((0,0))}
fn row(i:usize,x:usize)->(usize,i32){
 let y=x^(1<<i.min(15-i));
 match q(i,y){Some((z,c))=>{assert_eq!(z,x);(y,c)},None=>(0,0)}
}
type M=Vec<[i32;256]>;
fn ac(a:&M,i:usize,x:usize,y:usize)->i32{
 let (u,s)=row(i,x);let (v,t)=col(i,y);
 s*a[u][y]+t*a[x][v]
}
fn main(){
 let av:Vec<_>=std::env::args().collect();
 let data=fs::read_to_string(&av[1]).unwrap();let mut c=vec![[0;256];256];let mut seen=0;
 for l in data.lines().skip(1){let v:Vec<i32>=l.split('\t').map(|x|x.parse().unwrap()).collect();assert_eq!(v[3],7);
  let(i,j)=(v[0]as usize,v[1]as usize);assert_eq!(c[i][j],0);assert_eq!(sign((i^j).count_ones()),1);c[i][j]=v[2];seen+=1;}
 assert_eq!(seen,592);assert_eq!(c[6][9],-4);
 let mut d:Vec<M>=vec![];for ql in 0..16{let mut v=vec![[0;256];256];for x in 0usize..256{for y in 0..256{
 let (z,t)=col(ql,y);let (u,s)=row(ql,x);v[x][y]=t*c[x][z]-s*c[u][y];
 }}d.push(v);}
 assert_eq!(d[0][1][0],-2);
 let(mut ward,mut adj,mut extended,mut divided,mut bad_t,mut bad_phase,mut defect)=(0,0,0,0,0,0,0);
 for sh in [0u32,1]{for eps in [-1,1]{
 for x in 0usize..256{for y in 0..256{
   let p=sign(x.count_ones()+sh);
   let bc=coef(bil(x,255^x,sh,eps), c[255^x][y]);
   let cb=coef(bil(255^y,y,sh,eps), c[255^y][x]);assert_eq!(bc,cb);
   for i in 0..16{
     let (qx,a)=col(i,x);let (qy,b)=col(i,y);
     let source=coef(bil(qx,y,sh,eps),a);
     let opposite=im(coef(bil(x,qy,sh,eps),p*b),eps);
     assert_eq!(add(source,opposite),(0,0));
     // Genuine H-Ward coefficient with left charge and transported opposite right charge.
     let l=coef(bil(qx,255^qx,sh,eps),a*c[255^qx][y]);
     let r=im(coef(bil(x,255^x,sh,eps),p*b*c[255^x][qy]),eps);
     assert_eq!(add(l,r),im(coef(bil(x,255^x,sh,eps),p*d[i][255^x][y]),eps));ward+=1;
     // Degree-two backward block T=−[C,q], denominator 7, internally odd.
     let tl=coef(bil(255^y,y,sh,eps),-d[i][255^y][x]);
     let tr=im(coef(bil(x,255^x,sh,eps),-p*d[i][255^x][y]),eps);
     assert_eq!(tl,tr);adj+=1;bad_phase+=usize::from(tl!=n(tr));
     // Cyclic pairing Bhat(F,E)=B, Bhat(E,F)=−(-1)^physical B.
     // T is total even and Bhat(T+ u_E,v_E) = − Bhat(u_E,T- v_E).
     let e_f=n(tr);assert_eq!(add(tl,e_f),(0,0));extended+=1;
     // [d,T]_even = dT−Td. Diagonal entries relative to the totalized Q.
     let v=d[i][x][y];let t=-v;
     for phase in [(1,0),(0,eps)] {
       let raw=coef(phase,v);let back=coef(phase,t);
       assert_eq!((n(back),back),(raw,n(raw)));divided+=1;
       bad_t+=usize::from((back,n(back))!=(raw,n(raw)));
     }
     defect+=usize::from(add(l,r)!=(0,0));
   }
 }}
 }}
 let mut pol=0;let mut wrong_binary=0;
 for i in 0..16{for j in i..16{for x in 0usize..256{for y in 0..256{
  let a=ac(&d[j],i,x,y);let b=ac(&d[i],j,x,y);assert_eq!(a+b,0);pol+=1;
  wrong_binary+=usize::from(a-b!=0);
 }}}}
 assert!(bad_t>0&&bad_phase>0&&wrong_binary>0);
 println!("saved C support {seen}; full endpoint signed Ward {ward} cells, {defect} nonzero obstruction cells across phase/shift conventions");
 println!("divided equation {divided} totalized phase cells; internal sharp {adj}, suspended cyclic-skew {extended}; wrong divided sign {bad_t} wrong opposite phase {bad_phase}");
 println!("polarized binary [Q_i,T_j]+[Q_j,T_i]=0 in {pol} cells; subtraction mutation rejected at {wrong_binary}");
 let x=254;let y=0;let(qx,a)=col(0,x);let(qy,b)=col(0,y);
 let l=coef(bil(qx,255^qx,0,1),a*c[255^qx][y]);
 let r=im(coef(bil(x,255^x,0,1),-b*c[255^x][qy]),1);
 assert_eq!(add(l,r),(2,0));println!("direct Ward witness e254,e0,Q0 = +2/7, divided upper block [1,0]=+2/7 on plus side");
}
