use std::{fs,fmt::Write};
use num_bigint::BigInt;use num_rational::BigRational as Q;
use serde_json::{Value,json};use sha2::{Sha256,Digest};
fn bind(p:&str,w:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),w);b}
fn q(n:i64)->Q{Q::from_integer(n.into())}
fn rq(n:i64,d:i64)->Q{Q::new(n.into(),d.into())}
fn parse(s:&str)->Q{let(a,b)=s.split_once('/').unwrap();Q::new(a.parse::<BigInt>().unwrap(),b.parse().unwrap())}
fn s(n:u32)->i64{if n%2==0{1}else{-1}}
fn h(i:usize)->i64{s((i&5).count_ones())}
fn col(i:usize,x:usize)->(usize,i64){let p=i.min(15-i);let b=1<<p;if (x&b!=0)==(i<8){(0,0)}else{(x^b,s((x&(b-1)).count_ones())*if i<8{1}else{2*h(i)})}}
fn row(i:usize,x:usize)->(usize,i64){let j=x^(1<<i.min(15-i));let (r,a)=col(i,j);if a==0{(0,0)}else{assert_eq!(r,x);(j,a)}}
type M=Vec<[i64;256]>;
fn left(a:&M,n:&[(usize,i64)],x:usize,y:usize)->i64{n.iter().map(|&(i,k)|{let(p,c)=row(i,x);a[p][y]*c*k}).sum()}
fn right(a:&M,n:&[(usize,i64)],x:usize,y:usize)->i64{n.iter().map(|&(i,k)|{let(p,c)=col(i,y);a[x][p]*c*k}).sum()}
fn phase(k:usize)->(i64,i64){match k%4{0=>(1,0),1=>(0,1),2=>(-1,0),_=>(0,-1)}}
fn main(){
 let av:Vec<_>=std::env::args().collect();let dst=&av[4];
 let x:Value=serde_json::from_slice(&bind(&av[1],"695f749ed62aec4c6399b3b808e05ba7c76ee9b18fb683ec1912878d2dae7073")).unwrap();
 assert_eq!(x["exact_held_out_match"],206);assert_eq!(x["held_out_outside_selected_row_span"],0);assert_eq!(x["missing"],json!([]));assert_eq!(x["rank"],36);
 let tr:Q=x["groups"].as_array().unwrap().iter().map(|v|parse(v.as_str().unwrap())).sum();
 assert_eq!(tr,q(9));assert_eq!(x["trace_K_M4"],json!("9"));
 let data=String::from_utf8(bind(&av[2],"f99cc615eadbc1f03ee55e1bd4af891e16ef3854d270b0a4ea4d288d30aaf0c9")).unwrap();
 let frame=String::from_utf8(bind(&av[3],"52688bd376e1bbbf7353e38f53a2b0c826347b339b681491e391306adf10f0be")).unwrap();
 assert!(frame.contains("inverse active label -i and radical +i"));
 let mut k=vec![[0;256];256];
 for l in data.lines().skip(1){let v:Vec<i64>=l.split('\t').map(|x|x.parse().unwrap()).collect();assert_eq!(k[v[0]as usize][v[1]as usize],0);k[v[0]as usize][v[1]as usize]=v[2];}
 assert_eq!(k[6][9],-128);
 let norm=rq((0..256).flat_map(|i|(0..256).map(move|j|(i,j))).map(|(i,j)|k[i][j]*k[j][i]).sum(),256*64*64);
 assert_eq!(norm,q(7));let b=&tr/&norm;assert_eq!(b,rq(9,7));assert_eq!(x["b4"],json!(b.to_string()));
 let r:M=k.iter().map(|v|v.map(|a|a*9)).collect(); // actual R_STF numerator over 224
 assert_eq!(rq(r[6][9],224),rq(-36,7));
 let mut diag=String::from("out\tin\tnum\tden\n");
 let mut hs=String::from("direction\tlabel\tout\tin\tdelta_power\tplus_num\tminus_re_num\tminus_im_num\tden\n");
 for i in 0..256{for j in 0..256{if r[i][j]!=0{let a=rq(r[i][j],224);writeln!(diag,"{i}\t{j}\t{}\t{}",a.numer(),a.denom()).unwrap();}}}
 let mut count=[0usize;32];let mut wcheck=0;let mut negate=0;
 for label in 0..32{
 let q0=if label<16{vec![]}else{vec![(label-16,1)]};
 let n0=if label>=16{vec![]}else if label<8{vec![(label+8,-2)]}else{vec![(label-8,1)]};
 let q1=[q0.clone(),n0.clone()].concat();
 let q2:Vec<_>=q0.iter().map(|&(k,c)|(k,3*c)).chain(n0.iter().map(|&(k,c)|(k,2*c))).collect();
 for i in 0..256{for j in 0..256{
 let d=left(&r,&q0,i,j)-right(&r,&q0,i,j);
 let fwd=[2*d,2*left(&r,&q1,i,j),left(&r,&q2,i,j)];
 let src=[2*d,-2*right(&r,&q1,i,j),-right(&r,&q2,i,j)];
 let rev=[-src[0],18*src[0]-src[1],-150*src[0]+18*src[1]-src[2]];
 let l=[0,fwd[1],fwd[2]];
 let rr=[0,-src[1],-src[2]];
 let tmp=[-fwd[0],18*fwd[0]-fwd[1]+l[1]+rr[1],-150*fwd[0]+18*fwd[1]-fwd[2]-18*(l[1]+rr[1])+l[2]+rr[2]];
 assert_eq!(tmp,rev);wcheck+=1;
 if d!=0{count[label]+=1;negate+=1;}
 for(dir,a)in [("forward",fwd),("reversed",rev)]{for (n,v) in a.into_iter().enumerate(){if v==0{continue;}
  let q=rq(v,448);let eps=phase(3);assert_eq!(eps,(0,-1));
  writeln!(hs,"{dir}\t{label}\t{i}\t{j}\t{}\t{}\t0\t{}\t{}",3+n,q.numer(),-q.numer(),q.denom()).unwrap();
 }}
 if (label,i,j)==(16,1,0){assert_eq!(rq(d,224),rq(18,7));}
 }}
 }
 assert_eq!(&count[..16],&[0;16]);assert_eq!(&count[16..],&[272;16]);
 assert_eq!(wcheck,32*256*256);assert_eq!(negate,4352);
 // Check the distinction between the order-four product coefficient and the scalar-Gram normalized edge difference.
 let m1=q(9);let m3=rq(1,7);let e3=q(2)*m3.clone();let product4=q(2)*b.clone()+q(2)*m1.clone()*m3;
 let normalized4=&product4-&m1*&e3;
 assert_eq!(product4,rq(36,7));assert_eq!(normalized4,rq(18,7));
 fs::write(format!("{dst}/R-stf.tsv"),diag).unwrap();fs::write(format!("{dst}/divided-upper.tsv"),hs).unwrap();
 println!("actual exact ∑physical groups={tr}; Tr_norm K²={norm}; b4={b}; raw product STF={product4}, constant-lift normalized difference STF={normalized4}");
 println!("[q0,R]_[1,0]=18/7 at raw active label 16; delta³ plus upper and paired opposite -18i/7; reverse leading -18/7 and +18i/7");
 println!("all {wcheck} raw-label cells through upper δ⁵; {} leading nonzero, sign mutation rejected on {negate}; scalar coefficients excluded from exported STF-only matrices",count.iter().sum::<usize>());
}
