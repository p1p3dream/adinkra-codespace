use std::{collections::BTreeMap as B,fs,fmt::Write};
use sha2::{Sha256,Digest}; use serde_json::Value;
use num_bigint::BigInt;use num_rational::BigRational;
fn parse(t:&str)->BigRational{match t.split_once('/'){Some((x,y))=>BigRational::new(x.parse::<BigInt>().unwrap(),y.parse::<BigInt>().unwrap()),None=>BigRational::from_integer(t.parse::<BigInt>().unwrap())}}
type Mat=Vec<[i64;256]>;
fn pin(p:&str,s:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),s);b}
fn s(n:u32)->i64{if n%2==0 {1}else{-1}}
fn h(i:usize)->i64{s((i&5).count_ones())}
fn col(l:usize,u:usize)->(usize,i64){let j=l.min(15-l);let b=1<<j;if (u&b!=0)==(l<8){return (0,0);} (u^b,s((u&(b-1)).count_ones())*if l<8{1}else{2*h(l)})}
fn row(l:usize,u:usize)->(usize,i64){let v=u^(1<<l.min(15-l));let (j,c)=col(l,v);if c==0{(0,0)}else{assert_eq!(j,u);(v,c)}}
fn act(a:&Mat,q:&[(usize,i64)],x:usize,y:usize,left:bool)->i64{
 q.iter().map(|&(l,c)|if left{let(k,d)=row(l,x);c*d*a[k][y]}else{let(k,d)=col(l,y);c*d*a[x][k]}).sum()
}
fn gcd(mut n:i64,mut d:i64)->i64{n=n.abs();while d!=0{let q=n%d;n=d;d=q;}n}
fn frac(n:i64,d:i64)->(i64,i64){let g=gcd(n,d);(n/g,d/g)}
fn phase(x:i64,d:i64)->(i64,i64){match d.rem_euclid(4){0=>(x,0),1=>(0,x),2=>(-x,0),_=>(0,-x)}}
fn bil(x:usize,y:usize,eps:i64,par:i64)->(i64,i64){
 if x^y!=255{return(0,0);}
 let sw=(0..8).filter(|i|x>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum();
 phase(s(sw),(-eps+2*par)*x.count_ones()as i64+2*par)
}
fn mul((a,b):(i64,i64),c:i64)->(i64,i64){(a*c,b*c)}
fn im((a,b):(i64,i64),eps:i64)->(i64,i64){(-eps*b,eps*a)}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let ss=String::from_utf8(pin(&a[1],"be1296648104aad124f2654d1a1ba6a9c24a5a75dc25b1de3f4bb4438499d3c0")).unwrap();
 let mut old=B::new();
 for l in ss.lines().skip(1){let x:Vec<_>=l.split('\t').collect();let mut n=x[1..].iter().map(|x|x.parse::<i64>().unwrap());
  let ix=(usize::from(x[0]=="reversed"),n.next().unwrap() as usize,n.next().unwrap() as usize,n.next().unwrap() as usize,n.next().unwrap() as usize);
  let v=(n.next().unwrap(),n.next().unwrap(),n.next().unwrap(),n.next().unwrap());assert!(old.insert(ix,v).is_none());}
 assert_eq!(old.len(),50432);
 let r0=String::from_utf8(pin(&a[2],"8da8bcfeddab2332bc42001f9a5a346f46d32517237ba6a7ed8513ab76d0bf33")).unwrap();
 let g=pin(&a[3],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let ga=|v:usize,i:usize,j:usize|{let x=72+2*(1024*v+32*i+j);i16::from_le_bytes([g[x],g[x+1]])as i64};
 let mut r4=vec![[0;256];256];let mut k=vec![[0;256];256];
 for l in r0.lines().skip(1){let v:Vec<i64>=l.split('\t').map(|s|s.parse().unwrap()).collect();let(i,j)=(v[0]as usize,v[1]as usize);
  assert_eq!(224%v[3],0);r4[i][j]=224/v[3]*v[2];assert_eq!(r4[i][j]%9,0);k[i][j]=r4[i][j]/9;}
 assert_eq!(k[6][9],-128);
 let proj:Value=serde_json::from_slice(&pin(&a[4],"1ca1d4d22cc441bc34321aa7d018ad90d57a622dade1fcf5d26b39279613e9d9")).unwrap();
 let mut omega=vec![[0;256];256];
 for t in proj["sectors"].as_array().unwrap(){let w=match t["dimension"].as_i64().unwrap(){44=>21,84=>-11,_=>0};
 for x in t["entries"].as_array().unwrap(){let n=x[2].as_str().unwrap().parse::<i64>().unwrap();let d=x[3].as_str().unwrap().parse::<i64>().unwrap();assert_eq!(4%d,0);
  omega[x[0].as_u64().unwrap()as usize][x[1].as_u64().unwrap()as usize]+=4/d*n*w;
 }}
 let sq:i64=(0..256).flat_map(|i|(0..256).map(move|j|(i,j))).map(|(i,j)|omega[i][j]*omega[j][i]).sum();assert_eq!(2*sq,231*16*256);
 let mut matched=0usize;let mut wrong_phase=0;let mut wrong_rev=0;let mut check=0;
 let mut out=String::from("channel\tlabel\tout\tin\tcoefficient_of_b5_or_c5_num\tden\topp_imag_num\n");
 let mut fifth_rev=0;let mut bad_rev5=0;let mut fifth_upper=String::from("channel\tedge\tlabel\tout\tin\tdelta_power\tnum\tden\topp_imag_num\n");
 let mut supports=[[0usize;32];2];let mut rows=B::<(usize,usize,usize),[i64;2]>::new();
 for label in 0..32{
  let p=if label<16{vec![]}else{vec![(label-16,1)]};
  let n:Vec<_>=if label>=16{vec![]}else{(0..16).filter_map(|j|{let z=ga(2,j,label)-2*ga(7,j,label);(z!=0).then_some((j,z))}).collect()};
  let qr1=[p.clone(),n.clone()].concat();
  let qr2:Vec<_>=p.iter().map(|&(j,c)|(j,3*c)).chain(n.iter().map(|&(j,c)|(j,2*c))).collect();
  for i in 0..256{for j in 0..256{
   let base=act(&r4,&p,i,j,true)-act(&r4,&p,i,j,false);
   let f=[2*base,2*act(&r4,&qr1,i,j,true),act(&r4,&qr2,i,j,true)];
   let r=[-2*base,36*base+2*act(&r4,&qr1,i,j,false),-300*base-36*act(&r4,&qr1,i,j,false)+act(&r4,&qr2,i,j,false)];
   for (edge,s) in [f,r].into_iter().enumerate(){for (d,c) in s.into_iter().enumerate(){
    match old.remove(&(edge,label,i,j,d+3)){Some(x)=>{
     assert_ne!(c,0);let (n,d)=frac(c,448);assert_eq!(x,(n,0,-n,d));matched+=1;
     wrong_phase+=usize::from(n!=-n);
     if edge==1&&n!=0{wrong_rev+=1;}
    },None=>assert_eq!(c,0)}
   }}
   for (ch,(m,den)) in [(&k,32),(&omega,2)].into_iter().enumerate(){
    let v=act(m,&p,i,j,true)-act(m,&p,i,j,false); // 2K,2Omega; same coefficient for upper/h
    let left1=act(m,&qr1,i,j,true);let right1=act(m,&qr1,i,j,false);
    let direct_rev=[-v,18*v+right1];let from_whisker=[-v,18*v-left1+left1+right1];
    assert_eq!(direct_rev,from_whisker);fifth_rev+=1;bad_rev5+=usize::from(direct_rev!=[-v,18*v-left1]);
    for (edge,values) in [[v,left1],direct_rev].into_iter().enumerate(){for(d,c) in values.into_iter().enumerate(){if c!=0{let(n,d0)=frac(c,den);writeln!(fifth_upper,"{ch}\t{edge}\t{label}\t{i}\t{j}\t{}\t{n}\t{d0}\t{}",d+4,-n).unwrap();}}}
    if v!=0{let (num,den)=frac(v,den);supports[ch][label]+=1;writeln!(out,"{ch}\t{label}\t{i}\t{j}\t{num}\t{den}\t{}",-num).unwrap();}
    if v!=0{rows.entry((label,i,j)).or_default()[ch]=v;}
    for eps in [-1,1]{for par in [0,1]{
     let d1=act(m,&p,255^j,i,true)-act(m,&p,255^j,i,false);
     let d2=act(m,&p,255^i,j,true)-act(m,&p,255^i,j,false);
     let l=mul(bil(255^j,j,eps,par),d1);let r=im(mul(bil(i,255^i,eps,par),s(i.count_ones()+par as u32)*d2),eps);
     assert_eq!(l,r);check+=1;
    }}
   }
 }}
 }
 assert!(old.is_empty());assert_eq!(matched,50432);
 let mut dual=[[0i64;2];2];
 for (&(l,x,y),a) in &rows{let b=rows.get(&(47-l,y,x)).copied().unwrap_or([0,0]);for i in 0..2{for j in 0..2{dual[i][j]+=h(l-16)*a[i]*b[j];}}}
 let dn=[32,2];let dd:Vec<_>=(0..2).flat_map(|i|(0..2).map(move|j|frac(dual[i][j],2*256*dn[i]*dn[j]))).collect();
 assert_eq!(dd,vec![(-224,1),(0,1),(0,1),(-7392,1)]);
 println!("full Casimir-dual pairing (K,Omega) × projected (2K,2Omega) = {dd:?}");
 let a0=rows[&(16,1,0)];let (r1,v1)=rows.iter().find(|(_,r)|a0[0]*r[1]-a0[1]*r[0]!=0).unwrap();
 println!("all {matched} historical entries validated against freshly decoded producers, both directions and phases; {wrong_phase} isolated phase mutants and {wrong_rev} reversal-sign entry probes");
 println!("fifth projected K and Omega commutators active supports {:?} / {:?}; {check} signed opposite sharp cells",supports[0],supports[1]);
 println!("witness at (label,out,in)=(16,1,0): b5 {:?}, c5 {:?}; second {r1:?}: b5 {:?}, c5 {:?}",frac(a0[0],32),frac(a0[1],2),frac(v1[0],32),frac(v1[1],2));
 if a.len()>=8 {
  let (b5,c5,src)=if a[6]=="--omega-receipt"{
    let data=pin(&a[7],&a[8]);let j:Value=serde_json::from_slice(&data).unwrap();
    let plus=parse(j["trace_plus"].as_str().unwrap());let minus=parse(j["trace_minus"].as_str().unwrap());assert_eq!(plus,minus);
    let mut cases=B::new();let mut gr=vec![parse("0");6];
    for row in j["cases"].as_array().unwrap(){let k=row[0].as_u64().unwrap()as usize;let n=row[1].as_u64().unwrap()as usize;let l=row[2].as_u64().unwrap()as usize;
      let u=parse(row[3].as_str().unwrap());assert_eq!(u,parse(row[4].as_str().unwrap()));gr[k]+=&u;assert!(cases.insert((k,n,l),u).is_none());}
    let mut bins=B::<(usize,usize),BigRational>::new();let mut bin_keys=std::collections::BTreeSet::new();
    for row in j["bins"].as_array().unwrap(){let k=row[0].as_u64().unwrap()as usize;let l=row[1].as_u64().unwrap()as usize;let d=row[2].as_u64().unwrap()as usize;let u=row[3].as_u64().unwrap()as usize;
      assert!(bin_keys.insert((k,l,d,u)));let v=parse(row[4].as_str().unwrap());assert_eq!(v,parse(row[5].as_str().unwrap()));*bins.entry((k,l)).or_insert_with(||parse("0"))+=v;}
    assert_eq!((cases.len(),bin_keys.len(),bins.len()),(21,50,15));for ((k,l),v) in bins{assert_eq!(v,cases[&(k,0,l)]);}
    for (v,w) in gr.iter().zip(j["groups"].as_array().unwrap()){assert_eq!(*v,parse(w.as_str().unwrap()));}assert_eq!(gr.into_iter().sum::<BigRational>(),plus);
    assert_eq!(j["axes"],9);assert_eq!(j["moment_checks"],45);assert_eq!(j["opposite_bound_by_transport"],true);
    let cv=plus*parse("2/231");assert_eq!(cv,parse(j["omega_coefficient_plus"].as_str().unwrap()));assert_eq!(cv,parse(j["omega_coefficient_minus"].as_str().unwrap()));
    (None,cv,Some(a[8].clone()))
  }else {(Some(parse(&a[6])),parse(&a[7]),None)};
  let w=|z:[i64;2]|{
    let omega=&c5*parse(&format!("{}/2",z[1]));
    let kv=b5.as_ref().map(|b|b*parse(&format!("{}/32",z[0])));
    kv.map(|x|(x+omega.clone()).to_string()).unwrap_or_else(||format!("({}/32)*b5 + {omega}",z[0]))
  };
  println!("numeric fifth projection, b5={}, c5={}; witnesses {}, {}; independent Omega dual {}",
    b5.as_ref().map(ToString::to_string).unwrap_or("unmeasured".to_owned()),c5,w(a0),w(*v1),&c5*parse("-7392"));
  let j=serde_json::json!({"b5":b5.as_ref().map(|b|b.to_string()),"c5":c5.to_string(),"source_receipt_sha":src,
     "native_witness_K_Omega_projection":[w(a0),w(*v1)],"Omega_dual_fixed_charge":(&c5*parse("-7392")).to_string()});
  fs::write(format!("{}.numeric.json",&a[5]),serde_json::to_vec(&j).unwrap()).unwrap();
 }
 fs::write(&a[5],out).unwrap();
 let mut self_adjoint=0;for mat in [&k,&omega]{for x in 0..256{for y in 0..256{for eps in [-1,1]{for par in [0,1]{
  let a=mul(bil(255^y,y,eps,par),mat[255^y][x]);let b=mul(bil(x,255^x,eps,par),mat[255^x][y]);
  assert_eq!(a,b);self_adjoint+=1;
 }}}}}
 println!("fifth forward/reverse whisker through δ⁵ {fifth_rev} cells, omitted-connection mutants {bad_rev5}; self-adjoint coefficient bases {self_adjoint} full cells");
 fs::write(format!("{}.upper.tsv",&a[5]),fifth_upper).unwrap();
}
