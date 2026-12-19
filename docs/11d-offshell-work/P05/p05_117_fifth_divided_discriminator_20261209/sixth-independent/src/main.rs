use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use serde_json::{Value as V,json};
use std::{fs,collections::{BTreeSet, BTreeMap}};
use sha2::{Sha256,Digest};
fn n(a:i64,b:i64)->Q{Q::new(a.into(),b.into())}
fn read(s:&str)->String{fs::read_to_string(s).unwrap()}
fn sha(s:&str)->String{format!("{:x}",Sha256::digest(s.as_bytes()))}
fn q(s:&V)->Q{s.as_str().unwrap().parse().unwrap()}
fn z(s:&V)->Z{s.as_str().unwrap().parse().unwrap()}
fn u(s:&V)->usize{s.as_u64().unwrap() as usize}
fn ints(s:&str)->Vec<i64>{s.split_whitespace().map(|v|v.parse().unwrap()).collect()}
fn comm(x:&[i128],i:usize)->Vec<i128>{
 let mut a=vec![0;65536];let j=if i<8{i}else{15-i};let b=1<<j;
 for v in 0usize..256{if (v&b==0)!=(i<8){continue}let w=v^b;let mut e=if (v&(b-1)).count_ones()%2==0{1}else{-1};
 if i>=8{e*=if (j&5).count_ones()%2==0{2}else{-2};}
 for t in 0..256{a[w*256+t]+=e*x[v*256+t];a[t*256+v]-=e*x[t*256+w];}}
 a}
fn tr(x:&[i128],y:&[i128])->i128{(0..65536).map(|i|x[i]*y[(i%256)*256+i/256]).sum()}
fn main(){
 let a:Vec<String>=std::env::args().collect(); let ins:Vec<_>=a[1..].iter().map(|x|read(x)).collect();
 let grid:Vec<_>=ins[0].lines().skip(1).map(ints).collect();
 let weights:BTreeMap<usize,Q>=ins[1].lines().map(|s|{let v=ints(s);(v[0] as usize,n(v[1],v[2]))}).collect();
 assert_eq!(weights.len(),11);
 let metric=[1,-2,2,-2,2,-2,2,-2,2];
 let mut failed=vec![]; for i in 0..9{for j in i..9{for k in j..9{for l in k..9{
 let ids=[i,j,k,l];let val=weights.iter().map(|(&a,w)|w*Q::from_integer(ids.iter().map(|&b|grid[a][b+1]).product::<i64>().into())).sum::<Q>();
 let g=|i:usize,j:usize|if i==j{n(1,metric[i])}else{n(0,1)};
 let want=n(4,99)*(g(i,j)*g(k,l)+g(i,k)*g(j,l)+g(i,l)*g(j,k));if val!=want{failed.push(json!([ids,val.to_string(),want.to_string()]));}}}}}
 let split:Vec<[i64;9]>=grid.iter().map(|g|std::array::from_fn(|i|if i==0{g[1]}else{let p=(i-1)/2;let lo=g[2+2*p];let hi=g[3+2*p];if i%2==1{lo+hi}else{2*(hi-lo)}})).collect();
 let mut neutral=0;for i in 0..9{for j in i..9{for k in j..9{for l in k..9{let v=[i,j,k,l];let mut d=[0i32;4];for a in v{if a>0{d[(a-1)/2]+=if a%2==1{1}else{-1};}}if d[0]!=0 || d[1]!=d[2] || d[2]!=d[3]{continue;}neutral+=1;
 let g=|a:usize,b:usize|if a==0 && b==0{1}else if a>0 && b>0 && a!=b && (a-1)/2==(b-1)/2{2}else{0};let expect=n(4*(g(i,j)*g(k,l)+g(i,k)*g(j,l)+g(i,l)*g(j,k)),99);
 let have=weights.iter().map(|(i,w)|w*n(v.iter().map(|&j|split[*i][j]).product(),1)).sum::<Q>();assert_eq!(have,expect);if v==[0,0,0,0]{let t=&weights[&0];assert_ne!(&have-t,expect);assert_ne!(&have-t*n(2,1),expect);}}}}}assert_eq!(neutral,17);
 let mut seen=BTreeSet::new();let mut nm=vec![n(0,1);7];let mut first=None;
 for l in ins[2].lines(){let v:V=serde_json::from_str(l).unwrap();let i=u(&v["axis"]); assert!(seen.insert(i));assert_eq!(v["q"].as_i64().unwrap(),grid[i][10]);
 assert_eq!(v["source_counts"],json!([8194,33670,65644,66128,34094,8284,688]));
 let den=z(&v["denominator"]);assert!(den>Z::from(0));
 assert_eq!(v["n0_by_k"].as_array().unwrap().len(),7);
 assert_eq!(v["right_splits"].as_array().unwrap().len(),7);
 for k in 0..7{let s=v["right_splits"][k].as_array().unwrap();assert_eq!(s.len(),5);
 assert_eq!(s.iter().map(z).sum::<Z>(),z(&v["n0_by_k"][k]));
 let x=weights[&i].clone()*Q::new(z(&v["n0_by_k"][k]),den.clone());if first.is_none()&&x!=n(0,1){first=Some(x.clone());}nm[k]+=x;}}
 assert_eq!(seen,weights.keys().copied().collect());
 let v:V=serde_json::from_str(&ins[3]).unwrap();let mut n1=n(0,1);let mut keys=BTreeSet::new();let mut raw=n(0,1);
 for b in v["bins"].as_array().unwrap(){let a=[u(&b[0]),u(&b[1]),u(&b[2]),u(&b[3])];assert!(keys.insert(a));assert_eq!(b[4],b[5]);
 let x=q(&b[4]); raw+=&x; n1+=x*n(36+2*(a[2]+a[3])as i64,3);}
 assert_eq!(keys.len(),50);assert_eq!(raw,n(0,1));assert_eq!(q(&v["trace_plus"]),n(0,1));
 let nr:Vec<Q>=ins[4].lines().filter(|s|s.starts_with("k=")).map(|s|s.split_whitespace().last().unwrap().parse().unwrap()).collect();
 assert_eq!(nr.len(),5);let n2=nr.iter().sum::<Q>()*n(84,1);assert_eq!(n2,n(0,1));
 let n0=nm.iter().sum::<Q>();let full=&n0+&n1+&n2;
 let x=first.unwrap();assert_ne!(&full-&x,full);assert_ne!(&full-&x*n(2,1),full);
 let p:V=serde_json::from_str(&ins[5]).unwrap();let mut o=vec![0i128;65536];let mut k=vec![0i128;65536];
 for sec in p["sectors"].as_array().unwrap(){let scale=match u(&sec["dimension"]){44=>21,84=>-11,128=>0,_=>panic!()};
 for e in sec["entries"].as_array().unwrap(){let r=u(&e[0])*256+u(&e[1]);o[r]+=scale*e[2].as_str().unwrap().parse::<i128>().unwrap()*(4/e[3].as_str().unwrap().parse::<i128>().unwrap());}}
 for l in ins[6].lines().skip(1){let t=ints(l);k[t[0]as usize*256+t[1]as usize]=t[2]as i128;}
 let mut ks=vec![0i128;65536];for i in 0..256{for j in 0..256{if k[i*256+j]!=0{for l in 0..256{ks[i*256+l]+=k[i*256+j]*k[j*256+l];}}}}
 assert_eq!(tr(&o,&ks), (105*256*4*4096)/2);assert_eq!(tr(&o,&o),231*256*16/2);assert_eq!(tr(&o,&k),0);assert_eq!(tr(&o,&(0..65536).map(|i|i128::from(i%257==0)).collect::<Vec<_>>()),0);
 for (mat,val) in [(&ks,tr(&o,&ks)),(&o,tr(&o,&o)),(&k,0)]{let mut a=0;let mut bad=0;for i in 0usize..16{let h=if (i.min(15-i)&5).count_ones()%2==0{1}else{-1};let v=tr(&comm(&o,15-i),&comm(mat,i));a+=h*v;bad+=v;}
 assert_eq!(a,-32*val);if val!=0{assert_ne!(a,bad);}}
 let def=&full*n(4,231)-n(5,539);assert_eq!(n(15,28)*n(4,231)-n(5,539),n(0,1));
 assert_ne!(def,&full*n(4,231));assert_ne!(def,&full*n(4,231)+n(5,539));
 println!("{}",json!({"input_shas":ins.iter().map(|s|sha(s)).collect::<Vec<_>>(),"qualified_torus_neutral_moments":neutral,"unrestricted_control_failures":failed.len(),"unnormalized_charge_dual":(-def.clone()*n(3696,1)).to_string(),"n0_by_k":nm.iter().map(ToString::to_string).collect::<Vec<_>>(),"n0":n0.to_string(),"n1":n1.to_string(),"n2":n2.to_string(),"one_edge_trace":full.to_string(),"one_edge_omega_coefficient":(&full*n(2,231)).to_string(),"even_sixth_omega_coefficient":def.to_string(),"square_trace":"105/2","zero_threshold_trace":"15/28","rejects":["omit-nonzero-node","flip-nonzero-node","omit-K-square","flip-K-square","unsigned-paired-charge"]}));
}
