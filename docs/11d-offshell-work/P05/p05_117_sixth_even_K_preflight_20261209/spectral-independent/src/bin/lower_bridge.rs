use std::{fs,collections::BTreeMap as B};use num_rational::BigRational as Q;use num_traits::Zero;use serde_json::{Value as V,json};use sha2::{Sha256,Digest};
fn q(a:i64,b:i64)->Q{Q::new(a.into(),b.into())}
fn frac(v:&V)->Q{v.as_str().unwrap().parse().unwrap()}
fn u(v:&V)->usize{v.as_u64().unwrap()as usize}
fn digest(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn main(){
 let a:Vec<_>=std::env::args().collect();let b=fs::read(&a[1]).unwrap();let z:V=serde_json::from_slice(&b).unwrap();let f=fs::read(&a[2]).unwrap();
 assert_eq!(digest(&f),"fd109de1ceeb520e87e45dfc718b3e7101ff8a0d7e2f741efb7e196c23145371");
 let old:V=serde_json::from_slice(&f).unwrap();assert_eq!(old["b5"],"50/7");let old=old["per_k"].as_array().unwrap().iter().map(frac).collect::<Vec<_>>();assert_eq!(old.len(),6);assert_eq!(old.iter().cloned().sum::<Q>(),q(50,1));
 let mut base=vec![q(0,1);4];
 for r in 0..=4{let mut x=q([1,4,6,4,1][r],16);for t in 0..4{base[t]+=&x;x*=q(-8-r as i64-2*t as i64,2*(t+1) as i64);}}
 let t=[q(1,1),q(-1,3),q(1,5),q(-1,7)];
 let mut pref=vec![base];for h in 1..=8{pref.push((0..4).map(|j|(0..=j).map(|k|&pref[h-1][j-k]*&t[k]).sum()).collect());}
 let transfer=|n:usize,h:usize,d:usize|&pref[h][n-d]/&pref[h][n]/q((-2i64).pow(d as u32),1);
 for h in 0..=8{assert_eq!(transfer(1,h,1),q(3,30+2*h as i64));}
 let mut ab=B::<(usize,usize,usize),Q>::new();let mut blocked=B::<(usize,usize,usize),usize>::new();
 for y in z["rows"].as_array().unwrap(){let k=&y["key"];let kk=(u(&k[0]),u(&k[1]),u(&k[2]));
 if y["complete"]==true{*ab.entry(kk).or_default()+=frac(&y["trace"]);}else{*blocked.entry(kk).or_insert(0)+=1;}}
 assert!(blocked.keys().all(|x|x.0<2));
 let cal=|d:usize|ab.iter().filter(|(k,_)|k.0>=d).map(|(&(n,_,h),v)|v*transfer(n,h,d)).sum::<Q>();
 assert_eq!(cal(3),q(1,1));assert_eq!(cal(2),q(9,1));
let raw=include_bytes!("../../old-b4-groups.json");
assert_eq!(digest(raw),"bb2fe29ab5193ea97c6054795717d93a922a211a714347e49625e2fb59d5f14c");
let old4:V=serde_json::from_slice(raw).unwrap();assert_eq!(old4["trace_K_M4"],"9");
for k in 0..5{
let v:Q=ab.iter().filter(|(z,_)|z.0>=2&&z.1==k).map(|(&(n,_,h),y)|y*transfer(n,h,2)).sum();
assert_eq!(v,frac(&old4["groups"][k]));}

 let plan:V=serde_json::from_slice(&fs::read(&a[3]).unwrap()).unwrap();
 let mut costs=B::<(usize,usize),usize>::new();
 for rr in plan["by_id"].as_array().unwrap(){for e in rr[2].as_array().unwrap(){*costs.entry((u(&e[1]),u(&e[2]))).or_insert(0)+=1;}}
 let mut omitted=B::new();for k in 0..6{if let Some((&(kk,h),_))=costs.iter().filter(|((kk,_),_)|*kk==k).max_by_key(|(_,c)|*c){assert_eq!(kk,k);omitted.insert(k,h);}}
 let reduced=plan["by_id"].as_array().unwrap().iter().map(|r|{
 let a=r[2].as_array().unwrap().iter().filter(|k|omitted.get(&u(&k[1]))!=Some(&u(&k[2]))).cloned().collect::<Vec<_>>();
 json!([r[0],a.len(),a])
 }).collect::<Vec<_>>();
 let pending:usize=reduced.iter().map(|v|u(&v[1])).sum();
 let mut res=vec![];let mut total=q(0,1);let mut done=true;
 for k in 0..6{let mut unknown=blocked.keys().filter(|(n,kk,_)|*n==1&&*kk==k).map(|(_,_,h)|*h).collect::<Vec<_>>();
 let candidates=ab.iter().filter(|((n,kk,h),_)|*n>=1&&*kk==k&&(*n>1||!unknown.contains(h))).map(|(&(_,_,h),v)|(h,v)).collect::<Vec<_>>();
 let baseline:Q=ab.iter().filter(|((n,kk,h),_)|*n>=1&&*kk==k&&(*n>1||!unknown.contains(h))).map(|(&(n,_,h),v)|v*transfer(n,h,1)).sum();
 let v:Q=ab.iter().filter(|((n,kk,h),_)|*n==1&&*kk==k&&!unknown.contains(h)).map(|(_,v)|v.clone()).sum();
 if unknown.len()>1{done=false;res.push(json!({"k":k,"blocked_right_lengths":unknown}));continue;}
 if let Some(h)=unknown.pop(){let u=(&old[k]-baseline)/transfer(1,h,1);total+=&v+&u;res.push(json!({"k":k,"reconstructed_right_length":h,"trace":(&v+&u).to_string(),"used_known_groups":candidates.len()}));}
 else{assert_eq!(baseline,old[k]);total+=&v;res.push(json!({"k":k,"trace":v.to_string(),"direct":true}));}
 }
 println!("{}",json!({"complete_n1":done,"n1_trace":done.then(||total.to_string()),"factored_snapshot_sha":digest(&b),"b5_source_sha":"fd109de1ceeb520e87e45dfc718b3e7101ff8a0d7e2f741efb7e196c23145371","literal_b3_and_b4_control":[cal(3).to_string(),cal(2).to_string()],"all_five_old_b4_groups_exact":true,"omitted_one_h_per_k":omitted,"pending_typed":pending,"by_id":reduced,"per_k":res,"no_new_reads":true}));
}
