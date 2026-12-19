use std::{collections::{BTreeMap,BTreeSet},fs};
use num_bigint::BigInt as Z;
use num_rational::BigRational as R;
use num_traits::Zero;
use serde_json::{json,Value};
fn main(){let take=|p:&str|fs::read_to_string(p).unwrap();let weights=take("weights.tsv").lines().map(|s|{let a:Vec<i32>=s.split_whitespace().map(|t|t.parse().unwrap()).collect();(a[0],R::new(a[1].into(),a[2].into()))}).collect::<BTreeMap<_,_>>();let mut used=BTreeSet::new();
let mut groups:[R;6]=Default::default();let mut cases=BTreeMap::new();let mut byaxis=BTreeMap::new();
for l in (take("physics.jsonl")+&take("shard1.jsonl")).lines(){let x:Value=serde_json::from_str(l).unwrap();let id=x["axis"].as_i64().unwrap()as i32;assert!(used.insert(id));let den:Z=x["denominator"].as_str().unwrap().parse().unwrap();let mut ks:[Z;6]=Default::default();let mut tagged=BTreeSet::new();
for row in x["terms"].as_array().unwrap(){let key:Vec<usize>=(0..4).map(|j|row[j].as_u64().unwrap()as usize).collect();let(k,ld,rd,ru)=(key[0],key[1],key[2],key[3]);assert!(k<=5&&ld<=8&&rd+ru<=2&&ld+rd<=5+k&&8-ld+ru<=5-k&&tagged.insert(key.clone()));let v:Z=row[4].as_str().unwrap().parse().unwrap();ks[k]+=&v;*cases.entry(key).or_insert_with(R::zero)+=&weights[&id]*R::new(v,den.clone());}assert_eq!(tagged.len(),50);for(k,v)in ks.iter().enumerate(){assert_eq!(v.to_string(),x["groups"][k].as_str().unwrap());groups[k]+=&weights[&id]*R::new(v.clone(),den.clone())}byaxis.insert(id,R::new(ks.into_iter().sum(),den).to_string());}
assert_eq!(used,weights.keys().cloned().collect());let t:R=groups.iter().sum();let n=R::new(614741349136072704i64.into(),(256i64*2097152*2097152).into());let d=&t/&n;assert_eq!(cases.into_values().sum::<R>(),t);println!("{}",json!({"axes":byaxis,"raw_trace":t.to_string(),"norm":n.to_string(),"one_edge_coefficient":d.to_string(),"two_edge_projected":(&d*Z::from(2)).to_string(),"fixed_charge_functional":(&t*Z::from(-64)).to_string(),"per_k":groups.map(|q|q.to_string()),"n1_angular_mean":"0 by harmonicity"}));}
