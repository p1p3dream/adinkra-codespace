use num_bigint::BigInt;use num_rational::BigRational as Q;use serde_json::{Value,json};use std::{collections::BTreeMap,fs};use sha2::{Sha256,Digest};
fn q(a:i64)->Q{Q::from_integer(a.into())} fn powi(n:i64)->i64{match n.rem_euclid(4){0=>1,2=>-1,_=>panic!("wrong parity for this raw slot")}}
fn rat(a:&Value)->Q{Q::new(a[0].as_str().unwrap().parse::<BigInt>().unwrap(),a[1].as_str().unwrap().parse::<BigInt>().unwrap())}
fn ser(a:&Q)->[String;2]{[a.numer().to_string(),a.denom().to_string()]}
fn bank(path:&str)->BTreeMap<(u8,u16),Q>{let d:Value=serde_json::from_slice(&fs::read(path).unwrap()).unwrap();d["rows"].as_array().unwrap().iter().map(|a|((a[0].as_u64().unwrap()as u8,a[1].as_u64().unwrap()as u16),Q::new(a[2].as_i64().unwrap().into(),d["denominator"].as_i64().unwrap().into()))).collect()}
fn main(){
 let a:Vec<_>=std::env::args().collect(); let b=fs::read(&a[4]).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),"52688bd376e1bbbf7353e38f53a2b0c826347b339b681491e391306adf10f0be");
 let j:Value=serde_json::from_slice(&fs::read(&a[1]).unwrap()).unwrap();let plus=bank(&a[2]);let minus=bank(&a[3]);
 let raw_target=0x00bf48e0u32;let k=raw_target.count_ones() as i64;let l=(raw_target as u16).count_ones() as i64;
 let normal=Q::new((-3).into(),2.into());let(mut raw,mut native,mut conjugated,mut old,mut wrong)=(q(0),q(0),q(0),q(0),q(0));let mut n=0;
 for t in j["results"][0]["terms"].as_array().unwrap(){if t["u"].is_null(){continue}
 let u=t["u"].as_u64().unwrap() as u8;let m=t["m"].as_u64().unwrap() as u16;
 let rad=16-i64::from(m.count_ones());let act=k-rad;let ur=i64::from(u.count_ones());assert!(act>=ur&&(act-ur)%2==0);
 // Flipping the sign of the active metric flips each right-creation factor and each vacuum pair.
 let omega_flip=powi(2*(ur+(act-ur)/2));
 for x in t["terms"].as_array().unwrap(){let p=x[0].as_i64().unwrap();let r=x[1].as_i64().unwrap();let v=rat(&x[2])*normal.pow(p as i32);let a=&v*&plus[&(u,m)];let dual_word=i64::from(m.count_ones());
 let phase=powi(2*r-4+ur-dual_word);
 assert_eq!(powi(2*r-4+rad-act),phase*omega_flip);
 raw+=&a*q(powi(2*r-4+rad-act));native+=&a*q(phase*omega_flip);old+=&a;wrong+=&a*q(phase);
 // U_- inverse * g^-1 equals g^-1 * U_+ inverse. Lambda factors at the resulting argument
 // are already the plus off-point values times the separate g^-1 bidegree phase.
 conjugated+= &v*&minus[&(u,m)]*q(powi(2*r-4+2*l-k));
 n+=1;
 }}
 assert_eq!(old,rat(&j["results"][0]["at_seed_normal_minus_three_halves"]));assert_eq!(raw,native);assert_eq!(raw,conjugated);assert_ne!(wrong,raw);
 println!("{}",json!({"scope":"same raw U and same native point/target for opposite marked seed transported by g; not independent opposite physical seed data, not a detector read","b":0,"target":raw_target,"delta_curve":"-3/2","seed_normal":"-3/2","positive_raw":ser(&old),"opposite_raw_native_fock":ser(&native),"opposite_raw_inverse_coordinate_phase":ser(&raw),"opposite_raw_conjugated_leg":ser(&conjugated),"wrong_unchanged_active_vacuum":ser(&wrong),"signed_jets_joined":n,"equation_orientation":"native seed orientation, z_native=delta_curve; fixed minimal table is distinct"}));
}
