use num_bigint::BigInt;
use num_integer::Integer;
use serde_json::Value;
fn main(){
 let b=std::fs::read("slot.json").unwrap();let j:Value=serde_json::from_slice(&b).unwrap();
 let get=|n:&str|j[n].as_str().unwrap().parse::<BigInt>().unwrap();
 let n=get("num");let d=get("den");assert!(d>0.into()&&n.gcd(&d)==1.into());
 let p=BigInt::from(65521);let raw=get("raw_cut_dot").mod_floor(&p);
 assert_eq!(raw,BigInt::from(j["independent_dot_mod65521"].as_u64().unwrap()));
 let val=(n*d.modpow(&BigInt::from(65519),&p)).mod_floor(&p);
 assert_eq!(j["slot"],serde_json::json!({"n":0,"k":2,"h":6,"rt":0,"r":2,"i":2,"j":0}));
 assert!(j["total_moves"].as_u64().unwrap()<80_000_000);
 assert!(j["peak_live_upper"].as_u64().unwrap()<5_000_000);
 println!("PASS normalized reduced fraction, modular independent cut, scope and caps; slot mod 65521={val}");
}
