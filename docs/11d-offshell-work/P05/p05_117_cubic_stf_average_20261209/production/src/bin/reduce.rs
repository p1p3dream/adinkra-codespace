use num_bigint::BigInt as Z;
use num_integer::Integer;
use num_traits::ToPrimitive;
use serde_json::Value;
fn r(x:&Value)->i64{x.as_str().unwrap().parse::<Z>().unwrap().mod_floor(&Z::from(65521)).to_i64().unwrap()}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 for l in std::fs::read_to_string(&a[1]).unwrap().lines(){
  let j:Value=serde_json::from_str(l).unwrap();
  let d=r(&j["denominator"]);assert_ne!(d,0);
  let inv=(0..16).fold((1,d),|(a,z),i|(if 65519>>i&1!=0{a*z%65521}else{a},z*z%65521)).0;
  let split=j["bins"].as_array().unwrap();
  for b in split{
    println!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",j["i"],j["j"],j["t"],b[0],b[1],b[2],b[3],r(&b[4])*inv%65521);
  }
  eprintln!("{} {}",j["node"],j["groups"].as_array().unwrap().iter().map(|v|(r(v)*inv%65521).to_string()).collect::<Vec<_>>().join(","));
 }
}
