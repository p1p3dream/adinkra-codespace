use num_bigint::BigInt as Z;
use num_integer::Integer;
use num_traits::ToPrimitive;
use serde_json::Value;
fn modv(x:&Value)->i64{x.as_str().unwrap().parse::<Z>().unwrap().mod_floor(&Z::from(65521)).to_i64().unwrap()}
fn main(){let a:Vec<_>=std::env::args().collect();for p in &a[1..]{let j:Value=serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap();let d=modv(&j["denominator"]);assert_ne!(d,0);let iv=(0..16).fold((1,d),|(a,z),i|(if 65519>>i&1!=0{a*z%65521}else{a},z*z%65521)).0;println!("{} {:?}",j["node"],j["groups"].as_array().unwrap().iter().map(|v|modv(v)*iv%65521).collect::<Vec<_>>());}}
