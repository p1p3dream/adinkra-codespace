include!("../primitives.rs");
fn main(){let a:Vec<_>=std::env::args().collect();let t:Value=serde_json::from_slice(&fs::read(&a[1]).unwrap()).unwrap();
 let mut den=zi(1);let mut entries=vec![];
 for x in t["literal_read"].as_array().unwrap(){let r=x[0].as_u64().unwrap() as usize;let n=x[3].as_str().unwrap().parse::<Z>().unwrap();let d=x[4].as_str().unwrap().parse::<Z>().unwrap();den=den.lcm(&d);entries.push((r,n,d));}
 for r in 0..5{let v=entries.iter().filter(|x|x.0==r).map(|x|&x.1*(&den/&x.2)).collect::<Vec<_>>();let g=v.iter().fold(zi(0),|g,x|g.gcd(x));println!("{r} {} {}",g.bits(),v.iter().map(|x|(x/&g).bits()).max().unwrap());}
}
