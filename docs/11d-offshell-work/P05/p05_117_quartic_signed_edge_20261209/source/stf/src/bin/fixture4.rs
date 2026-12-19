use serde_json::json;
fn main(){
 let a:Vec<_>=std::env::args().collect();
 for l in std::fs::read_to_string(&a[1]).unwrap().lines().skip(1){
  let v:Vec<i64>=l.split('\t').map(|x|x.parse().unwrap()).collect();
  let (x,y,z)=(v[1],v[2],v[3]);
  let groups=[v[10].pow(3),x.pow(6),x.pow(4)*y*y,x*x*y*y*z*z,x.pow(5)*y];
  println!("{}",json!({"node":v[0],"coordinate":&v[1..10],"q":v[10],"groups":groups.iter().map(ToString::to_string).collect::<Vec<_>>(),"denominator":"1"}));
 }
}
