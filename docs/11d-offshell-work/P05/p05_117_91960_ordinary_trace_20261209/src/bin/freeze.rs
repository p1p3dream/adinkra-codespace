use serde_json::{Value,json};
use sha2::{Sha256,Digest};
use std::{collections::{BTreeMap as M,BTreeSet as S},io::{Write,BufWriter},path::Path};
const P:i64=65521;
fn read(p:&Path,h:&str)->Vec<u8>{let b=std::fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),h);b}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert_eq!(a.len(),4);
 let kd="a4469534add8f4785adca6b13b75cdbc132bca6b4f6c2c796f9b019fcbad8bac";
 let v:Value=serde_json::from_slice(&read(Path::new(&a[1]),kd)).unwrap();
 let weights:Vec<i64>=serde_json::from_value(v["generator"].clone()).unwrap();
 let ids:Vec<String>=serde_json::from_value(v["columns"].clone()).unwrap();
 assert_eq!(ids.len(),50);assert_eq!(weights.len(),50);assert_eq!(v["free_column"],49);assert_eq!(weights[49],1);
 let w=ids.iter().zip(weights).map(|(k,v)|(k.as_str(),v)).collect::<M<_,_>>();
 let inp=Path::new(&a[2]);let out=Path::new(&a[3]); let mut report=vec![];
 for (j,pin,n) in [
    (1,"860da58ba8464fbb9332c2bc2b2f228640ec89d20d0286c169c15db8d8923c32",2),
    (3,"2971dd53b3a84cd9bc71abe9dfa9dd6622ed346f325b154fca8b17b00e5e8158",8),
    (5,"cce3c8ac2396a733d7ed38ff2af53a98b55682de5d1494e80b7c71786beaaf7a",16),
    (7,"eac6b5fb4aebe6945ba19b2ede3b4fb6ae43d4ed66ace74511b31741083883a6",24),
 ]{
    let raw=read(&inp.join(format!("j{j}/transport.tsv")),pin);
    let txt=std::str::from_utf8(&raw).unwrap();let mut l=txt.lines();
    assert_eq!(l.next().unwrap(),"map_id\tepsilon\tpair_mask\tw\tderivative\tcoefficient_mod_65521");
    let mut m=M::<(i8,u16,u8,i8),i64>::new();let mut seen=S::new();let mut nr=0;
    for l in l{
        let [id,e,b,v,d,c]:[&str;6]=l.split('\t').collect::<Vec<_>>().try_into().unwrap();
        assert!(id.starts_with(&format!("j{j}-")));
        let k=(e.parse().unwrap(),b.parse().unwrap(),v.parse().unwrap(),d.parse().unwrap());
        let c:i64=c.parse().unwrap();
        *m.entry(k).or_default()=(m.get(&k).copied().unwrap_or(0)+c*w[id]).rem_euclid(P);
        seen.insert(id);nr+=1;
    }
    assert_eq!(seen.len(),n);
    m.retain(|_,v|*v!=0);
    let p=out.join(format!("frozen-j{j}.tsv"));let mut o=BufWriter::new(std::fs::File::create_new(&p).unwrap());
    for ((e,m,w,d),c) in &m{writeln!(o,"{e}\t{m}\t{w}\t{d}\t{c}").unwrap();}o.flush().unwrap();
    report.push(json!({"grade":j,"input_sha":pin,"input_terms":nr,"frozen_terms":m.len(),"frozen_sha":format!("{:x}",Sha256::digest(std::fs::read(&p).unwrap())),"derivative_terms":m.keys().filter(|k|k.3>=0).count()}));
 }
 println!("{}",json!({"schema":"p05-91960-fixed-line-formal-source-v1","kernel_sha":kd,"grades":report,"physical_reads":0}));
}
