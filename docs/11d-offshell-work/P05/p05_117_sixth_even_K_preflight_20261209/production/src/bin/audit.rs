use std::{collections::{BTreeMap,BTreeSet},fs::{self,OpenOptions},io::Write};
use serde_json::{Value,json};
use sha2::{Digest,Sha256};
const P:[i64;3]=[65521,65519,65537];
fn hash(x:&[u8])->String{format!("{:x}",Sha256::digest(x))}
fn ff(x:&str,p:i64)->i64{
 let a=x.strip_prefix('-').unwrap_or(x);
 let z=a.bytes().fold(0,|s,b|{assert!(b.is_ascii_digit());(10*s+i64::from(b-b'0'))%p});
 if a.len()<x.len(){(-z).rem_euclid(p)}else{z}
}
fn pow(mut x:i64,mut y:i64,p:i64)->i64{let mut a=1;while y>0{if y&1!=0{a=a*x%p;}x=x*x%p;y>>=1;}a}
fn rail(num:&str,den:&str)->[i64;3]{P.map(|p|{let d=ff(den,p);assert_ne!(d,0);ff(num,p)*pow(d,p-2,p)%p})}
fn combine(a:[i64;3],b:[i64;3],mul:bool)->[i64;3]{std::array::from_fn(|i|if mul{a[i]*b[i]%P[i]}else{(a[i]+b[i])%P[i]})}
fn val(x:&Value)->usize{x.as_u64().unwrap()as usize}
fn s(x:&Value)->&str{x.as_str().unwrap()}
fn read(p:&str)->(Value,String){let d=fs::read(p).unwrap();(serde_json::from_slice(&d).unwrap(),hash(&d))}
fn scalar(f:&str)->[i64;3]{let (n,d)=f.split_once('/').unwrap_or((f,"1"));rail(n,d)}
fn main(){
 let mut args=std::env::args().skip(1);
 let join=args.next().unwrap();let roster_hash=args.next().unwrap();let weight_hash=args.next().unwrap();
 let manifest=args.next().unwrap();let result=args.next().unwrap();let audit=args.next().unwrap();
 let rb=fs::read("K-roster.tsv").unwrap();let wb=fs::read("K-weights.tsv").unwrap();
 assert_eq!(hash(&rb),roster_hash);assert_eq!(hash(&wb),weight_hash);
 let mut weights=BTreeMap::new();for l in String::from_utf8(wb).unwrap().lines(){
  let v=l.split('\t').collect::<Vec<_>>();assert_eq!(v.len(),4);
  assert!(weights.insert((v[0].parse::<usize>().unwrap(),v[1].parse::<usize>().unwrap()),rail(v[2],v[3])).is_none());
 }
 let mut nodes=BTreeMap::new();for l in String::from_utf8(rb).unwrap().lines(){
  let v=l.split('\t').map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>();
  assert_eq!(v.len(),12);assert!(nodes.insert(v[0] as usize,(v[10],v[11] as usize)).is_none());
 }
 let mut normal=[[0;3];4];let mut hashlist=String::new();let mut count=0;
 for (&id,&(q,mask)) in nodes.iter().rev(){
  for rt in (0..5).rev(){
   let pre=format!("nodes/{id}/{rt}");
   let path=format!("{pre}/plan-{roster_hash}.json");
   let (plan,ph)=read(&path);assert_eq!(plan["q"],q);assert_eq!(plan["node"],id);assert_eq!(plan["rt"],rt);
   let path_f=format!("{pre}/sparse-finish-{roster_hash}.json");
   let (f,fh)=read(&path_f);assert_eq!(f["q"],q);assert_eq!(f["node"],id);assert_eq!(f["rt"],rt);
   let leaves=plan["leaves"].as_array().unwrap();assert_eq!(val(&f["receipts"]),leaves.len());
   hashlist.push_str(&format!("{ph}\t{path}\n{fh}\t{path_f}\n"));
   let mut unique=BTreeSet::new();
   for k in leaves.iter().rev(){
    let sl=k.as_array().unwrap().iter().map(val).collect::<Vec<_>>();assert_eq!(sl.len(),7);
    assert!(unique.insert(sl.clone()));let n=sl[0];assert_eq!(sl[3],rt);assert_ne!(mask>>n&1,0);
    assert!(!(id==0&&n==0&&sl[1]==6));assert!(!(id==124&&sl==[0,2,6,0,2,2,0]));
    let loc=format!("{pre}/n{}-k{}-h{}-r{}-i{}-j{}.json",n,sl[1],sl[2],sl[4],sl[5],sl[6]);
    let (v,h)=read(&loc);assert_eq!(v["node"],id);assert_eq!(v["q"],q);assert_eq!(v["normal_slot"],*k);
    let weighted=combine(rail(s(&v["num"]),s(&v["den"])),weights[&(id,n)],true);
    normal[n]=combine(normal[n],weighted,false);count+=1;hashlist.push_str(&format!("{h}\t{loc}\n"));
   }
  }
 }
 let (e0,eh0)=read("prior-e0-k6.json");assert_eq!(eh0,"05b7fa0c2b44f068875519170640d12cd54930a57f50cf19585d36c521d7a4f4");
 let (e124,eh124)=read("prior-node124.json");assert_eq!(eh124,"cf55790c1a135023a2b27c4d6d03be36dcca8d7daec3be3dda89d9156f6d4f61");
 for (i,v) in e0["bins"].as_array().unwrap().iter().enumerate(){assert_eq!((val(&v[0]),val(&v[1]),val(&v[2])),(0,6,4+i));normal[0]=combine(normal[0],combine(rail(s(&v[3]),s(&v[4])),weights[&(0,0)],true),false);}
 normal[0]=combine(normal[0],combine(rail(s(&e124["num"]),s(&e124["den"])),weights[&(124,0)],true),false);
 hashlist.push_str(&format!("{eh0}\tprior-e0-k6.json\n{eh124}\tprior-node124.json\n"));
 let (joined,jh)=read(&join);assert_eq!(joined["complete"],true);assert_eq!(val(&joined["matched_receipts"]),count);
 let jn=joined["trace_k_orders"].as_array().unwrap();assert_eq!(jn.len(),4);
 for i in 0..4{assert_eq!(normal[i],scalar(s(&jn[i])));}
 let total=normal.into_iter().fold([0;3],|a,b|combine(a,b,false));assert_eq!(total,scalar(s(&joined["trace_k"])));
 let b6=combine(total,rail("1","7"),true);assert_eq!(b6,scalar(s(&joined["b6"])));
 let mutation=combine(total,rail("1","6"),true);
 if total!=[0;3]{assert_ne!(mutation,b6);}else{assert_ne!(rail("1","6"),rail("1","7"));}
 let norm_digest=hash(hashlist.as_bytes());
 let finalj=json!({"b6":joined["b6"],"nodes":nodes.len(),"node_ids":nodes.keys().collect::<Vec<_>>(),"normal_subtotals":jn,
  "trace_k":joined["trace_k"],"receipt_hashes":{"source_trace":jh,"receipt_chain":joined["receipt_chain"],"leaf_manifest_sha":norm_digest,"leaf_manifest":manifest,"roster_sha":roster_hash,"weights_sha":weight_hash,"e0_k6_sha":eh0,"node124_exception_sha":eh124},"new_leaf_count":count});
 let final_bytes=format!("{finalj}\n");let fh=hash(final_bytes.as_bytes());
 let aud=json!({"status":"pass","final_sha256":fh,"method":"separate reverse traversal and three-prime weighted moment join","prime":P,"normal_residues":normal,"b6_residues":b6,"divide_by_6_mutation":mutation,"new_leaf_count":count,"nodes":nodes.len(),"receipt_manifest_sha256":norm_digest});
 for (p,data) in [(manifest,hashlist),(result,final_bytes),(audit,format!("{aud}\n"))]{
  let mut f=OpenOptions::new().create_new(true).write(true).open(p).unwrap();
  f.write_all(data.as_bytes()).unwrap();f.sync_all().unwrap();
 }
}
