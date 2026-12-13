use serde_json::{Value,json};use std::{collections::{BTreeMap,BTreeSet,HashMap},fs::{self,File},io::{Write,BufWriter},process::Command,time::Instant};
const P:i64=65521;const C:i64=41224;
const H:[i64;16]=[1,-1,1,-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1,1];
const SITES:[[u32;4];4]=[[1,18,222,64495],[1,1,254,61435],[1,108,24,65439],[1,116,46,32703]];
const TENSORS:[(&str,&str);4]=[("120-22-tensor.json.gz","506a479072c7701f3aee3cfb74b3ee1c337d0f041526c9ab2bfb709ae9e14f00"),("120-11-tensor.json.gz","699d3811a51ae74a57b086039c12a0c7a6bf40744ad90a49c136b56c71660670"),("210-11-tensor.json.gz","f4f04ae3fdd511b1bd344927a4520b734daaf55a9230139d5a739d4743966af6"),("210-22-tensor.json.gz","e173e5df8ccf57e1eccabf79906c5cfa6fe66ccd5c3d0d10b9bfff702bcdfe53")];
fn digest(p:&str)->String {let o=Command::new("sha256sum").arg(p).output().unwrap(); assert!(o.status.success());String::from_utf8(o.stdout).unwrap().split_whitespace().next().unwrap().to_owned()}
fn load(p:&str)->Value {serde_json::from_reader(File::open(p).unwrap()).unwrap()}
fn gunzip(p:&str)->Vec<(u32,u32,i64)> {let o=Command::new("gzip").args(["-dc","--",p]).output().unwrap();assert!(o.status.success());serde_json::from_slice(&o.stdout).unwrap()}
fn atomic<T:serde::Serialize>(p:&str,x:&T){let f=format!("{p}.tmp");let mut w=BufWriter::new(File::create(&f).unwrap());serde_json::to_writer(&mut w,x).unwrap();w.write_all(b"\n").unwrap();w.flush().unwrap();w.get_ref().sync_all().unwrap();fs::rename(f,p).unwrap();File::open(".").unwrap().sync_all().unwrap();}
fn sg(n:u32)->i64{if n%2==0{1}else{-1}}
fn add<K:Ord+Copy>(m:&mut BTreeMap<K,i64>,k:K,v:i64){let x=(m.get(&k).copied().unwrap_or(0)+v).rem_euclid(P); if x==0{m.remove(&k);}else{m.insert(k,x);}}
fn g(i:u32,w:u32)->Option<(u32,i64)> {
 let j=i.min(15-i); let b=1<<j;
 if (w&b!=0)!=(i<8){return None;}
 let base=sg((w&(b-1)).count_ones());
 Some((w^b,if i<8 {2*sg((j&5).count_ones())*base}else{base}))
}
fn gpre(i:u32,w:u32)->Option<(u32,i64)>{
 let (v,_)=g(15-i,w)?;let (a,x)=g(i,v).unwrap();assert_eq!(a,w);Some((v,x))
}
struct Meter{start:Instant,moves:usize,peak:usize}
impl Meter{fn new()->Self{Self{start:Instant::now(),moves:0,peak:0}} fn tick(&mut self,n:usize,live:usize){
 self.moves+=n;self.peak=self.peak.max(live);assert!(self.moves<=2_000_000&&self.peak<=1_000_000&&self.start.elapsed().as_secs_f64()<210.);
}}
type Vac=Vec<(u32,i64)>;
fn fullvac(w:u32,u:u32,m:u32,cache:&mut HashMap<(u32,u32),Vac>,items:&mut usize,work:&mut Meter)->Vac {
 if m==0{return vec![(w,1)];}
 if let Some(r)=cache.get(&(w,m)){return r.clone();}
 let k=m.trailing_zeros();let p=15-k;let n=m^(1<<k);
 let sign=H[p as usize]*sg((n&((1<<k)-1)).count_ones());
 let mut out=BTreeMap::new();
 if let Some((v,x))=gpre(p,w){
  for (a,b) in fullvac(v,u,n,cache,items,work){work.tick(1,*items+out.len()+128);add(&mut out,a,b*x*C*sign*sg(w.count_ones()+u.count_ones()));}
 }
 if n&(1<<p)!=0{
  for (a,b) in fullvac(w,u,n^(1<<p),cache,items,work){work.tick(1,*items+out.len()+128);add(&mut out,a,-b*sign*sg((n&((1<<p)-1)).count_ones()));}
 }
 let out:Vac=out.into_iter().collect();*items+=out.len()+1;work.tick(1,*items+128);cache.insert((w,m),out.clone());out
}
fn word(site:[u32;4],mask:u32,work:&mut Meter,cache:&mut HashMap<(u32,u32),Vac>,items:&mut usize)->BTreeMap<u32,i64>{
 let [_,v,u,m]=site;let mut z:BTreeMap<(u32,u32),i64>=[((v,m),1)].into();
 for i in 0..16u32 {if mask&(1<<i)!=0 {
  let mut next=BTreeMap::new();let p=15-i;
  for (&(w,m),&x) in &z {
   let s=sg(w.count_ones()+u.count_ones());
   if m&(1<<i)!=0 {work.tick(1,*items+z.len()+next.len()+128);add(&mut next,(w,m^(1<<i)),x*s*sg((m&((1<<i)-1)).count_ones()));}
   if m&(1<<p)==0 {work.tick(1,*items+z.len()+next.len()+128);add(&mut next,(w,m^(1<<p)),x*s*H[i as usize]*sg((m&((1<<p)-1)).count_ones()));}
   if let Some((w0,y))=gpre(i,w){work.tick(1,*items+z.len()+next.len()+128);add(&mut next,(w0,m),x*C*y);}
  }
  z=next;
 }}
 let mut out=BTreeMap::new();for ((w,m),x) in z{for (t,y) in fullvac(w,u,m,cache,items,work){work.tick(1,*items+out.len()+128);add(&mut out,t,x*y);}}
 out
}
fn main(){
 assert_eq!(C*C%P,P-1);
 let i:usize=std::env::var("SITE_INDEX").unwrap().parse().unwrap();assert!((9..=12).contains(&i));let site=SITES[i-9];
 let d=load("binding14.json");assert_eq!(digest("binding14.json"),"fc6b55786fcec664ffd6b602cd8f561480daf7a09f35f79948d1878a355c71f9");assert_eq!(d["sites"][i],json!(site));
 let a=load("raw5-cursor.json");
 assert_eq!(a["site"],json!(site));assert!(a["key"].is_null());
 let p=a["partial"].as_str().unwrap();assert_eq!(a["sha"],digest(p));
 let archive_sha=["b76c89692ddea2b5c588c822b6d91eaed99df072749877ca834277a70c7edb9e","151826f19252c1473723ee353c8ff43577327541f201945f4d0133cfa2f19eb9","3ee75c11f5ba90422efa001e172b231f5618b05c2f167ebaf7dd887b7960924d","9575d24db0efa27937628c6dd1772009af4ab6c4e96025019d6d5f014e78df36"][i-9];
 assert_eq!(a["sha"],archive_sha);
 let mut covered=BTreeSet::new();let mut first=BTreeSet::new();
 let add_masks=|z:&mut BTreeSet<u32>,rows:Vec<(u32,u32,i64)>| {for (m,_,_) in rows {assert_eq!(m.count_ones(),4);for j in 0..16 {if m&(1<<j)==0 {z.insert(m|(1<<j));}}}};
 for (f,h) in TENSORS {assert_eq!(digest(f),h);add_masks(&mut covered,gunzip(f));}
 assert_eq!(covered.len(),2614);
 if i==9 {
   assert_eq!(digest("degree5-pair4.json"),"2eeed4e381b50b120c67621f075d756e2698a2e717671ca87a154ce02d504e82");
   let p=load("degree5-pair4.json");
   add_masks(&mut first,serde_json::from_value(p["entries"].clone()).unwrap());
   for f in ["120-11-tensor.json.gz","210-11-tensor.json.gz"]{add_masks(&mut first,gunzip(f));}
   let mut others=BTreeSet::new();add_masks(&mut others,gunzip("210-22-tensor.json.gz"));
   assert_eq!(first.union(&others).copied().collect::<BTreeSet<_>>(),covered);
   assert_eq!(first.len(),2608);assert_eq!(covered.difference(&first).count(),6);
   let b=load("raw5-extension.json");assert_eq!(b["site"],json!(site));assert_eq!(b["offset"],6);assert_eq!(b["total"],6);assert!(b["next_mask"].is_null());
   assert_eq!(b["archive"],digest("raw5-cursor.json"));assert_eq!(b["input"],a["sha"]);assert_eq!(b["stencil"],digest("raw5-extra-6.json.gz"));
 }else{first=covered.clone();}
 assert_eq!(a["total"],first.len());assert_eq!(a["next"],first.len());
 let all:BTreeSet<u32>=(0..1u32<<16).filter(|m|m.count_ones()==5).collect();assert_eq!(all.len(),4368);assert_eq!(all.difference(&covered).count(),1754);
 let mut archived=BTreeMap::<u32,BTreeMap<u32,i64>>::new();
 let mut paths=vec![p];if i==9{paths.push("raw5-extra-6.json.gz");}
 for (i,f) in paths.iter().enumerate(){for (m,t,x) in gunzip(f){assert!(covered.contains(&m));assert_eq!(first.contains(&m),i==0);assert!(x>0&&x<P);assert!(archived.entry(m).or_default().insert(t,x).is_none());}}
 let known=covered.iter().copied().collect::<Vec<_>>();let missing=all.difference(&covered).copied().collect::<Vec<_>>();
 let mut receipts=vec![]; let mut new=vec![];let mut n=0;
 for (phase,words) in [("known",known),("missing",missing)] {
  if phase=="missing"&&std::env::args().nth(1).as_deref()==Some("qualify"){break;}
  for (pass,chunk) in words.chunks(128).enumerate(){let mut m=Meter::new();let mut ca=HashMap::new();let mut items=0;
   let before=n;
   for &key in chunk {
    let out=word(site,key,&mut m,&mut ca,&mut items);
    m.tick(out.len()+1,items+new.len()+1024);
    if phase=="known"{assert_eq!(Some(&out).filter(|x|!x.is_empty()),archived.get(&key),"signed overlap failed mask {key}");}
    else{new.extend(out.into_iter().map(|(t,v)|(key,t,v)));}
    n+=1;
   }
   receipts.push(json!({"phase":phase,"pass":pass,"begin":before,"next":n,"first":chunk[0],"last":chunk[chunk.len()-1],"moves":m.moves,"live_bound":m.peak,"seconds":m.start.elapsed().as_secs_f64()}));
  }
  println!("{} checked through {} words; signed known keys {}",phase,n,archived.values().map(BTreeMap::len).sum::<usize>());
 }
 let e=json!({"site":site,"index":i,"known_checked":2614,"new_words":n-2614,"source_cursor":digest("raw5-cursor.json"),"extension":if i==9 {Some(digest("raw5-extension.json"))} else {None},"half_spin_root":C,"passes":receipts,"new_keys":new.len()});
 if n==4368 {let mut all=archived.iter().flat_map(|(&m,r)|r.iter().map(move |(&t,&v)|(m,t,v))).chain(new).collect::<Vec<_>>();all.sort();assert!(all.windows(2).all(|w|w[0].0!=w[1].0||w[0].1!=w[1].1));atomic("complete-raw.json",&all);}
 atomic(if n==4368{"raw-receipt.json"}else{"qualification.json"},&e);
}
