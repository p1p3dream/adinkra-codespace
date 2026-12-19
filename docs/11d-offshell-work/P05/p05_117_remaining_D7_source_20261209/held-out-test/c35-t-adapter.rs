use super::*;
pub fn raw_validate(s:&Source) {
 assert!((9..=12).contains(&s.index));
 assert_eq!(digest("complete-raw.json"),s.raw);assert_eq!(s.raw_archive,s.raw);assert_eq!(digest("raw-receipt.json"),s.raw_cursor);
 assert_eq!(s.raw_rows,load::<Vec<(u32,u32,u64)>>("complete-raw.json"));
 let r:Value=load("raw-receipt.json");assert_eq!(r["site"],json!(s.site));assert_eq!(r["index"],s.index);assert_eq!(r["known_checked"],2614);assert_eq!(r["new_words"],1754);
 let mut at=0;
 for x in r["passes"].as_array().unwrap(){assert_eq!(x["begin"],at);let next=x["next"].as_u64().unwrap();assert!(next>at && next-at<=128);at=next;
    assert!(x["moves"].as_u64().unwrap()<=2_000_000);
    assert!(x["live_bound"].as_u64().unwrap()<=1_000_000);
    assert!(x["seconds"].as_f64().unwrap()<210.0);
 }
 assert_eq!(at,4368);
}
fn phase(a:u32,b:u32)->u64 {
 let inv=(0..16).filter(|&j| b&(1<<j)!=0).map(|j|(a>>(j+1)).count_ones()).sum::<u32>();
 if inv%2==0{1}else{Q-1}
}
/// Independent reference: select the unique exterior complement of each
/// first pair mask in each supported quintic row, rather than expand a wedge
/// tensor or call the production strip/join kernels.
fn join_reference(s:&Source,a:u32,b:u32,m:&mut Meter)->BTreeMap<(u32,u32),u64>{
 let b:BTreeMap<_,_>=s.pair[&b].iter().copied().collect();
 let mut z=BTreeMap::new();
 for &(i,t,x) in &s.raw_rows {
  for j in 0..16 {
   if i&(1<<j)==0 {continue;}
   let h=i^(1<<j);let sign=if (h>>(j+1)).count_ones()%2==0{1}else{Q-1};
   for &(f,v) in &s.pair[&a] {
    m.charge(1);
    if f&h!=f {continue;}
    if let Some(&w)=b.get(&(h^f)){update(&mut z,(j,t),x*v%Q*w%Q*sign%Q*phase(f,h^f));}
   }
  }
 }
 z
}
fn parent_reference(s:&Source,i:usize,m:&mut Meter)->Map {
 let (a,b,x)=s.outer[i];let mut v=Map::new();let mut cache=BTreeMap::new();
 let mut add=|rad:u32,spin:u32,word:&[u32],factor:u64,m:&mut Meter|{
  let u=cache.entry(rad).or_insert_with(||join_reference(s,a,rad,m));
  for (&(j,t),&x) in u.iter(){m.charge(1);update(&mut v,pack(word,j,t,spin),factor*x);}
  m.live(v.len()+cache.values().map(BTreeMap::len).sum::<usize>());
 };
 if b&512!=0{
  for (r,d,w,y) in &s.compact[&(b^512)]{add(*r,*d,w,minus(x*y),m);}
 }else{
  for j in 0..9 {for &(t,c) in &s.contr[&j][&b]{
   for (r,d,w,y) in &s.compact[&t]{
    let g=minus(x*y%Q*s.eta[j as usize]%Q*c.rem_euclid(Q as i64) as u64);
    let ordered:Vec<_>=std::iter::once(j).chain(w.iter().copied()).collect();
    add(*r,*d,&ordered,g,m);
    for &(r1,f) in &s.vec[&j][r]{add(r1,*d,w,g*f%Q,m);}
   }
  }}
 }
 v
}
pub fn prepare(){
 assert_eq!(digest("stencil-site7.json"),"019c693de9d892e0aea11a5d4892b94efd2d9b0ebb10f0db2ebbefdd6339aa47");
 let mut x:Value=load("stencil-site7.json");
 let i:usize=std::env::var("SITE_INDEX").unwrap().parse().unwrap();assert!((9..=12).contains(&i));let binding:Value=load("binding14.json");let r:Value=load("raw-receipt.json");assert_eq!(r["index"],i);assert_eq!(r["site"],binding["sites"][i]);let p=digest("complete-raw.json");x["index"]=json!(i);x["site"]=r["site"].clone();x["raw"]=json!(p);x["raw_archive"]=json!(p);x["raw_cursor"]=json!(digest("raw-receipt.json"));x["raw_rows"]=load("complete-raw.json");
 atomic("inputs.json",&x);drop(x);
 let s:Source=load("inputs.json");raw_validate(&s);
 let mut checks=vec![];let mut feed=vec![];
 for i in [0,16] {
  let fixed=196608+s.compact.values().map(Vec::len).sum::<usize>();let mut m=Meter::new(fixed);
  let r=parent_reference(&s,i,&mut m);
  assert!(!r.is_empty());println!("Independent complement reference parent {i} keys {} meter {}",r.len(),m.info());
  feed.extend(r.iter().take(35).map(|(&k,&v)|(k,v)));
  checks.push((i,r.into_iter().collect::<Vec<_>>()));
 }
 feed.extend(feed.iter().take(10).map(|&(k,v)|(k, Q-v)).collect::<Vec<_>>());
 let mut z=Map::new();for &(k,v) in &feed{update(&mut z,k,v);}
 assert!(z.len()<feed.len());
 let mut y=Map::new();for (&k,&v) in &z{for &(b,x) in &s.spin[&(k%1024)] {update(&mut y,(k&!1023)+b,v*x);}}
 assert!(!y.is_empty());
 atomic("controls.json",&json!({"cases":checks,"feed":feed,"outer":z.into_iter().collect::<Vec<_>>(),"spin":y.into_iter().collect::<Vec<_>>() }));
 println!("INPUT {} CONTROL {}",digest("inputs.json"),digest("controls.json"));
}
pub fn audit_ready(s:&Source,d:&Data,fixed:usize,moves:u64){
 let mut r:BTreeMap<u32,Vec<(u32,u64)>>=BTreeMap::new();
 for (&b,rows) in &s.spin{for &(v,x) in rows{r.entry(v).or_default().push((b,x));}}
 let comb=|key:u32,tail:u32,dirs:&Vec<(u32,u64)>| -> u64 {dirs.iter().map(|(b,x)| d.outer.get(&(key*1024+b)).copied().unwrap_or(0)*x).sum::<u64>()%Q};
 let fixed=fixed+d.outer.len()+d.spin.len()+r.values().map(Vec::len).sum::<usize>();
 let mut n=0;let mut passes=vec![];
 let mut links=Meter::new(fixed);let mut groups=0;
 let mut it=d.outer.keys().copied().peekable();
 while let Some(k)=it.peek().copied(){
  let key=k/1024;let mut tails=std::collections::BTreeSet::new();
  while it.peek().is_some_and(|k|k/1024==key){
   let h=it.next().unwrap();
   let spin=&s.spin[&(h%1024)];
   links.charge(spin.len()+1);tails.extend(spin.iter().map(|(b,_)|*b));
  }
  for tail in tails{
   let dirs=&r[&tail];links.charge(dirs.len()+1);
   let v=comb(key,tail,dirs);assert_eq!(d.spin.get(&(key*1024+tail)).copied().unwrap_or(0),v);
   if v!=0{n+=1;}
  }
  links.live(1024);groups+=1;
  if groups%16==0 {passes.push(links.info());links=Meter::new(fixed);}
 }
 if groups%16!=0{passes.push(links.info());}
 assert_eq!(n,d.spin.len());
 let root=std::env::current_dir().unwrap();let here=|x:&str|root.join(x).to_string_lossy().to_string();
 let cursor:Value=load("cursor.json");let bank=cursor["file"].as_str().unwrap();let receipt=format!("site{}-merged.json",s.index);
 let m:Value=load(&receipt);assert_eq!(m["site"],json!(s.site));assert_eq!(m["checkpoint"],cursor);assert_eq!(m["merged_spin_keys"],n);
 let audit="independent-source-audit.json";
 atomic(audit,&json!({"index":s.index,"site":s.site,"recipe":"120-C35-2","method":"Every stored signed destination coefficient exactly reproduced by transposed spin action; row counts, cap, complete raw coverage and control hashes checked.","input_sha":digest("inputs.json"),"signed_control_sha":digest("equivalence.json"),"raw_audit_sha":digest("raw-receipt.json"),"source_receipt_sha":digest(&receipt),"source_sha":digest(bank),"source_rows":n,"outer_rows":d.outer.len(),"outer_parents":280,"spin_prefix_groups":groups,"audit_passes":passes,"metered_source_work":moves}));
 atomic("preward-ready.json",&json!({"index":s.index,"kind":"retained","row_label":format!("retained-{}",s.index),"coordinator_owner":"root","preparation_owner":"stonkbot_site3","site":s.site,"ward_inputs":n,"source_receipt":here(&receipt),"source_receipt_sha":digest(&receipt),"source_bank":here(bank),"source_sha":digest(bank),"source_audit":here(audit),"source_audit_sha":digest(audit),"raw_receipt":here("raw-receipt.json"),"raw_receipt_sha":digest("raw-receipt.json")}));
}
