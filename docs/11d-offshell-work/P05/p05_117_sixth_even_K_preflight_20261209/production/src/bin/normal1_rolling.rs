use num_bigint::BigInt as Z;
use num_integer::Integer;
use num_traits::Zero;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{array::from_fn, collections::HashMap as Map, fs, process::Command, time::Instant};
const C: i64 = 4096;
fn pw(x: i64, n: usize) -> i64 {
    x.pow(n as u32)
}
fn fac(n: usize) -> i64 {
    (1..=n as i64).product()
}
fn bin(n: i64, k: usize) -> i64 {
    (0..k).map(|i| n - i as i64).product::<i64>() / fac(k)
}
fn zi(x: i64) -> Z {
    Z::from(x)
}
fn sign(p: u32) -> i64 {
    1 - 2 * (p % 2) as i64
}
fn h(i: usize) -> i64 {
    sign((i & 5).count_ones())
}
type M = [[i64; 16]; 16];
fn m(g: impl Fn(usize, usize) -> i64) -> M {
    from_fn(|i| from_fn(|j| g(i, j)))
}
fn mul(a: &M, b: &M) -> M {
    m(|i, j| (0..16).map(|k| a[i][k] * b[k][j]).sum())
}
fn osc(i: usize, u: u8) -> Option<(u8, i64)> {
    let b = 1 << i.min(15 - i);
    if (u & b != 0) != (i < 8) {
        None
    } else {
        Some((
            u ^ b,
            sign((u & (b - 1)).count_ones()) * if i < 8 { -2 * h(i) } else { 1 },
        ))
    }
}
type Adr = (u8, u8, u8, u16);
type Key = (u8, u8, u16, u16, u8);
fn add<K: std::hash::Hash + Eq,H:std::hash::BuildHasher>(b: &mut Map<K,Z,H>, k: K, v: Z) {
    *b.entry(k).or_default() += v
}
fn pin(file: &str, sha: &str) -> Vec<u8> {
    let b = fs::read(file).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), sha);
    b
}
struct Act {
    spin: Vec<Vec<(u8, i64)>>,
    ext: Vec<Vec<(usize, i64)>>,
}
impl Act {
    fn new(a: M) -> Self {
        let mut spin = vec![vec![]; 256];
        for u in 0..=255u8 {
            let mut row = Map::new();
            for i in 0..16 {
                for j in 0..16 {
                    if a[j][i] == 0 {
                        continue;
                    }
                    if let Some((v, d)) = osc(15 - i, u) {
                        if let Some((w, e)) = osc(j, v) {
                            *row.entry(w).or_default() += -a[j][i] * h(i) * d * e;
                        }
                    }
                }
            }
            for (w, c) in row {
                if c != 0 {
                    spin[w as usize].push((u, c));
                }
            }
        }
        let ext = (0..16)
            .map(|i| {
                (0..16)
                    .filter_map(|j| {
                        if a[i][j] != 0 {
                            Some((j, a[i][j]))
                        } else {
                            None
                        }
                    })
                    .collect()
            })
            .collect();
        Self { spin, ext }
    }
}
fn lc(dx: usize, dy: usize, i: usize, j: usize, r: i64, c: i64, d: i64, q: i64) -> i64 {
    if i > dx || j > dy {
        return 0;
    }
    let mut total = 0;
    for n in 0..=(dx - i).min(dy - j) {
        total += bin(4 - r - j as i64, n)
            * pw(q, n)
            * bin(r - i as i64 - n as i64, dx - i - n)
            * pw(c, dx - i - n)
            * bin(4 - r - j as i64 - n as i64, dy - j - n)
            * pw(d, dy - j - n);
    }
    total * sign((dy + j) as u32)
}
fn main() {
    let ar: Vec<_> = std::env::args().collect();
    let pack = pin(
        &ar[1],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    assert_eq!(ar.len(),10);
    let det: Value = serde_json::from_slice(&pin(
        &ar[3],
        "526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b",
    ))
    .unwrap();
    let mut dd = zi(1);
    let rawdet: Vec<_> = det["literal_read"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| {
            let y = x[4].as_str().unwrap().parse::<Z>().unwrap();
            assert!(y > zi(0));
            dd = dd.lcm(&y);
            (
                (
                    x[0].as_u64().unwrap() as u8,
                    x[1].as_u64().unwrap() as u8,
                    x[2].as_u64().unwrap() as u16,
                    0,
                    0,
                ),
                x[3].as_str().unwrap().parse::<Z>().unwrap(),
                y,
            )
        })
        .collect();
    assert_eq!(rawdet.len(), 44);
    let base: Map<Key, Z> = rawdet
        .into_iter()
        .map(|(k, x, y)| {
            let (d, r) = dd.div_rem(&y);
            assert!(r.is_zero());
            (k, x * d)
        })
        .collect();
    let g: Vec<M> = (0..11)
        .map(|s| {
            m(|i, j| {
                let b = 72 + 2 * (1024 * s + 32 * i + j);
                i16::from_le_bytes([pack[b], pack[b + 1]]) as i64
            })
        })
        .collect();
    let op = |i, j| mul(&g[i], &g[j]);
    let zz = m(|_, _| 0);
    let mut axs = vec![(g[0], op(0, 7), m(|i, j| -op(0, 2)[i][j]), 0, 0)];
    for k in 2..=5 {
        for t in [-2, 2] {
            let a = m(|i, j| g[k][i][j] + t * g[k + 5][i][j]);
            let (u, v, c, d) = if k == 2 {
                (zz, zz, 1, t)
            } else {
                let (aa, b, dd, e) = (op(k, 7), op(7, k + 5), op(2, k), op(2, k + 5));
                (
                    m(|i, j| aa[i][j] - t * b[i][j]),
                    m(|i, j| dd[i][j] + t * e[i][j]),
                    0,
                    0,
                )
            };
            axs.push((a, u, v, c, d));
        }
    }
    let grid=pin(&ar[4],"ea7395f07527fb314176fa97357e9bb93dc195f4efb36f5e0e072e966173935f");
    let grid=std::str::from_utf8(&grid).unwrap().lines().map(|l|l.split('\t').map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>()).collect::<Vec<_>>();
    assert_eq!(grid.len(),216);
    control();
    let mut factors:[Z;5]=from_fn(|_|Z::zero());
    for (key,v) in &base { let i=key.0 as usize; factors[i]=factors[i].gcd(v); }
    let primitive=base.iter().map(|(key,v)| {
      let (p,rem)=v.div_rem(&factors[key.0 as usize]); assert!(rem.is_zero());
      (key,p.to_string().parse::<i64>().unwrap())
    }).collect::<Vec<_>>();
    let qs=axs.iter().map(|a|mul(&a.0,&a.0)[0][0]).collect::<Vec<_>>();
    let now=Instant::now();let id:usize=ar[5].parse().unwrap();let rt:u8=ar[6].parse().unwrap();
    assert!(rt<5);let (coord,declared_q,allow)=sparse_node(&ar[8],&ar[9],id);let w=&coord;
    if id<216 {assert_eq!(w,&grid[id][..9]);}
    let mix=|j|m(|r,c|axs.iter().zip(w).map(|(&(a,u,v,_,_),s)|s*match j{0=>a,1=>u,_=>v}[r][c]).sum());
    let a=mix(0);let (u,v)=(mix(1),mix(2));
    let c=axs.iter().zip(w).map(|(a,s)|a.3*s).sum::<i64>();
    let d=axs.iter().zip(w).map(|(a,s)|a.4*s).sum::<i64>();
    let q=w.iter().zip(&qs).map(|(s,q)|s*s*q).sum::<i64>();
    assert_eq!(mul(&a,&a)[0][0],q);assert_eq!(q,declared_q);
    let mut slots=roster(id,rt,allow,c,d,q);
    assert!([327,328,348,350].contains(&id) && allow[1]);
    if ar[2]!="-" {let g=typed(id,rt);slots.retain(|s|g.contains(&s.key(rt)));assert_eq!(slots.len(),g.len());}
    assert!(slots.len()>0);
    if ar[2]=="-" {println!("{}",json!({"node":id,"rt":rt,"q":q,"eligible_normals":allow,"leaves":slots.iter().map(|s|s.key(rt)).collect::<Vec<_>>() }));return;}
    let output=std::path::Path::new(&ar[7]);assert!(output.is_dir());
    let mut todo=vec![];
    for s in slots.iter().copied(){
      let p=output.join(s.name());if p.exists(){check_receipt(&p,id,rt,s);continue}
      todo.push(s);
    }
    if todo.is_empty(){println!("{}",json!({"node":id,"rt":rt,"q":q,"eligible_normals":allow,"receipts":slots.len(),"reused":true,"partial_normal":1}));return;}
    let (data,sd) = { assert_eq!(ar.len(),10); pin(
        &ar[2],
        "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796",
    );
    let z = Command::new("gzip").args(["-cd", &ar[2]]).output().unwrap();
    assert!(z.status.success());
    let mut seed = Map::<Adr, (Z, Z)>::new();
    let mut sd: [[Z;5];7]=from_fn(|_|from_fn(|_|zi(1)));
    let (_, v) = std::str::from_utf8(&z.stdout)
        .unwrap()
        .split_once("\"entries\":[[")
        .unwrap();
    for t in v.strip_suffix("]]}").unwrap().split("],[") {
        let (a, v) = t.split_once(",[").unwrap();
        let a: Vec<u8> = a.split(',').map(|x| x.parse().unwrap()).collect();
        if a[0] > 5 || (ar[5]=="0" && a[0]==6) {
            continue;
        }
        let (w, v) = v.split_once("],").unwrap();
        let m = w
            .split(',')
            .filter(|t| !t.is_empty())
            .fold(0u16, |m, t| m | (1 << t.parse::<u8>().unwrap()));
        assert_eq!(a[1] as u32+16-m.count_ones(),5+2*a[0] as u32);
        let (x, y) = v.split_once(',').unwrap();
        let x = x.parse::<Z>().unwrap();
        let y = y.parse::<Z>().unwrap();
        assert!(y > zi(0));
        sd[a[0] as usize][a[1] as usize]=sd[a[0] as usize][a[1] as usize].lcm(&y);
        assert!(seed.insert((a[0], a[1], a[2], m), (x, y)).is_none());
    }
    let data: Map<Adr, Z> = seed
        .into_iter()
        .map(|(k, (x, y))| {
            let (d,r)=sd[k.0 as usize][k.1 as usize].div_rem(&y);
            assert!(r.is_zero());
            (k, x * d)
        })
        .collect();
    eprintln!("retained source rows={}",data.len());
    (data,sd) };
    let khat=kh(&a,&axs,&qs);let rhs=right_bank(&a);let lr=transpose(&rhs);let ca=[Act::new(u),Act::new(v)];
    let mut det=Cloud::default();
    let mut meter=Meter{moves:0,peak:0,max_moves:80_000_000,res:0};
    for (&(rr,f,mo,_,_),val) in &primitive{
        if rr!=rt{continue}
        for (&mask,&amp) in &khat{
            let ids=(0..16).filter(|&x|mask>>x&1!=0).collect::<Vec<_>>();
            for ((ld,mi),sg) in alt(mo,&ids){
                assert_eq!(15+rt as usize-mi.count_ones()as usize,2*ld);
                add(&mut det,(f,mi),zi(*val)*(-2*amp*sg));
            }
        }
    }
    trim(&mut det);
    let raw:Vec<Vec<Cloud>>=(0..7).map(|k|(0..5).map(|r|data.iter().filter(|(s,_)|s.0==k&&s.1==r).map(|(s,x)|((s.2,s.3),x.clone())).collect()).collect()).collect();
    drop(data);let raw_keys=raw.iter().flatten().map(Cloud::len).sum::<usize>();
    let mut bra:Vec<_>=det.iter().collect();bra.sort_unstable_by_key(|p|*p.0);
    let mut backward_max=0;let mut band_max=0;let mut band_counts=[0usize;5];
    for b in (0..=4).rev(){
      let group=todo.iter().copied().filter(|s|s.h.min(4)==b).collect::<Vec<_>>();
      if group.is_empty(){continue}
      let mut sums=group.iter().map(|_|(zi(0),0usize,0usize,0usize)).collect::<Vec<_>>();
      let mut pending=vec![(0,bra.len())];let mut accepted_ranges=vec![];
      while let Some((lo,hi))=pending.pop(){
        let bank=roll_back(&bra[lo..hi],b,&rhs,raw_keys+det.len());
        let (bank,back_moves,back_peak)=match bank {
          Ok(y)=>y,Err(cap)=>{
            assert!(hi-lo>1,"detector singleton exceeds unchanged cap");
            eprintln!("detector stripe split {id}:{rt}:b{b}:{lo}..{hi}, {cap}");
            let m=lo+(hi-lo)/2;pending.push((m,hi));pending.push((lo,m));continue;
          }
        };
        backward_max=backward_max.max(back_moves);band_max=band_max.max(back_peak);
        if back_moves>=79_000_000 && hi-lo>1{
           let m=lo+(hi-lo)/2;pending.push((m,hi));pending.push((lo,m));continue;
        }
        let work=80_000_000-back_moves;
        let mut cache=Map::<(usize,usize,usize,usize),Cloud>::new();let mut cache_live=0;
        let mut subtotal=vec![];let mut reject=false;
        for s in group.iter().copied(){
          let input=&raw[s.k][s.r];let key=(s.k,s.r,s.i,s.j);
          let frozen=bank.len()+raw_keys+det.len();
          let res=frozen+cache_live;
          let attempt=if let Some(z)=cache.get(&key){
             tail(z,&lr,&bank,s.h,work,res)
          }else{
             compact(input,&ca,s.i,s.j,work,res).and_then(|(v,c,p)|{
               let z=tail(&v,&lr,&bank,s.h,work-c,res+v.len()).map(|(x,w,l)|(x,w+c,l.max(p)));
               if v.len()+cache_live<350_000 && v.len()+res<4_900_000{cache_live+=v.len();cache.insert(key,v);}
               z
             })
          };
          let y=match attempt{
             Ok((a,w,p))=>Ok((a,w,p,1)),
             Err(_)=>adaptive(input,&ca,s,&lr,&bank,work,frozen+cache_live),
          };
          match y{Ok(v)=>subtotal.push(v),Err(cap)=>{
            eprintln!("source singleton needs smaller detector stripe {id}:{rt}:b{b}:{lo}..{hi}: {s:?} {cap}");
            reject=true;break;
          }}
        }
        if reject{
           assert!(hi-lo>1,"source and detector singleton exceeds unchanged cap");
           let m=lo+(hi-lo)/2;pending.push((m,hi));pending.push((lo,m));continue;
        }
        for (v,(x,w,p,t)) in sums.iter_mut().zip(subtotal){v.0+=x;v.1+=w;v.2=v.2.max(p.max(back_peak));v.3+=t;}
        band_counts[b]+=1;accepted_ranges.push((lo,hi));
        eprintln!("finished detector stripe {id}:{rt}:b{b}:{lo}..{hi}, bank={} back_moves={back_moves}",bank.len());
      }
      accepted_ranges.sort_unstable();let mut next=0;for (l,r) in accepted_ranges{assert_eq!(l,next);next=r;}assert_eq!(next,bra.len());
      for (s,(dot_z,spent,peak,tiles)) in group.iter().zip(sums){
       let p=series(1,4,s.h)[s.n];
       let polar=zi(pw(-2,s.n));
       let num=dot_z*&factors[rt as usize]*lc(s.ax,s.ay,s.i,s.j,s.r as i64,c,d,q-c*d)*p.numer()*polar;
       let den:Z=&sd[s.k][s.r]*&dd*1024*p.denom()*pw(4,s.i+s.j)*fac(s.i)*fac(s.j);
       let x=num_rational::BigRational::new(num,den);
       let leaf=json!({"node":id,"q":q,"normal_slot":s.key(rt),"num":x.numer().to_string(),"den":x.denom().to_string(),"moves":spent,"tiles":tiles,"detector_bands":band_counts[b],"peak_live_upper":peak,"engine":"rolling stripes"});
       let pending=output.join(format!(".{}-{}",s.name(),std::process::id()));
       use std::io::Write;
       let mut f=fs::OpenOptions::new().write(true).create_new(true).open(&pending).unwrap();
       writeln!(f,"{}",leaf).unwrap();f.sync_all().unwrap();
       let dst=output.join(s.name());fs::hard_link(&pending,&dst).expect("exclusivity");fs::remove_file(&pending).unwrap();
      }
    }
    let summary=json!({"node":id,"rt":rt,"q":q,"eligible_normals":allow,"receipts":slots.len(),"partial_normal":1,"detector_bands":band_counts,"backward_max":backward_max,"backward_peak":band_max,"secs":now.elapsed().as_secs_f64(),"engine":"rolling stripes"});
    println!("{summary}");
}
type Cloud=Map<(u8,u16),Z,std::hash::BuildHasherDefault<Fast>>;
type Bank=Vec<Vec<(usize,u8,i64)>>;
fn trim(x:&mut Cloud){x.retain(|_,v|!v.is_zero())}
struct Meter{moves:usize,peak:usize,max_moves:usize,res:usize}
impl Meter{
 fn edge(&mut self)->Result<(),&'static str>{self.moves+=1;if self.moves>=self.max_moves{Err("moves")}else{Ok(())}}
 fn live(&mut self,n:usize)->Result<(),&'static str>{let n=n+self.res;self.peak=self.peak.max(n);if n>=5_000_000{Err("live keys")}else{Ok(())}}
}
fn transpose(b:&Bank)->Bank{
 let mut z=vec![vec![];256];for (u,q) in b.iter().enumerate(){for &(j,v,c) in q{z[v as usize].push((j,u as u8,c));}}z
}
fn right(x:&Cloud,b:&Bank,back:bool,down_only:bool,meter:&mut Meter)->Result<Cloud,&'static str>{
 let mut z=Cloud::default();
 for (&(u,m),v) in x {
  for &(j,u1,c) in &b[u as usize]{
   for down in [true,false]{
    if down_only && down!=back{continue}
    // Physical forward down adds to the dual exterior; the backward word removes.
    let physical_down=if back{down}else{!down};
    let bit=1u16<<if physical_down{j}else{15-j};
    if (m&bit!=0)==down {
     let m1=m^bit;let sg=sign((m&(bit-1)).count_ones())*if physical_down{1}else{h(j)};
     meter.edge()?;
     add(&mut z,(u1,m1),v*(c*sg*if physical_down{-1}else{1}));
     meter.live(z.len())?;
    }
   }
  }
 }
 trim(&mut z);Ok(z)
}
fn compact_forward(x:&Cloud,a:&Act,meter:&mut Meter)->Result<Cloud,&'static str>{
 let mut spin=vec![vec![];256];for (out,row) in a.spin.iter().enumerate(){for &(i,c) in row{spin[i as usize].push((out as u8,c));}}
 let mut z=Cloud::default();
 for (&(u,m),v) in x{
  for &(j,c) in &spin[u as usize]{meter.edge()?;add(&mut z,(j,m),v*c);meter.live(z.len())?;}
  for t in 0..16 {for &(o,c) in &a.ext[t]{
   if m>>o&1==0 {continue}
   if t==o {meter.edge()?;add(&mut z,(u,m),v*(4*c));}
   else if m>>t&1==0{
    let lo=t.min(o);let hi=t.max(o);
    let sg=sign((m&(((1u16<<hi)-1)^((1u16<<(lo+1))-1))).count_ones());
    meter.edge()?;add(&mut z,(u,m^(1<<t)^(1<<o)),v*(4*c*sg));
   }
   meter.live(z.len())?;
  }}
 }
 trim(&mut z);Ok(z)
}
fn dot(a:&Cloud,b:&Cloud)->Z{if a.len()>b.len(){return dot(b,a)} a.iter().filter_map(|(k,v)|b.get(k).map(|x|x*v)).sum()}
include!("../kernel.rs");
include!("../series.rs");
include!("../khat.rs");
fn right_masked(x:&Cloud,b:&Bank,ok:&Cloud,meter:&mut Meter)->Result<Cloud,&'static str>{
 let mut z=Cloud::default();
 for (&(u,m),v) in x {for &(j,u1,c) in &b[u as usize]{
  for down in [true,false] {
   let bit=1u16<<if down{j}else{15-j};
   if (m&bit!=0)==down{continue;}
   meter.edge()?;
   let key=(u1,m^bit);if !ok.contains_key(&key){continue;}
   let sg=sign((m&(bit-1)).count_ones())*if down{-1}else{h(j)};
   add(&mut z,key,v*(c*sg));meter.live(z.len())?;
  }
 }}
 trim(&mut z);Ok(z)
}
const GRIDS:[(&str,&str);4]=[
 (include_str!("../../n0.tsv"),"ea7395f07527fb314176fa97357e9bb93dc195f4efb36f5e0e072e966173935f"),
 (include_str!("../../n1.tsv"),"db9f4f595e8fcec17ee2233b88c143b149fcd00c50f85cf91a7455939d1c9964"),
 (include_str!("../../n2.tsv"),"fff1a27e86022f45bb8698765388014b82a6b067d07d793d0e8554bb5a6b31e5"),
 (include_str!("../../n3.tsv"),"36d1b3fc315e215cc2033be67b6544ae2403124b528f7f6174a29a01bfe5c9f5"),
];
fn eligibility(w:&[i64])->[bool;4]{
 from_fn(|n|{let (t,sha)=GRIDS[n];assert_eq!(format!("{:x}",Sha256::digest(t)),sha);
 t.lines().any(|l|l.split('\t').take(9).map(|x|x.parse::<i64>().unwrap()).eq(w.iter().copied()))})
}
#[derive(Clone,Copy,Debug)]struct Slot{n:usize,k:usize,h:usize,r:usize,i:usize,j:usize,ax:usize,ay:usize}
impl Slot{
 fn name(self)->String{format!("n{}-k{}-h{}-r{}-i{}-j{}.json",self.n,self.k,self.h,self.r,self.i,self.j)}
 fn key(self,rt:u8)->[usize;7]{[self.n,self.k,self.h,rt as usize,self.r,self.i,self.j]}
}
fn roster(id:usize,rt:u8,allow:[bool;4],c:i64,d:i64,q:i64)->Vec<Slot>{
 let mut out=vec![];
 for (n,admit) in allow.into_iter().enumerate(){if !admit{continue;}
  for k in 0..=6-n{if id==0&&n==0&&k==6{continue}
   for h in 0..=8-2*n{for r in 0..5{
    let twice=rt as i64-r as i64+2*k as i64+4+h as i64;
    if twice%2!=0{continue}
    let down=twice/2;let up=4+h as i64-down;
    let ax=6+k as i64-n as i64-down;let ay=6-k as i64-n as i64-up;
    if down<0||up<0||ax<0||ay<0||ax>r as i64||ay>4-r as i64{continue}
    let (ax,ay)=(ax as usize,ay as usize);
    assert_eq!(r as i64,rt as i64+ax as i64-ay as i64);
    for i in 0..=ax{for j in 0..=ay{
      if id==124&&(n,k,h,rt,r,i,j)==(0,2,6,0,2,2,0){continue}
      if lc(ax,ay,i,j,r as i64,c,d,q-c*d)!=0{out.push(Slot{n,k,h,r,i,j,ax,ay});}
    }}
   }}
  }
 }
 out
}
fn check_receipt(p:&std::path::Path,id:usize,rt:u8,s:Slot){
 let j:Value=serde_json::from_slice(&fs::read(p).unwrap()).unwrap();
 assert_eq!(j["node"],id);assert_eq!(j["normal_slot"],json!(s.key(rt)));
 assert!(j["den"].as_str().unwrap().parse::<Z>().unwrap()>zi(0));
}
fn compact(x:&Cloud,a:&[Act;2],i:usize,j:usize,cap:usize,res:usize)->Result<(Cloud,usize,usize),&'static str>{
 let mut m=Meter{moves:0,peak:res,max_moves:cap,res};
 let mut x=x.clone();
 for (i,steps) in [(1,j),(0,i)]{for _ in 0..steps{
  m.res=res+x.len();let y=compact_forward(&x,&a[i],&mut m)?;
  m.live(y.len())?;x=y;
 }}
 Ok((x,m.moves,m.peak))
}
fn tail(x:&Cloud,lr:&Bank,b:&Cloud,h:usize,cap:usize,res:usize)->Result<(Z,usize,usize),&'static str>{
 let mut m=Meter{moves:0,peak:res,max_moves:cap,res};
 let f=h.saturating_sub(4);if f==0{return Ok((dot(x,b),0,res))}
 let mut x=x.clone();
 for _ in 1..f{
  m.res=res+x.len();let y=right(&x,lr,false,false,&mut m)?;
  m.live(y.len())?;x=y;
 }
 m.res=res;m.live(x.len())?;
 let y=right_dot(&x,lr,b,&mut m)?;
 Ok((y,m.moves,m.peak))
}
#[derive(Default)]struct Fast(u64);
impl std::hash::Hasher for Fast {
 fn finish(&self)->u64{
  let x=self.0.wrapping_mul(0x9e3779b97f4a7c15);
  x^(x>>17)
 }
 fn write(&mut self,b:&[u8]){for &a in b{self.0=(self.0<<8)|a as u64;}}
 fn write_u8(&mut self,x:u8){self.0=(self.0<<8)|x as u64;}
 fn write_u16(&mut self,x:u16){self.0=(self.0<<16)|x as u64;}
}
fn sparse_node(p:&str,sha:&str,id:usize)->([i64;9],i64,[bool;4]){
 let b=pin(p,sha);
 let mut addresses=std::collections::HashSet::new();
 let mut ids=std::collections::HashSet::new();
 let mut answer=None;
 for line in std::str::from_utf8(&b).unwrap().lines(){
   let x=line.split('\t').map(|a|a.parse::<i64>().unwrap()).collect::<Vec<_>>();
   assert_eq!(x.len(),12);assert!(x[0]>=0);assert!(ids.insert(x[0]));let coord:[i64;9]=x[1..10].try_into().unwrap();
   assert!(addresses.insert(coord));assert!((1..16).contains(&x[11]));
   if id as i64==x[0]{answer=Some((coord,x[10],from_fn(|i|x[11]>>i&1!=0)));}
 }
 answer.expect("node absent from authenticated sparse roster")
}
fn right_dot(x:&Cloud,b:&Bank,ok:&Cloud,meter:&mut Meter)->Result<Z,&'static str>{
 let mut dot=zi(0);
 for (&(u,m),v) in x {for &(j,u1,c) in &b[u as usize]{
  for down in [true,false]{
   let bit=1u16<<if down{j}else{15-j};if (m&bit!=0)==down{continue;}
   meter.edge()?;
   if let Some(w)=ok.get(&(u1,m^bit)){
    let sg=sign((m&(bit-1)).count_ones())*if down{-1}else{h(j)};
    dot+=v*w*(c*sg);
   }
  }
 }}
 Ok(dot)
}
#[test]fn streamed_midpoint_exact(){
 let m=m(|i,j|if i==j{1}else if i==j^4{-2}else{0});
 let rhs=right_bank(&m);let fw=transpose(&rhs);
 let x:Cloud=[((12,33),zi(-2)),((179,45),zi(7)),((191,67),zi(1))].into_iter().collect();
 let mt=||Meter{moves:0,peak:0,max_moves:80_000_000,res:0};
 let y=right(&x,&fw,false,false,&mut mt()).unwrap();assert!(!y.is_empty());
 let test=right_dot(&x,&fw,&y,&mut mt()).unwrap();assert!(test>zi(0));
 assert_eq!(test,dot(&y,&y));
 assert_eq!(test,dot(&right_masked(&x,&fw,&y,&mut mt()).unwrap(),&y));
 let swapped:Cloud=y.iter().map(|(k,z)|(*k,-z)).collect();
 assert_eq!(right_dot(&x,&fw,&swapped,&mut mt()).unwrap(),-test);
}
fn roll_back(data:&[(&(u8,u16),&Z)],b:usize,rhs:&Bank,live:usize)->Result<(Cloud,usize,usize),&'static str>{
 let mut cur:Cloud=data.iter().map(|(k,v)|(**k,(*v).clone())).collect();
 let mut m=Meter{moves:0,peak:live+cur.len(),max_moves:80_000_000,res:live};
 for _ in 0..b{m.res=live+cur.len();let next=right(&cur,rhs,true,false,&mut m)?;m.live(next.len())?;cur=next;}
 Ok((cur,m.moves,m.peak))
}
fn adaptive(input:&Cloud,a:&[Act;2],s:Slot,lr:&Bank,bank:&Cloud,work:usize,res:usize)->Result<(Z,usize,usize,usize),&'static str>{
 let mut input:Vec<_>=input.iter().collect();input.sort_unstable_by_key(|q|*q.0);
 let mut ranges=vec![(0,input.len())];let(mut sum,mut attempts,mut cap,mut c)=(zi(0),0,0,0);
 while let Some((lo,hi))=ranges.pop(){
  let z:Cloud=input[lo..hi].iter().map(|(k,v)|(**k,(*v).clone())).collect();
  let ans=compact(&z,a,s.i,s.j,work,res+z.len()).and_then(|(f,w,p)|{
   tail(&f,lr,bank,s.h,work-w,res+f.len()+z.len()).map(|(x,m,l)|(x,m+w,l.max(p)))
  });
  match ans{
   Ok((x,m,l))=>{sum+=x;attempts+=m;cap=cap.max(l);c+=1;}
   Err(e)=>{if hi-lo<=1{return Err(e)}let mid=lo+(hi-lo)/2;ranges.push((mid,hi));ranges.push((lo,mid));}
  }
 }
 Ok((sum,attempts,cap,c))
}
#[test]fn stripes_linear(){
 let m=m(|i,j|if i==j{1}else if i==j^4{-2}else{0});
 let rhs=right_bank(&m);let fw=transpose(&rhs);
 let x:Cloud=[((12,33),zi(-2)),((179,45),zi(7)),((191,67),zi(1))].into_iter().collect();
 let mt=||Meter{moves:0,peak:0,max_moves:80_000_000,res:0};
 let y=right(&x,&fw,false,false,&mut mt()).unwrap();
 let mut pairs:Vec<_>=y.iter().collect();pairs.sort_unstable_by_key(|p|*p.0);
 let whole=roll_back(&pairs,1,&rhs,0).unwrap().0;
 let lhs:Z=pairs.chunks(3).map(|q|dot(&x,&roll_back(q,1,&rhs,0).unwrap().0)).sum();
 assert!(!lhs.is_zero());assert_eq!(lhs,dot(&x,&whole));
 let twice=right(&y,&fw,false,false,&mut mt()).unwrap();
 let s=Slot{n:0,k:0,h:6,r:0,i:0,j:0,ax:0,ay:0};let a=[Act::new(m),Act::new(m)];
 let got=adaptive(&x,&a,s,&fw,&twice,80_000_000,0).unwrap().0;assert!(!got.is_zero());assert_eq!(got,dot(&twice,&twice));
}
fn typed(id:usize,rt:u8)->std::collections::BTreeSet<[usize;7]>{
 let src=pin("normal1-typed.json","2adfb1d6a4fb1069cbb65e6d31bc18b7f912bfd72ed1b6a71884d0900180791f");
 let j:Value=serde_json::from_slice(&src).unwrap();let mut seen=std::collections::BTreeSet::new();
 for a in j["by_id"].as_array().unwrap(){
  if a[0].as_u64().unwrap()!=id as u64{continue;}
  let v=a[2].as_array().unwrap();assert_eq!(a[1].as_u64().unwrap() as usize,v.len());
  for z in v{
   let row:[usize;7]=z.as_array().unwrap().iter().map(|x|x.as_u64().unwrap() as usize).collect::<Vec<_>>().try_into().unwrap();
   assert_eq!(row[0],1);if row[3]==rt as usize{assert!(seen.insert(row));}
  }
 }
 seen
}
