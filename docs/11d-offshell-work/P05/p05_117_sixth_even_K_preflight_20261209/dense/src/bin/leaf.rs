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
fn add<K: std::hash::Hash + Eq>(b: &mut Map<K, Z>, k: K, v: Z) {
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
    assert_eq!(ar[2],"-","dense checker is coefficient-blind"); assert_eq!(ar[5],"124"); assert_eq!(ar.len(),7); let source=addresses(&ar[6]);
    let pack = pin(
        &ar[1],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    let (data,sd) = if ar[2]=="-" {(Map::new(),zi(1))} else { assert_eq!(ar[5],"0"); assert_eq!(ar.len(),6); pin(
        &ar[2],
        "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796",
    );
    let z = Command::new("gzip").args(["-cd", &ar[2]]).output().unwrap();
    assert!(z.status.success());
    let mut seed = Map::<Adr, (Z, Z)>::new();
    let mut sd = zi(1);
    let (_, v) = std::str::from_utf8(&z.stdout)
        .unwrap()
        .split_once("\"entries\":[[")
        .unwrap();
    for t in v.strip_suffix("]]}").unwrap().split("],[") {
        let (a, v) = t.split_once(",[").unwrap();
        let a: Vec<u8> = a.split(',').map(|x| x.parse().unwrap()).collect();
        if a[0] != 6 {
            continue;
        }
        let (w, v) = v.split_once("],").unwrap();
        let m = w
            .split(',')
            .filter(|t| !t.is_empty())
            .fold(0u16, |m, t| m | (1 << t.parse::<u8>().unwrap()));
        assert_eq!(a[1] as u32+16-m.count_ones(),17);
        let (x, y) = v.split_once(',').unwrap();
        let x = x.parse::<Z>().unwrap();
        let y = y.parse::<Z>().unwrap();
        assert!(y > zi(0));
        sd = sd.lcm(&y);
        assert!(seed.insert((a[0], a[1], a[2], m), (x, y)).is_none());
    }
    let data: Map<Adr, Z> = seed
        .into_iter()
        .map(|(k, (x, y))| {
            let (d, r) = sd.div_rem(&y);
            assert!(r.is_zero());
            (k, x * d)
        })
        .collect();
    assert!(!data.is_empty()); eprintln!("exclusive k6 source rows={}",data.len());
    (data,sd) };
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
    for id in ar[5..6].iter().map(|i|i.parse::<usize>().unwrap()){
        let now=Instant::now();let w=&grid[id][..9];
        let mix=|j|m(|r,c|axs.iter().zip(w).map(|(&(a,u,v,_,_),s)|s*match j{0=>a,1=>u,_=>v}[r][c]).sum());
        let a=mix(0);let (u,v)=(mix(1),mix(2));
        let c=axs.iter().zip(w).map(|(a,s)|a.3*s).sum::<i64>();
        let d=axs.iter().zip(w).map(|(a,s)|a.4*s).sum::<i64>();
        let q=w.iter().zip(&qs).map(|(s,q)|s*s*q).sum::<i64>();
        assert_eq!(mul(&a,&a)[0][0],q);assert_ne!(q,0);
        let khat=kh(&a,&axs,&qs);
        let rhs=right_bank(&a);let lr=transpose(&rhs);
        synthetic(&rhs, &lr, id==0);
        let ac=[Act::new(u),Act::new(v)];
        if id==0 && ar[2]=="-" {generic_control(&rhs,&lr,&ac);}
        let mut sums=std::collections::BTreeMap::<(usize,usize,usize),num_rational::BigRational>::new();
        let mut output=vec![];let mut passed=true;
        for rt in 0..5u8{
            let mut meter=Meter{moves:0,peak:0,max_moves:if ar[2]=="-"{80_000_000}else{300_000_000}};
            let mut det=Cloud::new();
            for (&(r,u,mo,_,_),val) in &primitive{
                if r!=rt{continue}
                for (&mask,&n) in &khat{
                    let ids=(0..16).filter(|&j|mask>>j&1!=0).collect::<Vec<_>>();
                    for ((ld,mi),sg) in alt(mo,&ids){
                        assert_eq!(15+rt as usize-mi.count_ones()as usize,2*ld);
                        if ar[2]!="-"&&ld!=4{continue}
                        add(&mut det,(u,mi),zi(*val)*(-2*n*sg));
                    }
                }
            }
            trim(&mut det);
            let mut back=vec![det];
            for h in 0..4{
                match right(&back[h],&rhs,true,ar[2]!="-",&mut meter){
                    Ok(x)=>back.push(x),
                    Err(msg)=>{output.push(json!({"rt":rt,"back_depth":h+1,"cap":msg,"moves":meter.moves,"peak":meter.peak}));passed=false;break;}
                }
            }
            if !passed {break}
            let bsize=back.iter().map(Cloud::len).collect::<Vec<_>>();
            if rt!=0 { break; }
            let support_ok=price_front(rt,&source,&back,&lr,&ac,c,d,q,&mut meter);
            if !support_ok { passed=false; }
            if id==0 {
              let (moves,live)=pilot_bound(rt,&lr,&ac[0]);
              eprintln!("e0 k6 forward structural upper rt={rt} moves={moves} keys={live}, measured backward={}",meter.moves);
              assert!(moves+meter.moves<300_000_000 && live<5_000_000);
            }
            if ar[2]!="-" {
                let n=0;let k=6;
                for r in rt..5 {
                    let ax=(r-rt) as usize;
                    let h=8-ax;let b=h.min(4);let fl=h-b;
                    let raw: Cloud=data.iter().filter(|(&(_,sr,_,_),_)|sr==r).map(|(&(_,_,u,m),x)|((u,m),x.clone())).collect();
                    let mut compact=raw;
                    for i in 0..=ax {
                        let weight=lc(ax,0,i,0,r as i64,c,d,q-c*d);
                        if weight!=0 {
                            let mut fr=compact.clone();for _ in 0..fl{fr=right(&fr,&lr,false,true,&mut meter).expect("physical cap; no seal");}
                            let prod=dot(&fr,&back[b]);
                            let pref=series(1,4,h)[n];
                            let den=&sd*&dd*1024*pref.denom()*pw(4,i)*fac(i);
                            let x=num_rational::BigRational::new(prod*&factors[rt as usize]*weight*pref.numer(),den);
                            *sums.entry((n,k,h)).or_default()+=x;
                        }
                        if i<ax{compact=compact_forward(&compact,&ac[0],&mut meter).expect("physical cap; no seal");}
                    }
                }
            }
            output.push(json!({"rt":rt,"back_sizes":bsize,"moves":meter.moves,"peak":meter.peak}));
        }
        println!("{}",json!({"node":id,"q":q,"passed":passed,"mode":if ar[2]=="-"{"exact seedless backward cut"}else{"exact k6/n0 only"},"partitions":output,"bins":sums.into_iter().map(|((n,k,h),x)|json!([n,k,h,x.numer().to_string(),x.denom().to_string()])).collect::<Vec<_>>(),"secs":now.elapsed().as_secs_f64()}));
        if !passed{std::process::exit(3)}
    }
}
type Cloud=Map<(u8,u16),Z>;
type Bank=Vec<Vec<(usize,u8,i64)>>;
fn trim(x:&mut Cloud){x.retain(|_,v|!v.is_zero())}
struct Meter{moves:usize,peak:usize,max_moves:usize}
impl Meter{
 fn edge(&mut self)->Result<(),&'static str>{self.moves+=1;if self.moves>=self.max_moves{Err("moves")}else{Ok(())}}
 fn live(&mut self,n:usize)->Result<(),&'static str>{self.peak=self.peak.max(n);if n>=5_000_000{Err("live keys")}else{Ok(())}}
}
fn transpose(b:&Bank)->Bank{
 let mut z=vec![vec![];256];for (u,q) in b.iter().enumerate(){for &(j,v,c) in q{z[v as usize].push((j,u as u8,c));}}z
}
fn right(x:&Cloud,b:&Bank,back:bool,down_only:bool,meter:&mut Meter)->Result<Cloud,&'static str>{
 let mut z=Cloud::new();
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
 let mut z=Cloud::new();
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
fn synthetic(b:&Bank,bt:&Bank,deep:bool){
 let mut x=Cloud::new();
 for u in [0u8,9,25,192,255]{
  for m in [0u16,1,1024,16384,65535]{x.insert((u,m),zi(1+u as i64+m as i64));}
 }
 let mut meter=Meter{moves:0,peak:0,max_moves:20_000_000};
 let mut edges=0;
 for (&(u,m),val) in &x{
  for &(j,v,c) in &bt[u as usize]{for remove in [false,true]{
   let idx=if remove{15-j}else{j};
   let mut iw:Vec<_>=(0..16).filter(|i|m>>i&1!=0).collect();
   let loc=iw.binary_search(&idx);
   let sign=match (loc,remove){
     (Ok(p),true)=>{iw.remove(p);(-1i64).pow(p as u32)*h(j)},
     (Err(p),false)=>{iw.insert(p,idx);-(-1i64).pow(p as u32)},
     _=>continue,
   };
   let m1=iw.into_iter().fold(0u16,|a,i|a|1<<i);
   let v1=Cloud::from([((v,m1),zi(1))]);
   let src=Cloud::from([((u,m),val.clone())]);
   let fwd=right(&src,bt,false,false,&mut meter).unwrap();
   let back=right(&v1,b,true,false,&mut meter).unwrap();
   assert_eq!(dot(&fwd,&v1),dot(&src,&back));
   assert_eq!(dot(&fwd,&v1),val*(c*sign));edges+=1;
  }}
 }
 assert!(edges>0);eprintln!("signed literal wedge/transpose edge checks={edges}");
 if !deep{return;}
 // Realistic toy right word with a nonzero eighth coefficient, independent of native sparsity.
 let toy:Bank=(0..256).map(|u|if u==0{(0..8).map(|j|(j,0,1)).collect()}else{vec![]}).collect();
 let source=Cloud::from([((0,0),zi(3))]);let endpoint=Cloud::from([((0,255),zi(5))]);
 let mut y=source.clone();let mut z=endpoint.clone();
 for _ in 0..4 { y=right(&y,&toy,false,true,&mut meter).unwrap(); z=right(&z,&toy,true,true,&mut meter).unwrap(); }
 // Repeated odd exterior operator by itself nilpotent, control must cancel rather than use unsigned paths.
 assert!(dot(&y,&z).is_zero());
 // On the same signed native axes compare uncut and half cut h=8 with all actual right rails.
 let src=Cloud::from([((192,1),zi(3)),((1,2),zi(5))]);
 let mut front=src.clone();for _ in 0..4{front=right(&front,bt,false,false,&mut meter).unwrap();}
 let mut whole=front.clone();for _ in 0..4{whole=right(&whole,bt,false,false,&mut meter).unwrap();}
 let dst=whole.iter().take(2).map(|(k,_)|(*k,zi(1))).collect::<Cloud>();
 if !dst.is_empty(){
  let mut back=dst.clone();for _ in 0..4{back=right(&back,b,true,false,&mut meter).unwrap();}
  assert_eq!(dot(&front,&back),dot(&whole,&dst));
  let mut mutated=back.clone();
  for v in mutated.values_mut(){*v=-v.clone()}
  let d=dot(&whole,&dst);if !d.is_zero(){assert_ne!(dot(&front,&mutated),d);}
 }
}
fn pilot_bound(rt:u8,lr:&Bank,a:&Act)->(usize,usize){
 let mut spin=[0usize;256];for row in &a.spin{for &(i,_)in row{spin[i as usize]+=1;}}
 let mut ext=[0usize;16];for row in &a.ext{for &(i,_)in row{ext[i]+=1;}}
 let fm=lr.iter().map(Vec::len).max().unwrap();
 let mut moves=0;let mut live=0;
 for r in rt.max(1)..=4{
  let pop=r as usize-1;
  let roots=(r-rt) as usize;
  let mut states=256*bin(16,pop) as usize;
  let cm=spin.into_iter().max().unwrap()+pop*ext.into_iter().max().unwrap();
  moves+=roots*states*cm;
  // At e0 c=0; with ay=0, lc is nonzero only for i=ax.
  for j in 0..(4-roots.min(4)){
    moves+=states*fm;live=live.max(states);
    states=(states*fm).min(256*bin(16,pop+j+1) as usize);
  }
  live=live.max(states);
 }
 (moves,live)
}
// Fully general signed split kernel. Not enabled for physical sources by this binary.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
struct Slot{n:usize,k:usize,h:usize,r:u8,rt:u8,ax:usize,ay:usize}
fn slot(n:usize,k:usize,h:usize,r:u8,rt:u8)->Option<Slot>{
 if n>4 || k+n>6 || h>8-2*n{return None}
 let twice=rt as i64-r as i64+2*k as i64+4+h as i64;
 if twice%2!=0{return None}
 let down=twice/2;let up=4+h as i64-down;
 let ax=6+k as i64-n as i64-down;let ay=6-k as i64-n as i64-up;
 if down<0||up<0||ax<0||ay<0||ax>r as i64||ay>4-r as i64{return None}
 assert_eq!(r as i64,rt as i64+ax-ay);
 Some(Slot{n,k,h,r,rt,ax:ax as usize,ay:ay as usize})
}
fn slot_eval(src:&Cloud, back:&[Cloud], lr:&Bank, a:&[Act;2], q:i64,c:i64,d:i64,x:Slot,meter:&mut Meter)->Result<num_rational::BigRational,&'static str>{
 let mut total=num_rational::BigRational::from_integer(zi(0));
 let b=x.h.min(4);let f=x.h-b;let pref=series(1,4,x.h)[x.n];
 let mut y=src.clone();
 for j in 0..=x.ay{
  let mut compact=y.clone();
  for i in 0..=x.ax{
   let w=lc(x.ax,x.ay,i,j,x.r as i64,c,d,q-c*d);
   if w!=0 {
    let mut fr=compact.clone();for _ in 0..f{fr=right(&fr,lr,false,false,meter)?;}
    let prod=dot(&fr,&back[b]);
    total+=num_rational::BigRational::new(prod*w*pw(q,x.n)*pref.numer(),zi(pref.denom()*pw(4,i+j)*fac(i)*fac(j)));
   }
   if i<x.ax{compact=compact_forward(&compact,&a[0],meter)?;}
  }
  if j<x.ay{y=compact_forward(&y,&a[1],meter)?;}
 }
 Ok(total)
}
fn generic_control(rhs:&Bank,lr:&Bank,ac:&[Act;2]){
 let mut slots=0;
 for rt in 0..5{for r in 0..5{for n in 0..=4{for k in 0..=6{for h in 0..=8{
  if let Some(x)=slot(n,k,h,r,rt){
   slots+=1;
   if k==6{assert_eq!(n,0);assert_eq!((x.ax,x.ay),(r as usize-rt as usize,0));assert_eq!(h,8-x.ax);}
  }
 }}}}}
 let src=Cloud::from([((192,1),zi(3)),((1,2),zi(5))]);let mut meter=Meter{moves:0,peak:0,max_moves:20_000_000};
 let mut whole=src.clone();for _ in 0..8{whole=right(&whole,lr,false,false,&mut meter).unwrap();}
 let end=whole.iter().map(|(k,v)|(*k,v.clone())).collect::<Cloud>();
 let mut back=vec![end.clone()];for b in 0..4{back.push(right(&back[b],rhs,true,false,&mut meter).unwrap());}
 let p=series(1,4,8)[0];let a=dot(&end,&whole);assert!(!a.is_zero());
 let expected=num_rational::BigRational::new(a*p.numer(),zi(*p.denom()));
 assert_eq!(slot_eval(&src,&back,lr,ac,1,0,0,slot(0,6,8,2,2).unwrap(),&mut meter).unwrap(),expected);
 eprintln!("general split slots {slots}; nonzero h8 exact cut versus unsplit PASS");
}
type Set=std::collections::HashSet<(u8,u16)>;
fn addresses(file:&str)->Vec<Vec<Set>>{
 use std::io::{Read,BufReader};
 use std::process::Stdio;
 pin(file,"8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796");
 let mut child=Command::new("gzip").args(["-dc",file]).stdout(Stdio::piped()).spawn().unwrap();
 let mut reader=BufReader::new(child.stdout.take().unwrap());
 let mut col=[0usize;3];let (mut mask,mut v,mut at,mut phase)=(0u16,0usize,0usize,0usize);
 let mut src:Vec<Vec<Set>>=(0..7).map(|_|(0..5).map(|_|Set::new()).collect()).collect();
 let mut total=0usize;let mut marker=0usize;
 for ch in reader.by_ref().bytes(){let b=ch.unwrap();
  if phase==0 {
   let needle=b"\"entries\":[[";if b==needle[marker]{marker+=1;if marker==needle.len(){phase=1;}}
   else{marker=usize::from(b==needle[0]);}
  }else if phase==1 {
   match b{b'0'..=b'9'=>v=v*10+usize::from(b-b'0'),b','=>{assert!(at<3);col[at]=v;v=0;at+=1},b'['=>{assert_eq!(at,3);phase=2;},_=>panic!("address syntax {b}")}
  }else if phase==2{
   match b{b'0'..=b'9'=>{v=v*10+usize::from(b-b'0');at=4;},b','=>{assert!(at==4 && v<16&&mask&(1<<v)==0);mask|=1<<v;v=0;at=3;},b']'=>{
    if at==4{assert!(v<16&&mask&(1<<v)==0);mask|=1<<v;}
    let [k,r,u]=col;assert!(u<256&&r<=4);assert_eq!(r+16-mask.count_ones() as usize,5+2*k);
    if k<=6{assert!(src[k][r].insert((u as u8,mask)));}
    total+=1;phase=3;
   },_=>panic!("mask syntax {b}")}
  }else if phase==3{
   // Drop both coefficients without tokenizing, storing, or performing arithmetic.
   if b==b']'{phase=4;}
  }else if phase==4{
   if b==b'['{(mask,v,at,phase)=(0,0,0,1);}
   else if b==b']'{phase=5;}
   else{assert_eq!(b,b',');}
  }
 }
 assert!(child.wait().unwrap().success());assert_eq!(phase,5);assert_eq!(total,216712);
 let mut sha=Sha256::new();
 for (k,rs) in src.iter().enumerate(){for (r,p) in rs.iter().enumerate(){let mut kk=p.iter().copied().collect::<Vec<_>>();kk.sort_unstable();
 for (u,m) in kk{sha.update([k as u8,r as u8,u]);sha.update(m.to_le_bytes());}
 }}
 println!("{}",json!({"type":"source-addresses","bytes_format":"u8 k,r,u,LE u16 mask","rows":src.iter().map(|v|v.iter().map(Set::len).collect::<Vec<_>>()).collect::<Vec<_>>(),"sha":format!("{:x}",sha.finalize()),"physical_rows_accessed":0}));
 src
}
fn cbank(a:&Act)->(Vec<Vec<u8>>,Vec<Vec<usize>>){
 let mut s=vec![vec![];256];for (j,b) in a.spin.iter().enumerate(){for &(i,_)in b{s[i as usize].push(j as u8);}}
 let mut e=vec![vec![];16];for (t,b) in a.ext.iter().enumerate(){for &(o,_)in b{e[o].push(t);}}
 (s,e)
}
fn sp_comp(x:&Set,a:&(Vec<Vec<u8>>,Vec<Vec<usize>>),m:&mut Meter,fixed:usize)->Result<Set,&'static str>{
 let mut z=Set::new();
 for &(u,mask) in x{
  for &v in &a.0[u as usize]{m.edge()?;z.insert((v,mask));m.live(fixed+z.len())?;}
  for o in 0..16{if mask&(1<<o)==0{continue}for &t in &a.1[o]{
   if o==t||mask&(1<<t)==0{m.edge()?;z.insert((u,mask^(1<<t)^(1<<o)));m.live(fixed+z.len())?;}
  }}
 }
 Ok(z)
}
fn sp_right(x:&Set,bank:&Bank,m:&mut Meter,fixed:usize, accept:Option<&Cloud>)->Result<Set,&'static str>{
 let mut z=Set::new();
 for &(u,mask) in x{
  for &(j,v,_) in &bank[u as usize]{for bit in [1u16<<j,1u16<<(15-j)]{
   // Distinguished by index, not by the value of bit (the two index sets can overlap across rails).
   let insert=bit==1u16<<j;
   if (mask&bit==0)!=insert{continue}
   m.edge()?;let y=(v,mask^bit);
   if accept.is_none_or(|b|b.contains_key(&y)){z.insert(y);m.live(fixed+z.len())?;}
  }}
 }
 Ok(z)
}
fn price_front(rt:u8,src:&[Vec<Set>],back:&[Cloud],bank:&Bank,a:&[Act;2],c:i64,d:i64,q:i64,m:&mut Meter)->bool{
 let aa=[cbank(&a[0]),cbank(&a[1])];
 let frozen=back.iter().map(Cloud::len).sum::<usize>();
 for n in 0..=4{for k in 0..=6{for h in 0..=8{
  if (n,k,h)!=(0,2,6){continue;}
  let start=m.moves;let mut hits=0;let mut pass=0;let mut peak=0;
  let b=h.min(4);let f=h-b;
  for r in 0..5u8{
   let Some(x)=slot(n,k,h,r,rt) else{continue};
   for j in 0..=x.ay{for i in 0..=x.ax{
    if lc(x.ax,x.ay,i,j,r as i64,c,d,q-c*d)==0{continue}
    let bra=&back[b];let anchor=&src[k][r as usize];if anchor.is_empty(){continue}
    let z=(||{
      let mut fr=anchor.clone();
      for ai in (0..2).rev(){for _ in 0..[i,j][ai]{fr=sp_comp(&fr,&aa[ai],m,frozen+fr.len())?;peak=peak.max(fr.len());}}
      for depth in 0..f{fr=sp_right(&fr,bank,m,frozen+fr.len(),if depth+1==f{Some(bra)}else{None})?;peak=peak.max(fr.len());}
      if f==0{hits+=fr.iter().filter(|y|bra.contains_key(y)).count();}else{hits+=fr.len();}
      Ok::<(),&'static str>(())
    })();
    if let Err(cap)=z{
     println!("{}",json!({"type":"forward-cap","n":n,"k":k,"h":h,"rt":rt,"r":r,"lambda":[i,j],"first_unfinished_leaf":true,"cap":cap,"rt_moves":m.moves,"slot_moves":m.moves-start,"midpoint_hits_before_cap":hits,"frozen_keys":frozen,"peak_all_live":m.peak}));
     return false
    }
    pass+=1;
   }}
  }
  if pass!=0{println!("{}",json!({"type":"slot","n":n,"k":k,"h":h,"rt":rt,"leaves":pass,"midpoint_hit_upper":hits,"moves":m.moves-start,"front_peak_upper":peak,"frozen_keys":frozen}));}
 }}}
 true
}
#[test]
fn planted_signed_support(){
 let spin=m(|i,j|if i==j{sign(i as u32)}else if i==(j^4){2}else{0});
 let a=Act::new(spin);let ab=cbank(&a);let br=right_bank(&spin);let b=transpose(&br);
 let x=Cloud::from([((192,33),zi(3)),((12,65),zi(-4)),((21,128),zi(5))]);
 let xs=Set::from_iter(x.keys().copied());
 let mt=||Meter{moves:0,peak:0,max_moves:1_000_000};
 let y=compact_forward(&x,&a,&mut mt()).unwrap();
 let ys=sp_comp(&xs,&ab,&mut mt(),0).unwrap();
 assert!(!y.is_empty());assert!(y.keys().all(|k|ys.contains(k)));
 let exact=right(&y,&b,false,false,&mut mt()).unwrap();
 assert!(!exact.is_empty());
 let mut accept=Cloud::new();let mut sorted=exact.keys().copied().collect::<Vec<_>>();sorted.sort_unstable();
 let first=sorted[0];let last=*sorted.last().unwrap();
 accept.insert(first,zi(1));accept.insert(last,zi(1));
 let raw=sp_right(&ys,&b,&mut mt(),0,Some(&accept)).unwrap();
 assert!(raw.contains(&first)&&raw.contains(&last));assert_eq!(raw.len(),2);
 let omitted=Cloud::from([(last,zi(1))]);let mutation=sp_right(&ys,&b,&mut mt(),0,Some(&omitted)).unwrap();
 assert!(!mutation.contains(&first));assert_ne!(raw,mutation);
}
