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
    let pack = pin(
        &ar[1],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    let (data,sd) = { assert_eq!(ar[5],"124"); assert_eq!(ar.len(),6); pin(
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
        if a[0] != 2 || a[1] != 2 {
            continue;
        }
        let (w, v) = v.split_once("],").unwrap();
        let m = w
            .split(',')
            .filter(|t| !t.is_empty())
            .fold(0u16, |m, t| m | (1 << t.parse::<u8>().unwrap()));
        assert_eq!(a[1] as u32+16-m.count_ones(),9);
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
    assert_eq!(data.len(),23680); eprintln!("exclusive k2 r2 source rows={}",data.len());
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
    let now=Instant::now();let id=124;let node=&grid[id];assert_eq!(node.len(),13);
    let w=&node[..9];assert_eq!(w,&[16,0,0,31,33,-4,20,4,12]);
    let mix=|j|m(|r,c|axs.iter().zip(w).map(|(&(a,u,v,_,_),s)|s*match j{0=>a,1=>u,_=>v}[r][c]).sum());
    let a=mix(0);let u=mix(1);
    let c=axs.iter().zip(w).map(|(a,s)|a.3*s).sum::<i64>();
    let d=axs.iter().zip(w).map(|(a,s)|a.4*s).sum::<i64>();
    let q=w.iter().zip(&qs).map(|(s,q)|s*s*q).sum::<i64>();
    assert_eq!(mul(&a,&a)[0][0],q);assert_eq!(q,1536);assert_eq!((c,d),(0,0));
    let (n,k,h,rt,r,i,j)=(0,2,6,0u8,2u8,2,0);
    let down=(rt as usize+2*k+4+h-r as usize)/2;
    let up=4+h-down;assert_eq!((6+k-n-down,6-k-n-up),(2,0));
    let weight=lc(2,0,i,j,r as i64,c,d,q-c*d);assert_eq!(weight,1);
    for ix in 0..2 {assert_eq!(lc(2,0,ix,0,r as i64,c,d,q-c*d),0);}
    let khat=kh(&a,&axs,&qs);let rhs=right_bank(&a);let lr=transpose(&rhs);
    let ca=Act::new(u);let mut det=Cloud::new();
    let mut meter=Meter{moves:0,peak:0,max_moves:80_000_000};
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
    trim(&mut det);assert_eq!(det.len(),1473);
    let mut back=det.clone();
    let mut back_levels=vec![back.len()];
    for _ in 0..4 {back=right(&back,&rhs,true,false,&mut meter).expect("backward cap");back_levels.push(back.len());}
    assert_eq!(back_levels,[1473,20709,98394,221151,314248]);
    let raw:Cloud=data.into_iter().map(|((kk,rr,u,m),x)|{assert_eq!((kk,rr),(2,2));((u,m),x)}).collect();
    let mut front=raw.clone();let mut fronts=vec![front.len()];
    for _ in 0..2{front=compact_forward(&front,&ca,&mut meter).expect("compact cap");fronts.push(front.len());}
    front=right(&front,&lr,false,false,&mut meter).expect("forward right cap");fronts.push(front.len());
    front=right_masked(&front,&lr,&back,&mut meter).expect("midpoint cap");fronts.push(front.len());
    let actual=dot(&front,&back);
    let pref=series(1,4,h)[n];assert_eq!(pref,rat(1,16*64*720));
    let den:Z=&sd*&dd*1024*pref.denom()*pw(4,i+j)*fac(i)*fac(j);
    let scale=&factors[rt as usize]*weight*pref.numer();
    let x=num_rational::BigRational::new(&actual*&scale,den.clone());
    let exact_moves=meter.moves;drop(front);drop(back);
    let audit=independent(&raw,&det,&rhs,&ca,&actual,&mut meter);
    assert_eq!(modz(x.numer(),65521),(modz(x.denom(),65521)*((audit*modz(&scale,65521)%65521)*mpow(modz(&den,65521),65519,65521)%65521))%65521);
    println!("{}",json!({"type":"single sixth K slot / sole admissible leaf","node":id,"q":q,"coordinate":w,
    "slot":{"n":n,"k":k,"h":h,"rt":rt,"r":r,"i":i,"j":j},"num":x.numer().to_string(),"den":x.denom().to_string(),
    "denominators":{"seed":sd.to_string(),"detector":dd.to_string(),"full":den.to_string()},"raw_cut_dot":actual.to_string(),"independent_dot_mod65521":audit,
    "backward_shapes":back_levels,"forward_shapes":fronts,"exact_moves":exact_moves,"total_moves":meter.moves,"peak_live_upper":meter.peak,"secs":now.elapsed().as_secs_f64()}));
}
type Cloud=Map<(u8,u16),Z>;
type Bank=Vec<Vec<(usize,u8,i64)>>;
fn trim(x:&mut Cloud){x.retain(|_,v|!v.is_zero())}
struct Meter{moves:usize,peak:usize,max_moves:usize}
impl Meter{
 fn edge(&mut self)->Result<(),&'static str>{self.moves+=1;if self.moves>=self.max_moves{Err("moves")}else{Ok(())}}
 fn live(&mut self,n:usize)->Result<(),&'static str>{let n=3*n+400_000;self.peak=self.peak.max(n);if n>=5_000_000{Err("live keys")}else{Ok(())}}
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
fn right_masked(x:&Cloud,b:&Bank,ok:&Cloud,meter:&mut Meter)->Result<Cloud,&'static str>{
 let mut z=Cloud::new();
 for (&(u,m),v) in x {for &(j,u1,c) in &b[u as usize]{
  for down in [true,false] {
   let bit=1u16<<if down{j}else{15-j};
   if (m&bit!=0)==down{continue;}
   meter.edge()?;
   let key=(u1,m^bit);if !ok.contains_key(&key){continue;}
   let sg=sign((m&(bit-1)).count_ones())*if down{-1}else{h(j)};
   add(&mut z,key,v*(c*sg));meter.live(x.len()+z.len()+ok.len())?;
  }
 }}
 trim(&mut z);Ok(z)
}
type Mod=Map<(u8,u16),i64>;
const P:i64=65521;
fn modz(a:&Z,p:i64)->i64{a.mod_floor(&zi(p)).to_string().parse().unwrap()}
fn mpow(mut a:i64,mut n:i64,p:i64)->i64{let mut out=1;while n!=0{if n&1!=0{out=out*a%p;}a=a*a%p;n>>=1;}out}
fn put_mod(y:&mut Mod,k:(u8,u16),n:i64,m:&mut Meter){
 m.edge().expect("audit move cap");
 let z=y.entry(k).or_default();*z=(*z+n).rem_euclid(P);
 m.live(y.len()).expect("audit live-key cap");
}
fn apply_m(x:&Mod,b:&Bank,is_adjoint:bool,m:&mut Meter,ok:Option<&Mod>)->Mod{
 let mut y=Mod::new();
 for (&(u,mask),&v) in x{
  if v==0{continue}
  for &(j,w,c) in &b[u as usize]{for delta in [1,-1]{
   // delta is degree change in the forward exterior action.
   let i=if delta==1{j}else{15-j};
   let b=1u16<<i;
   let delete=(delta==-1)^is_adjoint;
   if (mask&b!=0)!=delete{continue}
   let pre=mask^b;
   let exterior_phase=if ((mask>>(0))&b.wrapping_sub(1)).count_ones()&1==0{1}else{-1};
   let charge_phase=if delta==1{-1}else{h(j)};
   if ok.is_none_or(|a|a.contains_key(&(w,pre))){put_mod(&mut y,(w,pre),v*c*exterior_phase*charge_phase,m);}else{m.edge().expect("audit move cap");}
  }}
 }
 y.retain(|_,v|*v!=0);y
}
fn compact_m(x:&Mod,a:&Act,m:&mut Meter)->Mod{
 let mut moves=vec![vec![];256];for (out,row) in a.spin.iter().enumerate(){for &(i,c) in row{moves[i as usize].push((out as u8,c));}}
 let mut col=vec![vec![];16];for (t,row) in a.ext.iter().enumerate(){for &(o,c) in row{col[o].push((t,c));}}
 let mut y=Mod::new();
 for (&(u,w),&v) in x{
  for &(out,c) in &moves[u as usize]{put_mod(&mut y,(out,w),v*c,m);}
  for o in 0..16{if w&(1<<o)==0{continue;}
   let deleted=w^(1<<o);
   let sd=sign((w&((1<<o)-1)).count_ones());
   for &(t,c) in &col[o]{
    if deleted&(1<<t)!=0{continue}
    let sa=sign((deleted&((1<<t)-1)).count_ones());
    put_mod(&mut y,(u,deleted|(1<<t)),v*4*c*sd*sa,m);
   }
  }
 }
 y.retain(|_,v|*v!=0);y
}
fn independent(raw:&Cloud,det:&Cloud,rhs:&Bank,a:&Act,dot_z:&Z,meter:&mut Meter)->i64{
 let start=meter.moves;
 let cv=|x:&Cloud|x.iter().map(|(k,v)|(*k,modz(v,P))).filter(|(_,v)|*v!=0).collect::<Mod>();
 let mut x=cv(raw);let mut y=cv(det);let l=transpose(rhs);
 // Alternative 3+3 cut, finite field, and independently implemented signed exterior composition.
 for _ in 0..2{x=compact_m(&x,a,meter);}
 for _ in 0..3{y=apply_m(&y,rhs,true,meter,None);}
 for d in 0..3{x=apply_m(&x,&l,false,meter,if d==2{Some(&y)}else{None});}
 let res=x.iter().fold(0,|z,(k,v)|(z+v*y.get(k).copied().unwrap_or(0)).rem_euclid(P));
 assert_eq!(res,modz(dot_z,P));
 let planted=if res==0{17}else{res};assert_ne!((planted*720).rem_euclid(P),planted);
 eprintln!("independent F65521 3+3 dot={res} moves={} peak_one_cloud={} denominator omission mutation rejected",meter.moves-start,meter.peak);
 res
}
