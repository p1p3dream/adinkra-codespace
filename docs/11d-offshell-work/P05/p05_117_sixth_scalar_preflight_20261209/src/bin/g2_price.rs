use num_bigint::BigInt as Z;
use num_integer::Integer;
use num_traits::Zero;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{array::from_fn, collections::HashMap, fs, process::Command, time::Instant};

use num_traits::ToPrimitive;
use std::hash::{Hasher,BuildHasherDefault};
#[derive(Default)] struct H(u64);
impl Hasher for H{#[inline] fn finish(&self)->u64{self.0} #[inline] fn write(&mut self,b:&[u8]){for v in b {self.write_u8(*v)}} #[inline] fn write_u64(&mut self,x:u64){self.0=(self.0.rotate_left(7)^x).wrapping_mul(0x517cc1b727220a95)} #[inline] fn write_u8(&mut self,x:u8){self.write_u64(x as u64)} #[inline] fn write_u16(&mut self,x:u16){self.write_u64(x as u64)} #[inline] fn write_usize(&mut self,x:usize){self.write_u64(x as u64)}}
type Map<K,V>=HashMap<K,V,BuildHasherDefault<H>>;
#[derive(Clone,Copy,Default,PartialEq,Eq)] struct Pair(i128,i128);
impl Pair{#[inline] fn ax(&mut self,o:Self,c:i64){self.0+=o.0*(c as i128);self.1+=o.1*(c as i128);} fn to_z(self)->Z { Z::from(self.0)+(Z::from(self.1)<<60usize) } }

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
            let mut row = Map::default();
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

#[derive(Default)] struct Cache {nz:Map<u64,Pair>, zero:std::collections::HashSet<u64,BuildHasherDefault<H>>}
impl Cache{
 fn len(&self)->usize{self.nz.len()+self.zero.len()}
 fn get(&self,k:u64)->Option<Pair>{if self.zero.contains(&k){Some(Pair::default())}else{self.nz.get(&k).copied()}}
 fn put(&mut self,k:u64,v:Pair){if v==Pair::default(){if self.zero.len()>5000000{self.zero.clear();}self.zero.insert(k);}else{if self.nz.len()>1500000{self.nz.clear();}self.nz.insert(k,v);}}
}
fn read(
    k: Adr,
    i: usize,
    j: usize,
    ac: &[Act; 2],
    cache: &mut Cache,
    reach: &CartanReach,
    data: &Map<Adr, Pair>,
) -> Pair {
    if !reach.could_be_nonzero(k,i,j){return Pair::default();}
    if i + j == 0 {
        return data.get(&k).cloned().unwrap_or_default();
    }
    let ck=((((u64::from(k.0)*5+u64::from(k.1))*256+u64::from(k.2))*65536+u64::from(k.3))*5+(i as u64))*5+j as u64; if let Some(a) = cache.get(ck) {
        return a.clone();
    }
    let (n, r, u, m) = k;
    let (a, y, z) = if i > 0 { (0, i - 1, j) } else { (1, 0, j - 1) };
    let mut total = Pair::default();
    for &(v, c) in &ac[a].spin[u as usize] {
        total.ax(read((n,r,v,m),y,z,ac,cache,reach,data),c);
    }
    for t in 0..16 {
        if m >> t & 1 == 0 {
            continue;
        }
        for &(o, c) in &ac[a].ext[t] {
            if t == o {
                total.ax(read(k,y,z,ac,cache,reach,data),4*c);
            } else if m >> o & 1 == 0 {
                let lo = t.min(o);
                let hi = t.max(o);
                let sg = sign((m & (((1u16 << hi) - 1) ^ ((1u16 << (lo + 1)) - 1))).count_ones());
                total.ax(read((n,r,u,m^(1<<t)^(1<<o)),y,z,ac,cache,reach,data),4*c*sg);
            }
        }
    }
    cache.put(ck,total);
    total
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
    let producer=fs::read(if cfg!(target_os="linux"){std::path::PathBuf::from("/proc/self/exe")}else{std::env::current_exe().unwrap()}).unwrap(); let producer_sha=format!("{:x}",Sha256::digest(&producer));
    let order=ar[4].parse::<usize>().unwrap(); assert!([3,5,6].contains(&order)); let depth=2*order; let sel:Vec<usize>=ar[6].split(':').map(|s|s.parse().unwrap()).collect();assert!(sel.len()==3);let(selected,part,parts)=(sel[0],sel[1],sel[2]);assert!(selected<5&&part<parts&&parts<=16);
    let pack = pin(
        &ar[1],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    pin(
        &ar[2],
        "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796",
    );
    let z = Command::new("gzip").args(["-cd", &ar[2]]).output().unwrap();
    assert!(z.status.success());
    let mut seed = Map::<Adr, (Z, Z)>::default();
    let mut sd = zi(1);
    let (_, v) = std::str::from_utf8(&z.stdout)
        .unwrap()
        .split_once("\"entries\":[[")
        .unwrap();
    for t in v.strip_suffix("]]}").unwrap().split("],[") {
        let (a, v) = t.split_once(",[").unwrap();
        let a: Vec<u8> = a.split(',').map(|x| x.parse().unwrap()).collect();
        if a[0] as usize > order {
            continue;
        }
        let (w, v) = v.split_once("],").unwrap();
        let m = w
            .split(',')
            .filter(|t| !t.is_empty())
            .fold(0u16, |m, t| m | (1 << t.parse::<u8>().unwrap()));
        let (x, y) = ("1","1");let _=v;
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
    let det: Value = serde_json::from_slice(&pin(
        &ar[3],
        "4696b6beaceff33abf7d5e3152b585fda3e36a62a1d5774dfb022cc21352f058",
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
    assert_eq!(rawdet.len(), 6314);
    let base: Map<Key, Z> = rawdet
        .into_iter()
        .map(|(k, x, y)| {
            let (d, r) = dd.div_rem(&y);
            assert!(r.is_zero());
            (k, x * d)
        })
        .collect();

    let mut det_ids:Vec<_>=base.keys().copied().filter(|a|a.0 as usize==selected).collect();det_ids.sort_unstable();assert_eq!(det_ids.len(),[2204,2090,1782,228,10][selected]);let det_count=det_ids.iter().enumerate().filter(|(i,_)|i%parts==part).count();
    let dig:[Z;5]=from_fn(|r|base.iter().filter(|(a,_)|a.0 as usize==r).fold(zi(0),|s,(_,v)|s.gcd(v)));
    let sig:Vec<Z>=(0..=order).map(|k|data.iter().filter(|(a,_)|a.0 as usize==k).fold(zi(0),|s,(_,v)|s.gcd(v))).collect();
    let data:Map<Adr,Pair>=data.iter().map(|(a,v)|{let n=(v/&sig[a.0 as usize]).to_i128().unwrap();let d=1i128<<60;(*a,Pair(n%d,n/d))}).collect();
    let frame=CartanFrame::make(&pack,data.keys().copied());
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
    // Degree-eight scalar ONLY, integrating the right module with normalized left trace.
    // No earlier-order scalar measurements are made.
    let grid=fs::read_to_string(&ar[5]).unwrap();let qv=[1,-2,2,-2,2,-2,2,-2,2];
    let pre=prefixes(order);let mut scale=zi(1);
    for l in 0..=depth{for h0 in 0..=order{for i in 0..=4{for j in 0..=4-i{
     let f=&pre[l][h0]/R::from_integer(zi(pw(2,l)*fac(l)*pw(4,i+j)*fac(i)*fac(j)));
     scale=scale.lcm(f.denom());
    }}}}
    let denominator=&sd*&dd*&scale;
    for id in ar.iter().skip(7).map(|s|s.parse::<usize>().unwrap()){
     let v:Vec<i64>=grid.lines().nth(id).unwrap().split_whitespace().take(9).map(|s|s.parse().unwrap()).collect();
     let comb=|sel:usize| m(|i,j|axs.iter().zip(&v).map(|(b,z)|z*match sel{0=>b.0[i][j],1=>b.1[i][j],_=>b.2[i][j]}).sum());
     let (a,ract,pact)=(comb(0),comb(1),comb(2));let ac=[Act::new(ract),Act::new(pact)];let reach=frame.reach(&ac);
     let c:i64=axs.iter().zip(&v).map(|(b,z)|b.3*z).sum();let d:i64=axs.iter().zip(&v).map(|(b,z)|b.4*z).sum();
     let q:i64=qv.iter().zip(&v).map(|(s,x)|s*x*x).sum();assert_eq!(mul(&a,&a),m(|i,j|if i==j{q}else{0}));
     let qp=q-c*d;let right=right_bank(&a);
     let mut cloud:Map<(u8,u8,u16,u8),i128>=base.iter().filter(|(a,_)|det_ids.binary_search(a).map(|i|i%parts==part).unwrap_or(false)).map(|(&(r,u,m,_,_),b)|((r,u,m,0),(b/&dig[r as usize]).to_i128().unwrap())).collect();
     let mut weights=Map::default();
     let mut groups=vec![Z::zero();order+1];let mut split=vec![vec![vec![Z::zero();depth+1];order+1];order+1];let mut cache=Cache::default();let mut sizes=vec![];
     let start=Instant::now();let mut visited=0usize;
     for l in 0..=depth{
      sizes.push(cloud.len());let mut next=Map::default();
      for (&(rt,uo,mo,down),b) in &cloud {
       if b.is_zero(){continue}let down=down as usize;let up=l-down;
       for k in 0..=order{if down>order+k||up>order-k{continue}
        let ax=order+k-down;let ay=order-k-up;let r=rt as i64+ax as i64-ay as i64;
        if !(0..=4).contains(&r)||r+16-mo.count_ones()as i64!=5+2*k as i64{continue}
        let ws=weights.entry((k,l,down,r)).or_insert_with(||{
         let mut ws=Map::<(usize,usize,usize),Z>::default();
         for h0 in 0..=ax.min(ay){
          let x=ax-h0;let y=ay-h0;if x>r as usize||y>4-r as usize{continue}
          for i in 0..=x{for j in 0..=y{
           let mut w=&pre[l][h0]*R::from_integer(zi(pw(q,h0)*lc(x,y,i,j,r,c,d,qp)));
           w/=R::from_integer(zi(pw(2,l)*fac(l)*pw(4,i+j)*fac(i)*fac(j)));
           w*=R::from_integer(scale.clone());assert!(w.is_integer());add(&mut ws,(i,j,h0),w.to_integer()*&sig[k]*&dig[rt as usize]);
          }}
         }
         ws.retain(|_,w|!w.is_zero());ws
        });
        for (&(i,j,h0),v) in ws.iter(){let _=(i,j,h0,v);let _=reach.could_be_nonzero((k as u8,r as u8,uo,mo),i,j);let t=Pair::default();if t!=Pair::default(){let y=t.to_z()*Z::from(*b)*v;groups[k]+=&y;split[k][h0][l]+=y;} visited+=1;assert!(visited<120_000_000,"terminal cap");}
       }
       if l<depth{for &(lab,ui,s)in &right[uo as usize]{for dwn in [false,true]{
        let dn=down+usize::from(dwn);let un=l+1-dn;if un>order||dn>depth{continue;}
        if let Some((mi,z))=rad(mo,lab,dwn){if l+1==depth && (dn<order || !data.contains_key(&((dn-order) as u8,rt,ui,mi))){continue;} *next.entry((rt,ui,mi,dn as u8)).or_insert(0i128)+=b*((s*z*if dwn{-1}else{1}) as i128);}
       }}}
      }
      next.retain(|_,v|!v.is_zero());assert!(next.len()<2_000_000,"frontier cap");cloud=next;
     }
     println!("{}",json!({"id":id,"variant":"cartan-g2-price-only","selected_rt":selected,"selected_part":part,"part_count":parts,"detector_count":det_count,"producer_sha":producer_sha,"order":order,"splits":split.iter().map(|y|y.iter().map(|r|r.iter().map(ToString::to_string).collect::<Vec<_>>()).collect::<Vec<_>>()).collect::<Vec<_>>(),"v":v,"q":q,"den":denominator.to_string(),"nums":groups.iter().map(ToString::to_string).collect::<Vec<_>>(),"cloud":sizes,"cached":cache.len(),"terminal_reads":visited,"seconds":start.elapsed().as_secs_f64()}));
    }
}
use num_rational::BigRational as R;
fn rr(n:i64,d:i64)->R{R::new(zi(n),zi(d))}
fn prefixes(s:usize)->Vec<Vec<R>>{
 let mul=|a:&[R],b:&[R]|(0..=s).map(|n|(0..=n).map(|j|&a[j]*&b[n-j]).sum::<R>()).collect::<Vec<_>>();
 let mut b=rr(1,1);let mut cos2=vec![b.clone()];
 for i in 1..=s {b*=rr(1-2*i as i64,2*i as i64);cos2.push(&b*rr(1,2));}
 let t:Vec<_>=(0..=s).map(|i|rr(sign(i as u32),1+2*i as i64)).collect();
 let mut a:Vec<_>=(0..=s).map(|i|rr(sign(i as u32)*(i as i64+1),1)).collect();
 for _ in 0..8{a=mul(&a,&cos2);}
 let mut res=vec![a];for _ in 0..2*s{res.push(mul(res.last().unwrap(),&t));}
 assert_eq!(res[0][1],rr(-4,1));assert_eq!(res[0][2],rr(41,4));assert_eq!(res[0][3],rr(-85,4));res
}
fn rad(m:u16,i:usize,down:bool)->Option<(u16,i64)>{
    let b=1u16<<if down{i}else{15-i};
    if (m&b!=0)!=down{return None}
    Some((m^b,sign((m&(b-1)).count_ones())*if down{1}else{h(i)}))
}
fn right_bank(a:&M)->Vec<Vec<(usize,u8,i64)>>{
  let mut outs=vec![vec![];256];
  for u in 0..=255u8 {for p in 0..16{
    if let Some((v,o))=osc(p,u){
       for j in 0..16{
         let c=a[j][15-p]*h(p);
         if c!=0{outs[v as usize].push((j,u,c*o*sign(u.count_ones())));}
       }
    }
  }}
  outs
}

include!("../cartan.rs");
#[cfg(test)]
mod controls {
 use super::*;
 fn full(k:Adr,i:usize,j:usize,a:&[Act;2],dat:&Map<Adr,Pair>)->Pair{
  if i+j==0{return dat.get(&k).copied().unwrap_or_default();}
  let (n,r,u,m)=k;
  let (kind,ii,jj)=if i>0{(0,i-1,j)}else{(1,0,j-1)};
  let mut z=Pair::default();
  for &(v,c) in &a[kind].spin[u as usize]{z.ax(full((n,r,v,m),ii,jj,a,dat),c);}
  for (t,o) in a[kind].ext.iter().enumerate(){if m>>t&1==0{continue;}for &(v,c) in o{
   if t==v{z.ax(full(k,ii,jj,a,dat),4*c);}else if m>>v&1==0{
    let mut w=m; let mut sg=1;for b in [t,v]{sg*=sign((w&((1<<b)-1)).count_ones());w^=1<<b;}
    z.ax(full((n,r,u,w),ii,jj,a,dat),4*c*sg);
   }}}
  z
 }
 #[test]
 fn exact_signed_ordered_synthetic(){
  let raw=std::fs::read(std::env::var("P05_PACK").unwrap()).unwrap();
  let g:Vec<M>=(0..11).map(|s|m(|i,j|{let b=72+2*(1024*s+32*i+j);i16::from_le_bytes([raw[b],raw[b+1]]) as i64})).collect();
  let q=|a,b|mul(&g[a],&g[b]);
  let x=q(3,7);let y=q(7,8);let p=q(2,3);let r=q(2,8);
  let ac=[Act::new(m(|i,j|x[i][j]-2*y[i][j])),Act::new(m(|i,j|p[i][j]+2*r[i][j]))];
  let mut dat=Map::default();let mut ks=vec![];let mut v=12345u64;
  for n in 0..7{for r in 0..5{
   for _ in 0..36{v=v.wrapping_mul(6364136223846793005u64).wrapping_add(1);
    let k=(n,r,(v>>39)as u8,(v>>18)as u16);ks.push(k);dat.insert(k,Pair(i128::from((v as i8)%17),0));}
  }}
  let reach=CartanFrame::make(&raw,dat.keys().copied());let rr=reach.reach(&ac);
  let mut cache=Cache::default();let mut nonz=0;let mut rej=0;
  for (n,r,u,m) in ks{for &(i,j) in &[(0,0),(1,0),(0,1),(1,1),(2,1),(1,2),(2,2)]{
   for shift in [0,1,4,7]{let k=(n,r,u.rotate_left(shift),m.rotate_left(shift));let a=full(k,i,j,&ac,&dat);let b=read(k,i,j,&ac,&mut cache,&rr,&dat);
    assert!(a==b);nonz+=usize::from(a!=Pair::default());rej+=usize::from(!rr.could_be_nonzero(k,i,j));}
  }}
  assert!(nonz>100&&rej>100);println!("{nonz} exact nonzero cases, {rej} safe rejected cases");
 }
}
