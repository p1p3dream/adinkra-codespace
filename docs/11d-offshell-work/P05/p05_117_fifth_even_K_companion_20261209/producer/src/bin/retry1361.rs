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
fn read(
    k: Adr,
    i: usize,
    j: usize,
    ac: &[Act; 2],
    cache: &mut Map<(Adr, usize, usize), Z>,
    zeros: &mut std::collections::HashSet<u64>,
    data: &Map<Adr, Z>,
) -> Z {
    if i + j == 0 {
        return data.get(&k).cloned().unwrap_or_default();
    }
    if let Some(a) = cache.get(&(k, i, j)) {
        return a.clone();
    }
    let (n, r, u, m) = k;
    let tag=((Reach::key(n,r,u,m) as u64)<<6)|((i as u64)<<3)|j as u64;
    if zeros.contains(&tag){return Z::zero()}
    let (a, y, z) = if i > 0 { (0, i - 1, j) } else { (1, 0, j - 1) };
    let mut total = Z::zero();
    for &(v, c) in &ac[a].spin[u as usize] {
        total += read((n, r, v, m), y, z, ac, cache, zeros, data) * c;
    }
    for t in 0..16 {
        if m >> t & 1 == 0 {
            continue;
        }
        for &(o, c) in &ac[a].ext[t] {
            if t == o {
                total += read(k, y, z, ac, cache, zeros, data) * (4 * c);
            } else if m >> o & 1 == 0 {
                let lo = t.min(o);
                let hi = t.max(o);
                let sg = sign((m & (((1u16 << hi) - 1) ^ ((1u16 << (lo + 1)) - 1))).count_ones());
                total +=
                    read((n, r, u, m ^ (1 << t) ^ (1 << o)), y, z, ac, cache, zeros, data) * (4 * c * sg);
            }
        }
    }
    if !total.is_zero(){cache.insert((k, i, j), total.clone());}else{zeros.insert(tag);}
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
    let mut seed = Map::<Adr, (Z, Z)>::new();
    let mut sd = zi(1);
    let (_, v) = std::str::from_utf8(&z.stdout)
        .unwrap()
        .split_once("\"entries\":[[")
        .unwrap();
    for t in v.strip_suffix("]]}").unwrap().split("],[") {
        let (a, v) = t.split_once(",[").unwrap();
        let a: Vec<u8> = a.split(',').map(|x| x.parse().unwrap()).collect();
        if a[0] > 5 {
            continue;
        }
        let (w, v) = v.split_once("],").unwrap();
        let m = w
            .split(',')
            .filter(|t| !t.is_empty())
            .fold(0u16, |m, t| m | (1 << t.parse::<u8>().unwrap()));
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
    let grid=pin(&ar[4],"c2f24bd00b1381c6af2a76cb71ce495f530f92a31bf7360eb196260f5cb7e612");
    let grid=std::str::from_utf8(&grid).unwrap().lines().map(|l|l.split('\t').map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>()).collect::<Vec<_>>();
    assert_eq!(grid.len(),2241);
    control();
    let mut factors:[Z;5]=from_fn(|_|Z::zero());
    for (key,v) in &base { let i=key.0 as usize; factors[i]=factors[i].gcd(v); }
    let mut primitive=base.iter().map(|(key,v)| {
      let (p,rem)=v.div_rem(&factors[key.0 as usize]); assert!(rem.is_zero());
      (key,p.to_string().parse::<i64>().unwrap())
    }).collect::<Vec<_>>();
    primitive.sort_by_key(|(k,_)|**k);
    let mut ord=std::collections::BTreeMap::new();let mut by_r=[0usize;5];
    for (k,_) in &primitive{let r=k.0 as usize;ord.insert(**k,by_r[r]);by_r[r]+=1;}
    let qs=axs.iter().map(|a|mul(&a.0,&a.0)[0][0]).collect::<Vec<_>>();
    let mut cs=vec![];
    let mut common=zi(1);
    for l in 0..=6 {
      let a=series(1,4,l);
      for n in 0..=(6-l)/2 {
        let rem=6-l-2*n;
        for i in 0..=rem {for j in 0..=rem-i {
          common=common.lcm(&zi(a[n].denom()*pw(4,i+j)*fac(i)*fac(j)));
        }}
      }
      cs.push(a);
    }
    let den=&sd*&dd*&common*zi(1024);
    eprintln!("seed_rows={} seed_lcm={} detector_lcm={} scale={} den={}",data.len(),sd,dd,common,den);
    for id in ar[5..].iter().map(|x|x.parse::<usize>().unwrap()){
      let now=Instant::now(); let node=&grid[id]; assert_eq!(node.len(),11);
      let w=&node[..9]; let q=w.iter().zip(&qs).map(|(w,q)|w*w*q).sum::<i64>();
      let mix=|j|m(|r,c|axs.iter().zip(w).map(|(&(a,u,v,_,_),s)|s*match j{0=>a,1=>u,_=>v}[r][c]).sum());
      let a=mix(0);let u=mix(1);let v=mix(2);
      let c=axs.iter().zip(w).map(|(a,s)|a.3*s).sum::<i64>();
      let d=axs.iter().zip(w).map(|(a,s)|a.4*s).sum::<i64>();
      assert_eq!(mul(&a,&a)[0][0],q); assert_eq!(q,w.iter().zip(&qs).map(|(w,q)|w*w*q).sum::<i64>());
      let qp=q-c*d;
      let khat=kh(&a,&axs,&qs);
      let ac=[Act::new(u),Act::new(v)];
      let reach_right=right_bank(&a);
      let reach=Reach::build(&data,&ac,&reach_right);
      let mut tail=Tail::build(&reach,&reach_right);tail.include_lambda2(&data,&ac);
      let mut zeros=std::collections::HashSet::new();
      let mut moves=0usize;let mut groups:[Z;6]=from_fn(|_|Z::zero());let mut counts=vec![0usize;7];
      let mut cache_evictions=0usize;let mut cache_peak=0usize;
      let n_part=30; 
      for part in 0..n_part {
        let part_moves0=moves; let dr=if part<25{part/5}else{2}; let left_slot=Some(part%5);let shard=usize::from(part>=25);
        let mut group:[Z;6]=from_fn(|_|Z::zero());
      let mut cloud=Map::new();let mut radial=Map::<u16,Map<(usize,u16),i64>>::new();
      for (&(r,uo,mo,_,_),v) in &primitive{
        if r as usize != dr || (dr==2 && ord[&(r,uo,mo,0,0)]%2!=shard) {continue}
        let row=radial.entry(mo).or_insert_with(||{
            let mut row=Map::new();
            for (&mask,&n) in &khat {
                let ids=(0..16).filter(|&i|mask>>i&1!=0).collect::<Vec<_>>();
                for ((ld,mi),c) in alt(mo,&ids){*row.entry((ld,mi)).or_default()+=-2*n*c;}
            }
            row.retain(|_,v|*v!=0);row
        });
        for (&(ld,mi),&c) in row.iter(){if left_slot.is_some() && left_slot!=Some(ld){continue};*cloud.entry((r,uo,mi,ld,0usize)).or_insert(0i64)+=v*c;}
      }
      let right=&reach_right;
      let mut cache=Map::new();
      for l in 0..=6 {
        counts[l]=counts[l].max(cloud.len());
        let mut next=Map::new();
        for (&(rt,uo,mo,ld,rd),v) in &cloud{
          if *v==0{continue}
          if cache.len()>1_500_000{cache.clear();cache_evictions+=1;}
          if zeros.len()>3_000_000{zeros.clear();}
          let ru=l-rd;
          for n in 0..=(6-l)/2 {for k in 0..=5 {
            if k+n>5 {continue}
            let dt=ld+rd;let ut=4-ld+ru;
            if dt>5+k-n||ut>5-k-n{continue}
            let ax=5+k-n-dt;let ay=5-k-n-ut;
            let r=rt as i64+ax as i64-ay as i64;
            if !(0..=4).contains(&r)||r+16-mo.count_ones() as i64!=5+2*k as i64{continue}
            if ax>r as usize || ay>4-r as usize {continue} // exact native lambda bidegree
            let key=(k as u8,r as u8,uo,mo);
            let scale=cs[l][n]*rat(pw(q,n),1);
            let mut val=Z::zero();
            for i in 0..=ax {for j in 0..=ay {
              let w=lc(ax,ay,i,j,r,c,d,qp);
              if w==0{continue}
              let ds=zi(scale.denom()*pw(4,i+j)*fac(i)*fac(j));
              let (ds,rem)=common.div_rem(&ds);assert!(rem.is_zero());
              val+=read(key,i,j,&ac,&mut cache,&mut zeros,&data)*(ds*(scale.numer()*w));
              assert!(cache.len()<2_000_000,"compact cache cap");
              cache_peak=cache_peak.max(cache.len());
            }}
            if !val.is_zero(){group[k]+=val*(*v);}
          }}
          if l<6 {
            if l==4 && !tail.has(ld+rd,rt,uo,mo){continue}
            for &(label,ui,s) in &right[uo as usize] {for down in [true,false]{
              if let Some((mi,z))=rad(mo,label,down){
                moves+=1;assert!(moves-part_moves0<150_000_000,"spectator moves cap");
                if l==3 && !tail.has(ld+rd+usize::from(down),rt,ui,mi){continue}
                if l==4 {
                  let dt=ld+rd+usize::from(down);
                  if !(dt>=4 && reach.has(0,dt-4,rt,ui,mi)) && !(dt>=5 && reach.has(1,dt-5,rt,ui,mi)){continue}
                }
                if l==5 {
                  let dt=ld+rd+usize::from(down);
                  if !(5..=10).contains(&dt)||!data.contains_key(&((dt-5) as u8,rt,ui,mi)){continue}
                }
                *next.entry((rt,ui,mi,ld,rd+usize::from(down))).or_insert(0i64)+=v*(s*z*if down{-1}else{1});
                assert!(next.len()<2_000_000,"spectator cloud cap: node {id}, part {part}, transition length {} moves {moves}",l+1);
              }
            }}
          }
        }
        next.retain(|_,v|*v!=0);cloud=next;
      }
      for k in 0..6 {groups[k]+=&group[k]*&factors[dr];}
      }
      println!("{}",json!({"node":id,"coordinate":w,"q":q,"groups":groups.iter().map(ToString::to_string).collect::<Vec<_>>(),"denominator":den.to_string(),"cloud_counts":counts,"moves":moves,"partitions":n_part,"reach":reach.counts,"tail_keys":tail.count,"tail_edges":tail.edges,"lambda_bidegree_gate":true,"length4_union":true,"r2_detector_shards":2,"cache_evictions":cache_evictions,"cache_peak":cache_peak,"elapsed_seconds":now.elapsed().as_secs_f64()}));
    }
}
include!("../kernel.rs");
include!("../series.rs");
include!("../khat.rs");
include!("../reach.rs");
include!("../tail.rs");
include!("../lambda2.rs");
