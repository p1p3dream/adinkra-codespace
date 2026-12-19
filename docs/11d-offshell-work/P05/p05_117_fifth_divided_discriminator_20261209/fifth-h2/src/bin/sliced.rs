use num_bigint::BigInt as Z;
use num_integer::Integer;
use num_traits::Zero;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{array::from_fn, collections::HashMap as Map, fs, process::Command, time::Instant};
const C: i64 = 8192;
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
    data: &Map<Adr, Z>,
) -> Z {
    if i + j == 0 {
        return data.get(&k).cloned().unwrap_or_default();
    }
    if let Some(a) = cache.get(&(k, i, j)) {
        return a.clone();
    }
    let (n, r, u, m) = k;
    let (a, y, z) = if i > 0 { (0, i - 1, j) } else { (1, 0, j - 1) };
    let mut total = Z::zero();
    for &(v, c) in &ac[a].spin[u as usize] {
        total += read((n, r, v, m), y, z, ac, cache, data) * c;
    }
    for t in 0..16 {
        if m >> t & 1 == 0 {
            continue;
        }
        for &(o, c) in &ac[a].ext[t] {
            if t == o {
                total += read(k, y, z, ac, cache, data) * (4 * c);
            } else if m >> o & 1 == 0 {
                let lo = t.min(o);
                let hi = t.max(o);
                let sg = sign((m & (((1u16 << hi) - 1) ^ ((1u16 << (lo + 1)) - 1))).count_ones());
                total +=
                    read((n, r, u, m ^ (1 << t) ^ (1 << o)), y, z, ac, cache, data) * (4 * c * sg);
            }
        }
    }
    cache.insert((k, i, j), total.clone());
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
        assert_eq!(a[1] as u32+16-m.count_ones(),5+2*a[0] as u32);
        assert_eq!((a[2].count_ones()+m.count_ones())%2,0);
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
    let den: Z = &sd * &dd * C * 2097152;
    eprintln!(
        "seed_rows={} seed_lcm={} detector_lcm={} common_scale={} denominator={}",
        data.len(),
        sd,
        dd,
        C,
        den
    );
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

 let gdata=pin(&ar[4],"b7459adf03a583bdee8c751a7197fc372e68654f0aff0df0d34b8ec68a8b6d85");
 let mut vertices=Vec::new();for x in 0..9{vertices.push((x,x,0i64));}for x in 0..9{for y in x+1..9{for t in [-1i64,1]{vertices.push((x,y,t));}}}
 let mut forms=vec![std::collections::BTreeMap::new();81];for l in std::str::from_utf8(&gdata).unwrap().lines(){let p=l.split_whitespace().map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>();assert_eq!(vertices[p[0] as usize],(p[1]as usize,p[2]as usize,p[3]));let w=p[4]as u16;assert_eq!(w.count_ones(),8);assert!(forms[p[0]as usize].insert(w,p[5]).is_none());}
 for i in ar[5..].iter().map(|x|x.parse::<usize>().unwrap()){
 let start=Instant::now();let form=&forms[i];let (ii,jj,t)=vertices[i];let ai=axs[ii];let aj=axs[jj];let comb=|u:&M,v:&M|m(|r,c|u[r][c]+t*v[r][c]);
 let(a,u,v,c,d)=(comb(&ai.0,&aj.0),comb(&ai.1,&aj.1),comb(&ai.2,&aj.2),ai.3+t*aj.3,ai.4+t*aj.4);let q=mul(&a,&a)[0][0];
    let mut merged=std::collections::BTreeMap::<(usize,usize,usize,usize),Z>::new();let mut allcounts=vec![];let mut allmoves=0;let ids:std::collections::BTreeMap<_,_>=base.keys().map(|k|(*k,())).collect();let order:Vec<_>=ids.keys().cloned().collect();assert_eq!(order.len(),44);for chunk in order.chunks(2){let mut initial=Map::new();
    let mut radial=Map::<u16,Map<(usize,u16),i64>>::new();
    for (&(r,uo,mo,_,_),v) in &base{
        if !chunk.iter().any(|p|p.0==r && p.1==uo && p.2==mo){continue;} let out=radial.entry(mo).or_insert_with(||{
            let mut out=Map::new();
            for (&w,&n) in form {for (k,c) in alt8(w,mo){*out.entry(k).or_default()+=(-8)*n*c;}}
            out.retain(|_,v|*v!=0);out
        });
        for (&(ld,mi),&c) in out.iter(){add(&mut initial,(r,uo,mi,ld,0usize),v*c);}
    }
        let right=right_bank(&a);let ac=[Act::new(u),Act::new(v)];let qp=q-c*d;
        let mut cloud=initial.clone();let mut cache=Map::new();let mut moves=0;
        let mut terms=std::collections::BTreeMap::<(usize,usize,usize,usize),Z>::new();
        for k in 0..=5{for ld in 0..=8{for rd in 0..=2{for ru in 0..=2-rd{
          if ld+rd<=5+k && 8-ld+ru<=5-k{terms.insert((k,ld,rd,ru),Z::zero());}
        }}}}
        assert_eq!(terms.len(),50);
        let mut counts=vec![];
        for t in 0..=2 {
          counts.push(cloud.len());let mut next=Map::new();
          for (&(rt,uo,mo,ld,rd),w) in &cloud{
            if w.is_zero(){continue}
            let ru=t-rd;
            for k in 0..=5 {
              let Some(sum)=terms.get_mut(&(k,ld,rd,ru)) else{continue};
              let ax=5+k-ld-rd;let ay=5-k-(8-ld)-ru;
              let r=rt as i64+ax as i64-ay as i64;
              if !(0..=4).contains(&r)||r+16-mo.count_ones() as i64!=5+2*k as i64{continue}
              let key=(k as u8,r as u8,uo,mo);
              for i in 0..=ax{for j in 0..=ay{
                 let z=lc(ax,ay,i,j,r,c,d,qp);if z==0{continue}
                 let scale=pw(2,8+t)*fac(t)*pw(4,i+j)*fac(i)*fac(j);
                 assert_eq!(C%scale,0);
                 let val=read(key,i,j,&ac,&mut cache,&data);
                 if !val.is_zero(){*sum+=w*val*(z*(C/scale));}
              }}
            }
            if t==2{continue}
            for &(label,ui,s) in &right[uo as usize]{for down in [true,false]{
              if let Some((mi,z))=rad(mo,label,down){
                moves+=1;assert!(moves<15_000_000);
                add(&mut next,(rt,ui,mi,ld,rd+usize::from(down)),w*(s*z*if down{-1}else{1}));
                assert!(next.len()<500_000);
              }
            }}
          }
          next.retain(|_,x|!x.is_zero());cloud=next;
        }
        for(key,w)in terms{*merged.entry(key).or_default()+=w;}allcounts.push(counts);allmoves+=moves;}let terms=merged;let moves=allmoves;let counts=allcounts;let mut groups:[Z;6]=from_fn(|_|Z::zero());
        let terms=terms.into_iter().map(|((k,l,d,u),v)|{groups[k]+=&v;json!([k,l,d,u,v.to_string()])}).collect::<Vec<_>>();
        println!("{}",json!({"axis":i,"q":q,"denominator":den.to_string(),"terms":terms,"groups":groups.iter().map(ToString::to_string).collect::<Vec<_>>(),"moves":moves,"cloud_counts":counts,"elapsed_seconds":start.elapsed().as_secs_f64()}));
    }
}
include!("rad.inc");
fn alt8(w:u16,m:u16)->Map<(usize,u16),i64>{
 let mut labels=vec![];let mut blocks=vec![];
 for i in 0..8{let a=w>>i&1!=0;let b=w>>(15-i)&1!=0;
   match (a,b){
    (true,true)=>{labels.push(i);labels.push(15-i);blocks.push((i,Some(15-i)));},
    (true,false)=>{labels.push(i);blocks.push((i,None));},
    (false,true)=>{labels.push(15-i);blocks.push((15-i,None));},
    (false,false)=>{}
   }
 }
 let sg=sign(labels.iter().enumerate().map(|(i,x)|labels[i+1..].iter().filter(|y|x>*y).count() as u32).sum());
 let mut row=Map::from([((0,m),sg)]);
 for (a,b) in blocks {
   let mut new=Map::new();
   for ((k,m),c) in row{
      if let Some(b)=b {
         *new.entry((k+1,m)).or_default()-=c*h(a);
         for x in [false,true]{if let Some((mi,d))=rad(m,a,x){
           for y in [false,true]{if let Some((mo,e))=rad(mi,b,y){*new.entry((k+usize::from(x)+usize::from(y),mo)).or_default()+=c*d*e;}}
         }}
      } else {
         for x in [false,true]{if let Some((mi,d))=rad(m,a,x){*new.entry((k+usize::from(x),mi)).or_default()+=c*d;}}
      }
   }
   new.retain(|_,x|*x!=0);row=new;
 }
 row
}
fn perm(o:&mut Map<(usize,u16),i64>,m:u16,rem:&[usize],seq:&mut Vec<usize>,v:i64){
 if rem.is_empty(){word(o,m,seq,0,v);return}
 for i in 0..rem.len(){let mut q=rem.to_vec();seq.push(q.remove(i));perm(o,m,&q,seq,v*sign(i as u32));seq.pop();}
}
fn test_alt(){
 for (w,m) in [(0x00ffu16,0x003f),(0xf00f,0xcccc),(0xf00f,0xaaaa),(0x0ff0,0xffff),(0xff00,0x3333),(0x5aa5,0xc1f2)]{
  let ids=(0..16).filter(|&i|w>>i&1!=0).collect::<Vec<_>>();let mut o=Map::new();perm(&mut o,m,&ids,&mut vec![],1);
  o.retain(|_,v|*v!=0);for v in o.values_mut(){assert_eq!(*v%fac(8),0);*v/=fac(8);}
  assert_eq!(o,alt8(w,m));
 }
 eprintln!("PASS six Alt8 pair blocks versus literal 40320-permutation signed controls");
}
