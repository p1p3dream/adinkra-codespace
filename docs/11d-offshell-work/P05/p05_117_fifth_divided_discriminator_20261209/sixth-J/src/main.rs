use num_bigint::BigInt as Z;
use num_integer::Integer;
use num_traits::Zero;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{array::from_fn, collections::HashMap as Map, fs, process::Command, time::Instant};
const C: i64 = 1572864;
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
    if !total.is_zero(){cache.insert((k,i,j),total.clone());}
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
        if a[0] > 6 {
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
let gdata=pin(&ar[4], "567621620c190ef34b00cc67b25909b675f0750d5fd949d05276dd411ac3d8e0");
let mut forms=std::collections::BTreeMap::new();
for l in std::str::from_utf8(&gdata).unwrap().lines(){
  let v:Vec<i64>=l.split_whitespace().map(|s|s.parse().unwrap()).collect();
  assert_eq!(v.len(),3); let m=v[1] as u16; assert_eq!(m.count_ones(),8);
  let b=forms.entry(v[0] as usize).or_insert_with(std::collections::BTreeMap::new);
  assert!(b.insert(m,v[2]).is_none());
}
assert_eq!(forms.len(),36);
    test_alt();let mut ord=[0usize;7];for &(k,_,_,_) in data.keys(){ord[k as usize]+=1;}assert_eq!(ord[6],688);
    let mut factor:[Z;5]=Default::default();for (k,w) in &base{factor[k.0 as usize]=factor[k.0 as usize].gcd(w);}
let grid=pin("grid.tsv","7764ba6dd399cb09400aaff4f4ccc9691d8a29105255244e828776b6156f1f7c");
let mut vecs=vec![];
for l in std::str::from_utf8(&grid).unwrap().lines().skip(1){
  let v:Vec<i64>=l.split_whitespace().map(|s|s.parse().unwrap()).collect();
  assert_eq!(v[0] as usize,vecs.len());let w:[i64;9]=v[1..10].try_into().unwrap();
  vecs.push((w,v[10]));
}
    for id in ar[5..].iter().map(|s|s.parse::<usize>().unwrap()){
     let form=&forms[&id];
    let mut initial:[Map<(u8,u16),i64>;5]=from_fn(|_|Map::new());let mut rows:Map<u16,Map<(usize,u16),i64>>=Map::new();for (&(r,u,m,_,_),w)in &base{assert_eq!(m.count_ones(),11+r as u32);let v=(w/&factor[r as usize]).to_string().parse::<i64>().unwrap();let bank=rows.entry(m).or_insert_with(||{let mut z=Map::new();for(&a,&b)in form{for(j,c)in alt8(a,m){*z.entry(j).or_default()+=(-8)*b*c}}z});for(&(ld,mi),&c)in bank.iter(){assert_eq!(m.count_ones()+8,mi.count_ones()+2*ld as u32);*initial[r as usize].entry((u,mi)).or_default()+=c*v;}}
     let start=Instant::now();let (vv,expectq)=vecs[id]; let co=|f:fn(&(M,M,M,i64,i64))->&M|m(|r,c|(0..9).map(|i|vv[i]*f(&axs[i])[r][c]).sum());
let(a,u,v,c,d)=(co(|x|&x.0),co(|x|&x.1),co(|x|&x.2),(0..9).map(|i|vv[i]*axs[i].3).sum::<i64>(),(0..9).map(|i|vv[i]*axs[i].4).sum::<i64>());
let ac=[Act::new(u),Act::new(v)];let right=right_bank(&a);let reach=Reach::build(&data,&ac,&right);let q=mul(&a,&a)[0][0];assert_eq!(q,expectq);let qp=q-c*d;let mut groups:[Z;7]=Default::default();let mut splits:[[Z;5];7]=Default::default();let mut nm=0;
     for rt in 0..=4{let mut cloud=initial[rt].clone();let mut ch=Map::new();let mut moves=0usize;
     for l in 0usize..=4{let mut next=Map::new();for (&(u,m),&w) in &cloud{if w==0{continue}let z=11+rt+8+l-m.count_ones()as usize;assert_eq!(z%2,0);let dt=z/2;let ut=8+l-dt;for k in 0usize..=6{if 6+k<dt||ut>6-k{continue}let x=6+k-dt;let y=6-k-ut;let rr=rt as i64 +x as i64-y as i64;if !(0..=4).contains(&rr)||rr+16-m.count_ones()as i64!=5+2*k as i64{continue}let key=(k as u8,rr as u8,u,m);if ch.len()>1000000{ch.clear();}
     for i in 0..=x{for j in 0..=y{let weight=lc(x,y,i,j,rr,c,d,qp);if weight==0{continue}let scale=pw(2,8+l)*fac(l)*pw(4,i+j)*fac(i)*fac(j);assert_eq!(C%scale,0);let v=read(key,i,j,&ac,&mut ch,&data);if !v.is_zero(){splits[k][l]+=v*w*(&factor[rt]*(weight*(C/scale)));}}}}
     if l==4{continue}for &(j,ui,s)in &right[u as usize]{for down in [true,false]{if let Some((mi,b))=rad(m,j,down){moves+=1;assert!(moves<150000000);let dn=dt+usize::from(down);
     if l==2&&!(dn>=5&&reach.has(0,dn-5,rt as u8,ui,mi))&&!(dn>=6&&reach.has(1,dn-6,rt as u8,ui,mi)){continue}
     if l==3&&(!(6..=12).contains(&dn)||!data.contains_key(&((dn-6)as u8,rt as u8,ui,mi))){continue}
     *next.entry((ui,mi)).or_insert(0i64)+=w*s*b*if down{-1}else{1};assert!(next.len()<2000000);
     }}}}next.retain(|_,w|*w!=0);cloud=next;}nm+=moves;}
     for k in 0..7{groups[k]=splits[k].iter().sum();}
     println!("{}",json!({"axis":id,"q":q,"n0_by_k":groups.map(|v|v.to_string()),"right_splits":splits.map(|a|a.map(|v|v.to_string())),"denominator":den.to_string(),"source_counts":ord,"moves":nm,"seconds":start.elapsed().as_secs_f64()}));
    }
}
include!("reach.rs");
include!("rad.rs");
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
