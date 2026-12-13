#![allow(dead_code, unused_imports)]
use rustc_hash::FxHashMap as F;
use serde_json::{Number, Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap as B, fs, process::Command, time::Instant};
const Q: i64 = 65521;
const C: i64 = 41224;
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
const SEED: &str = "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796";
const TABLES: &str = "7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1";
const VAC: &str = "ca624ad77977ed6604d189dea8cfdc02bef2217b97a45dd9f676e731a4ffc045";
const ROW: &str = "1d7fbb5a4b61e0af2e9b74625ef9b90fb2a1c5012c2e3310c9cf1d114d0d031c";
const COR: &str = "e3c7099cac6ec08898e9479df34a3b633fc9b5d1800152c31c7f3f817402c5ab";
const OP: &str = "5258072b97b6015bc31b588141b3ca7922991cd9a46d096350a8371b0306c083";
type Row = F<(u8, u16), i64>;
type Bank = F<(u8, u8, u16), i64>;
fn m(x: i64) -> i64 {
    x.rem_euclid(Q)
}
fn inv(v: i64) -> i64 {
    pow(v, Q - 2)
}
fn pow(v: i64, mut e: i64) -> i64 {
    let (mut a, mut b) = (m(v), 1);
    assert_ne!(a, 0);
    while e != 0 {
        if e & 1 == 1 {
            b = m(a * b)
        }
        a = m(a * a);
        e >>= 1;
    }
    b
}
fn sg(c: u32) -> i64 {
    1 - 2 * (c & 1) as i64
}
fn ins<K: std::hash::Hash + Eq>(z: &mut F<K, i64>, k: K, x: i64) {
    use std::collections::hash_map::Entry;
    match z.entry(k) {
        Entry::Occupied(mut e) => {
            let a = m(*e.get() + x);
            if a == 0 {
                e.remove();
            } else {
                *e.get_mut() = a;
            }
        }
        Entry::Vacant(e) => {
            let a = m(x);
            if a != 0 {
                e.insert(a);
            }
        }
    }
}
fn sha(x: &[u8]) -> String {
    format!("{:x}", Sha256::digest(x))
}
fn pin(p: &str, h: &str) -> Vec<u8> {
    let x = fs::read(p).unwrap();
    assert_eq!(sha(&x), h, "{p}");
    x
}
fn js(p: &str, h: &str) -> Value {
    serde_json::from_slice(&pin(p, h)).unwrap()
}
fn gz(p: &str, h: &str) -> Vec<u8> {
    pin(p, h);
    let b = Command::new("gzip").args(["-dc", p]).output().unwrap();
    assert!(b.status.success());
    b.stdout
}
fn n(x: &Value) -> i64 {
    x.as_i64().unwrap()
}
fn read_mod(x: &Number) -> i64 {
    let t = x.to_string();
    t.trim_start_matches('-').bytes().fold(0, |v, b| {
        assert!(b.is_ascii_digit());
        m(v * 10 + i64::from(b - b'0'))
    }) * if t.starts_with('-') { -1 } else { 1 }
}
fn g(i: u8, w: u8) -> Option<(u8, i64)> {
    let j = i.min(15 - i);
    let b = 1u8 << j;
    if (w & b != 0) != (i < 8) {
        return None;
    }
    let s = sg((w & (b - 1)).count_ones());
    Some((
        w ^ b,
        if i < 8 {
            2 * sg((j & 5).count_ones()) * s
        } else {
            s
        },
    ))
}
fn gpre(i: u8, w: u8) -> Option<(u8, i64)> {
    let (v, _) = g(15 - i, w)?;
    let (k, x) = g(i, v).unwrap();
    assert_eq!(k, w);
    Some((v, x))
}
fn toggle(pos: u8, mask: u16) -> i64 {
    sg((mask & ((1u16 << pos) - 1)).count_ones())
}
fn literal_step(z: Row, i: u8, upar: u8, is_dual: bool, root: i64, transpose: bool) -> Row {
    let p = if is_dual { 15 - i } else { i };
    let j = 15 - p;
    let fac = if is_dual { inv(4 * H[i as usize]) } else { 1 };
    let mut r = Row::default();
    for ((w, b), x) in z {
        let s = sg(w.count_ones() + u32::from(upar));
        let y = m(x * fac);
        if (b & (1 << p) != 0) == transpose {
            ins(&mut r, (w, b ^ (1 << p)), y * s * toggle(p, b));
        }
        if (b & (1 << j) == 0) == transpose {
            ins(
                &mut r,
                (w, b ^ (1 << j)),
                y * s * toggle(j, b) * H[p as usize],
            );
        }
        if let Some((v, g0)) = if transpose { gpre(p, w) } else { g(p, w) } {
            ins(&mut r, (v, b), y * g0 * root * if is_dual { -1 } else { 1 });
        }
    }
    r
}
fn entry(word: usize, w0: usize) -> Option<(usize, i64)> {
    let mut ord = [0usize; 16];
    let mut n = 0;
    for b in 0..8 {
        for j in [b, 15 - b] {
            if word & (1 << j) != 0 {
                ord[n] = j;
                n += 1;
            }
        }
    }
    let mut k = 0;
    for i in 0..n {
        for j in i + 1..n {
            if ord[i] > ord[j] {
                k += 1;
            }
        }
    }
    let mut s = if k % 2 == 0 { 1 } else { -1 };
    let mut w = w0;
    for b in (0..8).rev() {
        let h = H[b];
        let occ = (w >> b) & 1;
        match ((word >> b) & 1, (word >> (15 - b)) & 1) {
            (1, 1) => s *= h * (1 - 2 * occ as i64),
            (1, 0) => {
                if occ == 0 {
                    return None;
                }
                s *= 2 * h * sg((w & ((1 << b) - 1)).count_ones());
                w ^= 1 << b;
            }
            (0, 1) => {
                if occ != 0 {
                    return None;
                }
                s *= sg((w & ((1 << b) - 1)).count_ones());
                w ^= 1 << b;
            }
            _ => (),
        }
    }
    for _ in 0..n {
        s = m(s * 2 * C);
    }
    Some((w, m(s)))
}
use serde::Deserialize;
type K = (u8, u8, u8, u8); // grade, t, u, compact input
type Lf = F<K, i64>;
type S = Vec<(usize, i64)>;
#[derive(Deserialize)]
struct Act {
    right: Vec<(usize, usize, i64)>,
    w: Vec<S>,
}
#[derive(Deserialize)]
struct Tab {
    center: Vec<Vec<(u8, i64)>>,
    primitive: Vec<Vec<S>>,
    actions: Vec<Act>,
    comp: Vec<Vec<S>>,
}
impl Tab {
    fn prim(&self, i: usize, t: u8, u: u8, mut f: impl FnMut(u8, u8, i64)) {
        if i < 16 {
            for &(s, x) in &self.primitive[i][t as usize] {
                f(s as u8, u, x)
            }
        } else {
            for &(s, x) in &self.primitive[i][u as usize] {
                f(t, s as u8, m(x * sg(t.count_ones())))
            }
        }
    }
    fn op(&self, a: usize, (r, t, u, w): K, k: i64, o: &mut Lf) {
        let ac = &self.actions[a];
        if a >= 9 {
            for &(w1, x) in &ac.w[w as usize] {
                ins(o, (r, t, u, w1 as u8), m(k * x));
            }
        }
        let s = if a >= 9 { -k } else { k };
        for &(i, l, x) in &ac.right {
            self.prim(i, t, u, |t0, u0, v| {
                self.prim(l, t0, u0, |t1, u1, y| {
                    ins(o, (r, t1, u1, w), m(m(s * x) * m(v * y)))
                })
            });
        }
    }
    fn one(&self, a: i64, k: K) -> Lf {
        let mut o = Lf::default();
        if a < 0 {
            ins(&mut o, k, 1);
            return o;
        }
        self.op(a as usize, k, 1, &mut o);
        for (n, rr) in [i16::from(k.0) + 1, i16::from(k.0) - 1]
            .into_iter()
            .enumerate()
        {
            if !(0..=4).contains(&rr) {
                continue;
            }
            let kk = (rr as u8, k.1, k.2, k.3);
            for &(j, x) in &self.comp[a as usize][n] {
                match j {
                    36 => ins(&mut o, kk, m(x * (4 - rr as i64))),
                    37 => ins(&mut o, kk, m(x * rr as i64)),
                    _ => self.op(9 + j, kk, x, &mut o),
                }
            }
        }
        o
    }
    fn ctr(&self, (r, t, u, w): K) -> (K, i64) {
        let (t1, ts) = self.center[1][u as usize];
        let (u1, us) = self.center[2][t as usize];
        let (w1, ws) = self.center[3][w as usize];
        let fac = m(m(sg(u32::from(r) + t.count_ones() * u.count_ones())
            * pow(-C, i64::from(t.count_ones() + u.count_ones())))
            * m(m(ts * us) * ws));
        ((4 - r, t1, u1, w1), fac)
    }
}
#[derive(Default)]
struct Native {
    seed: F<(u8, u8, u8), Vec<(u16, i64)>>,
    rows: F<(u8, u8), F<u16, i64>>,
    hits: u64,
    miss: u64,
}
fn fd(m: u16) -> u8 {
    m as u8 ^ ((m >> 8) as u8).reverse_bits()
}
impl Native {
    fn read(&mut self, (r, t, u, w): K) -> i64 {
        let p = (u.count_ones() % 2) as u8;
        let Some(items) = self.seed.get(&(r, u, t ^ w)) else {
            return 0;
        };
        let q = self.rows.entry((t, p)).or_insert_with(|| {
            let mut q = Row::from_iter([((t, 0), 1)]);
            for b in 0..8 {
                for i in [b, 15 - b] {
                    q = literal_step(literal_step(q, i, p, true, C, true), i, p, false, C, true);
                }
            }
            q.into_iter()
                .map(|((w, m), v)| {
                    assert_eq!(w, t ^ fd(m));
                    (m, v)
                })
                .collect()
        });
        let mut z = 0;
        for &(k, v) in items {
            if let Some(&h) = q.get(&k) {
                z = m(z + h * v);
                self.hits += 1
            } else {
                self.miss += 1
            }
        }
        z
    }
}
#[path = "../../../p05_117_spinor1408_vacuum_transport_20261209/src/vacuum_factor.rs"]
mod vf;
use std::collections::BTreeSet;
type Key=(i8,u16,u8,i8);
type Poly=B<Key,i64>;
fn addp(p:&mut Poly,k:Key,x:i64){let y=m(p.get(&k).copied().unwrap_or(0)+x);if y==0{p.remove(&k);}else{p.insert(k,y);}}
fn plus(p:&mut Poly,q:&Poly,c:i64){for (&k,&x) in q{addp(p,k,m(c*x));}}
#[derive(Deserialize)]struct Root{creator:Vec<Vec<(usize,i64)>>,active:Vec<Vec<(u8,i64)>>,derivative:Vec<Vec<(i8,i64)>>}
fn act(p:&Poly,r:&Root)->Poly{
    let mut q=Poly::new();
    for (&(e,mask,w,d),&x) in p{
        for b in 0..16{if mask>>b&1==0{continue;}
            let without=mask^(1<<b);
            for &(v,c) in &r.creator[b]{
                if without>>v&1!=0{continue;}
                let sign=sg((mask&((1<<b)-1)).count_ones()+(without&((1<<v)-1)).count_ones());
                addp(&mut q,(e,without | (1<<v),w,d),x*c*sign);
            }
        }
        for &(v,c) in &r.active[w as usize]{addp(&mut q,(e,mask,v,d),x*c);}
        if d>=0{for &(v,c) in &r.derivative[d as usize]{addp(&mut q,(e,mask,w,v),x*c);}}
    }q
}
fn canonical(w:u8,a:i64)->Poly{
    let mut r=Poly::new();
    for mask in 0..=u16::MAX {
        let j=mask.count_ones();
        if j>8||j%2==0{continue;}
        let Some((t,v))=entry(mask.reverse_bits() as usize,w as usize) else{continue};
        let h=(0..16).filter(|&i|mask>>i&1!=0).map(|i|H[i]).product::<i64>();
        let x=m(m(m(a*pow(-inv(16),((j-1)/2).into()))*sg(j*(j-1)/2)*h)*v);
        for e in [-1,1]{r.insert((e,mask,t as u8,-1),x);}
    }
    r
}
fn main(){
    let a:Vec<_>=std::env::args().collect();
    assert_eq!(a.len(),9,"plan TARGET CONTRACTIONS BRIDGE ROOTS FROZEN-DIR FROZEN-RECEIPT RECEIPT-SHA OUTPUT");
    let target=a[1].parse::<usize>().unwrap();assert!([44,84].contains(&target));
    let c=js(&a[2],"4e1e4dda9f208781b979450eff1a2aaa428478130914d78d8e5234a6c9ea65fa");
    let b=js(&a[3],"0f6d44b813af3732d85f8192c930a841551656a45b91cd51d738ba1c023425f9");
    let g=js(&a[4],"1ecc30c4466e9487a642f28d25dc81d01bbef7f8041b88ddb4aed77801aa57bc");
    let roots:Vec<Root>=serde_json::from_value(g["roots"].clone()).unwrap();
    let freeze=js(&a[6],&a[7]);
    let c=c["targets"].as_array().unwrap().iter().find(|x|x["dimension"]==target).unwrap().clone();
    let b=b["rows"].as_array().unwrap().iter().filter(|x|x["dimension"]==target).cloned().collect::<Vec<_>>();
    let mut low=Poly::new();
    for j in [1,3,5,7] {
        let r=freeze["grades"].as_array().unwrap().iter().find(|x|x["grade"]==j).unwrap();
        let p=format!("{}/frozen-j{j}.tsv",&a[5]);
        let raw=pin(&p,r["frozen_sha"].as_str().unwrap());
        for l in std::str::from_utf8(&raw).unwrap().lines() {
            let [e,m,w,d,v]:[i64;5]=l.split_whitespace().map(|a|a.parse().unwrap()).collect::<Vec<_>>().try_into().unwrap();
            assert_eq!((m as u16).count_ones(),j);assert_eq!(d,-1);
            assert!(low.insert((e as i8,m as u16,w as u8,d as i8),v).is_none());
        }
    }
    let high=if target==44{0}else{192};
    let unit=canonical(high,1);
    let ((k,&x),(_, &v))=(unit.first_key_value().unwrap(),low.first_key_value().unwrap());
    assert_eq!(k,low.first_key_value().unwrap().0);
    let amp=m(v*inv(x));
    assert_eq!(low,canonical(high,amp),"literal shape/coefficient normalization of all nonzero/zero slots");
    let mut nodes=vec![low];let mut ids=B::<Vec<usize>,usize>::from([(vec![],0)]);
    for row in b.iter().skip(1){
        let p:Vec<usize>=serde_json::from_value(row["chronological_lowering"].clone()).unwrap();
        let last=*p.last().unwrap();let src=ids[&p[..p.len()-1]];
        let node=act(&nodes[src],&roots[last]);
        let mut q=Poly::new();
        for z in row["left_vector"].as_array().unwrap() {
            let w=z[0].as_u64().unwrap() as u8;
            let num=z[1][0].as_str().unwrap().parse::<i64>().unwrap();
            let den=z[1][1].as_str().unwrap().parse::<i64>().unwrap();
            plus(&mut q,&canonical(w,amp),m(num*inv(den)));
        }
        assert_eq!(node,q,"direct universal Clifford symbol disagrees with calibrated compact formal action");
        assert!(!node.is_empty()&&node.len()<=32_000);
        assert!(ids.insert(p,nodes.len()).is_none());nodes.push(node);
    }
    assert_eq!(nodes.len(),target);
    let full=js(&a[2],"4e1e4dda9f208781b979450eff1a2aaa428478130914d78d8e5234a6c9ea65fa");
    let f=full["detector_frame"].as_array().unwrap();
    let mut bank=B::<K,i64>::new();let mut top=vf::VacuumFactor::default();let mut count=0u64;
    for l in c["raw_leaf_terms"].as_array().unwrap(){
        let i=l[0].as_u64().unwrap() as usize;let j=l[1].as_u64().unwrap() as usize;
        let t=l[2].as_u64().unwrap() as u8;let weight=l[5].as_i64().unwrap();
        let [r,u,dual]:[u16;3]=std::array::from_fn(|k|f[j][k].as_u64().unwrap() as u16);
        assert_eq!(u32::from(r)+16-dual.count_ones(),5);
        for (&(eps,w0,w,d),&x) in &nodes[i]{
            assert_eq!(d,-1);if eps<0{continue;}
            assert_eq!(x,nodes[i][&(-eps,w0,w,d)]);
            let p=t^fd(w0);
            let Some((z,s))=entry(w0 as usize,p as usize) else{continue};assert_eq!(z,t as usize);
            let v=if dual==65535{sg(p.count_ones())}else{top.eval(p,(u.count_ones()%2) as u8,dual)};
            if v==0{continue}
            let key=(r as u8,p^fd(dual),u as u8,w);
            *bank.entry(key).or_default()=m(bank.get(&key).copied().unwrap_or(0)+m(m(x*s)*v)*weight);
            count+=1;
        }
    }
    bank.retain(|_,x|*x!=0);
    let rows=bank.into_iter().map(|((r,t,u,w),x)|[i64::from(r),i64::from(t),i64::from(u),i64::from(w),x]).collect::<Vec<_>>();
    assert!(!rows.is_empty()&&rows.len()<=2_000_000);
    let data=serde_json::to_vec(&rows).unwrap();fs::write(&a[8],&data).unwrap();
    println!("{}",json!({"schema":"p05-marked-ordinary-count5-one-functional-stencil-v1","target":target,"frozen_sha":a[7],"contractions_sha":"4e1e4dda9f208781b979450eff1a2aaa428478130914d78d8e5234a6c9ea65fa","formal_roots_sha":"1ecc30c4466e9487a642f28d25dc81d01bbef7f8041b88ddb4aed77801aa57bc","amp":amp,"left_highest_mask":high,"s2_over_s0":"canonical Clifford symbol with fixed grade ratios, full sparse equality","rank_one_rail_center":"equal plus/minus rails cancel center projectors with no extra factor","polynomial_equivariance_controls":nodes.len()-1,"source_node_sizes":nodes.iter().map(|m|m.len()).collect::<Vec<_>>(),"nonzero_leaf_contributions":count,"combined_keys":rows.len(),"bank_sha":sha(&data),"physical_reads":0}));
}
