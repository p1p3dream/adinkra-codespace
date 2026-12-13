use std::collections::BTreeMap;
const Q: u32 = 65521;
const C: u32 = 41224;
const H: [i16; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
fn sign(n: u32) -> i32 {
    if n & 1 == 0 { 1 } else { -1 }
}
fn red(x: i32) -> u32 {
    x.rem_euclid(Q as i32) as u32
}
fn add(x: u32, y: u32) -> u32 {
    let z = x + y;
    if z >= Q { z - Q } else { z }
}
fn mul(x: u32, y: u32) -> u32 {
    ((x as u64 * y as u64) % Q as u64) as u32
}
fn pow(mut x: u32, mut n: u32) -> u32 {
    let mut y = 1;
    while n > 0 {
        if n & 1 == 1 {
            y = mul(y, x);
        }
        x = mul(x, x);
        n >>= 1;
    }
    y
}
fn inv(x: u32) -> u32 {
    assert!(x != 0);
    pow(x, Q - 2)
}
fn bit(j: u8) -> u8 {
    j.min(15 - j)
}
fn parity(m: u16) -> u8 {
    let m = u32::from(m);
    (0..8)
        .map(|i| ((((m >> i) ^ (m >> (15 - i))) & 1) << i) as u8)
        .fold(0, |a, b| a | b)
}
type State = BTreeMap<(u8, u16), u32>;
fn insert(z: &mut State, k: (u8, u16), v: u32) {
    let x = add(z.get(&k).copied().unwrap_or(0), v);
    if x == 0 {
        z.remove(&k);
    } else {
        z.insert(k, x);
    }
}
fn qstep(z: &State, i: u8, u: u8, creator: bool) -> State {
    let p = if creator { i } else { 15 - i };
    let f = if creator {
        1
    } else {
        inv(red(4 * H[i as usize] as i32))
    };
    let mut y = State::new();
    let g = bit(p);
    for (&(w, m), &x) in z {
        let s = sign(w.count_ones() + u as u32);
        if (m >> p) & 1 != 0 {
            insert(
                &mut y,
                (w, m ^ (1 << p)),
                mul(mul(x, f), red(s * sign((m & ((1 << p) - 1)).count_ones()))),
            );
        }
        let j = 15 - p;
        if (m >> j) & 1 == 0 {
            insert(
                &mut y,
                (w, m ^ (1 << j)),
                mul(
                    mul(x, f),
                    red(s * H[p as usize] as i32 * sign((m & ((1 << j) - 1)).count_ones())),
                ),
            );
        }
        let occ = (w >> g) & 1 != 0;
        if occ == (p >= 8) {
            let v = w ^ (1 << g);
            let coeff = sign((v & ((1 << g) - 1)).count_ones())
                * (if p < 8 { 2 * H[p as usize] as i32 } else { 1 });
            let e = if creator { C } else { Q - C };
            insert(&mut y, (v, m), mul(mul(mul(x, f), e), red(coeff)));
        }
    }
    y
}
#[derive(Clone)]
struct Local {
    data: Vec<(u16, u32)>,
    exact: [u32; 4],
}
fn pairindex(m: u16, a: u8) -> usize {
    (((m >> a) & 1) | (((m >> (15 - a)) & 1) << 1)) as usize
}
fn local(a: u8, s: u8, u: u8, j: u8, end: u8) -> Local {
    let mut z = State::from([((s << a, 0), 1)]);
    for i in [a, 15 - a] {
        z = qstep(&qstep(&z, i, u, false), i, u, true);
    }
    if j != 16 {
        z = qstep(&z, j, u, false);
    }
    let mut d = Vec::new();
    let mut exact = [0; 4];
    for ((w, m), v) in z {
        assert!(w == 0 || w == 1 << a);
        assert_eq!(m & !((1 << a) | (1 << (15 - a))), 0);
        if w == end << a {
            d.push((m, v));
            exact[pairindex(m, a)] = v;
        }
    }
    Local { data: d, exact }
}
struct Chart(Vec<Local>);
impl Chart {
    fn build() -> Self {
        assert_eq!(mul(C, C), Q - 1);
        let mut a = vec![];
        for i in 0..8 {
            for s in 0..2 {
                for u in 0..2 {
                    for j in [16, i, 15 - i] {
                        for e in 0..2 {
                            a.push(local(i, s, u, j, e));
                        }
                    }
                }
            }
        }
        Self(a)
    }
    fn parts(&self, j: u8, t: u8, u: u8, w: u8) -> [&Local; 8] {
        std::array::from_fn(|a| {
            let s = ((t >> a) & 1) as usize;
            let p = (u.count_ones() & 1) as usize;
            let e = ((w >> a) & 1) as usize;
            let j = if j as usize == a {
                1
            } else if 15 - j as usize == a {
                2
            } else {
                0
            };
            &self.0[((((a * 2 + s) * 2 + p) * 3 + j) * 2) + e]
        })
    }
}
fn reorder(w: u8, m: u16) -> u32 {
    let mut s = 0;
    let mut older = 0u32;
    for a in 0..8 {
        let mut y = u32::from(w) & (1 << a);
        y |= (u32::from(m) & ((1 << a) | (1 << (15 - a)))) << 8;
        let mut n = y;
        while n != 0 {
            let j = n.trailing_zeros();
            s += (older >> (1 + j)).count_ones();
            n &= n - 1;
        }
        older |= y;
    }
    if s & 1 == 0 { 1 } else { Q - 1 }
}
fn product(parts: &[&Local], mask: u16, coef: u32, accept: &mut impl FnMut(u16, u32)) {
    if let Some((h, t)) = parts.split_first() {
        for &(k, v) in &h.data {
            product(t, mask | k, mul(v, coef), accept);
        }
    } else {
        accept(mask, coef);
    }
}

mod modern {
const P: i64 = 65521;
const C: i64 = 41224;
const L: usize = 65536;
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
fn md(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn inv(mut a: i64) -> i64 {
    assert!(md(a) != 0);
    let mut b = P - 2;
    let mut v = 1;
    while b > 0 {
        if b & 1 == 1 {
            v = md(v * a)
        }
        a = md(a * a);
        b >>= 1
    }
    v
}
fn sg(x: usize) -> i64 {
    if x.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn fold(m: usize) -> usize {
    (m & 255) ^ (((m >> 8) as u8).reverse_bits() as usize)
}
fn gamma(i: usize, w: usize) -> i64 {
    let b = i.min(15 - i);
    if ((w >> b) & 1 == 1) != (i < 8) {
        return 0;
    }
    sg(w & ((1 << b) - 1)) * if i < 8 { 2 * sg(b & 5) } else { 1 }
}
pub fn cov(ch: usize, par: usize) -> Vec<u16> {
    // ell annihilates creators on the right; psi is annihilated by duals on the left.
    // Set both empty components to 1, then normalize ell by ell.psi.
    let (mut ell, mut psi) = (vec![0i64; L], vec![0i64; L]);
    ell[0] = 1;
    psi[0] = 1;
    let mut norm = 1;
    for m in 1..L {
        let i = m.trailing_zeros() as usize;
        let a = 15 - i;
        let n = m ^ (1 << i);
        let w = ch ^ fold(m);
        let bit = 1 << i.min(a);
        let eps = sg(w) * sg(par);
        let si = sg(n & ((1 << i) - 1));
        let sa = sg(n & ((1 << a) - 1));
        let paired = n & (1 << a) != 0;
        ell[m] = md(-eps
            * si
            * (C * gamma(i, w) * ell[n]
                + if paired {
                    eps * H[i] * sa * ell[n ^ (1 << a)]
                } else {
                    0
                }));
        psi[m] = md(H[a]
            * si
            * (eps * C * gamma(a, w ^ bit) * psi[n]
                - if paired { sa * psi[n ^ (1 << a)] } else { 0 }));
        norm = md(norm + ell[m] * psi[m]);
    }
    let fac = inv(norm);
    ell.into_iter().map(|v| md(v * fac) as u16).collect()
}
pub fn contracted(j: usize, w: usize, u: usize, k: usize, cov: &[u16]) -> i64 {
    let a = 15 - j;
    let eps = sg(w) * sg(u);
    let mut v = -C * gamma(a, w) * (cov[k] as i64);
    if k & (1 << a) == 0 {
        v += eps * sg(k & ((1 << a) - 1)) * cov[k ^ (1 << a)] as i64;
    }
    if k & (1 << j) != 0 {
        v += eps * H[a] * sg(k & ((1 << j) - 1)) * cov[k ^ (1 << j)] as i64;
    }
    // h=±1 and 4^{-1}=49141 modulo 65521
    md(v * H[j] * 49141)
}

}

fn oldvac(ch:u8,up:u8,mask:u16,c:&Chart)->u32{
 let w=ch^parity(mask);
 let mut x=reorder(w,mask);
 for a in 0..8 {let s=((ch>>a)&1) as usize;let e=((w>>a)&1) as usize;
 let v=c.0[((((a*2+s)*2+up as usize)*3)*2)+e].exact[pairindex(mask,a as u8)];x=mul(x,v);}
 x
}
fn oldcoef(c:&Chart,j:u8,t:u8,u:u8,w:u8,m:u16)->u32{
 let mut x=mul(reorder(w,m),red(sign((t&((1<<bit(j))-1)).count_ones())));
 for (a,d) in c.parts(j,t,u,w).into_iter().enumerate(){x=mul(x,d.exact[pairindex(m,a as u8)]);}
 x
}
fn main(){
 let c=Chart::build();let mut vacuum=0u64;let mut terminal=0u64;
 for t in 0..=255u8 {for p in 0..=1u8{
  let d=modern::cov(t as usize,p as usize);
  for m in 0..=65535u16 {
   let a=oldvac(t,p,m,&c);let b=d[m as usize];
   if a!=u32::from(b){panic!("vacuum coefficient mismatch t={t} par={p} mask={m} w={} old={a} modern={b}",t^parity(m));}
   vacuum+=1;
  }
  // All j and an exact grid of synthetic theta masks, independently including off-domain w.
  for j in 0..16u8{for v in 0..256u16{
   let mask=(v*257).rotate_left((j%5)as u32)^u16::from(t);
   let w=t^parity(mask)^(1<<bit(j));
   for z in [w,w^1,w^128]{
    let a=oldcoef(&c,j,t,p,z,mask);let b=if z==w {modern::contracted(j as usize,z as usize,p as usize,mask as usize,&d) as u32}else{0};
    if a!=b{panic!("terminal coefficient mismatch t={t} par={p} j={j} w={z} m={mask} old={a} modern={b}");}terminal+=1;
   }
  }}
 }}
 println!("PASS vacuum coefficients={vacuum}, terminal synthetic coefficients={terminal}, c=41224, prime=65521, old coefficient=modern coefficient without sign or scale");
}
