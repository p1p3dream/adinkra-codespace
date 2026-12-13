use std::io::{self, Read};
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
struct Scan<'a> {
    b: &'a [u8],
    s: usize,
}
impl Scan<'_> {
    fn at(&self) -> u8 {
        self.b[self.s]
    }
    fn take(&mut self, c: u8) {
        assert_eq!(self.at(), c);
        self.s += 1
    }
    fn num(&mut self) -> i64 {
        let neg = self.at() == b'-';
        if neg {
            self.s += 1
        };
        assert!(self.at().is_ascii_digit());
        let mut n = 0;
        while self.at().is_ascii_digit() {
            n = md(10 * n + (self.at() - b'0') as i64);
            self.s += 1
        }
        if neg {
            md(-n)
        } else {
            n
        }
    }
}
use std::collections::{BTreeMap, HashMap};
fn gamma(i: usize, w: usize) -> i64 {
    let b = i.min(15 - i);
    if ((w >> b) & 1 == 1) != (i < 8) {
        return 0;
    }
    sg(w & ((1 << b) - 1)) * if i < 8 { 2 * sg(b & 5) } else { 1 }
}
fn cov(ch: usize, par: usize) -> Vec<u16> {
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
fn contracted(j: usize, w: usize, u: usize, k: usize, cov: &[u16]) -> i64 {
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
fn main() {
    assert_eq!(md(4 * 49141), 1);
    let args: Vec<_> = std::env::args().collect();
    assert!(args.len() == 2 || args.len() == 3);
    let mut buf = String::new();
    io::stdin().read_to_string(&mut buf).unwrap();
    let key = "\"entries\":[";
    let mut s = Scan {
        b: buf.as_bytes(),
        s: buf.find(key).unwrap() + key.len(),
    };
    let mut seed = HashMap::new();
    let mut rows = 0;
    while s.at() == b'[' {
        s.take(b'[');
        let _o = s.num();
        s.take(b',');
        let r = s.num() as usize;
        s.take(b',');
        let u = s.num() as usize;
        s.take(b',');
        s.take(b'[');
        let mut k = 0;
        while s.at() != b']' {
            let n = s.num() as usize;
            assert!(n < 16 && k & (1 << n) == 0);
            k |= 1 << n;
            if s.at() == b',' {
                s.take(b',')
            } else {
                break;
            }
        }
        s.take(b']');
        s.take(b',');
        let n = s.num();
        s.take(b',');
        let d = s.num();
        s.take(b']');
        rows += 1;
        *seed.entry((r, u, k)).or_insert(0) += md(n * inv(d));
        if s.at() == b',' {
            s.take(b',')
        } else {
            break;
        }
    }
    s.take(b']');
    assert_eq!(rows, 216712);
    let duals: Vec<_> = (0..512).map(|v| cov(v & 255, v >> 8)).collect();
    if args.len() == 3 {
        // A query is r,j,t,u,w: any source and output masks in the archived lambda chart.
        let mut sectors: HashMap<_, Vec<_>> = HashMap::new();
        for ((r, u, k), v) in seed {
            sectors.entry((r, u, fold(k))).or_default().push((k, md(v)));
        }
        let req = std::fs::read_to_string(&args[2]).unwrap();
        let mut out = String::new();
        for l in req.lines() {
            let a: Vec<usize> = l.split_whitespace().map(|v| v.parse().unwrap()).collect();
            let [r, j, t, u, w]: [usize; 5] = a.try_into().unwrap();
            assert!(r < 5 && j < 16 && t < 256 && u < 256 && w < 256);
            let d = &duals[t + 256 * (u.count_ones() % 2) as usize];
            let block = sectors.get(&(r, u, w ^ t ^ (1 << j.min(15 - j))));
            let mut x = 0;
            if let Some(b) = block {
                for &(k, v) in b {
                    x = md(x + v * contracted(j, w, u, k, d));
                }
            }
            out.push_str(&format!("{r} {j} {t} {u} {w} {x}\n"));
        }
        std::fs::write(&args[1], out).unwrap();
        return;
    }
    let mut out = BTreeMap::new();
    for (&(r, u, k), &v) in &seed {
        let v = md(v);
        if v == 0 {
            continue;
        }
        for w in [192usize, 63] {
            for j in 0..16usize {
                let t = w ^ fold(k) ^ (1 << j.min(15 - j));
                let p = (u.count_ones() & 1) as usize;
                let n = contracted(j, w, u, k, &duals[t + 256 * p]);
                if n != 0 {
                    *out.entry((r, j, t, u, w)).or_insert(0i64) += n * v;
                }
            }
        }
    }
    let mut entries = Vec::new();
    for ((r, j, t, u, w), s) in out {
        let x = md(s);
        if x != 0 {
            entries.push(format!("[{r},{j},{t},{u},{w},{x}]"))
        }
    }
    std::fs::write(&args[1], format!("[{}]", entries.join(","))).unwrap();
    println!("{} nonzero chart entries", entries.len());
}
