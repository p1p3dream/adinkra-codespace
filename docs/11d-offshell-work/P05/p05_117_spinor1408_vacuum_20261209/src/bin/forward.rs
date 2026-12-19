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
    if x.count_ones() % 2 == 0 { 1 } else { -1 }
}
fn fold(m: usize) -> usize {
    (m & 255) ^ (((m >> 8) as u8).reverse_bits() as usize)
}
// Forward action on the subspace with w xor fold(m) fixed to ch.
// After either a creator or a dual, its new value is ch xor 2^min(i,15-i).
fn op(a: &[i64], ch: usize, i: usize, dual: bool, up: usize) -> Vec<i64> {
    let j = if dual { 15 - i } else { i };
    let k = 15 - j;
    let bit = j.min(k);
    let h = if dual { inv(md(4 * H[i])) } else { 1 };
    let mut b = vec![0; L];
    for (m, &v) in a.iter().enumerate() {
        if v == 0 {
            continue;
        }
        let w = ch ^ fold(m);
        let x = md(h * v);
        let p = sg(w) * sg(up);
        if m & (1 << j) == 0 {
            b[m ^ (1 << j)] += x * p * sg(m & ((1 << j) - 1))
        }
        if m & (1 << k) != 0 {
            b[m ^ (1 << k)] += x * p * H[j] * sg(m & ((1 << k) - 1))
        }
        if ((w >> bit) & 1 == 1) == (j < 8) {
            let gamma = sg(w & ((1 << bit) - 1)) * if j < 8 { 2 * sg(bit & 5) } else { 1 };
            b[m] += x * gamma * if dual { -C } else { C };
        }
    }
    for x in &mut b {
        *x = md(*x)
    }
    b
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
        if neg { md(-n) } else { n }
    }
}
fn main() {
    let mut buf = String::new();
    io::stdin().read_to_string(&mut buf).unwrap();
    let key = "\"entries\":[";
    let mut s = Scan {
        b: buf.as_bytes(),
        s: buf.find(key).unwrap() + key.len(),
    };
    use serde_json::{Value, json};
    let v: Value =
        serde_json::from_slice(&std::fs::read(std::env::args().nth(1).unwrap()).unwrap()).unwrap();
    let u0 = v["u"].as_u64().unwrap() as usize;
    let out = v["t"].as_u64().unwrap() as usize;
    let r0 = v["r"].as_i64().unwrap();
    let expected = v["theta_zero"].as_i64().unwrap();
    assert_eq!(v["left_compact_mask"], 128);
    let par = u0;
    let mut a = vec![0; L];
    let (mut rows, mut slice) = (0, 0);
    while s.at() == b'[' {
        s.take(b'[');
        let _o = s.num();
        s.take(b',');
        let r = s.num();
        s.take(b',');
        let u = s.num();
        s.take(b',');
        s.take(b'[');
        let mut m = 0;
        while s.at() != b']' {
            let n = s.num() as usize;
            assert!(n < 16 && m & (1 << n) == 0);
            m |= 1 << n;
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
        if r == r0 && u == u0 as i64 && (128 ^ fold(m)) == out {
            a[m] = md(a[m] + n * inv(d));
            slice += 1
        }
        if s.at() == b',' {
            s.take(b',')
        } else {
            break;
        }
    }
    s.take(b']');
    assert_eq!(rows, 216712);
    // Project onto number eigenvalue zero via the minimal polynomial, not the archived product of 16 elementary vacuum projectors.
    let mut z = a;
    for k in 1..=16 {
        let mut n = vec![0; L];
        for i in 0..16 {
            let tmp = op(&z, out, i, true, par);
            let back = op(&tmp, out ^ (1 << i.min(15 - i)), i, false, par);
            for (n, b) in n.iter_mut().zip(back) {
                *n += b
            }
        }
        let iv = inv(k);
        for (z, n) in z.iter_mut().zip(n) {
            *z = md(*z - iv * md(n))
        }
    }
    assert_eq!(z[0], expected);
    for i in 0..16 {
        assert!(op(&z, out, i, true, par).iter().all(|x| *x == 0));
    }
    println!(
        "{}",
        json!({"input_terms":rows,"contributing_terms":slice,"r":r0,"t":out,"u":u0,"forward_theta_zero":z[0],"annihilators_verified_on_all_65536_masks":16,"nonzero_vacuum_entries_in_sector":z.iter().filter(|&&x|x!=0).count(),"method":"forward native number polynomial at delta=1"})
    );
}
