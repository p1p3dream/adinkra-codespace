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
fn projection(mut z: Vec<i64>, ch: usize, u: usize) -> Vec<i64> {
    for k in 1..=16 {
        let mut n = vec![0; L];
        for i in 0..16 {
            let tmp = op(&z, ch, i, true, u);
            let v = op(&tmp, ch ^ (1 << i.min(15 - i)), i, false, u);
            for (o, b) in n.iter_mut().zip(v) {
                *o += b;
            }
        }
        for (b, y) in z.iter_mut().zip(n) {
            *b = md(*b - inv(k) * md(y));
        }
    }
    z
}
fn main() {
    use serde_json::{Value, json};
    let args: Vec<_> = std::env::args().collect();
    let f = |i: usize| serde_json::from_slice::<Value>(&std::fs::read(&args[i]).unwrap()).unwrap();
    let m = f(1);
    let old = f(2);
    assert_eq!(old["physical_native_top"], 43446);
    assert_eq!(m["rows"][0]["top_pair"][0], old["physical_native_top"]);
    let mut buf = String::new();
    io::stdin().read_to_string(&mut buf).unwrap();
    let key = "\"entries\":[";
    let mut s = Scan {
        b: buf.as_bytes(),
        s: buf.find(key).unwrap() + key.len(),
    };
    let subjects = [(1, 233, 255, 127), (3, 1, 24, 128), (1, 231, 254, 127)];
    let mut a = vec![vec![0; L]; subjects.len()];
    let mut terms = 0;
    while s.at() == b'[' {
        s.take(b'[');
        let _ = s.num();
        s.take(b',');
        let r = s.num();
        s.take(b',');
        let u = s.num();
        s.take(b',');
        s.take(b'[');
        let mut mask = 0;
        while s.at() != b']' {
            let j = s.num();
            assert!((0..16).contains(&j));
            mask |= 1usize << j;
            if s.at() == b',' { s.take(b',') } else { break }
        }
        s.take(b']');
        s.take(b',');
        let x = s.num();
        s.take(b',');
        let y = s.num();
        s.take(b']');
        for (i, &(grade, right, t, w)) in subjects.iter().enumerate() {
            if r == grade && u == right as i64 && fold(mask) ^ w == t {
                a[i][mask] = md(a[i][mask] + x * inv(y));
            }
        }
        terms += 1;
        if s.at() == b',' { s.take(b',') } else { break }
    }
    assert_eq!(terms, 216712);
    let mut values = vec![];
    for (v, &(_, u, t, _)) in a.into_iter().zip(subjects.iter()) {
        let z = projection(v, t, u);
        values.push((z[0], z[L - 1]));
    }
    assert_eq!(
        values[0].0,
        m["rows"][0]["raw_migrated_theta0"].as_i64().unwrap()
    );
    assert_eq!(values[1].1, m["rows"][1]["top_pair"][0].as_i64().unwrap());
    assert_eq!(
        values[2].0,
        m["rows"][1]["raw_migrated_theta0"].as_i64().unwrap()
    );
    let mut unit = vec![0; L];
    unit[0] = 1;
    let v = projection(unit, 24, 1);
    let unit24 = md(v[L - 1] * inv(v[0]));
    assert_eq!(unit24, 1);
    let z0 = md(-33854 * values[0].0);
    let z1 = md(unit24 * 31667 * values[2].0);
    let det = md(43446 * z1 - values[1].1 * z0);
    assert_eq!(det, m["determinant"].as_i64().unwrap());
    println!(
        "{}",
        json!({"prime":P,"new_forward_subjects_grade_right_t_w":subjects,"theta0_and_top":values,"reference_unit24":unit24,"independent_top_pair_matrix":[[43446,z0],[values[1].1,z1]],"unscaled_determinant":det,"rational_column_normalization":"multiply second column by c","normalized_determinant":md(C*det),"scope":"two odd grade-zero sourced directions only","replayed_330_rows":0})
    );
}
