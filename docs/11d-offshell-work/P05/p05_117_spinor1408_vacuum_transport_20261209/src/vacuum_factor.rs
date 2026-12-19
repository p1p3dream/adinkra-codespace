use std::collections::HashMap;

const P: i64 = 65521;
const C: i64 = 41224;
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];

pub fn fold(m: u16) -> u8 {
    m as u8 ^ ((m >> 8) as u8).reverse_bits()
}
fn sg(n: u32) -> i64 {
    if n & 1 == 0 { 1 } else { -1 }
}
fn g(i: u8, p: u8) -> Option<(u8, i64)> {
    let b = 1 << i.min(15 - i);
    if (p & b != 0) != (i < 8) {
        return None;
    }
    let h = if i < 8 { 2 * H[i as usize] } else { 1 };
    Some((p ^ b, h * sg((p & (b - 1)).count_ones())))
}
#[derive(Default)]
pub struct VacuumFactor {
    memo: HashMap<(u8, u8, u16), i64>,
}
impl VacuumFactor {
    // Ratio from the theta-zero component at w xor fold(m) to the
    // (w,m) component in the same annihilator vacuum. u_par is 0 or 1.
    pub fn eval(&mut self, w: u8, u_par: u8, m: u16) -> i64 {
        assert!(u_par <= 1);
        if m == 0 {
            return 1;
        }
        if let Some(&z) = self.memo.get(&(w, u_par, m)) {
            return z;
        }
        let k = m.trailing_zeros() as u8;
        let p = 15 - k;
        let n = m ^ (1 << k);
        let pre = w ^ (1 << p.min(k));
        let mut a = 0;
        if let Some((out, x)) = g(p, pre) {
            assert_eq!(out, w);
            a += C * sg(w.count_ones() + u32::from(u_par)) * x * self.eval(pre, u_par, n);
        }
        if n >> p & 1 != 0 {
            a -= sg((n & ((1 << p) - 1)).count_ones()) * self.eval(w, u_par, n ^ (1 << p));
        }
        let z = (a * H[p as usize] * sg((n & ((1 << k) - 1)).count_ones())).rem_euclid(P);
        self.memo.insert((w, u_par, m), z);
        z
    }
}
