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
// Forward action of the normalized antisymmetric left Clifford word (distinct labels).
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
                s *= 2 * h * sg(w & ((1 << b) - 1));
                w ^= 1 << b;
            }
            (0, 1) => {
                if occ != 0 {
                    return None;
                }
                s *= sg(w & ((1 << b) - 1));
                w ^= 1 << b;
            }
            _ => (),
        }
    }
    for _ in 0..n {
        s = md(s * 2 * C);
    }
    Some((w, md(s)))
}
fn main() {
    use serde_json::json;
    use std::collections::BTreeSet;
    let mut words = BTreeSet::from([0usize]);
    for i in 0..16 {
        words.insert(1 << i);
        for j in i + 1..16 {
            words.insert((1 << i) | (1 << j));
        }
    }
    for j in 3..=16 {
        for s in [0, 3, 8, 11] {
            let mask = (((1u32 << j) - 1) as u16).rotate_left(s);
            words.insert(mask as usize);
        }
    }
    let mut n = 0u64;
    let mut nz = 0u64;
    for (t, u) in [(22, 0), (24, 1)] {
        let mut v = vec![0; L];
        v[0] = 1;
        let z = projection(v, t, u);
        assert_ne!(z[0], 0);
        for i in 0..16 {
            assert!(op(&z, t, i, true, u).iter().all(|&x| x == 0));
        }
        for &word in &words {
            let mut y = z.clone();
            let mut ch = t;
            for j in (0..16).rev() {
                if word & (1usize << j) != 0 {
                    y = op(&y, ch, j, false, u);
                    ch ^= 1 << j.min(15 - j);
                }
            }
            assert_eq!(ch, t ^ fold(word));
            for m in 0..L {
                let pred = t ^ fold(m);
                let val = entry(word, pred)
                    .map(|(i, s)| {
                        assert_eq!(i, ch ^ fold(m));
                        md(s * z[m])
                    })
                    .unwrap_or(0);
                assert_eq!(y[m], val, "word={word} theta={m}");
                nz += u64::from(val != 0);
                n += 1;
            }
        }
    }
    println!(
        "{}",
        json!({"prime":P,"c":C,"all_degree_two_words":120,"distinct_words":words.len(),"degrees_tested":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16],"right_parities_tested":2,"native_coefficient_comparisons":n,"nonzero_coefficients":nz,"physical_reads":0,"scope":"creator action on actual annihilator-kernel states only"})
    );
}
