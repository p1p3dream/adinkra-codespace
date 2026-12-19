// Integral second construction. On a pair S x S the cross Casimir is
// 11 - (sum g_i x g^i)^2. Work in the null creator/annihilator basis.
use std::collections::BTreeMap;
type Vec4 = BTreeMap<[u8; 4], i128>;
fn add(dst: &mut Vec4, z: &Vec4, n: i128) {
    for (&w, &m) in z {
        *dst.entry(w).or_default() += n * m;
    }
    dst.retain(|_, x| *x != 0);
}
fn cliff(v: &Vec4, j: usize) -> Vec4 {
    let mut out = Vec4::new();
    for (&w, &c) in v {
        let t = w[0] ^ w[j];
        let sign = |x: u8| if x.count_ones() % 2 == 0 { 1i128 } else { -1 };
        *out.entry(w).or_default() += c * sign(t);
        for i in 0..5 {
            let m = 1 << i;
            if t & m != 0 {
                let mut a = w;
                a[0] ^= m;
                a[j] ^= m;
                *out.entry(a).or_default() += 2 * c * sign(t & (m - 1));
            }
        }
    }
    out
}
fn projector(x: u8, k: usize) -> Vec4 {
    let mut z = Vec4::from([([x, 31, 31, 31], 1)]);
    for i in (0..6).rev() {
        if i == k {
            continue;
        }
        let mut r = Vec4::new();
        let i = i as i128;
        let eig = -130 + 52 * i - 4 * i * i;
        add(&mut r, &z, 33 - eig as i128);
        for j in 1..4 {
            add(&mut r, &cliff(&cliff(&z, j), j), -1);
        }
        z = r;
    }
    z
}
fn read(z: &Vec4, b: u8, t: u8) -> i128 {
    let mut v = 0;
    for (&[x, i, j, k], &c) in z {
        let mut a = [i, j, k];
        a.sort();
        if x ^ t == 31 && a == [b, 31, 31] {
            let p = (0..5)
                .filter(|h| t & (1 << h) != 0)
                .map(|h| h + 1)
                .sum::<u32>();
            v += if p % 2 == 0 { c } else { -c };
        }
    }
    v
}
fn main() {
    let test = [[63, -77, -45], [-7, 0, -8], [147, 77, 45]];
    for k in 1..=3 {
        let z = projector(0, k);
        for (i, b) in [0, 7, 15].into_iter().enumerate() {
            let r = read(&z, b, b);
            let s = if b == 0 {
                0
            } else {
                read(&projector(b, k), b, 0)
            };
            assert_eq!(r + s, test[i][k - 1] * [1105920, 16588800, 1105920][i]);
            println!("{i} {k}: {r} + {s}");
            if i == 1 && k == 1 {
                assert_ne!(r - s, 0);
            }
        }
    }
}
