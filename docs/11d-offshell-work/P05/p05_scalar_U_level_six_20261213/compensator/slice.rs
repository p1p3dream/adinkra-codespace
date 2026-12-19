#![allow(dead_code)]
include!("../minimal_tower/edge641/nucleus.inc");
const P: i64 = 65521;
fn inv(x: i64) -> i64 {
    let (mut z, mut a, mut b) = (1, x, P - 2);
    while b > 0 {
        if b & 1 != 0 {
            z = z * a % P;
        }
        a = a * a % P;
        b /= 2;
    }
    z
}
fn bit(i: usize) -> usize {
    1 << (i % 8)
}
fn c(i: usize, x: usize) -> i64 {
    sign(x as u32, i % 8) * if i >= 8 && x & bit(i) != 0 { -1 } else { 1 }
}
fn spin(m: u32) -> (usize, Vec<i64>) {
    let b = (m >> 8).count_ones();
    let mut r = (0..256).map(|_| (-1i64).pow(b / 2)).collect::<Vec<_>>();
    let mut off = 0;
    for i in (0..16).rev() {
        if (m >> i) & 1 != 0 {
            for (j, x) in r.iter_mut().enumerate() {
                *x *= c(i, j ^ off);
            }
            off ^= bit(i);
        }
    }
    (off, r)
}
// Spin9 polynomial on Lambda^(2,4); on Lambda8 use the normalized
// invariant and its noncompact-direction derivatives, not a Spin10 projector.
fn b4(g: &[G], m: u32, roots: &[i64]) -> Form {
    let mut a = Form::from([(m, 1)]);
    for &e in roots {
        let mut z = Form::new();
        plus(&mut z, &a, -e);
        for i in 0..9 {
            for j in 0..i {
                let f = mul(g[i], g[j]);
                plus(&mut z, &act(f, &act(f, &a)), -1);
            }
        }
        a = z;
    }
    a
}
fn rank(r: &mut [Vec<i64>], p: i64) -> usize {
    let mut i = 0;
    for j in 0..r[0].len() {
        let Some(k) = (i..r.len()).find(|&k| r[k][j] != 0) else {
            continue;
        };
        r.swap(i, k);
        for k in i + 1..r.len() {
            let (a, b) = (r[i][j], r[k][j]);
            if b == 0 {
                continue;
            }
            for h in j..r[k].len() {
                r[k][h] = (a * r[k][h] - b * r[i][h]) % p;
            }
        }
        i += 1;
    }
    i
}
fn main() {
    let mu = |d: i64| ((16 - 2 * d).pow(2) - 16) / 2;
    for (j, k) in [(2, 2), (3, 2), (4, 2), (3, 3)] {
        let mut a = vec![];
        let cols = (0u32..65536)
            .filter(|t| t.count_ones() == k)
            .collect::<Vec<_>>();
        let mut checked = 0;
        for x in (0u32..65536).filter(|t| t.count_ones() == j) {
            let v = |y: u32| (-1i64).pow((x & y).count_ones());
            let row = cols.iter().map(|t| v(*t)).collect::<Vec<_>>();
            if k == 2 {
                assert_eq!(row.iter().sum::<i64>(), mu(j as i64));
            } else {
                for i in 0..16 {
                    let s: i64 = cols
                        .iter()
                        .zip(&row)
                        .filter(|(t, _)| **t & (1 << i) != 0)
                        .map(|(_, u)| *u)
                        .sum();
                    assert_eq!(
                        s + (0..16).filter(|&b| b != i).map(|b| v(1 << b)).sum::<i64>(),
                        mu(3) * v(1 << i)
                    );
                }
            }
            a.push(row);
            checked += 1;
        }
        let n = rank(&mut a, 32003);
        println!(
            "level {j}, degree {k}, all {checked} relations, slice rank {n}/{}",
            cols.len()
        );
    }
    let (_, o, ps) = seed();
    let mut mat = vec![];
    for form in std::iter::once(&o).chain(ps.iter()) {
        let mut t = vec![vec![0; 256]; 256];
        let mut ph = None;
        for (&m, &v) in form {
            let p = (m >> 8).count_ones() % 2;
            assert_eq!(ph.get_or_insert(p), &p);
            let (s, r) = spin(m);
            for j in 0..256 {
                t[j][j ^ s] += v * r[j];
            }
        }
        mat.extend(t);
    }
    let n = rank(&mut mat, 32003);
    println!(
        "660 concatenated image rank {n}/256; mu2 mu3 mu4 mu8 {:?}",
        [2, 3, 4, 8].map(mu)
    );
    assert_eq!(n, 256);
}
