use std::collections::{BTreeMap, BTreeSet};
type W = Vec<i64>;
type Ch = BTreeMap<W, i64>;
// Decompose by multiplying by the Weyl denominator in the Laurent ring.
fn decomp(mut z: Ch, n: usize) -> Ch {
    let roots = (0..n).flat_map(|i| {
        let mut e = vec![0; n];
        e[i] = 2;
        let mut v = vec![e.clone()];
        for j in i + 1..n {
            for h in [-2, 2] {
                let mut r = e.clone();
                r[j] = h;
                v.push(r);
            }
        }
        v
    });
    for r in roots {
        for (mut w, k) in z.clone() {
            for i in 0..n {
                w[i] -= r[i];
            }
            *z.entry(w).or_default() -= k;
        }
        z.retain(|_, k| *k != 0);
    }
    z.retain(|w, _| w[n - 1] >= 0 && w.windows(2).all(|p| p[0] >= p[1]));
    z
}
fn power(n: usize, k: usize, symmetric: bool) -> Ch {
    let mut a = vec![Ch::new(); k + 1];
    a[0].insert(vec![0; n], 1);
    for b in 0..1 << n {
        for r in 1..=k {
            let j = if symmetric { r } else { k + 1 - r };
            for (mut w, c) in a[j - 1].clone() {
                for i in 0..n {
                    w[i] += if b >> i & 1 == 1 { 1 } else { -1 }
                }
                *a[j].entry(w).or_default() += c;
            }
        }
    }
    a.pop().unwrap()
}
fn d5(w: &[i64]) -> i128 {
    let mut a = 1i128;
    let mut b = 1i128;
    let rho = [8i128, 6, 4, 2, 0];
    for i in 0..5 {
        for j in i + 1..5 {
            let x = rho[i] + w[i] as i128;
            let y = rho[j] + w[j] as i128;
            a *= x * x - y * y;
            b *= rho[i] * rho[i] - rho[j] * rho[j];
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
fn tally(label: &str, s: &str, j: usize) -> Option<i128> {
    let mut seen = BTreeSet::new();
    let mut n = 0;
    for l in s.lines().filter(|l| l.starts_with(label)) {
        let a = l
            .replace(['[', ']', ','], "")
            .split_whitespace()
            .skip(1)
            .map(|s| s.parse::<i64>().unwrap())
            .collect::<W>();
        if !seen.insert(a[..5].to_vec()) || a[4] < 0 || a[j] < 0 || a[j] > a[7] {
            return None;
        }
        n += a[j] as i128 * d5(&a) * if a[4] == 0 { 1 } else { 2 };
    }
    (seen.len() == 126).then_some(n)
}
fn main() {
    let ext = decomp(power(4, 3, false), 4);
    let sym = decomp(power(4, 3, true), 4);
    println!("Spin9 wedge3 {ext:?} sym3 {sym:?}");
    let shared = ext
        .keys()
        .filter(|w| sym.contains_key(*w))
        .cloned()
        .collect::<WList>();
    assert_eq!(shared, vec![vec![3, 1, 1, 1]]);
    assert_eq!(ext[&shared[0]] * sym[&shared[0]], 1);
    let p = power(5, 3, false);
    let e = decomp(p.clone(), 5);
    assert_eq!(e[&vec![3, 3, 1, 1, 1]], 1);
    let mut t = Ch::new();
    for (v, b) in p {
        for i in 0..11 {
            let mut w = v.clone();
            if i < 10 {
                w[i / 2] += if i % 2 == 0 { 2 } else { -2 };
            }
            *t.entry(w).or_default() += b
        }
    }
    let e4 = decomp(power(5, 4, false), 5);
    assert!(!e4.contains_key(&vec![4; 5]));
    for c in [decomp(t, 5), decomp(power(5, 5, false), 5)] {
        println!("degree five support {c:?}");
        for w in [vec![5, 3, 3, 3, 1], vec![5, 5, 3, 3, 1]] {
            assert!(!c.contains_key(&w));
        }
    }
    let z = std::fs::read_to_string("g_rank.log").unwrap();
    let b = std::fs::read_to_string("g_joint.log").unwrap();
    let dims = [
        tally("bounds", &z, 11),
        tally("bounds", &z, 13),
        tally("joint", &b, 10),
    ];
    assert_eq!(dims, [Some(65536); 3]);
    println!("A, T', both: {dims:?}");
    assert_eq!(tally("bounds", z.split_once('\n').unwrap().1, 11), None);
    println!("omitted position rejected");
}
type WList = Vec<W>;
