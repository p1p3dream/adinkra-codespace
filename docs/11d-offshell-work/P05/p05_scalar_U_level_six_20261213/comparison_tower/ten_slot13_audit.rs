// No modular arithmetic or orbit reconstruction. Check integral exterior tensors.
use std::collections::BTreeMap;
type Z = BTreeMap<u32, i128>;
fn parity(n: usize) -> i128 {
    if n % 2 == 0 {
        1
    } else {
        -1
    }
}
fn insert(v: &mut Z, a: &[usize], x: i128) {
    let mut s = 0u32;
    let mut n = 0;
    for &i in a {
        if s >> i & 1 == 1 {
            return;
        }
        n += (s >> i).count_ones() as usize;
        s |= 1 << i;
    }
    *v.entry(s).or_default() += parity(n) * x;
}
fn masks(x: u32) -> Vec<usize> {
    (0..32).filter(|i| (x >> i) & 1 == 1).collect()
}
fn check(t: &Z, k: usize) -> bool {
    let mut images = vec![Z::new(); 6];
    for (&w, &c) in t {
        let m = masks(w);
        assert_eq!(m.len(), k);
        for i in 0..5 {
            assert_eq!(
                k,
                (if k == 13 && i >= 2 { 1 } else { 3 })
                    + 2 * m.iter().filter(|a| (*a >> i) & 1 == 1).count()
            );
        }
        for (i, &a) in m.iter().enumerate() {
            for j in 0..5 {
                if a >> j & 1 == 0 {
                    continue;
                }
                let mut b = m.clone();
                b[i] ^= 1 << j;
                let mut n = (a & ((1 << j) - 1)).count_ones();
                if j < 4 {
                    if a >> (j + 1) & 1 == 1 {
                        continue;
                    }
                    b[i] ^= 2 << j;
                    n *= 2;
                } else {
                    n += a.count_ones();
                }
                insert(&mut images[j], &b, c * parity(n as usize));
            }
            for l in i + 1..k {
                if a ^ m[l] != 31 {
                    continue;
                }
                let h = masks(a as u32);
                let mut n = h.len() * (h.len() + 1) / 2;
                for b in h {
                    n += (m[l] & ((1 << b) - 1)).count_ones() as usize;
                }
                let mut b = m.clone();
                b.remove(l);
                b.remove(i);
                insert(&mut images[5], &b, c * parity(n + i + l - 1));
            }
        }
    }
    images.iter().all(|v| v.values().all(|&x| x == 0))
}
fn main() {
    let mut a = Z::new();
    let mut b = Z::new();
    for l in std::fs::read_to_string(std::env::args().nth(1).unwrap())
        .unwrap()
        .lines()
    {
        let mut f = l.split_whitespace();
        let t = match f.next().unwrap() {
            "13" => &mut a,
            "5" => &mut b,
            _ => panic!(),
        };
        assert!(t
            .insert(
                f.next().unwrap().parse().unwrap(),
                f.next().unwrap().parse().unwrap()
            )
            .is_none());
        assert!(f.next().is_none());
    }
    for (t, k) in [(&a, 13), (&b, 5)] {
        assert!(!t.is_empty() && check(t, k));
        let mut z = t.clone();
        let f = *z.keys().next().unwrap();
        *z.get_mut(&f).unwrap() *= -1;
        assert!(!check(&z, k));
        z.remove(&f);
        assert!(!check(&z, k));
        println!("degree {k}: {} terms, five simple roots and symplectic trace zero, sign and omission rejected",t.len());
    }
    let mut dots = Z::new();
    for (&u, &c) in &a {
        for (&v, &d) in &b {
            if u & v == v {
                let w = u ^ v;
                let mut m = masks(v);
                m.extend(masks(w));
                let mut r = Z::new();
                insert(&mut r, &m, c * d);
                *dots.entry(w).or_default() += r[&u];
            }
        }
    }
    dots.retain(|_, c| *c != 0);
    println!(
        "nonzero contractions {}, first {:?}",
        dots.len(),
        dots.first_key_value()
    );
    assert!(!dots.is_empty());
}
