// Exact separating rows for a single top spinor, no exterior-word ranks.
use std::collections::BTreeMap;
fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}
fn normalize(v: &mut [i64]) {
    let g = v.iter().copied().fold(0, gcd);
    if g != 0 {
        for a in v {
            *a /= g
        }
    }
}
fn separate(rows: &[Vec<i64>]) -> Option<Vec<i64>> {
    let n = rows.len();
    let last = rows[0].len() - 1;
    let mut p = BTreeMap::<usize, Vec<i64>>::new();
    for (i, row) in rows.iter().enumerate() {
        let mut r = row.clone();
        r.extend((0..n).map(|j| i64::from(i == j)));
        for (&c, b) in &p {
            let (a, d) = (b[c], r[c]);
            for (u, t) in r.iter_mut().zip(b) {
                *u = *u * a - t * d
            }
            normalize(&mut r)
        }
        if let Some(c) = (0..last).find(|&k| r[k] != 0) {
            p.insert(c, r);
        } else if r[last] != 0 {
            let mut out = r[last + 1..].to_vec();
            normalize(&mut out);
            return Some(out);
        }
    }
    None
}
fn main() {
    let mut masks = vec![];
    for m in 1..32u32 {
        let mut ok = true;
        for r in 0..=4 {
            if m >> r & 1 == 0 {
                continue;
            }
            let i = (1u32 << r) - 1;
            let mut sets = BTreeMap::<_, Vec<u32>>::new();
            for j in 0..512u32 {
                let s = j.count_ones();
                let l = (i ^ j).count_ones();
                if m >> s & 1 == 1 && [2, 3].contains(&(l % 4)) {
                    sets.entry((s, (i & j).count_ones()))
                        .or_default()
                        .push(j ^ i);
                }
            }
            let mut rows = BTreeMap::new();
            for a in (0u32..512).filter(|a| [0, 1, 4].contains(&a.count_ones())) {
                let mut v: Vec<_> = sets
                    .values()
                    .map(|t| {
                        t.iter()
                            .map(|b| {
                                (-1i64).pow(a.count_ones() * b.count_ones() - (a & b).count_ones())
                            })
                            .sum::<i64>()
                    })
                    .collect();
                v.push(if a == 0 { 15 } else { -1 });
                let key = (a.count_ones(), (i & a).count_ones());
                if let Some(w) = rows.insert(key, v.clone()) {
                    assert_eq!(w, v)
                }
            }
            let data = rows.values().cloned().collect::<Vec<_>>();
            if let Some(cert) = separate(&data) {
                let val = (0..data[0].len())
                    .map(|k| data.iter().zip(&cert).map(|(v, &a)| a * v[k]).sum::<i64>())
                    .collect::<Vec<_>>();
                assert!(val[..sets.len()].iter().all(|&x| x == 0));
                assert_ne!(val[sets.len()], 0);
                if [(29, 0), (27, 0), (14, 2), (10, 1), (18, 1), (6, 1)].contains(&(m, r)) {
                    println!(
                        "mask {m} output {r} sets {:?} rows {rows:?} dual {cert:?} product {val:?}",
                        sets.keys().collect::<Vec<_>>()
                    );
                }
                ok = false;
            }
        }
        if ok {
            masks.push(m)
        }
    }
    println!(
        "survive {:?}",
        masks
            .iter()
            .map(|m| (0..5).filter(|i| m >> i & 1 == 1).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    );
    for m in masks {
        assert!((m & 28).count_ones() >= 2);
        assert!(m & 1 == 0 || m & 12 == 12);
        assert!(m & 16 != 0 || m & 1 != 0);
    }
}
