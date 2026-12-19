fn chr(i: u32, m: u32) -> i128 {
    (-1i128).pow((i.count_ones() * m.count_ones() - (i & m).count_ones()) % 2)
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn main() {
    type K = (u32, u32, u32);
    use std::collections::{BTreeMap as M, BTreeSet as S};
    let blades = (0..512u32)
        .filter(|m| m.count_ones() <= 4)
        .collect::<Vec<_>>();
    let odd = blades
        .iter()
        .copied()
        .filter(|m| matches!(m.count_ones(), 2 | 3))
        .collect::<Vec<_>>();
    let even = blades
        .iter()
        .copied()
        .filter(|m| !odd.contains(m))
        .collect::<Vec<_>>();
    let key =
        |m: u32, k: usize| -> K { (m.count_ones(), m & 1, if k == 0 { 2 } else { (m >> k) & 1 }) };
    let keys = odd
        .iter()
        .flat_map(|&m| (0..9).map(move |k| key(m, k)))
        .collect::<S<_>>()
        .into_iter()
        .collect::<Vec<_>>();
    println!("{keys:?}");
    for j in 1..=4 {
        let mut seen = S::new();
        let mut table = vec![];
        for &i in blades.iter().filter(|m| m.count_ones() == j) {
            for &a in &even {
                if !seen.insert((i & 1, a.count_ones(), a & 1, (a & i).count_ones())) {
                    continue;
                }
                let mut r = vec![0i128; keys.len() + 2];
                for &m in &odd {
                    for k in 0..9 {
                        if i >> k & 1 == 1 {
                            r[keys.binary_search(&key(m, k)).unwrap()] += chr(m, a) * chr(m, i);
                        }
                    }
                }
                let n = if a == 0 { 15 } else { -1 };
                r[keys.len()] = n * (i & 1) as i128;
                r[keys.len() + 1] = n;
                table.push((i, a, r));
            }
        }
        let mut piv = M::<usize, Vec<i128>>::new();
        for (l, (_, _, r)) in table.iter().enumerate() {
            let mut r = r.clone();
            r.resize(r.len() + table.len(), 0);
            r[keys.len() + 2 + l] = 1;
            for (&i, v) in &piv {
                if r[i] == 0 {
                    continue;
                }
                let b = r[i];
                for j in 0..r.len() {
                    r[j] = v[i] * r[j] - b * v[j]
                }
                let d = r.iter().copied().fold(0, gcd).max(1);
                for u in &mut r {
                    *u /= d
                }
            }
            if let Some(i) = r.iter().position(|&a| a != 0) {
                if i >= keys.len() + 2 {
                    continue;
                }
                if i >= keys.len() {
                    let v = r[keys.len() + 2..]
                        .iter()
                        .enumerate()
                        .filter(|(_, x)| **x != 0)
                        .map(|(q, &x)| (table[q].0, table[q].1, x))
                        .collect::<Vec<_>>();
                    println!(
                        "grade {j} relation {v:?} gives {:?}",
                        &r[keys.len()..keys.len() + 2]
                    );
                }
                piv.insert(i, r);
            }
        }
        println!("grade {j} pivots {:?}", piv.keys());
    }
}
