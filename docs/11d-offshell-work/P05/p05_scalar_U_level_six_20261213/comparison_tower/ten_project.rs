use std::collections::{BTreeMap as M, BTreeSet as Set};
fn chi(m: u32, k: u32) -> i128 {
    (-1i128).pow(m.count_ones() * k.count_ones() - (m & k).count_ones())
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn val(j: i128, r: i128) -> i128 {
    (j - r) * (9 - j - r) - r
}
fn test(j: u32, p0: i128) {
    let sets: Vec<_> = (0u32..512).filter(|x| x.count_ones() == j).collect();
    let skew: Vec<_> = (0u32..512)
        .filter(|m| matches!(m.count_ones(), 2 | 3))
        .collect();
    let k = (1 << j) - 1;
    let key = |m: u32, i: u32| [m, m & i, m & k, m & i & k, k & i].map(u32::count_ones);
    let mut rep = M::new();
    for &m in &skew {
        for &i in &sets {
            rep.entry(key(m, i)).or_insert((m, i));
        }
    }
    let idx: M<_, _> = rep.keys().enumerate().map(|(l, &r)| (r, l)).collect();
    let n = idx.len();
    let mut a = vec![vec![0i128; n]; n];
    for (&(m, i), r) in rep.values().zip(a.iter_mut()) {
        for &b in &sets {
            if (b ^ i).count_ones() == 2 {
                r[idx[&key(m, b)]] += 1
            }
        }
    }
    let mut data = Set::new();
    for &i in &sets {
        for m in (0u32..512).filter(|m| matches!(m.count_ones(), 0 | 1 | 4)) {
            let mut z = vec![0; n + j as usize + 1];
            for &s in &skew {
                z[idx[&key(s, i)]] += chi(s, i) * chi(s, m)
            }
            z[n + (k & i).count_ones() as usize] = if m == 0 { 15 } else { -1 };
            data.insert(z);
        }
    }
    let mut rhs = M::new();
    for h in 0..=j {
        let mut w: Vec<i128> = (0..=j).map(|q| i128::from(q == j)).collect();
        for z in 0..=j {
            if z == h {
                continue;
            }
            let v = w.clone();
            for &i in &sets {
                let y = (i & k).count_ones() as usize;
                w[y] = sets
                    .iter()
                    .filter(|&&b| (b ^ i).count_ones() == 2)
                    .map(|&b| v[(b & k).count_ones() as usize])
                    .sum::<i128>()
                    - val(j as i128, z as i128) * v[y];
            }
        }
        assert_ne!(*w.last().unwrap(), 0);
        rhs.insert(h, w);
    }
    println!("G{j} columns {n} rows {} rhs {rhs:?}", data.len());
    for subset in 1..(1 << (j + 1)) {
        if (subset as u32).count_ones() != j {
            continue;
        }
        let kept: Vec<_> = (0..=j).filter(|i| subset >> i & 1 == 1).collect();
        let mut eq: Vec<Vec<i128>> = (0..n)
            .map(|i| (0..n).map(|l| i128::from(i == l)).collect())
            .collect();
        for &r in &kept {
            let old = eq.clone();
            for (i, y) in eq.iter_mut().enumerate() {
                for l in 0..n {
                    y[l] = -val(j as i128, r as i128) * old[i][l];
                    for p in 0..n {
                        y[l] += a[i][p] * old[p][l];
                    }
                }
            }
        }
        for e in &mut eq {
            e.resize(n + kept.len(), 0)
        }
        for r in &data {
            let mut e = r[..n].to_vec();
            for h in &kept {
                e.push(r[n..].iter().zip(&rhs[h]).map(|(x, y)| x * y).sum())
            }
            eq.push(e);
        }
        let mut piv = M::<usize, Vec<i128>>::new();
        let mut bad = Set::new();
        for mut row in eq {
            for x in &mut row {
                *x = x.rem_euclid(p0);
            }
            for c in 0..n {
                let t = row[c];
                if t == 0 {
                    continue;
                }
                if let Some(v) = piv.get(&c) {
                    for l in c..row.len() {
                        row[l] = (row[l] - t * v[l]).rem_euclid(p0);
                    }
                    continue;
                }
                let (mut inv, mut b, mut r) = (1, t, p0 - 2);
                while r > 0 {
                    if r % 2 == 1 {
                        inv = inv * b % p0
                    }
                    b = b * b % p0;
                    r /= 2
                }
                for x in &mut row {
                    *x = *x * inv % p0
                }
                assert_eq!(row[c], 1);
                piv.insert(c, row.clone());
                break;
            }
            if row[..n].iter().all(|&x| x == 0) {
                for (l, &h) in kept.iter().enumerate() {
                    if row[n + l] != 0 {
                        bad.insert(h);
                    }
                }
            }
        }
        println!(
            "G{j} p={p0} mask {subset} deficiency {} residual {bad:?}",
            n - piv.len()
        );
    }
}
fn main() {
    for p in [65521, 1000003] {
        for j in 1..=4 {
            test(j, p)
        }
    }
}
