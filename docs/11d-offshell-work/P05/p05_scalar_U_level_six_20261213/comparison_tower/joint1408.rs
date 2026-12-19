// Verify the joint two-output kernel on an explicit polynomial ray section.
use std::collections::BTreeMap as Map;
type F = Map<[u8; 5], i128>;
type Row = Map<usize, i128>;
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn put<K: Ord + Copy>(r: &mut Map<K, i128>, k: K, x: i128) {
    *r.entry(k).or_default() += x;
    if r[&k] == 0 {
        r.remove(&k);
    }
}
fn pivot<K: Ord + Copy>(b: &mut Map<K, Map<K, i128>>, mut v: Map<K, i128>) -> bool {
    while let Some((&k, _)) = v.last_key_value() {
        let g = v.values().copied().fold(0, gcd);
        for x in v.values_mut() {
            *x /= g
        }
        if let Some(t) = b.get(&k) {
            let (a, d) = (v[&k], t[&k]);
            let c = gcd(a, d);
            for x in v.values_mut() {
                *x *= d / c
            }
            for (&j, &y) in t {
                put(&mut v, j, -a / c * y)
            }
        } else {
            b.insert(k, v);
            return true;
        }
    }
    false
}
fn lower(v: &F, j: u8) -> F {
    let mut out = F::new();
    for (&k, &a) in v {
        for i in 0..5 {
            if (k[i] >> j) & 3 != 1 || (i >= 2 && k[i] == k[i - 1]) {
                continue;
            }
            let mut l = k;
            l[i] ^= if j == 4 { 16 } else { 3 << j };
            let mult = if i == 0 {
                1
            } else {
                l[1..].iter().filter(|&&x| x == l[i]).count() as i128
            };
            l[1..].sort_unstable();
            put(&mut out, l, a * mult)
        }
    }
    out
}
fn sgn(m: u32) -> i128 {
    if m.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn c(m: u32, i: u8) -> Vec<(u32, i128)> {
    let mut ans = vec![];
    let lo = 1u32 << i;
    let hi = 1u32 << (31 - i);
    if m & lo != 0 {
        ans.push((m ^ lo, sgn(m & (lo - 1))))
    }
    if m & hi == 0 {
        ans.push((m ^ hi, -sgn((i & 10) as u32) * sgn(m & (hi - 1))))
    }
    ans
}
fn wt(a: &[u8], m: u32) -> [i32; 5] {
    std::array::from_fn(|i| {
        a.iter()
            .copied()
            .chain((0u8..32).filter(|&j| m >> j & 1 == 1))
            .map(|j| if j >> i & 1 == 0 { -1 } else { 1 })
            .sum()
    })
}
fn emit(rr: &[F], k: [u8; 3], m: u32) -> Row {
    let mut z = Row::new();
    for j in 0..32 {
        for i in 0..32 {
            let mut key = [i, j, k[0], k[1], k[2]];
            key[1..].sort();
            for (l, r) in rr.iter().enumerate() {
                let Some(&a) = r.get(&key) else { continue };
                for (y, d) in c(m, j) {
                    for (b, e) in c(y, i) {
                        put(&mut z, (l << 32) | b as usize, a * d * e)
                    }
                }
            }
        }
    }
    z
}
fn main() {
    let mut inputs = vec![];
    let core = (0..32u32)
        .filter(|i| i.count_ones() >= 3)
        .fold(0u32, |a, i| a | 1 << i);
    for i in 1..5 {
        for j in i + 1..5 {
            let k = [30 ^ (1 << i) ^ (1 << j), 31, 31];
            let m = core | (1u32 << (1 + (1 << i))) | (1 << (1 + (1 << j)));
            let eps = if (i + j) % 2 == 1 { 1 } else { -1 };
            let s = eps
                * sgn(core & ((1 << (1 + (1 << i))) - 1))
                * sgn(core & ((1 << (1 + (1 << j))) - 1));
            inputs.push((k, m, -242 * s));
        }
    }
    for l in include_str!("joint1408.tsv").lines() {
        let a = l.split_whitespace().collect::<Vec<_>>();
        assert_eq!(a.len(), 5);
        let k = std::array::from_fn(|j| a[j + 1].parse::<u8>().unwrap());
        assert!(wt(&k, 0).iter().sum::<i32>() > 9);
        inputs.push((
            k,
            u32::from_str_radix(a[4], 16).unwrap(),
            a[0].parse().unwrap(),
        ));
    }
    assert_eq!(inputs.len(), 42);
    let mut terms = Map::new();
    for &(k, m, _) in &inputs {
        assert_eq!(wt(&k, m), [9, 7, 7, 7, 7]);
        assert!(matches!(m.count_ones(), 18 | 20 | 22 | 24));
        *terms.entry(m.count_ones()).or_insert(0) += 1;
    }
    println!("degree counts {terms:?}");
    for idx in 0..2 {
        let mut r = F::new();
        for line in std::fs::read_to_string(format!("row1408_{idx}.tsv"))
            .unwrap()
            .lines()
        {
            let a = line
                .split_whitespace()
                .map(|x| x.parse::<i128>().unwrap())
                .collect::<Vec<_>>();
            r.insert(std::array::from_fn(|j| a[j] as u8), a[5]);
        }
        let mut rr = vec![];
        let mut b = Map::new();
        let mut q = vec![(r, 0)];
        while let Some((v, d)) = q.pop() {
            if !pivot(&mut b, v.clone()) {
                continue;
            }
            for j in 0..5 {
                let nd = d + usize::from(j == 4);
                if nd < 2 {
                    q.push((lower(&v, j), nd));
                }
            }
            rr.push(v);
        }
        assert_eq!(rr.len(), 60);
        let mut z = Row::new();
        let mut reached = 0;
        for (j, &(k, m, s)) in inputs.iter().enumerate() {
            let r = emit(&rr, k, m);
            reached += usize::from(!r.is_empty());
            for (l, y) in r {
                put(&mut z, l, y * s)
            }
            if j == 5 {
                println!("row {idx} before correction: {} entries", z.len());
                assert_eq!(z.is_empty(), idx == 1);
            }
        }
        println!(
            "row {idx}: {} terms individually visible, {} nonzero entries after summation",
            reached,
            z.len()
        );
        assert!(z.is_empty());
        if idx == 0 {
            assert!(reached >= 36);
        }
    }
}
