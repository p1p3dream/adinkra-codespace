// Independent verifier: row contractions, opposite parity, descending exterior order.
use std::collections::BTreeMap as Map;
type F = Map<[u8; 5], i128>;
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
fn sign(b: u32) -> i128 {
    if b.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn act(m: u32, i: u8) -> Vec<(u32, i128)> {
    let mut ans = vec![];
    let a = 1u32 << i;
    let b = 1u32 << (31 - i);
    if m & a != 0 {
        ans.push((m ^ a, sign(m & !(a | (a - 1)))))
    }
    let mut f = 1;
    for p in 0..5 {
        if i >> p & 1 == 1 {
            f *= sign(((31 - i) & ((1 << p) - 1)) as u32)
        }
    }
    let n = i.count_ones();
    if (n * (n + 1) / 2 + 1 + 5 - n) % 2 != 0 {
        f = -f
    }
    if m & b == 0 {
        ans.push((m ^ b, f * sign(m & !(b | (b - 1)))))
    }
    ans
}
fn main() {
    let mut table = Map::<[u8; 3], Vec<(u32, i128)>>::new();
    let mut degrees = Map::new();
    for l in include_str!("mixedpair.tsv").lines() {
        let r = l.split_whitespace().collect::<Vec<_>>();
        let k: [u8; 3] = std::array::from_fn(|i| r[i + 1].parse().unwrap());
        let t = u32::from_str_radix(r[4], 16).unwrap();
        let a = r[0].parse::<i128>().unwrap();
        assert_eq!(k.len(), 3);
        assert!(k[0] <= k[1] && k[1] <= k[2]);
        for (j, n) in [9, 7, 7, 7, 7].into_iter().enumerate() {
            let w = k
                .into_iter()
                .chain((0..32u8).filter(|&d| t >> d & 1 == 1))
                .map(|x| if x >> j & 1 == 1 { 1 } else { -1 })
                .sum::<i32>();
            assert_eq!(n, w);
        }
        let d = t.count_ones();
        assert!(d >= 18 && d % 2 == 0);
        *degrees.entry(d).or_insert(0) += 1;
        table.entry(k).or_default().push((t, a));
    }
    intermediate(&table);
    println!("degree counts {degrees:?}");
    for (dim, idx) in [(10240, 0), (10240, 1), (1408, 0), (1408, 1)] {
        let mut seed = F::new();
        for row in std::fs::read_to_string(format!("row{dim}_{idx}.tsv"))
            .unwrap()
            .lines()
        {
            let a = row
                .split_whitespace()
                .map(|x| x.parse::<i128>().unwrap())
                .collect::<Vec<_>>();
            seed.insert(std::array::from_fn(|j| a[j] as u8), a[5]);
        }
        let mut roots = std::collections::VecDeque::from([(seed, 0)]);
        let mut span = Map::new();
        let mut counts = [0; 3];
        let mut touches = 0;
        let mut detections = 0;
        while let Some((r, h)) = roots.pop_front() {
            if !pivot(&mut span, r.clone()) {
                continue;
            }
            counts[h] += 1;
            for j in (0..5).rev() {
                let u = h + usize::from(j == 4);
                if u < if dim == 1408 { 2 } else { 3 } {
                    roots.push_back((lower(&r, j), u));
                }
            }
            let mut result = Map::new();
            let mut check = Map::new();
            for (&[i, a, b, c, d], &value) in &r {
                let mut prev = 99;
                for (j, k) in [
                    (a, [b, c, d]),
                    (b, [a, c, d]),
                    (c, [a, b, d]),
                    (d, [a, b, c]),
                ] {
                    if j == prev {
                        continue;
                    }
                    prev = j;
                    let Some(v) = table.get(&k) else { continue };
                    for &(m, q) in v {
                        for (n, s) in act(m, j) {
                            for (u, t) in act(n, i) {
                                let number = q * value * s * t;
                                put(&mut result, u, number);
                                if k[0] == 3 {
                                    put(&mut check, u, number)
                                }
                                touches += 1;
                            }
                        }
                    }
                }
            }
            assert!(result.is_empty());
            detections += check.len();
        }
        assert_eq!(
            counts,
            if dim == 1408 {
                [10, 50, 0]
            } else {
                [40, 200, 520]
            }
        );
        assert!(detections > 0);
        println!("{dim} anchor {idx} {counts:?} checks: {touches} signed entries, zero residual; omission detected at {detections} entries");
    }
}
fn intermediate(table: &Map<[u8; 3], Vec<(u32, i128)>>) {
    let mut start = F::new();
    for line in include_str!("row10240_1.tsv").lines() {
        let v = line
            .split_whitespace()
            .map(|x| x.parse::<i128>().unwrap())
            .collect::<Vec<_>>();
        start.insert(std::array::from_fn(|j| v[j] as u8), v[5]);
    }
    let mut todo = vec![start];
    let mut bb = Map::new();
    let mut proj = Map::new();
    let mut count = 0;
    let mut nonzero = 0;
    while let Some(f) = todo.pop() {
        if !pivot(&mut bb, f.clone()) {
            continue;
        }
        for j in 0..4 {
            todo.push(lower(&f, j));
        }
        for i in 0..32u8 {
            if i.count_ones() != 4 {
                continue;
            }
            let z = f
                .iter()
                .filter(|(k, _)| k[0] == i)
                .map(|(&k, &a)| (k[1..].to_vec(), a))
                .collect::<Map<_, _>>();
            if !pivot(
                &mut proj,
                z.iter()
                    .map(|(k, &a)| (<[u8; 4]>::try_from(k.as_slice()).unwrap(), a))
                    .collect(),
            ) {
                continue;
            }
            let mut res = Map::new();
            for (t, a) in z {
                for j in 0..4 {
                    if j > 0 && t[j - 1] == t[j] {
                        continue;
                    }
                    let mut l = t.clone();
                    let label = l.remove(j);
                    let k: [u8; 3] = l.try_into().unwrap();
                    if let Some(q) = table.get(&k) {
                        for &(m, d) in q {
                            for (n, s) in act(m, label) {
                                put(&mut res, n, s * a * d);
                                count += 1;
                            }
                        }
                    }
                }
            }
            nonzero += res.len();
        }
    }
    assert_eq!((bb.len(), proj.len(), count, nonzero), (40, 50, 176, 0));
    println!(
        "1144 intermediate {} top coordinates, {count} entries, {nonzero} nonzero",
        proj.len()
    );
}
