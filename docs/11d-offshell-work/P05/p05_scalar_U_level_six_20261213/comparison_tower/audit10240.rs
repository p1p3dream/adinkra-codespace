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
    let mut base = Map::new();
    let h = (0..32u32)
        .filter(|x| x.count_ones() > 2)
        .fold(0u32, |m, x| m | (1 << x));
    for a in 1..5 {
        for b in a + 1..5 {
            let mut s = 2940;
            for i in 1..5 {
                if i != a && i != b {
                    if a > i {
                        s = -s
                    }
                    if b > i {
                        s = -s
                    }
                }
            }
            let mut t = 0u32;
            for v in [1 + (1 << a), 1 + (1 << b)]
                .into_iter()
                .chain((0..32u32).filter(|&d| h >> d & 1 == 1))
            {
                s *= sign(t >> v);
                t |= 1 << v;
            }
            base.insert(([30 - (1 << a) - (1 << b), 31, 31], t), s);
        }
    }
    for l in include_str!("joint10240.tsv").lines() {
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
        if k.iter().map(|m| 2 * m.count_ones() as i32 - 5).sum::<i32>() <= 9 {
            assert_eq!(base.remove(&(k, t)), Some(a));
        }
        let d = t.count_ones();
        assert!(d >= 18 && d % 2 == 0);
        *degrees.entry(d).or_insert(0) += 1;
        table.entry(k).or_default().push((t, a));
    }
    assert!(base.is_empty());
    println!("degree counts {degrees:?}, original six terms recovered");
    for idx in 0..2 {
        let mut seed = F::new();
        for row in std::fs::read_to_string(format!("row10240_{idx}.tsv"))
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
                if u < 3 {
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
                                if k[0] == 6 {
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
        assert_eq!(counts, [40, 200, 520]);
        assert!(detections > 0);
        println!("anchor {idx} {counts:?} checks: {touches} signed entries, zero residual; omission detected at {detections} entries");
    }
}
