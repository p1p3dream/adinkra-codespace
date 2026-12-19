// Flat of all nonzero support rows; columns in [-1,1]. Integer elimination only.
use std::collections::{BTreeMap, BTreeSet};
type W = [i64; 5];
type R = Vec<W>;
fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}
fn pivot(a: W) -> usize {
    a.iter().position(|&x| x != 0).unwrap()
}
fn norm(a: W) -> W {
    let mut g = a.iter().copied().fold(0, gcd);
    if g == 0 {
        return a;
    }
    if a[pivot(a)] < 0 {
        g = -g;
    }
    a.map(|x| x / g)
}
fn clear(v: W, b: W) -> W {
    let j = pivot(b);
    if v[j] == 0 {
        return v;
    }
    norm(std::array::from_fn(|k| b[j] * v[k] - v[j] * b[k]))
}
fn push(q: &R, mut a: W) -> R {
    for &b in q {
        a = clear(a, b);
    }
    if a == [0; 5] {
        return q.clone();
    }
    a = norm(a);
    let mut r: R = q.iter().map(|&b| clear(b, a)).collect();
    r.push(a);
    r.sort_by_key(|&b| pivot(b));
    r
}
fn nz(a: W) -> usize {
    a.iter().filter(|&&l| l != 0).count()
}
fn permutations(p: &mut [usize; 5], i: usize, out: &mut Vec<[usize; 5]>) {
    if i == 5 {
        out.push(*p);
        return;
    }
    for k in i..5 {
        p.swap(i, k);
        permutations(p, i + 1, out);
        p.swap(i, k);
    }
}
fn main() {
    let mut perms = vec![];
    permutations(&mut [0, 1, 2, 3, 4], 0, &mut perms);
    let mut w = vec![];
    for m in 1..243 {
        let mut k = m;
        let a = std::array::from_fn(|_| {
            let x = k % 3;
            k /= 3;
            [0, 1, -1][x as usize]
        });
        if norm(a) == a {
            w.push(a);
        }
    }
    assert_eq!(w.len(), 121);
    let mut maps = vec![];
    let idx: BTreeMap<_, _> = w.iter().enumerate().map(|(i, &a)| (a, i)).collect();
    for p in perms {
        for s in 0..32u32 {
            if s.count_ones() % 2 != 0 {
                continue;
            }
            maps.push(
                w.iter()
                    .map(|a| {
                        1u128
                            << idx[&norm(std::array::from_fn(|j| {
                                a[p[j]] * (1 - 2 * ((s >> j & 1) as i64))
                            }))]
                    })
                    .collect::<Vec<_>>(),
            );
        }
    }
    assert_eq!(maps.len(), 1920);
    let mut q = BTreeMap::from([(0u128, R::new())]);
    for r in 1..=4 {
        let mut next = BTreeMap::new();
        let mut seen = BTreeSet::new();
        for a in q.values() {
            for &b in &w {
                if nz(b) == 1 {
                    continue;
                }
                let h = push(a, b);
                if h.len() != r || h.iter().any(|&x| nz(x) == 1) || !seen.insert(h.clone()) {
                    continue;
                }
                let mask: Vec<_> = w
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &x)| (push(&h, x).len() == r).then_some(i))
                    .collect();
                assert!(!mask.iter().any(|&i| nz(w[i]) == 1));
                let key = maps
                    .iter()
                    .map(|m| mask.iter().fold(0u128, |s, &i| s | m[i]))
                    .min()
                    .unwrap();
                next.entry(key).or_insert(h);
            }
        }
        let (mut all, mut pure, mut with2, mut with4) = (0, 0, 0, 0);
        for h in next.values() {
            let mask: Vec<_> = w
                .iter()
                .copied()
                .filter(|&x| push(h, x).len() == r)
                .collect();
            let cnt = |j| mask.iter().filter(|&&x| nz(x) == j).count();
            if cnt(3) + cnt(5) == 0 {
                continue;
            }
            let rank = |extra| {
                mask.iter()
                    .copied()
                    .filter(|&x| nz(x) % 2 == 1 || nz(x) <= extra)
                    .fold(R::new(), |q, a| push(&q, a))
                    .len()
            };
            all += 1;
            pure += (rank(0) == r) as usize;
            with2 += (rank(2) == r) as usize;
            with4 += (rank(4) == r) as usize;
            println!(
                "k{} pure{} Z{} #2,3,4,5={:?} rows={:?}",
                5 - r,
                (rank(0) == r) as u8,
                (rank(2) == r) as u8,
                [cnt(2), cnt(3), cnt(4), cnt(5)],
                h
            );
        }
        assert_eq!(all, with4);
        println!(
            "summary rank K={} pure-support {} Z-support {} general {}",
            5 - r,
            pure,
            with2,
            all
        );
        q = next;
    }
}
