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
fn rank(rows: &[Row]) -> usize {
    let mut b = Map::new();
    for r in rows.iter().rev() {
        pivot(&mut b, r.clone());
    }
    b.len()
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
type W = [i8; 4];
fn sf(m: u8) -> i64 {
    if m.count_ones() % 2 == 1 {
        -1
    } else {
        1
    }
}
fn sw(m: u32) -> i64 {
    if m.count_ones() % 2 == 1 {
        -1
    } else {
        1
    }
}
fn mul(m: u32, i: u8) -> Vec<(u32, i64, usize)> {
    let mut out = vec![];
    let b = 1u32 << i;
    if m & b != 0 {
        out.push((m ^ b, sw(m & (b - 1)), 0));
    }
    let j = 31 - i;
    let f = -sf(i & 21);
    for (u, s, d) in [
        (j, f * sf(j), 1),
        (j ^ 16, f * sf(j & 15), if j & 16 == 0 { 2 } else { 3 }),
    ] {
        let t = 1u32 << u;
        if m & t == 0 {
            out.push((m | t, s * sw(m & (t - 1)), d))
        }
    }
    out
}
fn wt(v: &[u8], m: u32) -> W {
    let mut w = [0i8; 4];
    for i in v
        .iter()
        .copied()
        .chain((0..32).filter(|&i| m >> i & 1 == 1))
    {
        for j in 0..4 {
            w[j] += if i >> j & 1 == 1 { 1 } else { -1 }
        }
    }
    w
}
type I = Map<usize, i128>;
fn add(v: &mut I, k: usize, x: i128) {
    let a = v.entry(k).or_default();
    *a += x;
    if *a == 0 {
        v.remove(&k);
    }
}
fn inputs() -> Vec<Map<[u8; 3], i128>> {
    let seed = Map::from([
        ([3, 31], 1i128),
        ([7, 27], -1),
        ([11, 23], 1),
        ([15, 19], -1),
    ]);
    let mut v = vec![];
    let mut seen = Map::new();
    let mut q = std::collections::VecDeque::from([seed]);
    while let Some(b) = q.pop_front() {
        if b.is_empty() || wt(b.keys().next().unwrap(), 0)[0] < 0 || !pivot(&mut seen, b.clone()) {
            continue;
        }
        for x in 0..32 {
            let mut f = Map::new();
            for (&[a, c], &n) in &b {
                let mut t = [x, a, c];
                t.sort();
                f.insert(t, n);
            }
            if wt(f.keys().next().unwrap(), 0)[0] >= 1 {
                v.push(f);
            }
        }
        for j in 0..5 {
            let mut c = Map::new();
            for (&k, &n) in &b {
                for t in 0..2 {
                    if k[t] >> j & 3 != 1 {
                        continue;
                    }
                    let mut z = k;
                    z[t] ^= if j == 4 { 16 } else { 3 << j };
                    z.sort();
                    put(&mut c, z, n);
                }
            }
            q.push_back(c);
        }
    }
    assert_eq!(seen.len(), 46);
    v
}
fn basis() -> Vec<F> {
    let mut a = F::new();
    for l in std::fs::read_to_string("row4224_1.tsv").unwrap().lines() {
        let s = l
            .split_whitespace()
            .map(|x| x.parse::<i128>().unwrap())
            .collect::<Vec<_>>();
        a.insert(std::array::from_fn(|i| s[i] as u8), s[5]);
    }
    let mut q = std::collections::VecDeque::from([(a, Map::from([([31, 31, 31], 1i128)]))]);
    let mut b = Map::new();
    let mut v = vec![];
    while let Some((f, t)) = q.pop_front() {
        if !pivot(&mut b, t.clone()) {
            continue;
        }
        for j in 0..5 {
            if j == 0 && wt(t.keys().next().unwrap(), 0)[0] == 1 {
                continue;
            }
            let mut r = Map::new();
            for (&k, &n) in &t {
                for i in 0..3 {
                    if k[i] >> j & 3 != 1 || (i > 0 && k[i] == k[i - 1]) {
                        continue;
                    }
                    let mut z = k;
                    z[i] ^= if j == 4 { 16 } else { 3 << j };
                    let a = z.iter().filter(|&&l| l == z[i]).count() as i128;
                    z.sort();
                    put(&mut r, z, a * n);
                }
            }
            if !r.is_empty() {
                q.push_back((lower(&f, j), r));
            }
        }
        v.push(f);
    }
    assert_eq!(v.len(), 2112);
    v
}
fn exact(vs: &[I], n: usize) -> usize {
    let mut incid = vec![std::collections::BTreeSet::new(); n];
    let mut vs = vs.to_vec();
    let mut active = std::collections::BTreeSet::new();
    for (j, v) in vs.iter().enumerate() {
        if !v.is_empty() {
            active.insert((v.len(), j));
        }
        for &i in v.keys() {
            incid[i].insert(j);
        }
    }
    let mut rank = 0;
    let mut cost = 0;
    while let Some((_, j)) = active.pop_first() {
        let r = std::mem::take(&mut vs[j]);
        let i = *r.keys().min_by_key(|&&k| incid[k].len()).unwrap();
        for &k in r.keys() {
            assert!(incid[k].remove(&j));
        }
        rank += 1;
        let g = r[&i];
        for h in std::mem::take(&mut incid[i]) {
            let t = &mut vs[h];
            assert!(active.remove(&(t.len(), h)));
            let f = t[&i];
            let d = gcd(g, f);
            cost += r.len() + t.len();
            assert!(cost < 15_000_000);
            for v in t.values_mut() {
                *v *= g / d;
            }
            for (&k, &v) in &r {
                let before = t.contains_key(&k);
                add(t, k, -(f / d) * v);
                if k != i {
                    if !before {
                        assert!(incid[k].insert(h));
                    } else if !t.contains_key(&k) {
                        assert!(incid[k].remove(&h));
                    }
                }
            }
            assert!(!t.contains_key(&i));
            if !t.is_empty() {
                let c = t.values().copied().fold(0, gcd);
                for v in t.values_mut() {
                    *v /= c;
                }
                active.insert((t.len(), h));
            }
        }
    }
    println!("rank {rank} touches {cost}");
    rank
}
fn main() {
    let ins = inputs();
    let mut ix = Map::new();
    for (i, k) in ins.iter().enumerate() {
        for (&s, &n) in k {
            ix.entry(s).or_insert(vec![]).push((i, n));
        }
    }
    let rows = basis();
    let mut bank = vec![vec![]; ins.len()];
    for (id, f) in rows.iter().enumerate() {
        let mut r = Map::new();
        for (&k, &a) in f {
            for j in 1..5 {
                if j > 1 && k[j] == k[j - 1] {
                    continue;
                }
                let mut z = k[1..].to_vec();
                z.remove(j - 1);
                let u = [z[0], z[1], z[2]];
                if let Some(list) = ix.get(&u) {
                    for &(l, n) in list {
                        put(&mut r, (l, k[0], k[j]), a * n);
                    }
                }
            }
        }
        for ((l, x, y), n) in r {
            bank[l].push((x, y, id, n));
        }
    }
    println!(
        "top bank {} {} terms {}",
        ins.len(),
        rows.len(),
        bank.iter().map(|r| r.len()).sum::<usize>()
    );
    let target = [17, 1, 1, 1];
    let mut by = Map::<W, usize>::new();
    let mut total = 0;
    let mut count = 0;
    for s in holes() {
        let w = wt(&[], 0xaaaaaaaa ^ s);
        let h = std::array::from_fn(|j| target[j] - w[j] + if j == 0 { 16 } else { 0 });
        *by.entry(h).or_default() += 1;
    }
    for (w, mult) in by {
        let mut index = Map::new();
        let mut vs = vec![];
        for m in holes() {
            for (c, r) in ins.iter().enumerate() {
                if wt(r.keys().next().unwrap(), 0xaaaaaaaa ^ m) != w {
                    continue;
                }
                let mut q = I::new();
                for &(i, j, h, f) in &bank[c] {
                    if let Some((l, g)) = act(j, m) {
                        if let Some((k, b)) = act(i, l) {
                            let n = index.len();
                            let x = *index.entry((h, k)).or_insert(n);
                            add(&mut q, x, f * g * b);
                        }
                    }
                }
                vs.push(q);
            }
        }
        if vs.is_empty() {
            continue;
        }
        let rank = exact(&vs, index.len());
        println!(
            "active {w:?} spectator multiplicity {mult} cols {} rank {rank}",
            vs.len()
        );
        total += rank * mult;
        count += vs.len() * mult;
    }
    assert_eq!(count, 3038);
    println!("transverse {target:?} parity rank {total} vs 1028 at origin");
}
fn holes() -> Vec<u32> {
    let mut v = vec![0];
    for i in (1..32).step_by(2) {
        v.push(1 << i);
        for j in (1..i).step_by(2) {
            v.push((1 << j) | (1 << i));
        }
    }
    v
}
fn act(i: u8, m: u32) -> Option<(u32, i128)> {
    let b = 1u32 << if i % 2 == 1 { i } else { 31 - i };
    if (m & b == 0) != (i % 2 == 1) {
        return None;
    }
    let t = if i % 2 == 1 {
        1
    } else {
        -2 * sf(i & 21) * sf(31 - i)
    };
    Some((m ^ b, (t * sw(m & (b - 1))) as i128))
}
