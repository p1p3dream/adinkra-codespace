// Weight 11,11,9,1: parity-ray kernel and first rotation constraint for the 4224 pencil.
use std::collections::{BTreeMap as Map, VecDeque};
type F = Map<[u8; 5], i128>;
type Row = Map<usize, i128>;
type W = [i16; 4];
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
fn weight(l: &[u8]) -> W {
    std::array::from_fn(|i| {
        l.iter()
            .map(|x| if x & (1 << i) == 0 { -1 } else { 1 })
            .sum()
    })
}
fn sub(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] - y[i])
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
fn build() -> Vec<[F; 2]> {
    let pair = std::array::from_fn(|i| {
        let mut phi = F::new();
        for line in std::fs::read_to_string(format!("row4224_{i}.tsv"))
            .unwrap()
            .lines()
        {
            let a = line
                .split_whitespace()
                .map(|x| x.parse::<i128>().unwrap())
                .collect::<Vec<_>>();
            phi.insert(std::array::from_fn(|i| a[i] as u8), a[5]);
        }
        phi
    });
    let mut b = Map::new();
    let mut b1 = Map::new();
    let mut q = VecDeque::from([(pair, 0)]);
    let mut basis = vec![];
    let mut cnt = [0; 3];
    while let Some((v, d)) = q.pop_front() {
        if !pivot(&mut b, v[0].clone()) {
            continue;
        }
        assert!(pivot(&mut b1, v[1].clone()));
        cnt[d] += 1;
        for j in 0..5 {
            let nd = d + usize::from(j == 3);
            if nd < 3 {
                q.push_back((v.each_ref().map(|x| lower(x, j)), nd));
            }
        }
        basis.push(v);
    }
    assert_eq!(cnt, [4, 24, 96]);
    basis
}
fn sign(k: u32) -> i128 {
    if k % 2 == 0 {
        1
    } else {
        -1
    }
}
fn act(mask: u32, i: u8) -> Vec<(u32, i128, usize)> {
    let mut out = vec![];
    let other = 31 ^ i;
    let mut swaps = 0;
    for r in 0..5 {
        if i >> r & 1 != 0 {
            swaps += (other & ((1 << r) - 1)).count_ones()
        }
    }
    let d = i.count_ones();
    let c = -sign(swaps + d * (d + 1) / 2);
    for (k, u, p) in [
        (i, 1, 0),
        (other, c * sign(other.count_ones()), 1),
        (
            other ^ 16,
            c * sign((other & 15).count_ones()),
            if other < 16 { 2 } else { 3 },
        ),
    ] {
        if ((mask >> k) & 1 == 1) == (p == 0) {
            let inv = (mask as u64 >> (k + 1)).count_ones();
            out.push((mask ^ (1 << k), u * sign(inv), p));
        }
    }
    out
}
fn thetas() -> Map<W, Vec<u32>> {
    let mut m = Map::new();
    m.insert([0; 4], vec![0u32]);
    let mut high = 12;
    for i in 0..32u8 {
        let u = weight(&[i]);
        high -= u.iter().sum::<i16>().max(0) / 2;
        let mut t = Map::new();
        for (w, xs) in m {
            for x in xs {
                for use_it in [false, true] {
                    let a = if use_it {
                        std::array::from_fn(|j| w[j] + u[j])
                    } else {
                        w
                    };
                    if a.iter().sum::<i16>() / 2 + high >= 10 {
                        t.entry(a).or_insert_with(Vec::new).push(if use_it {
                            x | (1 << i)
                        } else {
                            x
                        })
                    }
                }
            }
        }
        m = t;
    }
    m
}
fn wt(k: &[u8], m: u32) -> i32 {
    2 * ((m & 0xffff0000).count_ones() as i32 + k.iter().filter(|&&x| x >= 16).count() as i32)
        - k.len() as i32
        - m.count_ones() as i32
}
type Mat = Vec<Vec<[i64; 2]>>;
fn matrices() -> Vec<Mat> {
    let w = [11, 11, 9, 1];
    let rows = build();
    let th = thetas();
    let mut lookup = Map::new();
    let mut ms = vec![];
    let mut cols = vec![];
    for (idx, pair) in rows.iter().enumerate() {
        let k = pair[0].keys().next().unwrap();
        let u = weight(k);
        if let Some(ys) = th.get(&sub(w, u)) {
            for &m in ys {
                ms.push(((idx, m), wt(k, m)));
            }
        }
        for (f, r) in pair.iter().enumerate() {
            for (&k, &a) in r {
                assert_eq!(weight(&k), u);
                lookup.entry(k).or_insert_with(Vec::new).push((idx, f, a));
            }
        }
    }
    for a in 0..32 {
        for b in a..32 {
            for c in b..32 {
                let z = [a, b, c];
                if let Some(ys) = th.get(&sub(w, weight(&z))) {
                    for &m in ys {
                        cols.push((z, m, wt(&z, m)));
                    }
                }
            }
        }
    }
    assert_eq!((ms.len(), cols.len()), (364, 366));
    let mut out: Vec<Mat> = vec![];
    let mut hi: Vec<([u8; 3], u32, i32)> = vec![];
    for h in [3, 1] {
        let inp = cols
            .iter()
            .filter(|x| x.2 == h)
            .copied()
            .collect::<Vec<_>>();
        let tgt = ms
            .iter()
            .filter(|x| x.1 == h)
            .enumerate()
            .map(|(i, x)| (x.0, i))
            .collect::<Map<_, _>>();
        let n = inp.len();
        assert_eq!((n, tgt.len()), if h == 1 { (105, 104) } else { (62, 62) });
        assert!(inp.iter().all(|x| matches!(x.1.count_ones(), 14 | 16 | 18)));
        let mut mat = vec![vec![[0, 0]; n]; tgt.len()];
        let mut raises = Map::new();
        for (col, &(k, m, _)) in inp.iter().enumerate() {
            for j in 0..32 {
                for i in 0..32 {
                    let mut key = [i, j, k[0], k[1], k[2]];
                    key[1..].sort();
                    let Some(reads) = lookup.get(&key) else {
                        continue;
                    };
                    for (v, x, d) in act(m, j) {
                        if d > 1 {
                            continue;
                        }
                        for (z, y, e) in act(v, i) {
                            if e > 1 {
                                continue;
                            }
                            for &(id, f, a) in reads {
                                let l = tgt[&(id, z)];
                                mat[l][col][f] += (x * y * a) as i64;
                            }
                        }
                    }
                }
            }
            if h == 1 && m.count_ones() == 14 {
                for j in 0..3 {
                    if k[j] < 16 {
                        let mut l = k;
                        l[j] += 16;
                        l.sort();
                        *raises
                            .entry((l, m))
                            .or_insert_with(|| vec![0i64; n])
                            .get_mut(col)
                            .unwrap() += 1
                    }
                }
                for j in 0..16 {
                    let p = 1 << j;
                    let q = 1 << (j + 16);
                    if m & p > 0 && m & q == 0 {
                        let s = sign((m & (q - 2 * p)).count_ones());
                        raises
                            .entry((k, m ^ p ^ q))
                            .or_insert_with(|| vec![0i64; n])[col] += s as i64;
                    }
                }
            }
        }
        if h == 1 {
            let mut stack: Mat = vec![];
            for mut row in mat {
                row.resize(167, [0, 0]);
                stack.push(row)
            }
            for row in &out[0] {
                let mut e = vec![[0, 0]; 105];
                e.extend_from_slice(row);
                stack.push(e);
            }
            for (i, &(k, m, _)) in hi.iter().enumerate() {
                if m.count_ones() == 14 {
                    let mut z = vec![[0, 0]; 167];
                    z[i + 105][0] = -1;
                    if let Some(r) = raises.get(&(k, m)) {
                        for (j, &a) in r.iter().enumerate() {
                            z[j][0] = a;
                        }
                    }
                    stack.push(z);
                }
            }
            out.push(stack);
        } else {
            hi = inp;
            out.push(mat)
        }
    }
    out
}
const P: i64 = 65521;
fn inv(x: i64) -> i64 {
    let (mut a, mut b, mut c) = (x, 1, P - 2);
    while c > 0 {
        if c & 1 == 1 {
            b = b * a % P
        }
        a = a * a % P;
        c /= 2;
    }
    b
}
fn rankp(mut a: Vec<Vec<i64>>) -> usize {
    let n = a[0].len();
    let mut r = 0;
    for i in 0..n {
        let Some(p) = (r..a.len()).find(|&j| a[j][i] % P != 0) else {
            continue;
        };
        a.swap(r, p);
        let v = inv(a[r][i]);
        for j in r + 1..a.len() {
            if a[j][i] % P == 0 {
                continue;
            }
            let q = a[j][i] * v % P;
            for l in i + 1..n {
                a[j][l] = (a[j][l] - q * a[r][l]) % P;
            }
        }
        r += 1;
    }
    r
}
fn bound(m: &Mat) -> usize {
    let n = m[0].len();
    let mut a = m
        .iter()
        .map(|r| {
            r.iter()
                .map(|[x, y]| (x + y) % P)
                .chain(r.iter().map(|[_, y]| y % P))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    for i in 0..n {
        let p = (i..a.len()).find(|&j| a[j][i] != 0).unwrap();
        a.swap(i, p);
        let v = inv(a[i][i]);
        for x in &mut a[i] {
            *x = *x * v % P
        }
        for j in 0..a.len() {
            if j == i {
                continue;
            }
            let q = a[j][i];
            if q == 0 {
                continue;
            }
            for k in i..2 * n {
                a[j][k] = (a[j][k] - q * a[i][k]) % P;
            }
        }
    }
    let mut rows = a[n..].iter().map(|x| x[n..].to_vec()).collect::<Vec<_>>();
    let mut r = 0;
    let mut history = vec![];
    loop {
        let z = rankp(rows.clone());
        if z == r {
            break;
        }
        r = z;
        history.push(r);
        let u = rows.len();
        for j in u - (m.len() - n)..u {
            let mut y = vec![0; n];
            for i in 0..n {
                for k in 0..n {
                    y[k] = (y[k] + rows[j][i] * a[i][k + n]) % P
                }
            }
            rows.push(y);
        }
    }
    println!("mod {P} Krylov ranks {history:?}; upper {}", n - r);
    n - r
}
fn eliminate(mut a: Mat) -> Mat {
    assert_eq!(a.len(), 181);
    let mut n = 167;
    while a.len() > 166 {
        let row = a.pop().unwrap();
        let j = (105..n).find(|&i| row[i][0] == -1).unwrap();
        for r in &mut a {
            for i in 0..105 {
                for l in 0..2 {
                    r[i][l] += row[i][0] * r[j][l];
                }
            }
            r.remove(j);
        }
        n -= 1;
    }
    assert_eq!(n, 152);
    a
}
fn main() {
    let m = eliminate(matrices().pop().unwrap());
    let limit = bound(&m);
    let mut total = 0;
    for (x, y) in [(1, 8), (1, 20), (1, 32), (1, 56), (0, 1)] {
        let z = m
            .iter()
            .map(|r| r.iter().map(|[a, b]| x * a + y * b).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        for k in [if y == 8 || x == 0 { 2 } else { 1 }] {
            let mut block = vec![vec![0; 152 * k]; 166 * k];
            for i in 0..k {
                for j in 0..166 {
                    for l in 0..152 {
                        block[166 * i + j][152 * i + l] = z[j][l];
                        if i > 0 {
                            block[166 * i + j][152 * (i - 1) + l] = m[j][l][x as usize];
                        }
                    }
                }
            }
            let rows = block
                .iter()
                .map(|r| {
                    r.iter()
                        .enumerate()
                        .filter(|(_, u)| **u != 0)
                        .map(|(i, &u)| (i, u as i128))
                        .collect::<Row>()
                })
                .collect::<Vec<_>>();
            let f = 152 * k - rank(&rows);
            total += f;
            println!("{x}:{y} k{k} defect {f}");
        }
    }
    assert_eq!(total, limit);
    assert_eq!(limit, 63);
    println!("exhausted {total} dimensions of possible elementary divisors");
}
