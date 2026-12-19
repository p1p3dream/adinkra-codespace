use std::{collections::BTreeMap, fs};
#[cfg(not(alt))]
const P: i64 = 65521;
#[cfg(alt)]
const P: i64 = 65537;
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
const ETA: [i64; 10] = [1, 1, -1, 1, -1, 1, -1, 1, -1, -1];
type V = Vec<(usize, i64)>;
type Op = Vec<V>;
fn inv(y: i64) -> i64 {
    let mut x = y.rem_euclid(P);
    let mut n = P - 2;
    let mut a = 1;
    while n > 0 {
        if n & 1 != 0 {
            a = a * x % P;
        }
        n >>= 1;
        x = x * x % P;
    }
    assert_ne!(a, 0);
    a
}
fn canon(mut v: V) -> V {
    v.sort_unstable_by_key(|x| x.0);
    let mut w: V = vec![];
    for (i, x) in v {
        if let Some((j, y)) = w.last_mut() {
            if *j == i {
                *y = (*y + x) % P;
                continue;
            }
        }
        w.push((i, x % P));
    }
    w.retain(|x| x.1 != 0);
    for t in &mut w {
        t.1 = t.1.rem_euclid(P);
    }
    w
}
fn q(i: usize, x: usize) -> (usize, i64) {
    let c = [0, 1, 2, 4, 8, 3, 5, 6];
    let k = c.iter().position(|&j| j == i || 15 - j == i).unwrap();
    let b = 1 << k;
    let neg = (x & (b - 1)).count_ones() % 2 == 1;
    let t = if c[k] == i {
        if x & b == 0 {
            1
        } else {
            0
        }
    } else if x & b != 0 {
        2 * H[i]
    } else {
        0
    };
    (x ^ b, if neg { -t } else { t })
}
fn gam(a: usize, s: usize) -> (usize, i64) {
    if a == 0 {
        return (s, if s.count_ones() % 2 == 0 { 1 } else { -1 });
    }
    let b = 8 >> ((a - 1) / 2);
    let t = if (s / (2 * b)).count_ones() % 2 == 0 {
        1
    } else {
        -1
    };
    (s ^ b, if a % 2 == 0 && s & b == 0 { -t } else { t })
}
fn frame(a: usize, b: usize, i: usize) -> (usize, i64) {
    let (j, x) = gam(a, i);
    let (k, y) = gam(b, j);
    (k, x * y)
}
fn left(a: usize, b: usize) -> Op {
    (0usize..128)
        .map(|x| {
            let m = x * 2 + (x.count_ones() % 2) as usize;
            canon(
                (0..16)
                    .map(|i| {
                        let (j, s) = frame(a, b, i);
                        let (k, u) = q(15 - i, m);
                        let (n, v) = q(j, k);
                        (n / 2, H[i] * s * u * v)
                    })
                    .collect(),
            )
        })
        .collect()
}
fn lc(v: &V, op: &Op) -> V {
    let mut z = vec![];
    for &(k, x) in v {
        for &(j, t) in &op[k % 128] {
            z.push((k / 128 * 128 + j, x * t));
        }
    }
    canon(z)
}
// key (a,b,s,x); b=10 means a single vector, not a two-form.
fn put(z: &mut V, a: usize, b: usize, s: usize, x: usize, c: i64) {
    if a == b || c == 0 {
        return;
    }
    z.push((
        (((a.min(b) * 11 + a.max(b)) * 16 + s) * 128 + x),
        if a < b { c } else { -c },
    ));
}
fn decode(k: usize) -> (usize, usize, usize, usize) {
    (k / 2048 / 11, k / 2048 % 11, k / 128 % 16, k % 128)
}
// 8 times compact generator or 8 times the auxiliary signed-normal generator.
fn turn(v: &V, i: usize, j: usize, op: Option<&Op>) -> V {
    let mut z = vec![];
    for &(k, c) in v {
        let (a, b, s, x) = decode(k);
        if let Some(o) = op {
            for &(y, h) in &o[x] {
                put(&mut z, a, b, s, y, c * h);
            }
        }
        let (s1, t) = if j == 9 { gam(i, s) } else { frame(i, j, s) };
        put(&mut z, a, b, s1, x, 4 * c * t);
        for (l, is_a) in [(a, true), (b, false)] {
            let (l1, h) = if j == 9 {
                if l == 9 {
                    (i, -1)
                } else if l == i {
                    (9, -ETA[i])
                } else {
                    continue;
                }
            } else if l == i {
                (j, ETA[i])
            } else if l == j {
                (i, -ETA[j])
            } else {
                continue;
            };
            if is_a {
                put(&mut z, l1, b, s, x, 8 * c * h);
            } else {
                put(&mut z, a, l1, s, x, 8 * c * h);
            }
        }
    }
    canon(z)
}
type Gen = Vec<(usize, usize, Op)>;
fn cas(v: &V, g: &Gen, start: usize) -> V {
    let mut z = vec![];
    for (i, j, o) in g {
        if *i < start {
            continue;
        }
        let w = turn(v, *i, *j, Some(o));
        let w = turn(&w, *i, *j, Some(o));
        z.extend(w.into_iter().map(|(k, t)| (k, -ETA[*i] * ETA[*j] * t)));
    }
    canon(z)
}
fn seed(g: &Gen) -> V {
    for u in [0, 15, 1, 14] {
        let mut z = vec![];
        put(&mut z, 1, 10, u, 0, 1);
        // A candidate only; all 36 annihilation equations are checked below.
        for e in 1..=55 {
            let mut w = cas(&z, g, 0);
            w.extend(z.iter().map(|&(k, c)| (k, -64 * e * c)));
            z = canon(w);
            if z.is_empty() {
                break;
            }
        }
        if z.is_empty() {
            continue;
        }
        for (i, j, o) in g {
            assert!(turn(&z, *i, *j, Some(o)).is_empty());
        }
        let mut v = vec![];
        for (k, c) in z {
            let (b, _, s, x) = decode(k);
            put(&mut v, b, 9, s, x, 7 * c);
            for a in 0..9 {
                let (r, t) = gam(a, s);
                put(&mut v, a, b, r, x, c * t * ETA[a]);
            }
        }
        let v = canon(v);
        for (i, j, o) in g {
            assert!(turn(&v, *i, *j, Some(o)).is_empty());
        }
        return v;
    }
    panic!("no invariant")
}
fn trace(v: &V) -> V {
    let mut z = vec![];
    for &(k, c) in v {
        let (a, b, s, x) = decode(k);
        for (i, j, h) in [(a, b, 1), (b, a, -1)] {
            let (r, t) = if i == 9 { (s, 1) } else { gam(i, s) };
            put(&mut z, j, 10, r, x, t * h * c);
        }
    }
    canon(z)
}
fn sources(g: &Gen) -> [V; 4] {
    let v = seed(g);
    assert!(!v.is_empty() && trace(&v).is_empty());
    let scale = -inv(16);
    let m = turn(&v, 0, 9, None);
    let mm: Vec<_> = (0..9)
        .map(|a| {
            let mut y = turn(&m, a, 9, None);
            assert!(trace(&y).is_empty());
            for t in &mut y {
                t.1 = (t.1 * scale).rem_euclid(P);
            }
            y
        })
        .collect();
    for (i, j, o) in g {
        if *i != 0 {
            assert!(turn(&mm[0], *i, *j, Some(o)).is_empty());
        }
    }
    let contracted = |f: usize| {
        let mut z = vec![];
        for a in 1..=8 {
            let (j, h) = frame(0, a, 15 - f);
            let h = ETA[a] * h;
            for &(k, c) in &mm[a] {
                let x = k % 128;
                let mask = x * 2 + (x.count_ones() % 2) as usize;
                let (y, u) = q(j, mask);
                let (l, w) = q(f, y);
                z.push((k - x + l / 2, c * h * u * w));
            }
        }
        canon(z)
    };
    [v, mm[0].clone(), contracted(0), contracted(15)]
}
fn basis(data: &[u8]) -> Vec<Op> {
    let val = |i| i32::from_le_bytes(data[i..i + 4].try_into().unwrap()) as i64;
    let mut off = 4;
    let mut out = vec![];
    for _ in 0..22 {
        let n = val(off);
        off += 4;
        let mut o = vec![vec![]; 128];
        for _ in 0..n {
            let a = data[off] as usize;
            let b = data[off + 1] as usize;
            o[b / 2].push((a / 2, val(off + 2)));
            off += 6;
        }
        out.push(o);
    }
    assert_eq!(off, data.len());
    out
}
fn bank(g: &Gen, b: &[Op]) -> Vec<(usize, V)> {
    let s = sources(g);
    println!("p={P} sizes {:?}", s.each_ref().map(|v| v.len()));
    let mut a = vec![];
    for i in 0..22 {
        for j in 0..4 {
            a.push(([i, 27 + i, 51 + 2 * i, 52 + 2 * i][j], lc(&s[j], &b[i])));
        }
    }
    a.push((22, s[1].clone()));
    a.push((49, s[2].clone()));
    a.push((50, s[3].clone()));
    a.sort_by_key(|p| p.0);
    a
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    verify_labels(&args[3], &args[4]);
    let mut g = vec![];
    for i in 0..9 {
        for j in i + 1..9 {
            g.push((i, j, left(i, j)));
        }
    }
    let b = basis(&fs::read(&args[1]).unwrap());
    let a = bank(&g, &b);
    println!(
        "cols {}, terms {}",
        a.len(),
        a.iter().map(|x| x.1.len()).sum::<usize>()
    );
    run(a, &g, &args[2]);
}
type Row = Vec<i64>;
type Red = BTreeMap<usize, Row>;
fn insert(m: &mut Red, mut r: Row) -> bool {
    for j in 0..r.len() {
        let c = r[j];
        if c == 0 {
            continue;
        }
        if let Some(w) = m.get(&j) {
            for i in j..r.len() {
                r[i] = (r[i] - c * w[i]).rem_euclid(P);
            }
        } else {
            for (&h, w) in m.range(j + 1..) {
                let z = r[h];
                if z != 0 {
                    for i in h..r.len() {
                        r[i] = (r[i] - z * w[i]).rem_euclid(P);
                    }
                }
            }
            let s = inv(c);
            for x in &mut r {
                *x = (*x * s).rem_euclid(P);
            }
            for v in m.values_mut() {
                let s = v[j];
                if s != 0 {
                    for i in j..r.len() {
                        v[i] = (v[i] - s * r[i]).rem_euclid(P);
                    }
                }
            }
            m.insert(j, r);
            return true;
        }
    }
    false
}
fn apply(r: &Row, f: &[Row]) -> Row {
    f.iter()
        .map(|v| {
            v.iter()
                .zip(r)
                .map(|(a, b)| a * b)
                .sum::<i64>()
                .rem_euclid(P)
        })
        .collect()
}
fn run(a: Vec<(usize, V)>, g: &Gen, file: &str) {
    let mut raw = BTreeMap::new();
    for (j, (_, v)) in a.iter().enumerate() {
        for &(k, t) in v {
            raw.entry(k).or_insert_with(|| vec![0; a.len()])[j] = t;
        }
    }
    let mut cand = Red::new();
    let mut addrs = vec![];
    for (&k, r) in &raw {
        if insert(&mut cand, r.clone()) {
            addrs.push(k);
        }
    }
    println!("reference span {} from {} addresses", cand.len(), raw.len());
    assert_eq!(cand.len(), 50);
    let piv: Vec<_> = cand.keys().copied().collect();
    println!(
        "basis {:?}",
        piv.iter().map(|&i| a[i].0).collect::<Vec<_>>()
    );
    let mut m = Red::new();
    for (j, k) in addrs.iter().enumerate() {
        let mut r: Row = piv.iter().map(|&i| raw[k][i]).collect();
        r.extend((0..50).map(|i| i64::from(i == j)));
        assert!(insert(&mut m, r));
    }
    let coord = |v: &V| -> Row {
        let c: Vec<_> = addrs
            .iter()
            .map(|k| {
                v.binary_search_by_key(k, |z| z.0)
                    .map(|j| v[j].1)
                    .unwrap_or(0)
            })
            .collect();
        let y: Row = m
            .values()
            .map(|w| {
                w[50..]
                    .iter()
                    .zip(&c)
                    .map(|(x, t)| x * t)
                    .sum::<i64>()
                    .rem_euclid(P)
            })
            .collect();
        let mut rhs = vec![];
        for (i, &z) in y.iter().enumerate() {
            if z != 0 {
                rhs.extend(a[piv[i]].1.iter().map(|&(k, t)| (k, t * z)));
            }
        }
        assert!(canon(rhs) == *v, "incomplete coordinates");
        y
    };
    for (j, (_, v)) in a.iter().enumerate() {
        assert_eq!(coord(v), cand.values().map(|r| r[j]).collect::<Row>());
    }
    let mut ops = vec![];
    for start in [0, 1] {
        let f: Vec<Row> = piv
            .iter()
            .map(|&j| coord(&cas(&a[j].1, g, start)))
            .collect();
        ops.push(f);
    }
    let mut rows = vec![];
    let mut rr = Red::new();
    let mut mismatch = 0;
    let mut count = 0;
    let mut low = 0;
    let mut stats = BTreeMap::<usize, usize>::new();
    for line in fs::read_to_string(file).unwrap().lines() {
        let (k, v) = line.split_once('[').unwrap();
        let key: Vec<u32> = k.split_whitespace().map(|x| x.parse().unwrap()).collect();
        count += 1;
        if key[0] + 16 - key[2].count_ones() == 3 {
            low += 1;
        }
        let data: Row = v
            .trim_end_matches(']')
            .split(", ")
            .map(|x| x.parse().unwrap())
            .collect();
        assert_eq!(data.len(), 95);
        let r: Row = piv.iter().map(|&j| data[a[j].0]).collect();
        for j in 0..a.len() {
            let z = cand
                .values()
                .zip(&r)
                .map(|(v, &x)| v[j] * x)
                .sum::<i64>()
                .rem_euclid(P);
            if z != data[a[j].0] {
                mismatch += 1;
                *stats.entry(a[j].0).or_default() += 1;
            }
        }
        if key[0] + 16 - key[2].count_ones() == 3 && insert(&mut rr, r.clone()) {
            rows.push((k.to_string(), r));
        }
    }
    assert_eq!((mismatch, count, low), (0, 131, 21));
    assert_eq!(rows.len(), 11);
    println!("mismatches {mismatch} {stats:?}, raw {}", rows.len());
    let mut t = 0;
    while t < rows.len() {
        for (j, f) in ops.iter().enumerate() {
            let y = apply(&rows[t].1, f);
            if insert(&mut rr, y.clone()) {
                rows.push((format!("{}:{j}", rows[t].0), y));
            }
        }
        t += 1;
    }
    assert_eq!(rr.len(), 49);
    let mut identity = vec![0; 50];
    for i in [0, 14, 20, 9, 12, 3, 17, 21] {
        identity[i] = 2;
    }
    for i in [5, 7, 6, 8] {
        identity[i] = 1;
    }
    let marked = |r: &Row| {
        r.iter()
            .zip(&identity)
            .map(|(x, y)| x * y)
            .sum::<i64>()
            .rem_euclid(P)
    };
    for r in &rows {
        assert_eq!(marked(&r.1), 0);
    }
    for op in &ops {
        for i in 0..50 {
            assert_eq!(marked(&op.iter().map(|v| v[i]).collect()), 0);
        }
    }
    // Remove column zero, on which the scalar kernel has nonzero coordinate.
    let minor: Vec<_> = rows.iter().map(|(_, v)| v[1..].to_vec()).collect();
    let d = det(minor.clone());
    assert_ne!(d, 0);
    let mut planted = minor;
    planted[48] = planted[47].clone();
    assert_eq!(det(planted), 0);
    let mut bad = rows[0].1.clone();
    bad[0] = (bad[0] + 1) % P;
    assert_ne!(marked(&bad), 0);
    println!(
        "closed rank {}, delete basis column 0: det {d}; scalar and mutations checked",
        rr.len()
    );
    for (tag, _) in rows {
        println!("{}", tag.trim_end());
    }
}
fn det(mut a: Vec<Row>) -> i64 {
    let mut d = 1;
    for j in 0..a.len() {
        let Some(h) = (j..a.len()).find(|&k| a[k][j] != 0) else {
            return 0;
        };
        if j != h {
            a.swap(j, h);
            d = -d;
        }
        d = d * a[j][j] % P;
        let s = inv(a[j][j]);
        for k in j + 1..a.len() {
            let c = s * a[k][j] % P;
            for l in j..a.len() {
                a[k][l] = (a[k][l] - c * a[j][l]).rem_euclid(P);
            }
        }
    }
    d.rem_euclid(P)
}
fn verify_labels(path: &str, channels: &str) {
    let raw = fs::read(path).unwrap();
    let gamma = |a: usize, i: usize, j: usize| {
        let k = 72 + 2048 * a + 64 * i + 2 * j;
        i16::from_le_bytes([raw[k], raw[k + 1]]) as i64
    };
    for a in 0..9 {
        for s in 0..16 {
            let (h, t) = gam(a, s);
            for k in 0..32 {
                let x = if a == 0 {
                    gamma(0, k, s)
                } else {
                    gamma(2 + (a - 1) / 2, k, s) + ETA[a] * gamma(7 + (a - 1) / 2, k, s)
                };
                assert_eq!(x, if k == h { t } else { 0 });
            }
        }
    }
    let expected = [0, 15].map(|f| {
        (1..=8)
            .map(|a| {
                let (j, t) = frame(0, a, 15 - f);
                format!(
                    "[{a}, {j}, \"{}1/2\"]",
                    if t * ETA[a] < 0 { "-" } else { "" }
                )
            })
            .collect::<Vec<_>>()
            .join(", ")
    });
    assert_eq!(
        fs::read_to_string(channels).unwrap().trim(),
        format!("[[{}], [{}]]", expected[0], expected[1])
    );
}
