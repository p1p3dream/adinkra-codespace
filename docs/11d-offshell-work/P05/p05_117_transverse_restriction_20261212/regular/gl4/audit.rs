use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
};
const MODES: [usize; 8] = [0, 1, 2, 4, 8, 3, 5, 6];
const SIGN: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
fn act(a: usize, m: usize) -> (usize, i64) {
    let mut lower = 0;
    for (i, &c) in MODES.iter().enumerate() {
        let occupied = (m >> i) & 1;
        if a == c || a + c == 15 {
            let phase = if lower % 2 == 0 { 1 } else { -1 };
            let coef = if a == c {
                (1 - occupied) as i64
            } else {
                2 * SIGN[c] * occupied as i64
            };
            return (m ^ (1 << i), coef * phase);
        }
        lower += occupied;
    }
    unreachable!()
}
fn gcdinv(a: i64, p: i64) -> i64 {
    let (mut x, mut y, mut s, mut t) = (a, p, 1, 0);
    while y != 0 {
        let q = x / y;
        (x, y) = (y, x - y * q);
        (s, t) = (t, s - t * q);
    }
    assert_eq!(x, 1);
    s.rem_euclid(p)
}
fn detrows(rows: &[[i64; 22]], p: i64) -> (Vec<usize>, i64) {
    // fixed columns 0..20, pick rows scanning from the bottom
    let mut a = rows.to_vec();
    let mut idx: Vec<_> = (0..a.len()).collect();
    let mut d = 1;
    for c in 0..21 {
        let Some(i) = (c..a.len())
            .filter(|&r| a[r][c] % p != 0)
            .max_by_key(|&r| idx[r])
        else {
            return (idx[..c].to_vec(), 0);
        };
        idx.swap(i, c);
        a.swap(i, c);
        let u = a[c][c].rem_euclid(p);
        d = (d * u) % p;
        for j in c + 1..a.len() {
            let z = a[j][c] * gcdinv(u, p) % p;
            for k in c..21 {
                a[j][k] = (a[j][k] - z * a[c][k]).rem_euclid(p);
            }
        }
    }
    (idx[..21].to_vec(), d)
}
type M = BTreeMap<(usize, usize), i64>;
fn put(m: &mut M, i: usize, j: usize, k: i64) {
    if k != 0 {
        *m.entry((i, j)).or_default() += k;
    }
}
fn product(a: &M, b: &M) -> M {
    let mut c = M::new();
    for (&(i, j), &v) in a {
        for (&(_, k), &u) in b.range((j, 0)..=(j, 255)) {
            put(&mut c, i, k, v * u);
        }
    }
    c.retain(|_, x| *x != 0);
    c
}
fn inc(a: &mut M, b: &M, n: i64) {
    for (&(i, j), &k) in b {
        put(a, i, j, n * k);
    }
    a.retain(|_, x| *x != 0);
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let p: i64 = args[1].parse().unwrap();
    let raw = fs::read(&args[2]).unwrap();
    let data = fs::read(&args[3]).unwrap();
    let mut bytes = data.as_slice();
    fn next(b: &mut &[u8]) -> i64 {
        let (a, r) = b.split_at(4);
        *b = r;
        i32::from_le_bytes(a.try_into().unwrap()) as i64
    }
    assert_eq!(next(&mut bytes), 22);
    let mut bank = vec![];
    let mut places = BTreeMap::new();
    for _ in 0..22 {
        let mut op = M::new();
        for _ in 0..next(&mut bytes) {
            let (x, y) = (bytes[0] as usize, bytes[1] as usize);
            bytes = &bytes[2..];
            let v = next(&mut bytes);
            assert!(op.insert((x, y), v).is_none());
            *places.entry((x, y)).or_insert(0) += 1;
        }
        bank.push(op);
    }
    assert!(bytes.is_empty());
    let private: Vec<_> = bank
        .iter()
        .map(|b| *b.keys().find(|&k| places[k] == 1).unwrap())
        .collect();
    let mut it = raw[72..]
        .chunks_exact(2)
        .take(11 * 1024)
        .map(|q| i16::from_le_bytes([q[0], q[1]]) as i64);
    let mut g = vec![[[0; 32]; 32]; 11];
    for b in &mut g {
        for row in b {
            for x in row {
                *x = it.next().unwrap();
            }
        }
    }
    for a in [0, 2, 3, 4, 5, 7, 8, 9, 10] {
        for b in [0, 2, 3, 4, 5, 7, 8, 9, 10] {
            for i in 0..32 {
                for j in 0..32 {
                    let metric = if a == 0 && b == 0 {
                        2
                    } else if a != 0 && b != 0 && (a + 5 == b || b + 5 == a) {
                        1
                    } else {
                        0
                    };
                    let z = (0..32)
                        .map(|k| g[a][i][k] * g[b][k][j] + g[b][i][k] * g[a][k][j])
                        .sum::<i64>();
                    assert_eq!(z, if i == j { metric } else { 0 }, "{a} {b}");
                }
            }
        }
    }
    let mut qs = vec![];
    for i in 0..16 {
        let mut x = M::new();
        for j in 0..256 {
            let (k, v) = act(i, j);
            put(&mut x, k, j, v);
        }
        qs.push(x);
    }
    let lift = |a: usize, b: usize| {
        let mut l = M::new();
        for i in 0..16 {
            for j in 0..32 {
                let v = (0..32).map(|k| g[a][j][k] * g[b][k][i]).sum::<i64>();
                if v != 0 {
                    assert!(j < 16);
                    inc(&mut l, &product(&qs[15 - i], &qs[j]), -SIGN[i] * v);
                }
            }
        }
        l
    };
    let mut transforms = vec![];
    for short in [true, false] {
        let mut outputs = vec![M::new(); 22];
        for i in 2..=5 {
            for j in if short { 0..1 } else { i + 1..6 } {
                let x = lift(i, j);
                let y = lift(i + 5, if short { 0 } else { j + 5 });
                let yx = product(&y, &x);
                let xy = product(&x, &y);
                for (b, z) in bank.iter().zip(outputs.iter_mut()) {
                    // yxb - ybx - xby + bxy
                    inc(z, &product(&yx, b), 1);
                    inc(z, &product(&product(&y, b), &x), -1);
                    inc(z, &product(&product(&x, b), &y), -1);
                    inc(z, &product(b, &xy), 1);
                }
            }
        }
        let mut map = vec![];
        for z in outputs {
            let mut chk = M::new();
            let mut c = [0; 22];
            for i in 0..22 {
                let k = &private[i];
                let num = z.get(k).copied().unwrap_or(0);
                let den = bank[i][k];
                assert_eq!(num % den, 0);
                c[i] = num / den;
                inc(&mut chk, &bank[i], c[i]);
            }
            assert_eq!(z, chk);
            map.push(c);
        }
        println!(
            "p={p} short={short} exact expansions {} coefficients {}",
            map.len(),
            map.iter().flatten().filter(|x| **x != 0).count()
        );
        transforms.push(map);
    }
    let dot = |r: &[i64; 22]| {
        (0..22)
            .map(|i| {
                r[i] * match i {
                    5..=8 => 1,
                    0 | 3 | 9 | 12 | 14 | 17 | 20 | 21 => 2,
                    _ => 0,
                }
            })
            .sum::<i64>()
    };
    let mut rows = vec![];
    let mut tags = vec![];
    let mut keys = BTreeSet::new();
    for line in fs::read_to_string(&args[4]).unwrap().lines() {
        if let Some((k, r)) = line.split_once(" row [") {
            let a: Vec<u16> = k
                .split_whitespace()
                .take(3)
                .map(|v| v.parse().unwrap())
                .collect();
            if a[0] as u32 + (!a[2]).count_ones() != 3 {
                continue;
            }
            assert!(keys.insert(a.clone()));
            let v: [i64; 22] = r
                .split(',')
                .take(22)
                .map(|v| v.trim().parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            rows.push(v);
            tags.push(format!("raw{a:?}"));
            for (idx, f) in transforms.iter().enumerate() {
                let u = std::array::from_fn(|i| {
                    (0..22).map(|j| v[j] * f[i][j]).sum::<i64>().rem_euclid(p)
                });
                rows.push(u);
                tags.push(format!("{idx}:{a:?}"));
            }
        }
    }
    assert_eq!(rows.len(), 63);
    assert!(rows.iter().all(|r| dot(r) % p == 0));
    let (rr, d) = detrows(&rows, p);
    println!(
        "p={p} determinant={d} rank={} tags={:?}",
        rr.len(),
        rr.iter().map(|&k| &tags[k]).collect::<Vec<_>>()
    );
    assert_ne!(d, 0);
    let mut square: Vec<_> = rr.iter().map(|&i| rows[i]).collect();
    square[20] = square[19];
    assert_eq!(detrows(&square, p).1, 0);
    let mut fake = rows[0];
    fake[0] += 1;
    assert_ne!(dot(&fake) % p, 0);
}
