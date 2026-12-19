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
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let p: i64 = args[1].parse().unwrap();
    let raw = fs::read(&args[2]).unwrap();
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
    // Two perpendicular unit vectors (4+9) and (5+10).
    let vecgamma = |a: usize, r: usize, c: usize| g[a][r][c] + g[a + 5][r][c];
    for a in [4, 5] {
        for b in [4, 5] {
            for r in 0..32 {
                for c in 0..32 {
                    assert_eq!(
                        (0..32)
                            .map(|s| vecgamma(a, r, s) * vecgamma(b, s, c)
                                + vecgamma(b, r, s) * vecgamma(a, s, c))
                            .sum::<i64>(),
                        if a == b && r == c { 2 } else { 0 }
                    );
                }
            }
        }
    }
    let mut perm = vec![];
    for i in 0..16 {
        let mut col = vec![];
        for r in 0..32 {
            let z = (0..32)
                .map(|s| vecgamma(4, r, s) * vecgamma(5, s, i))
                .sum::<i64>();
            if z != 0 {
                col.push((r, z));
            }
        }
        assert_eq!(col.len(), 1);
        assert!(col[0].0 < 16);
        perm.push(col[0]);
    }
    for i in 0..16 {
        let (j, z) = perm[i];
        assert_eq!(perm[j], (i, -z));
        assert_eq!(perm[15 - i].0, 15 - j);
        assert_eq!(z * perm[15 - i].1 * SIGN[j], SIGN[i]);
    }
    // Recover the implementer from its transformed vacuum, not from Lie bivectors.
    let vac: Vec<_> = (0..256)
        .filter(|&m| MODES.iter().all(|i| act(perm[15 - i].0, m).1 == 0))
        .collect();
    assert_eq!(vac.len(), 1);
    let mut w = vec![];
    for x in 0usize..256 {
        let (mut y, mut value) = (vac[0], 1);
        for j in (0..8).rev() {
            if x >> j & 1 != 0 {
                let (u, f) = perm[MODES[j]];
                let (v, a) = act(u, y);
                value *= f * a;
                y = v;
            }
        }
        assert_ne!(value, 0);
        assert_eq!(x.count_ones() % 2, y.count_ones() % 2);
        w.push((y, value));
    }
    assert_eq!(w.iter().map(|t| t.0).collect::<BTreeSet<_>>().len(), 256);
    let bad = |w: &[(usize, i64)]| {
        let mut err = 0;
        for x in 0..256 {
            for i in 0..16 {
                let (y, a) = act(i, x);
                let (j, sg) = perm[i];
                let (z, b) = act(j, w[x].0);
                if w[y].1 * a != b * w[x].1 * sg || (a != 0 && z != w[y].0) {
                    err += 1;
                }
            }
        }
        err
    };
    assert_eq!(bad(&w), 0);
    let mut fake = w.clone();
    fake[0].1 *= -1;
    assert!(bad(&fake) > 0);
    let data = fs::read(&args[3]).unwrap();
    let mut bytes = data.as_slice();
    fn next(b: &mut &[u8]) -> i64 {
        let (a, r) = b.split_at(4);
        *b = r;
        i32::from_le_bytes(a.try_into().unwrap()) as i64
    }
    assert_eq!(next(&mut bytes), 22);
    let mut m = BTreeMap::new();
    let mut id = BTreeMap::new();
    for i in 0..22 {
        for _ in 0..next(&mut bytes) {
            let (x, y) = (bytes[0] as usize, bytes[1] as usize);
            bytes = &bytes[2..];
            let v = next(&mut bytes);
            // W B = B W in entries (W x, y), via direct image.
            m.entry((w[x].0, y)).or_insert([0; 22])[i] += v * w[x].1;
            let u = w.iter().position(|a| a.0 == y).unwrap();
            m.entry((x, u)).or_insert([0; 22])[i] -= v * w[u].1;
            id.entry((x, y)).or_insert([0; 22])[i] = v;
        }
    }
    assert!(bytes.is_empty());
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
    let mut tr = 0;
    for ((x, y), r) in id {
        let n = dot(&r);
        assert_eq!(
            n,
            if x == y && x.count_ones() % 2 == 0 {
                2
            } else {
                0
            }
        );
        tr += n;
    }
    assert_eq!(tr, 256);
    let mut rows = vec![];
    let mut tags = vec![];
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
            let v: [i64; 22] = r
                .split(',')
                .take(22)
                .map(|v| v.trim().parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            assert_eq!(dot(&v) % p, 0);
            rows.push(v);
            tags.push(format!("L{a:?}"));
        }
    }
    assert_eq!(rows.len(), 21);
    for (key, r) in m {
        assert_eq!(dot(&r), 0);
        if r != [0; 22] {
            rows.push(r);
            tags.push(format!("W{key:?}"));
        }
    }
    let (rr, d) = detrows(&rows, p);
    println!(
        "p={p} vacuum={} sign_errors={} selected_order_det={d} rank={} tags={:?}",
        vac[0],
        bad(&fake),
        rr.len(),
        rr.iter().map(|&k| &tags[k]).collect::<Vec<_>>()
    );
    assert_ne!(d, 0);
    let mut square: Vec<_> = rr.iter().map(|&i| rows[i]).collect();
    assert_eq!(rr.iter().filter(|&&i| i < 21).count(), 3);
    square[20] = square[19];
    assert_eq!(detrows(&square, p).1, 0);
}
