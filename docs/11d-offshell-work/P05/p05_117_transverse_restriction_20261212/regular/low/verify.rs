use std::{
    collections::BTreeMap,
    fs,
    io::{self, BufRead},
};
fn pow(mut a: i64, mut n: i64, p: i64) -> i64 {
    let mut b = 1;
    while n > 0 {
        if n % 2 == 1 {
            b = b * a % p;
        }
        a = a * a % p;
        n /= 2;
    }
    b
}
fn rank(mut m: Vec<Vec<i64>>, p: i64) -> (Vec<usize>, i64) {
    let mut rows: Vec<_> = (0..m.len()).collect();
    let mut det = 1;
    for c in 0..m[0].len() {
        let Some(k) = (c..m.len()).rev().find(|&i| m[i][c] != 0) else {
            return (vec![], 0);
        };
        m.swap(c, k);
        rows.swap(c, k);
        let z = m[c][c];
        det = det * z % p;
        let inv = pow(z, p - 2, p);
        for j in c + 1..m.len() {
            let f = m[j][c] * inv % p;
            for i in c..m[0].len() {
                m[j][i] = (m[j][i] - f * m[c][i]).rem_euclid(p);
            }
        }
    }
    rows.truncate(m[0].len());
    (rows, det)
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let p = args[1].parse::<i64>().unwrap();
    let base = &args[2];
    let bytes = fs::read(format!("{base}/clifford/basis.bin")).unwrap();
    let mut pos = 0;
    let int = |i| i32::from_le_bytes(bytes[i..i + 4].try_into().unwrap());
    let n = int(pos);
    pos += 4;
    assert_eq!(n, 22);
    let mut bank = vec![];
    for _ in 0..n {
        let size = int(pos);
        pos += 4;
        let mut m = BTreeMap::new();
        for _ in 0..size {
            assert!(m
                .insert((bytes[pos], bytes[pos + 1]), int(pos + 2))
                .is_none());
            pos += 6;
        }
        bank.push(m);
    }
    assert_eq!(pos, bytes.len());
    let mut original = BTreeMap::new();
    for l in fs::read_to_string(format!("{base}/mixed/results/final-{p}.log"))
        .unwrap()
        .lines()
    {
        if let Some((k, b)) = l.split_once(" row [") {
            let key: Vec<u16> = k
                .split_whitespace()
                .take(3)
                .map(|v| v.parse().unwrap())
                .collect();
            let row: Vec<i64> = b
                .trim_end_matches(']')
                .split(',')
                .map(|s| s.trim().parse().unwrap())
                .collect();
            assert_eq!(row.len(), 23);
            assert!(original.insert(key, row[..22].to_vec()).is_none());
        }
    }
    assert_eq!(original.len(), 131);
    for l in io::stdin().lock().lines() {
        let l = l.unwrap();
        let (k, b) = l.split_once('[').unwrap();
        let key: Vec<u16> = k.split_whitespace().map(|v| v.parse().unwrap()).collect();
        let row: Vec<i64> = b
            .trim_end_matches(']')
            .split(',')
            .map(|s| s.trim().parse().unwrap())
            .collect();
        assert_eq!(row.len(), 95);
        assert_eq!(original.get(&key).unwrap(), &row[..22]);
    }
    let low: Vec<_> = original
        .iter()
        .filter(|(k, _)| k[0] as u32 + (k[2] ^ 65535).count_ones() == 3)
        .collect();
    assert_eq!(low.len(), 21);
    // Decompose 2 I into exact GL4-commutant elements by diagonal occupation blocks.
    let weights: [&[(usize, i32)]; 10] = [
        &[(0, 2)],
        &[(14, 2)],
        &[(5, 1), (7, 1)],
        &[(20, 2)],
        &[(9, 2)],
        &[(12, 2)],
        &[(3, 2)],
        &[(17, 2)],
        &[(6, 1), (8, 1)],
        &[(21, 2)],
    ];
    let mut owner = [99; 256];
    for (group, terms) in weights.iter().enumerate() {
        let mut m = BTreeMap::new();
        for &(i, c) in *terms {
            for (&(x, y), &a) in &bank[i] {
                *m.entry((x, y)).or_insert(0) += a * c;
            }
        }
        for ((x, y), v) in m {
            if v == 0 {
                continue;
            }
            assert_eq!((x, v), (y, 2));
            assert_eq!(owner[x as usize], 99);
            owner[x as usize] = group;
        }
    }
    for i in 0usize..256 {
        assert_eq!(owner[i] == 99, i.count_ones() % 2 == 1);
    }
    let mut counts = [0; 10];
    for &g in &owner {
        if g != 99 {
            counts[g] += 1;
        }
    }
    assert_eq!(counts, [4, 16, 24, 16, 4, 4, 16, 24, 16, 4]);
    let groups: Vec<_> = bank
        .iter()
        .map(|m| {
            let g = owner[m.keys().next().unwrap().1 as usize];
            assert!(m.keys().all(|&(_, y)| owner[y as usize] == g));
            g
        })
        .collect();
    let mut hits = vec![];
    for mask in 1..1024 {
        let ids: Vec<_> = (0..22).filter(|&i| mask & (1 << groups[i]) != 0).collect();
        if ids.len() > low.len() {
            continue;
        }
        let matrix: Vec<Vec<_>> = low
            .iter()
            .map(|(_, x)| ids.iter().map(|&i| x[i]).collect())
            .collect();
        let (order, d) = rank(matrix.clone(), p);
        if d == 0 {
            continue;
        }
        hits.push(mask);
        if mask == 121 || mask == 902 {
            let mut square: Vec<_> = order.iter().map(|&i| matrix[i].clone()).collect();
            let mut t = square.clone();
            for i in 0..ids.len() {
                for j in 0..ids.len() {
                    t[i][j] = square[j][i];
                }
            }
            let (perm, dt) = rank(t, p);
            let inversions: usize = perm
                .iter()
                .enumerate()
                .map(|(k, i)| perm[..k].iter().filter(|&j| j > i).count())
                .sum();
            assert_eq!(d, if inversions % 2 == 0 { dt } else { p - dt });
            square[1] = square[0].clone();
            assert_eq!(rank(square, p).1, 0);
            let dim: i32 = (0..10)
                .filter(|&i| mask & (1 << i) != 0)
                .map(|i| counts[i])
                .sum();
            println!(
                "p={p} mask={mask} copies={dim} columns={ids:?} determinant={d} ordered_keys={:?}",
                order.iter().map(|&i| low[i].0).collect::<Vec<_>>()
            );
        }
    }
    println!("hits {hits:?}");
    assert_eq!(hits.len(), 538);
    assert!(hits.contains(&121) && hits.contains(&902));
    let pairs = hits
        .iter()
        .filter(|&&m| m < 512 && hits.contains(&(1023 - m)))
        .count();
    println!(
        "p={p} subsets excluded={} complementary pairs={pairs}",
        hits.len()
    );
}
