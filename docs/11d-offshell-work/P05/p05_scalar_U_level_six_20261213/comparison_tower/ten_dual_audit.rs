use std::collections::BTreeMap;
type W = [i16; 4];
const P: i64 = 1009;
fn sign(n: u32) -> i64 {
    1 - 2 * (n % 2) as i64
}
fn apply(a: &[usize], mut z: usize) -> (usize, i64) {
    let mut v = 1;
    for &i in a.iter().rev() {
        if i == 8 {
            v *= sign(z.count_ones());
            continue;
        }
        let b = 1 << (i % 4);
        if (z & b == 0) != (i < 4) {
            return (0, 0);
        }
        v *= sign((z & (b - 1)).count_ones());
        z ^= b;
    }
    (z, v)
}
fn beta(a: &[usize]) -> Vec<(usize, i64)> {
    let mut m = [[0i64; 16]; 16];
    for j in 0..16usize {
        let z = 15 - j;
        let (s, d) = apply(a, z);
        m[s][j] += 2 * d;
        for i in 0..4 {
            if a.contains(&i) && a.contains(&(i + 4)) {
                let h: Vec<_> = a
                    .iter()
                    .copied()
                    .filter(|&k| k != i && k != i + 4)
                    .collect();
                let (u, c) = apply(&h, z);
                let k = a.iter().filter(|&&k| k > i && k < i + 4).count();
                m[u][j] -= sign(k as u32) * c;
            }
        }
        let mut eta = 0;
        for i in 0..4 {
            if j & (1 << i) != 0 {
                eta += i
            }
        }
        for row in &mut m {
            row[j] *= sign(eta)
        }
    }
    let mut v = vec![];
    for i in 0..16 {
        for j in 0..=i {
            assert_eq!(m[j][i], -m[i][j]);
            if m[i][j] != 0 {
                v.push(((1 << i) + (1 << j), m[j][i]))
            }
        }
    }
    assert!(!v.is_empty());
    v
}
fn main() {
    let mut blocks = BTreeMap::<W, Vec<(usize, usize)>>::new();
    for w in 0..65536usize {
        if w.count_ones() != 11 {
            continue;
        }
        for i in 0..10 {
            let weight: W = std::array::from_fn(|k| {
                (0..16)
                    .filter(|&h| w >> h & 1 != 0)
                    .map(|h| if h >> k & 1 == 0 { 1 } else { -1 })
                    .sum::<i16>()
                    - 2 * i16::from(i == k)
                    + 2 * i16::from(i == k + 4)
            });
            if weight[3] <= 0 && weight.windows(2).all(|v| v[0] <= v[1]) {
                blocks.entry(weight).or_default().push((i, w))
            }
        }
    }
    assert_eq!(blocks.len(), 12);
    for kind in ["H3", "G4", "H2", "G3"] {
        let mut rels = vec![];
        for b in 0..512usize {
            let s: Vec<usize> = (0..9).filter(|i| b >> i & 1 != 0).collect();
            if s.len() != kind.as_bytes()[1] as usize - 48 {
                continue;
            }
            if kind.starts_with('G') {
                let mut row = vec![];
                for (j, &i) in s.iter().enumerate() {
                    let mut rem = s.clone();
                    rem.remove(j);
                    row.push((i, sign(j as u32), beta(&rem)))
                }
                if kind == "G3" {
                    row.push((9, 1, beta(&s)))
                }
                rels.push(row)
            } else {
                for &i in &s {
                    if i != 8 && !s.contains(&(i ^ 4)) {
                        rels.push(vec![(i, 1, beta(&s))])
                    }
                }
            }
        }
        let mut n = 0;
        let mut zero = 0;
        for (wt, v) in &blocks {
            let cols: Vec<_> = v
                .iter()
                .copied()
                .filter(|&(i, _)| {
                    i < if kind == "G3" {
                        10
                    } else if kind == "G4" {
                        9
                    } else {
                        8
                    }
                })
                .collect();
            zero += v.iter().filter(|(i, _)| *i == 8).count();
            let mut basis = vec![Vec::<(usize, i64)>::new(); cols.len()];
            let mut rank = 0;
            for rel in rels.iter().rev() {
                let mut rows = BTreeMap::<usize, Vec<i64>>::new();
                for (i, s, terms) in rel {
                    for (j, &(h, w)) in cols.iter().enumerate() {
                        if h != *i {
                            continue;
                        }
                        for &(xy, c) in terms {
                            if w & xy != xy {
                                continue;
                            }
                            let lo = xy.trailing_zeros();
                            let hi = xy.ilog2();
                            let between = ((w >> lo) & ((1 << (hi - lo)) - 1)).count_ones() - 1;
                            rows.entry(w - xy).or_insert_with(|| vec![0; cols.len()])[j] +=
                                s * c * sign(between);
                        }
                    }
                }
                for mut r in rows.into_values() {
                    for j in (0..cols.len()).rev() {
                        let a = r[j].rem_euclid(P);
                        if a == 0 {
                            continue;
                        }
                        if basis[j].is_empty() {
                            let b = (1..P).find(|u| u * a % P == 1).unwrap();
                            basis[j] = (0..=j)
                                .filter(|&u| r[u] % P != 0)
                                .map(|u| (u, r[u].rem_euclid(P) * b % P))
                                .collect();
                            rank += 1;
                            break;
                        }
                        for &(h, c) in &basis[j] {
                            r[h] -= a * c;
                        }
                    }
                }
                if rank == cols.len() {
                    break;
                }
            }
            assert_eq!(rank, cols.len(), "{kind} {wt:?}");
            n += rank;
        }
        assert_eq!(zero, 110);
        println!("{kind} full rank {n}, 12 anti-dominant blocks, zero-axis {zero}");
        assert_eq!(
            n,
            match kind {
                "G3" => 962,
                "G4" => 862,
                _ => 752,
            }
        );
    }
}
