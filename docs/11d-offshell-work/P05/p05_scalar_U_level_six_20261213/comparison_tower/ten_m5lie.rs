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

fn wt(m: usize) -> W {
    std::array::from_fn(|j| ((m >> (2 * j)) & 1) as i64 - ((m >> (2 * j + 1)) & 1) as i64)
}
fn rank(mut cols: Vec<Vec<i64>>) -> usize {
    let mut r = 0;
    for i in 0..cols[0].len() {
        let Some(j) = (r..cols.len()).find(|&j| cols[j][i] != 0) else {
            continue;
        };
        cols.swap(j, r);
        for l in r + 1..cols.len() {
            let z = cols[l][i];
            if z == 0 {
                continue;
            }
            for u in i..cols[l].len() {
                cols[l][u] = (cols[l][u] * cols[r][i] - z * cols[r][u]) % 65521;
            }
        }
        r += 1;
    }
    r
}
fn witness(q: &R, sizes: &[u32]) -> (usize, usize, usize, usize) {
    let mut root = vec![];
    for i in 0..10 {
        for j in i + 1..10 {
            if push(q, wt((1 << i) | (1 << j))) == *q {
                root.push((i, j));
            }
        }
    }
    let mut seed = 3117u64;
    let mut mats: Vec<Vec<i64>> = vec![vec![0; sizes.len() * 1024]; root.len()];
    for (s, &size) in sizes.iter().enumerate() {
        for m in 1usize..1024 {
            if m.count_ones() != size || push(q, wt(m)) != *q {
                continue;
            }
            seed = (seed * 16807) % 2147483647;
            let c = (seed % 65521) as i64;
            for (k, &(i, j)) in root.iter().enumerate() {
                for (x, y, sign) in [(i, j ^ 1, 1), (j, i ^ 1, -1)] {
                    if (m >> y) & 1 == 0 {
                        continue;
                    }
                    let b = m ^ (1 << y);
                    if (b >> x) & 1 != 0 {
                        continue;
                    }
                    let odd = (b & ((1 << x) - 1)).count_ones() + (b & ((1 << y) - 1)).count_ones();
                    mats[k][s * 1024 + (b | (1 << x))] +=
                        if odd % 2 == 0 { sign * c } else { -sign * c };
                }
            }
        }
    }
    let r = rank(mats);
    (r, root.len() - (5 - q.len()), root.len(), q.len())
}
fn main() {
    let mut tally = BTreeMap::new();
    for (j, line) in include_str!("ten_m5flat.log").lines().enumerate() {
        if !line.starts_with("k") {
            continue;
        }
        let rows = line
            .split("rows=")
            .nth(1)
            .unwrap()
            .split(|c| ", []".contains(c))
            .filter_map(|x| x.parse::<i64>().ok())
            .collect::<Vec<_>>();
        let q: R = rows.chunks(5).map(|c| c.try_into().unwrap()).collect();
        for (k, sizes, enabled) in [
            ("B", vec![5], line.contains("pure1")),
            ("BZ", vec![5, 2], line.contains("Z1")),
            ("BA", vec![5, 4], true),
        ] {
            if !enabled {
                continue;
            }
            let (r, d, n, _) = witness(&q, &sizes);
            assert!(r <= d);
            *tally.entry((k, 5 - q.len(), r == d)).or_insert(0) += 1;
            if r != d {
                println!("not certified line {} {k} rank {r}/{d} dim {n}", j + 1);
            }
        }
    }
    println!("tally {:?}", tally);
}
