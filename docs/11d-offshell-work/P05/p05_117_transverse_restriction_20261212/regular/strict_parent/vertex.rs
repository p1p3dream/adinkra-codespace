// Exact degree <=3 witness for the split B5 spin representation.
// No archived physical matrix is regenerated.
use std::collections::BTreeMap as Map;
type Poly = Map<Vec<usize>, i64>;
fn forms() -> Vec<Poly> {
    let mut out = vec![];
    for dir in 0..11 {
        let mut b = [[0i64; 32]; 32];
        for u in 0..32usize {
            let (v, s) = if dir == 10 {
                (u, (-1i64).pow(u.count_ones()))
            } else {
                let bit = 1 << (dir % 5);
                if (u & bit == 0) != (dir < 5) {
                    continue;
                }
                (u ^ bit, (-1i64).pow((u & (bit - 1)).count_ones()))
            };
            let m = 31 - v;
            let k = m.count_ones();
            let inversions: u32 = (0..5)
                .filter(|i| m >> i & 1 == 1)
                .map(|i| (v & ((1 << i) - 1)).count_ones())
                .sum();
            b[m][u] = s * (-1i64).pow(k * (k + 1) / 2 + inversions);
        }
        let mut f = Poly::new();
        for i in 0..32 {
            for j in 0..32 {
                assert_eq!(b[i][j], b[j][i]);
                if b[i][j] != 0 {
                    *f.entry(vec![i.min(j), i.max(j)]).or_default() += b[i][j]
                }
            }
        }
        assert!(!f.is_empty());
        out.push(f);
    }
    out
}
fn rank(cols: &[Poly]) -> usize {
    let mut pivots: Map<Vec<usize>, Poly> = Map::new();
    for v in cols {
        let mut x = v.clone();
        while let Some((k, c)) = x.first_key_value().map(|(k, c)| (k.clone(), *c)) {
            if let Some(p) = pivots.get(&k) {
                let a = p[&k];
                for n in x.values_mut() {
                    *n *= a;
                }
                for (j, n) in p {
                    *x.entry(j.clone()).or_default() -= c * n;
                }
                x.retain(|_, v| *v != 0);
                let gcd = x.values().fold(0i64, |mut a, v| {
                    let mut b = v.abs();
                    while b != 0 {
                        (a, b) = (b, a % b)
                    }
                    a
                });
                for y in x.values_mut() {
                    *y /= gcd;
                }
            } else {
                pivots.insert(k, x);
                break;
            }
        }
    }
    pivots.len()
}
fn main() {
    let fs = forms();
    let mut prev = [0usize; 4];
    for cut in 0..=2 {
        let n = 32 - cut;
        let quads: Vec<Poly> = fs
            .iter()
            .map(|f| {
                f.iter()
                    .filter(|(k, _)| k[0] >= cut)
                    .map(|(k, &v)| (k.clone(), v))
                    .collect()
            })
            .collect();
        let mut cubics = vec![];
        for f in &quads {
            for i in cut..32 {
                cubics.push(
                    f.iter()
                        .map(|(k, &v)| {
                            let mut j = k.clone();
                            j.push(i);
                            j.sort_unstable();
                            (j, v)
                        })
                        .collect(),
                );
            }
        }
        let a = rank(&quads);
        let b = rank(&cubics);
        assert_eq!((a, b), (11, 11 * n));
        let dims = [1, n, n * (n + 1) / 2 - a, n * (n + 1) * (n + 2) / 6 - b];
        if cut != 0 {
            for j in 1..4 {
                assert_eq!(dims[j] + prev[j - 1], prev[j]);
            }
        }
        println!("remove {cut} coordinates: relation ranks {a} {b}; dimensions {dims:?}");
        prev = dims;
        cubics[1] = cubics[0].clone();
        assert_eq!(rank(&cubics), b - 1);
    }
    println!(
        "first two coordinate forms regular to degree three; duplicate-column mutations rejected"
    );
}
