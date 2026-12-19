// Symmetric real Cl(9) by orthogonal multiplication on 8 coordinates.
// Column j stores the signed 1-based output index.
type G = [i32; 16];
fn eye() -> G {
    std::array::from_fn(|j| (j + 1) as i32)
}
fn mul(a: G, b: G) -> G {
    b.map(|x| x.signum() * a[x.unsigned_abs() as usize - 1])
}
fn gamma() -> Vec<G> {
    let mut gs = vec![];
    for i in 0..8 {
        let mut a = [0i32; 8];
        if i == 0 {
            a = std::array::from_fn(|j| j as i32 + 1)
        } else {
            a[0] = i as i32 + 1;
            a[i] = -1;
            for u in 0..7 {
                let word = [1 + u, 1 + (u + 1) % 7, 1 + (u + 3) % 7];
                for j in 0..3 {
                    if word[j] == i {
                        let (k, l) = (word[(j + 1) % 3], word[(j + 2) % 3]);
                        a[k] = l as i32 + 1;
                        a[l] = -1 - k as i32;
                    }
                }
            }
        }
        let mut g = [0; 16];
        for j in 0..8 {
            g[j] = a[j].signum() * (8 + a[j].abs());
            g[g[j].unsigned_abs() as usize - 1] = g[j].signum() * (j as i32 + 1);
        }
        gs.push(g)
    }
    gs.push(std::array::from_fn(|j| {
        (j as i32 + 1) * if j < 8 { 1 } else { -1 }
    }));
    for (i, &a) in gs.iter().enumerate() {
        assert_eq!(mul(a, a), eye());
        for &b in &gs[..i] {
            assert_eq!(mul(a, b), mul(b, a).map(|x| -x))
        }
    }
    gs
}
use std::collections::BTreeMap;
type Terms = BTreeMap<(usize, usize, usize), i64>;
fn main() {
    let gs = gamma();
    let mut y = vec![vec![Terms::new(); 16]; 2];
    for mask in 0u32..512 {
        let k = mask.count_ones();
        if k != 2 && k != 3 {
            continue;
        }
        let mut a = eye();
        for i in 0..9 {
            if mask >> i & 1 != 0 {
                a = mul(a, gs[i]);
            }
        }
        for j in 0..16 {
            let i = a[j].unsigned_abs() as usize - 1;
            if i >= j {
                continue;
            }
            for v in 0..16 {
                let u = a[v].unsigned_abs() as usize - 1;
                let t = i64::from(a[j].signum() * a[v].signum());
                *y[0][v].entry((i, j, u)).or_default() += if k == 2 { 24 * t } else { -24 * t };
                if k == 2 {
                    *y[1][v].entry((i, j, u)).or_default() += t;
                }
            }
        }
    }
    let mut m = eye();
    for grade in 0..=4 {
        let mut r = BTreeMap::new();
        for v in 0..16 {
            let p = m[v].unsigned_abs() as usize - 1;
            for (&(i, j, k), &a) in &y[0][v] {
                if p == i || p == j {
                    continue;
                }
                let mut z = [p, i, j];
                z.sort();
                let t = if i < p && p < j { -1 } else { 1 };
                *r.entry((z, k)).or_insert(0i64) += a * t * i64::from(m[v].signum());
            }
        }
        let n = r.values().map(|a| a * a).sum::<i64>();
        println!("grade {grade}, wedge norm {n}");
        m = mul(m, gs[grade]);
    }
    for a in 0..2 {
        let mut left = [[0; 16]; 16];
        let mut right = [[0; 16]; 16];
        for v in 0..16 {
            for (&(i, j, k), &z) in &y[a][v] {
                if i == v {
                    left[j][k] += z
                }
                if j == v {
                    left[i][k] -= z
                }
                if i == k {
                    right[v][j] += z
                }
                if j == k {
                    right[v][i] -= z
                }
            }
        }
        println!(
            "branch {a}: contractions {}, {} times I",
            left[0][0], right[0][0]
        );
        for i in 0..16 {
            for j in 0..16 {
                assert_eq!(left[i][j], if i == j { left[0][0] } else { 0 });
                assert_eq!(right[i][j], -left[i][j]);
            }
        }
    }
}
