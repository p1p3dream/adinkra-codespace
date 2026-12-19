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
use std::collections::BTreeMap as Fmap;
type Form = Fmap<u32, i64>;
fn plus(x: &mut Form, y: &Form, m: i64) {
    for (&k, &a) in y {
        *x.entry(k).or_default() += m * a;
    }
    x.retain(|_, n| *n != 0)
}
fn sign(m: u32, j: usize) -> i64 {
    (-1i64).pow((m & ((1 << j) - 1)).count_ones())
}
fn wedge(u: &Form, v: &Form) -> Form {
    let mut z = Form::new();
    for (&a, &x) in u {
        for (&b, &y) in v {
            if a & b != 0 {
                continue;
            }
            let mut s = 1;
            let mut k = a;
            while k != 0 {
                s *= sign(b, k.trailing_zeros() as usize);
                k &= k - 1;
            }
            *z.entry(a | b).or_default() += s * x * y;
        }
    }
    z.retain(|_, x| *x != 0);
    z
}
fn act(g: G, a: &Form) -> Form {
    let mut z = Form::new();
    for (&m, &t) in a {
        for j in 0..16 {
            if m >> j & 1 == 0 {
                continue;
            }
            let r = m ^ (1 << j);
            let i = g[j].unsigned_abs() as usize - 1;
            if r >> i & 1 == 0 {
                *z.entry(r | (1 << i)).or_default() +=
                    t * sign(m, j) * sign(r, i) * i64::from(g[j].signum());
            }
        }
    }
    z.retain(|_, x| *x != 0);
    z
}
fn d(u: &Form, j: usize) -> Form {
    u.iter()
        .filter(|(&m, _)| m >> j & 1 != 0)
        .map(|(&m, &x)| (m ^ (1 << j), x * sign(m, j)))
        .collect()
}
fn inner(a: &Form, b: &Form) -> i64 {
    a.iter()
        .map(|(k, &x)| x * b.get(k).copied().unwrap_or(0))
        .sum()
}
fn main() {
    let g = gamma();
    let mut f = vec![vec![Form::new(); 9]; 9];
    for i in 0..9 {
        for j in 0..9 {
            if i != j {
                let a = mul(g[i], g[j]);
                for k in 0..16 {
                    let l = a[k].unsigned_abs() as usize - 1;
                    if l > k {
                        f[i][j].insert((1 << l) | (1 << k), i64::from(a[k].signum()));
                    }
                }
            }
        }
    }
    let mut om = Form::new();
    for i in 0..9 {
        for j in 0..9 {
            let mut sq = Form::new();
            for k in 0..9 {
                plus(&mut sq, &wedge(&f[i][k], &f[k][j]), 1);
            }
            plus(&mut om, &wedge(&sq, &sq), 1);
        }
    }
    let gcd = om.values().fold(0i64, |mut a, &b| {
        let mut y = b.abs();
        while y != 0 {
            (a, y) = (y, a % y)
        }
        a
    });
    assert!(gcd > 0);
    for x in om.values_mut() {
        *x /= gcd;
    }
    for i in 0..9 {
        for j in 0..i {
            assert!(act(mul(g[i], g[j]), &om).is_empty());
        }
    }
    let psi: Vec<_> = g.iter().map(|&x| act(x, &om)).collect();
    let norm = inner(&om, &om);
    let p = inner(&psi[0], &psi[0]);
    assert!(p > 0);
    let b: Vec<_> = (0..16).map(|i| d(&om, i)).collect();
    let c: Vec<_> = psi
        .iter()
        .flat_map(|a| (0..16).map(move |j| d(a, j)))
        .collect();
    let l = inner(&b[0], &c[8 * 16]);
    let h = inner(&b[0], &b[0]);
    assert_eq!(2 * h, norm);
    for i in 0..16 {
        for j in 0..16 {
            assert_eq!(inner(&b[i], &b[j]), if i == j { h } else { 0 });
        }
    }
    for i in 0..9 {
        for j in 0..9 {
            assert_eq!(inner(&psi[i], &psi[j]), if i == j { p } else { 0 });
        }
        for v in 0..16 {
            let y = g[i][v];
            for t in 0..16 {
                assert_eq!(
                    inner(&b[t], &c[i * 16 + v]),
                    if y.unsigned_abs() as usize == t + 1 {
                        l * i64::from(y.signum())
                    } else {
                        0
                    }
                );
            }
        }
    }
    println!("primitive Omega: {} entries, squared norm {norm}, invariant under 36; vector norm {p}; h={h} l={l}",om.len());
    let mut r = vec![];
    for i in 0..9 {
        for v in 0..16 {
            let y = g[i][v];
            let mut a = Form::new();
            plus(&mut a, &c[16 * i + v], h);
            plus(
                &mut a,
                &b[y.unsigned_abs() as usize - 1],
                -l * i64::from(y.signum()),
            );
            r.push(a);
        }
    }
    let t = inner(&r[0], &r[0]);
    assert!(t > 0);
    assert_eq!(t % 8, 0);
    for i in 0..144 {
        for j in 0..=i {
            let y = g[i / 16][i % 16];
            let z = g[j / 16][j % 16];
            let tr = if y.abs() == z.abs() {
                i64::from(y.signum() * z.signum())
            } else {
                0
            };
            assert_eq!(inner(&r[i], &r[j]), t / 8 * (9 * i64::from(i == j) - tr));
        }
    }
    println!(
        "144 residual columns: exact Gram = {} (9 I - gamma^t gamma), rank 128",
        t / 8
    );
}
