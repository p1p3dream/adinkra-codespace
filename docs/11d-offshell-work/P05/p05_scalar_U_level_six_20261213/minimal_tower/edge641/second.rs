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
    // Rows indexed by final spinor and remaining exterior mask; a column
    // is D_i D_j T_s(e_k) with i<j.
    let mut rows = FormTable::new();
    let mut pos = 0;
    for branch in 0..=1 {
        for i in 0..16 {
            for j in i + 1..16 {
                let a = d(&d(&om, j), i);
                let z: Vec<_> = psi.iter().map(|y| d(&d(y, j), i)).collect();
                for k in 0..16 {
                    let mut add = |l: usize, r: &Form, t: i64| {
                        for (&mask, &x) in r {
                            *rows
                                .entry(16 * mask + l as u32)
                                .or_default()
                                .entry(pos)
                                .or_default() += x * t;
                        }
                    };
                    add(k, &a, if branch == 0 { 1 } else { -24 });
                    if branch == 1 {
                        for q in 0..9 {
                            let v = g[q][k];
                            add(v.unsigned_abs() as usize - 1, &z[q], i64::from(v.signum()));
                        }
                    }
                    pos += 1;
                }
            }
        }
    }
    assert_eq!(pos, 3840);
    let mut h = [0i64; 16];
    let mut checks = 0;
    for row in rows.values() {
        for (&col, &value) in row.range(1920..) {
            let k = col % 16;
            let mut p = (col - 1920) / 16;
            let mut i = 0;
            while p >= 15 - i {
                p -= 15 - i;
                i += 1;
            }
            let j = i + 1 + p;
            if j == k {
                h[i] += value;
            }
            if i == k {
                h[j] -= value;
            }
        }
        assert_eq!(h, [0; 16]);
        checks += 1;
    }
    println!(
        "3840 columns; 16 independent inherited trace relations verified on {checks} nonempty rows"
    );
    let mut piv = vec![None; pos];
    let mut rank = 0;
    for (_, row) in rows {
        if update(&mut piv, row) {
            rank += 1;
        }
        if rank == 3824 {
            break;
        }
    }
    println!("rank lower bound {rank} mod {P}, upper 3824 over Q");
}
type FormTable = Fmap<u32, Row>;
const P: i64 = 32003;
type Row = Fmap<usize, i64>;
fn update(b: &mut [Option<Vec<(usize, i64)>>], mut row: Row) -> bool {
    while let Some((j, t)) = row.pop_last() {
        let t = t.rem_euclid(P);
        if t == 0 {
            continue;
        }
        if let Some(r) = &b[j] {
            for &(i, x) in r {
                *row.entry(i).or_insert(0) -= t * x;
            }
        } else {
            let (mut a, mut z, mut x, mut y) = (t, P, 1, 0);
            while z != 0 {
                let q = a / z;
                (a, z) = (z, a - q * z);
                (x, y) = (y, x - y * q);
            }
            assert_eq!(a, 1);
            b[j] = Some(
                row.into_iter()
                    .map(|(i, x0)| (i, x0 % P * x % P))
                    .filter(|&(_, q)| q != 0)
                    .collect(),
            );
            return true;
        }
    }
    false
}
