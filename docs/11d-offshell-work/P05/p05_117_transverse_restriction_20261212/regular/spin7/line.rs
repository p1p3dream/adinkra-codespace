use std::{collections::BTreeMap as Map, fs};
const C: [usize; 8] = [0, 1, 2, 4, 8, 3, 5, 6];
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
fn q(i: usize, x: usize) -> (usize, i64) {
    let j = C.iter().position(|&a| a == i || a + i == 15).unwrap();
    let b = 1 << j;
    let insert = C[j] == i;
    let s = if (x & (b - 1)).count_ones() % 2 == 0 {
        1
    } else {
        -1
    };
    (
        x ^ b,
        if (x & b == 0) != insert {
            0
        } else if insert {
            s
        } else {
            2 * s * H[i]
        },
    )
}
type Row = Vec<i128>;
fn gcd(mut x: i128, mut y: i128) -> i128 {
    while y != 0 {
        (x, y) = (y, x % y);
    }
    x.abs()
}
fn reduce(r: &mut Row) {
    let a = r.iter().copied().fold(0, gcd);
    if a != 0 {
        let b = if *r.iter().find(|v| **v != 0).unwrap() < 0 {
            -a
        } else {
            a
        };
        for v in r {
            *v /= b;
        }
    }
}
fn kill(r: &mut Row, s: &Row, j: usize) {
    if r[j] == 0 {
        return;
    }
    let (x, y) = (s[j], r[j]);
    for k in 0..r.len() {
        r[k] = x * r[k] - y * s[k];
    }
    reduce(r);
}
fn kernel(rows: &[Row], n: usize) -> Vec<Row> {
    let mut piv = Map::<usize, Row>::new();
    for orig in rows {
        let mut r = orig.clone();
        assert_eq!(r.len(), n);
        for (&j, s) in &piv {
            kill(&mut r, s, j);
        }
        if let Some(j) = r.iter().position(|&x| x != 0) {
            reduce(&mut r);
            for s in piv.values_mut() {
                kill(s, &r, j);
            }
            piv.insert(j, r);
        }
    }
    let mut out = vec![];
    for i in 0..n {
        if piv.contains_key(&i) {
            continue;
        }
        let mut x = vec![0; n];
        x[i] = 1;
        for (&j, s) in &piv {
            let a = x[i] * s[i];
            for v in &mut x {
                *v *= s[j];
            }
            x[j] = -a;
            reduce(&mut x);
        }
        assert!(rows
            .iter()
            .all(|r| r.iter().zip(&x).map(|(u, v)| u * v).sum::<i128>() == 0));
        out.push(x);
    }
    out
}
fn main() {
    let data = fs::read(std::env::args().nth(1).unwrap()).unwrap();
    let g = |a: usize, r: usize, c: usize| {
        let k = 72 + 2 * (a * 1024 + r * 32 + c);
        i16::from_le_bytes([data[k], data[k + 1]]) as i128
    };
    let dirs = [2, 3, 4, 5, 7, 8, 9, 10, 0];
    let mut spin = vec![];
    let mut pairs = vec![];
    for (a, &i) in dirs.iter().enumerate() {
        for &j in &dirs[a + 1..] {
            let mut m = [[0; 16]; 16];
            for x in 0..16 {
                for y in 0..32 {
                    let z = (0..32)
                        .map(|k| g(i, y, k) * g(j, k, x) - g(j, y, k) * g(i, k, x))
                        .sum::<i128>();
                    if y < 16 {
                        m[y][x] = z
                    } else {
                        assert_eq!(z, 0)
                    }
                }
            }
            for x in 0..16 {
                for y in 0..16 {
                    assert_eq!(H[x] as i128 * m[15 - x][y] + H[y] as i128 * m[15 - y][x], 0);
                }
            }
            pairs.push((i, j));
            spin.push(m);
        }
    }
    let d4: Vec<_> = pairs
        .iter()
        .enumerate()
        .filter_map(|(i, &(_, b))| (b != 0).then_some(i))
        .collect();
    assert_eq!(d4.len(), 28);
    let cut = |a: i128| -> Vec<Row> {
        (0..16)
            .map(|k| {
                d4.iter()
                    .map(|&j| spin[j][k][0] + a * spin[j][k][15])
                    .collect()
            })
            .collect()
    };
    let stab = kernel(&cut(1), 28);
    assert_eq!(stab.len(), 21);
    let masks: Vec<_> = (0usize..256).filter(|x| x.count_ones() % 2 == 0).collect();
    let mut ix = [999; 256];
    for (k, &x) in masks.iter().enumerate() {
        ix[x] = k;
    }
    let mut lifts = vec![];
    for m in &spin {
        let mut op = Map::new();
        for i in 0..16 {
            for u in 0..16 {
                if m[u][i] == 0 {
                    continue;
                }
                for (k, &x) in masks.iter().enumerate() {
                    let (y, c) = q(15 - i, x);
                    let (z, d) = q(u, y);
                    if c * d != 0 {
                        *op.entry((ix[z], k)).or_insert(0i128) += m[u][i] * (H[i] * c * d) as i128;
                    }
                }
            }
        }
        op.retain(|_, v| *v != 0);
        lifts.push(op);
    }
    let equations = |stab: &[Row]| -> Vec<Row> {
        let mut eq = vec![];
        for h in stab {
            let mut block = vec![vec![0; 128]; 128];
            for (u, &i) in d4.iter().enumerate() {
                if h[u] != 0 {
                    for (&(a, b), &c) in &lifts[i] {
                        block[a][b] += h[u] * c;
                    }
                }
            }
            eq.extend(block);
        }
        eq
    };
    let fixed = kernel(&equations(&stab), 128);
    assert_eq!(fixed.len(), 1);
    let x = &fixed[0];
    let terms: Vec<_> = x
        .iter()
        .enumerate()
        .filter_map(|(j, &v)| (v != 0).then_some((masks[j], v)))
        .collect();
    println!(
        "stabilizer={} fixed_dimension={} x(mask,coefficient)={terms:?}",
        stab.len(),
        fixed.len()
    );
    let mut lin = vec![vec![0; 36]; 128];
    for (j, m) in lifts.iter().enumerate() {
        for (&(a, b), &v) in m {
            lin[a][j] += v * x[b];
        }
    }
    let fixed_dim = kernel(&lin, 36).len();
    for k in 0..128 {
        lin[k].push(x[k]);
    }
    let projective_dim = kernel(&lin, 37).len();
    assert_eq!((fixed_dim, projective_dim), (21, 21));
    let mut bad = x.clone();
    bad[ix[terms[0].0]] *= -1;
    let errors = |v: &Row| {
        equations(&stab)
            .iter()
            .filter(|r| r.iter().zip(v).map(|(u, w)| u * w).sum::<i128>() != 0)
            .count()
    };
    let b = errors(&bad);
    assert_ne!(b, 0);
    let y = kernel(&equations(&kernel(&cut(-1), 28)), 128);
    assert_eq!(y.len(), 1);
    assert!(errors(&y[0]) > 0);
    println!("Spin9 vector stabilizer={fixed_dim} line stabilizer={projective_dim} sign mutation violations={b} opposite spinor violations={}",errors(&y[0]));
}
