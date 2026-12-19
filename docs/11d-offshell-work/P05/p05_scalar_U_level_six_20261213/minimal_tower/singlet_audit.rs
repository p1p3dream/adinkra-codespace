// Direct 11-dimensional test; no transverse identification used in matrices.
type G = [i32; 32];
fn unit() -> G {
    std::array::from_fn(|i| i as i32 + 1)
}
fn mul(a: G, b: G) -> G {
    b.map(|t| t.signum() * a[t.unsigned_abs() as usize - 1])
}
fn transpose(a: G) -> G {
    let mut b = [0; 32];
    for (i, t) in a.into_iter().enumerate() {
        b[t.unsigned_abs() as usize - 1] = t.signum() * (i as i32 + 1);
    }
    b
}
fn neg(a: G) -> G {
    a.map(|x| -x)
}
fn rank(mut a: Vec<Vec<i64>>) -> usize {
    let mut row = 0;
    for j in 0..a[0].len() {
        if let Some(p) = (row..a.len()).find(|&i| a[i][j] != 0) {
            a.swap(p, row);
            for i in row + 1..a.len() {
                let x = a[i][j];
                if x != 0 {
                    for k in j..a[i].len() {
                        a[i][k] = (a[i][k] * a[row][j] - x * a[row][k]) % 32003;
                    }
                }
            }
            row += 1;
        }
    }
    row
}
fn main() {
    let g: Vec<G> = (0..11)
        .map(|j| {
            std::array::from_fn(|m: usize| {
                if j == 10 {
                    return (m as i32 + 1) * (-1i32).pow(m.count_ones());
                }
                let b = 1 << (j % 5);
                ((m ^ b) as i32 + 1)
                    * (-1i32).pow((m & (b - 1)).count_ones() + u32::from(j >= 5 && m & b != 0))
            })
        })
        .collect();
    for i in 0..11 {
        assert_eq!(
            mul(g[i], g[i]),
            if (5..10).contains(&i) {
                neg(unit())
            } else {
                unit()
            }
        );
        for j in 0..i {
            assert_eq!(mul(g[i], g[j]), neg(mul(g[j], g[i])));
        }
    }
    let mut c = unit();
    for &j in &g[5..10] {
        c = mul(c, j)
    }
    // Product of five skew generators anticommutes with symmetric ones.
    assert_eq!(transpose(c), neg(c));
    let mut all = vec![c];
    for b in 0u32..2048 {
        let n = b.count_ones();
        if ![1, 2, 4].contains(&n) {
            continue;
        }
        let mut a = c;
        for j in 0..11 {
            if b >> j & 1 != 0 {
                a = mul(a, g[j])
            }
        }
        assert_eq!(transpose(a), if n == 4 { neg(a) } else { a });
        all.push(a)
    }
    assert_eq!(all.len(), 397);
    for test in 0..4 {
        let matrix = all
            .iter()
            .map(|x| {
                let mut v = vec![];
                for j in 0..32 {
                    let idx = x[j].unsigned_abs() as usize - 1;
                    let s = i64::from(x[j].signum());
                    if test == 0 {
                        for i in 0..32 {
                            v.push(s * i64::from(idx == i))
                        }
                    }
                    if test == 1 && j < 16 {
                        for i in 0..16 {
                            v.push(s * i64::from(idx == i))
                        }
                    }
                    if test == 2 && j < 16 || test == 3 && j >= 16 {
                        for i in 0..9 {
                            let a = if idx >= 16 {
                                0
                            } else if idx < 9 {
                                i64::from(i == idx)
                            } else {
                                ((17 * i + 3 * idx + 13 * idx * i + 7 * i * i + 5 * idx * idx + 4)
                                    % 23) as i64
                                    - 11
                            };
                            v.push(s * a)
                        }
                    }
                    if test == 3 && j < 16 {
                        for i in 16..32 {
                            v.push(s * i64::from(idx == i))
                        }
                    }
                }
                v
            })
            .collect();
        let r = rank(matrix);
        println!(
            "{} rank {r} mod 32003",
            [
                "11D slots",
                "++ unrestricted",
                "++ nine rows",
                "-+ unrestricted and +- nine rows"
            ][test]
        );
        assert_eq!(r, [397, 94, 94, 209][test]);
    }
}
