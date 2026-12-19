#[allow(dead_code)]
mod raw {
    include!("../../p05_117_transverse_restriction_20261212/regular/strict_parent/vertex.rs");
    pub fn data() -> Vec<Poly> {
        forms()
    }
}
type Mat = [[i64; 16]; 16];
fn prod(x: Mat, y: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..16).map(|k| x[i][k] * y[k][j]).sum()))
}
fn tr(x: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| x[j][i]))
}
fn dot(x: Mat, y: Mat) -> i64 {
    x.iter()
        .flatten()
        .zip(y.iter().flatten())
        .map(|(a, b)| a * b)
        .sum()
}
fn main() {
    let mut b = [[[0i64; 32]; 32]; 11];
    for (i, f) in raw::data().into_iter().enumerate() {
        for (m, c) in f {
            let (u, v) = (m[0], m[1]);
            let t = c / (if u == v { 1 } else { 2 });
            assert_eq!(t.abs(), 1);
            b[i][u][v] = t;
            b[i][v][u] = t;
        }
    }
    let eye: Mat = std::array::from_fn(|i| std::array::from_fn(|j| i64::from(i == j)));
    let mut mixed = vec![];
    for i in 0..11 {
        let cut = |l: usize, r: usize| -> Mat {
            std::array::from_fn(|j| std::array::from_fn(|k| b[i][2 * j + l][2 * k + r]))
        };
        if i == 0 || i == 5 {
            let h = usize::from(i == 5);
            let t = cut(h, h);
            assert_eq!(prod(t, tr(t)), eye);
            assert_eq!(cut(1 - h, 1 - h), [[0; 16]; 16]);
            assert_eq!(cut(0, 1), [[0; 16]; 16]);
        } else {
            for h in 0..2 {
                assert_eq!(cut(h, h), [[0; 16]; 16]);
            }
            mixed.push(cut(1, 0));
        }
    }
    let a = mixed[8];
    assert_eq!(prod(tr(a), a), eye);
    let mut g = vec![];
    // normalized by the last transverse matrix; the first eight square to -1 after orthogonalization
    for i in 0..8 {
        let x = mixed[i % 4];
        let y = mixed[i % 4 + 4];
        let z = std::array::from_fn(|j| {
            std::array::from_fn(|k| x[j][k] + if i < 4 { y[j][k] } else { -y[j][k] })
        });
        g.push(prod(tr(a), z));
    }
    for i in 0..8 {
        for j in 0..8 {
            let x = prod(g[i], g[j]);
            let y = prod(g[j], g[i]);
            for s in 0..16 {
                for t in 0..16 {
                    assert_eq!(
                        x[s][t] + y[s][t],
                        if i == j && s == t {
                            if i < 4 {
                                -2
                            } else {
                                2
                            }
                        } else {
                            0
                        }
                    );
                }
            }
        }
    }
    let mut basis = vec![eye];
    for x in g {
        for i in 0..basis.len() {
            basis.push(prod(basis[i], x));
        }
    }
    for (i, &x) in basis.iter().enumerate() {
        for (j, &y) in basis.iter().enumerate() {
            assert_eq!(dot(x, y), 16 * i64::from(i == j));
        }
    }
    println!("11 translation forms: 2 pure half blocks invertible, 9 purely mixed");
    println!("reference-normalized transverse ratios Cl(4,4): 256 signed products, Gram 16 I; omit final ratio -> 128");
}
