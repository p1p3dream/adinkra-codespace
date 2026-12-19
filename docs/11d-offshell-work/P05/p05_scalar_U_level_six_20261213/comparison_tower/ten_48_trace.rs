type V = [i64; 16];
fn basis(i: usize) -> V {
    std::array::from_fn(|j| i64::from(i == j))
}
fn sign(x: usize) -> i64 {
    1 - 2 * (x.count_ones() as i64 % 2)
}
fn g(i: usize, u: V) -> V {
    let mut z = [0; 16];
    for (j, v) in u.into_iter().enumerate() {
        if i == 8 {
            z[j] += v * sign(j);
            continue;
        }
        let b = 1 << (i % 4);
        if (j & b != 0) == (i >= 4) {
            z[j ^ b] += v * sign(j & (b - 1));
        }
    }
    z
}
fn pair(a: V, b: V) -> i64 {
    (0..16).map(|j| sign(j & 10) * a[j] * b[15 - j]).sum()
}
fn prod(w: &[usize], q: V) -> V {
    w.iter().rev().fold(q, |s, &i| g(i, s))
}
fn main() {
    let q: V = std::array::from_fn(|i| i64::from(i == 0 || i == 15));
    assert_eq!(pair(q, q), 2);
    // t_{ij,k}, symmetric first two. Total symmetrization and first trace zero.
    let mut a = vec![vec![0i64; 549]; 165 + 9 + 45 * 16];
    let mut c = 0;
    for i in 0..9 {
        for j in i..9 {
            for k in 0..9 {
                let mut r = 0;
                for h in 0..9 {
                    for l in h..9 {
                        for m in l..9 {
                            let matches =
                                |u: usize, v: usize, w: usize| (u.min(v), u.max(v), w) == (i, j, k);
                            a[r][c] = i64::from(matches(h, l, m))
                                + i64::from(matches(l, m, h))
                                + i64::from(matches(m, h, l));
                            r += 1;
                        }
                    }
                }
                assert_eq!(r, 165);
                if i == 8 && j == 8 {
                    a[r + k][c] = 1;
                } else if i < 4 && j == i + 4 {
                    a[r + k][c] = 1;
                }
                let s = g(k, q);
                for u in 0..16 {
                    a[174 + c / 9 * 16 + u][c] = s[u];
                }
                c += 1;
            }
        }
    }
    assert_eq!(c, 405);
    for i in 0..9 {
        for j in i..9 {
            let mut p = 0;
            for r in 0..=i {
                for m in r..9 {
                    if (r, m) < (i, j) {
                        p += 1
                    }
                }
            }
            for (l, h) in [(i, j), (j, i)] {
                for b in 0..16 {
                    let y = g(if l == 8 { 8 } else { l ^ 4 }, basis(b));
                    for u in 0..16 {
                        a[174 + p * 16 + u][405 + h * 16 + b] += y[u] * if l == 8 { 1 } else { 2 };
                    }
                }
            }
        }
    }
    for (p, omit) in [(1009, false), (65521, false), (1009, true)] {
        let mut mat = a.clone();
        if omit {
            mat.drain(165..174);
        }
        let mut rank = 0;
        for j in 0..549 {
            if j == 405 {
                println!("constraint and raw map rank {rank}");
            }
            if let Some(i) = (rank..mat.len()).find(|&i| mat[i][j] % p != 0) {
                mat.swap(rank, i);
                let (past, after) = mat.split_at_mut(rank + 1);
                let v = &past[rank];
                for z in after {
                    if z[j] == 0 {
                        continue;
                    }
                    let t = z[j];
                    for h in j..549 {
                        z[h] = (v[j] * z[h] - t * v[h]) % p;
                    }
                }
                rank += 1;
            }
        }
        println!(
            "p {p} omit trace {omit} rank {rank} kernel upper {}",
            549 - rank
        );
        assert!(549 - rank <= 37);
    }
}
