// Independent control. Build real Euclidean gamma matrices as Pauli strings.
const P: i64 = 257;
const I: i64 = 16;
type V = [i64; 16];
fn dot(a: V, b: V) -> i64 {
    (0..16).map(|k| a[k] * b[k]).sum::<i64>() % P
}
fn sign(a: usize) -> i64 {
    if a.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn anticommute(a: usize, b: usize) -> bool {
    sign(((a >> 4) & b) ^ ((b >> 4) & a)) < 0
}
fn extend(g: &mut Vec<usize>, l: usize) -> bool {
    if g.len() == 9 {
        return true;
    }
    for k in l..256 {
        if sign((k >> 4) & k) == 1 && g.iter().all(|&a| anticommute(k, a)) {
            g.push(k);
            if extend(g, k + 1) {
                return true;
            }
            g.pop();
        }
    }
    false
}
fn gamma(g: usize, x: V) -> V {
    std::array::from_fn(|i| x[i ^ (g & 15)] * sign(i & (g >> 4)))
}
fn unit(a: usize) -> V {
    std::array::from_fn(|i| (a == i) as i64)
}
fn valid(g: &[usize]) -> bool {
    let mut v = [0; 16];
    for i in 0..16 {
        v[i] = 1 + i as i64;
    }
    for (l, &a) in g.iter().enumerate() {
        for (r, &b) in g.iter().enumerate() {
            for i in 0..16 {
                if gamma(a, gamma(b, v))[i] + gamma(b, gamma(a, v))[i] != 2 * (l == r) as i64 * v[i]
                {
                    return false;
                }
            }
        }
    }
    g.len() == 9
}
// Clifford action using high-bit strings and reversed occupation convention
fn c(j: usize, t: usize) -> (usize, i64) {
    let u = j % 8;
    (
        t ^ (1 << u),
        sign(t >> (u + 1)) * if j < 8 { 1 } else { I * sign(t & (1 << u)) },
    )
}
fn main() {
    assert_eq!(I * I + 1, P);
    let mut g = vec![];
    assert!(extend(&mut g, 1) && valid(&g));
    println!("Pauli {g:?}");
    let mut bad = g.clone();
    bad[2] = bad[3];
    assert!(!valid(&bad));
    for t in 0..256 {
        for i in 0..16 {
            for j in 0..16 {
                let (a, b) = c(i, t);
                let (d, e) = c(j, t);
                let (u, h) = c(j, a);
                let (v, l) = c(i, d);
                assert_eq!(u, v);
                assert_eq!((b * h + e * l - 2 * (i == j) as i64) % P, 0);
            }
        }
    }
    // Evaluate the exterior tensor by interior product on three distinct test vectors.
    let mut h = vec![[0i64; 256]; 256];
    let mut nonempty = 0;
    for a in 0..16 {
        for b in a + 1..16 {
            let mut x = unit(a);
            x[b] = I;
            assert_eq!(dot(x, x), 0);
            let mut r = [[[0; 16]; 16]; 16];
            for &m in &g {
                let s = dot(x, gamma(m, x));
                if s == 0 {
                    continue;
                }
                for &n in &g {
                    if n == m {
                        continue;
                    }
                    let y = gamma(n, x);
                    for k in 0..16 {
                        let z = gamma(m, gamma(n, unit(k)));
                        for j in 0..16 {
                            if z[j] != 0 {
                                for i in 0..16 {
                                    r[i][j][k] += s * y[i] * z[j];
                                }
                            }
                        }
                    }
                }
            }
            let mut block = vec![[0i64; 256]; 256];
            for i in 0..16 {
                for j in 0..i {
                    for k in 0..j {
                        let coeff = (r[i][j][k] + r[j][k][i] + r[k][i][j]
                            - r[i][k][j]
                            - r[k][j][i]
                            - r[j][i][k])
                            % P;
                        if coeff == 0 {
                            continue;
                        }
                        for t in 0..256 {
                            let (u, w) = c(k, t);
                            let (v, y) = c(j, u);
                            let (o, z) = c(i, v);
                            for l in [a, b] {
                                let (f, q) = c(l, o);
                                block[f][t] += x[l] * coeff * w * y * z * q;
                            }
                        }
                    }
                }
            }
            if block.iter().flatten().any(|v| v % P != 0) {
                nonempty += 1;
            }
            // One mixed 256-square minor test by signed row permutations, not echelon stacking.
            let m = (a * 37 + b * 53) % 256;
            for i in 0..256 {
                for j in 0..256 {
                    h[i ^ m][j] = (h[i ^ m][j]
                        + block[i][j] * sign((19 * a + b) & i) * (1 + a * 16 + b) as i64)
                        % P;
                }
            }
        }
    }
    let mut det = 1;
    for i in 0..256 {
        let j = (i..256).find(|&j| h[j][i] % P != 0).unwrap();
        if i != j {
            det = -det;
            h.swap(i, j)
        }
        let z = h[i][i];
        det = det * z % P;
        let inv = (1..P).find(|&u| (u * z - 1) % P == 0).unwrap();
        for j in i + 1..256 {
            let y = inv * h[j][i] % P;
            for k in i..256 {
                h[j][k] = (h[j][k] - h[i][k] * y) % P;
            }
        }
    }
    println!(
        "nonempty {nonempty}/120, determinant {} mod {P}, duplicate gamma rejected",
        det.rem_euclid(P)
    );
    assert_ne!(det, 0)
}
