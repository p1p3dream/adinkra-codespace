mod check {
    include!("ten_sparse.rs");
    fn dimension(w: W) -> i64 {
        let mut n = 1i128;
        let mut d = 1i128;
        for i in 0..5 {
            for j in i + 1..5 {
                for b in [1, -1] {
                    let r = (8 - 2 * i as i64) + b * (8 - 2 * j as i64);
                    n *= (w[i] + b * w[j] + r) as i128;
                    d *= r as i128;
                }
            }
        }
        assert_eq!(n % d, 0);
        (n / d) as i64 * if w[4] > 0 { 2 } else { 1 }
    }
    type V = [i64; 4];
    fn branches(t: V) -> Vec<V> {
        let mut b = vec![];
        for a in (t[1]..=t[0]).step_by(2) {
            for c in (t[2]..=t[1]).step_by(2) {
                for d in (t[3]..=t[2]).step_by(2) {
                    for e in (t[3] % 2..=t[3]).step_by(2) {
                        b.push([a, c, d, e]);
                    }
                }
            }
        }
        b
    }

    fn width(a: &Table, i: usize) -> i64 {
        let [n, u, v, w, z] = a.keys[i];
        branches([u, v, w, z])
            .iter()
            .map(|&[b, c, d, e]| dimension([n, b, c, d, e]))
            .sum()
    }
    fn minmask(c: Vec<Vec<i64>>, dims: &[i64], scale: i64, ban: usize) -> Vec<usize> {
        let p = 65521;
        let inv = |x: i64| (1..p).find(|j| j * x % p == 1).unwrap();
        let n = dims.len();
        let b: Vec<Vec<_>> = (0..n)
            .map(|i| {
                assert_eq!(c[i].iter().sum::<i64>(), 9 * scale * dims[i]);
                c[i].iter()
                    .map(|&v| v.rem_euclid(p) * inv((dims[i] * scale) % p) % p)
                    .collect()
            })
            .collect();
        let mut f = b.clone();
        for j in 0..n {
            let mut x: Vec<_> = (0..n).map(|i| (i == j) as i64).collect();
            for t in [9, 5, -3] {
                x = (0..n)
                    .map(|i| ((0..n).map(|k| b[i][k] * x[k]).sum::<i64>() - t * x[i]).rem_euclid(p))
                    .collect();
            }
            for i in 0..n {
                f[i][j] = x[i];
            }
        }
        let mut masks = vec![];
        for m in 1usize..(1 << n) {
            if m & ban != 0 || masks.iter().any(|&v| m & v == v) {
                continue;
            }
            let mut mat = f.clone();
            let mut rank = 0;
            for j in 0..n {
                if m >> j & 1 == 0 {
                    continue;
                }
                if let Some(k) = (rank..n).find(|&i| mat[i][j] != 0) {
                    mat.swap(rank, k);
                    let inv = inv(mat[rank][j]);
                    for i in rank + 1..n {
                        let v = mat[i][j] * inv % p;
                        for h in j..n {
                            mat[i][h] = (mat[i][h] - v * mat[rank][h]).rem_euclid(p);
                        }
                    }
                    rank += 1;
                }
            }
            if rank < m.count_ones() as usize {
                masks.push(m);
            }
        }
        masks
    }
    pub fn run() {
        let a = data();
        let z = nums(include_str!("ten_ladder.log").lines().nth(1).unwrap());
        let zdim = [9, 36, 84, 126, 44, 231, 594, 924];
        let vdim = [126, 924, 2772, 4158, 2772];
        let mut v = vec![vec![0; 5]; 5];
        let den = 30;
        for i in 0..5 {
            v[i][i] = [6, 9, 15, 30, 90][i] * vdim[i];
            if i < 4 {
                v[i][i + 1] = [264, 225, 180, 120][i] * vdim[i];
                v[i + 1][i] = v[i][i + 1];
            }
        }
        let labs = [149usize, 150, 151, 152, 153, 154, 155, 156, 158, 160, 161];
        let dims = [9, 36, 84, 126, 44, 231, 594, 924, 2772, 4158, 2772];
        for &i in &labs {
            println!("{} {:?} {}", i, a.keys[i], width(&a, i));
        }
        for (hasz, hasv) in [(true, false), (false, true), (true, true)] {
            let zm = if hasz {
                minmask(
                    z[z.len() - 64..].chunks(8).map(|a| a.to_vec()).collect(),
                    &zdim,
                    3628800,
                    if hasv { 1 } else { 9 },
                )
            } else {
                vec![0]
            };
            let vm = if hasv {
                minmask(v.clone(), &vdim, den, if hasz { 0 } else { 1 })
            } else {
                vec![0]
            };
            let mut l = i64::MAX;
            let mut cost = i64::MAX;
            let mut lists = Set::new();
            for &u in &zm {
                for &w in &vm {
                    let m = u | ((w & 1) << 3) | ((w & 30) << 6);

                    let b: Vec<_> = (0..11).filter(|&j| m >> j & 1 != 0).collect();
                    l = l.min(b.iter().map(|&j| dims[j]).sum());
                    cost = cost.min(b.iter().map(|&j| width(&a, labs[j])).sum());
                    lists.insert(m);
                }
            }
            let cert = |m: usize| -> (i64, i64, usize) {
                let js = (0..11).filter(|&i| m >> i & 1 != 0).collect::<Vec<_>>();
                (
                    js.iter().map(|&i| width(&a, labs[i])).sum(),
                    js.iter().map(|&i| dims[i]).sum(),
                    m,
                )
            };
            let mut list = lists.iter().copied().map(cert).collect::<Vec<_>>();
            list.sort();
            println!("min cost {:?}", &list[..3]);
            if hasz && !hasv {
                let alt = (1usize..256)
                    .filter(|&m| m != 20 && m & 9 == 0 && zm.iter().any(|&u| u & m == u))
                    .map(cert)
                    .min()
                    .unwrap();
                println!("Z other {alt:?}");
            }
            let t = 128 * hasz as i64 + 672 * hasv as i64;
            let base = width(&a, 163) * hasz as i64 + width(&a, 165) * hasv as i64;
            assert!(l >= t);
            println!(
                "T {t} masks {zm:?} {vm:?} L {l} free {} n11 {base} plus n10 {}",
                4 * l,
                base + cost
            );
        }
    }
}
fn main() {
    check::run()
}
