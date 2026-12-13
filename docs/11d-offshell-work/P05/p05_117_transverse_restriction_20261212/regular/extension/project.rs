// Evaluate the two Casimir sectors on archived low rows only.
fn inv(mut x: i64, p: i64) -> i64 {
    let mut y = 1;
    let mut n = p - 2;
    while n > 0 {
        if n % 2 == 1 {
            y = y * x % p;
        }
        x = x * x % p;
        n /= 2;
    }
    y.rem_euclid(p)
}
fn rank(mut a: Vec<Vec<i64>>, p: i64) -> usize {
    let mut t = 0;
    for j in 0..a[0].len() {
        if let Some(r) = (t..a.len()).find(|&i| a[i][j] % p != 0) {
            a.swap(t, r);
            let v = inv(a[t][j], p);
            let row = a[t].clone();
            for b in &mut a[t + 1..] {
                let c = b[j] * v % p;
                for k in j..row.len() {
                    b[k] = (b[k] - c * row[k]).rem_euclid(p);
                }
            }
            t += 1;
        }
    }
    t
}
fn project(c: &Mat, even: &[usize]) {
    let b = fs::read(std::env::args().nth(2).unwrap()).unwrap();
    let val = |i| i32::from_le_bytes(b[i..i + 4].try_into().unwrap());
    assert_eq!(val(0), 22);
    let mut j = 4;
    let mut forms = vec![vec![0i64; 26]; 128 * 128];
    for k in 0..22 {
        let n = val(j);
        j += 4;
        for _ in 0..n {
            let x = b[j] as usize;
            let y = b[j + 1] as usize;
            assert_eq!(even[x / 2], x);
            assert_eq!(even[y / 2], y);
            forms[(x / 2) * 128 + y / 2][k] = val(j + 2) as i64;
            j += 6;
        }
    }
    assert_eq!(j, b.len());
    for i in 0..128 {
        let s = (even[i] & 225).count_ones() as usize % 2;
        for l in 0..128 {
            let w = i64::from(i == l);
            let row = &mut forms[i * 128 + l];
            row[22 + s] = c[i][l] - 448 * w;
            row[24 + s] = 960 * w - c[i][l];
        }
    }
    for (arg, p) in [(3, 65521i64), (4, 65537)] {
        let mut a = forms.clone();
        for k in 0..22 {
            let j = (k..a.len()).find(|&i| a[i][k] % p != 0).unwrap();
            a.swap(j, k);
            let v = inv(a[k][k], p);
            for x in &mut a[k] {
                *x = (*x * v).rem_euclid(p);
            }
            let head = a[k].clone();
            for (i, r) in a.iter_mut().enumerate() {
                if i != k && r[k] != 0 {
                    let s = r[k];
                    for j in 0..26 {
                        r[j] = (r[j] - s * head[j]).rem_euclid(p);
                    }
                }
            }
        }
        assert!(a[22..].iter().flatten().all(|x| *x == 0));
        let mut lift = vec![vec![0; 4]; 22];
        for i in 0..22 {
            for s in 0..4 {
                let v = a[i][s + 22];
                lift[i][s] = if v > p / 2 { v - p } else { v };
            }
        }
        for r in &forms {
            for s in 0..4 {
                assert_eq!((0..22).map(|i| lift[i][s] * r[i]).sum::<i64>(), r[s + 22]);
            }
        }
        println!(
            "exact coordinates of the scaled 56 projectors {:?}",
            lift.iter().map(|r| (r[0], r[1])).collect::<Vec<_>>()
        );
        let mut rows = vec![];
        let mut addr = vec![];
        let mut extra = vec![];
        for l in fs::read_to_string(std::env::args().nth(arg).unwrap())
            .unwrap()
            .lines()
        {
            let (k, v) = l.split_once('[').unwrap();
            let key: Vec<u32> = k.split_whitespace().map(|x| x.parse().unwrap()).collect();
            assert_eq!(key.len(), 3);
            let count = key[0] + 16 - key[2].count_ones();
            if count != 3 {
                assert_eq!(count, 5);
                continue;
            }
            let row: Vec<i64> = v
                .trim_end_matches(']')
                .split(", ")
                .map(|x| x.parse().unwrap())
                .collect();
            assert_eq!(row.len(), 49);
            let mut z = vec![];
            for base in [0, 27] {
                for s in 0..2 {
                    z.push(
                        (0..22)
                            .map(|k| lift[k][s] * row[base + k])
                            .sum::<i64>()
                            .rem_euclid(p),
                    );
                }
            }
            assert!(!addr.contains(&key));
            addr.push(key);
            rows.push(z);
            let mut m = vec![];
            for base in [0, 27] {
                for s in 0..4 {
                    m.push(
                        (0..22)
                            .map(|k| lift[k][s] * row[base + k])
                            .sum::<i64>()
                            .rem_euclid(p),
                    );
                }
            }
            assert_eq!(m[..4].iter().sum::<i64>() % p, 0);
            extra.push(m);
        }
        assert_eq!(rows.len(), 21);
        assert_eq!(rank(rows.clone(), p), 4);
        assert_eq!(rank(extra, p), 5);
        let mut sel = vec![];
        for (i, r) in rows.into_iter().enumerate() {
            let mut b = sel.clone();
            b.push(r);
            if rank(b.clone(), p) > sel.len() {
                println!("p={p} {:?} {:?}", addr[i], b.last().unwrap());
                sel = b;
            }
        }
        let det = |mut mat: Vec<Vec<i64>>| {
            let mut d = 1;
            for i in 0..4 {
                let Some(k) = (i..4).find(|&k| mat[k][i] != 0) else {
                    return 0;
                };
                if k != i {
                    mat.swap(i, k);
                    d = -d;
                }
                d = d * mat[i][i] % p;
                let inv = inv(mat[i][i], p);
                for j in i + 1..4 {
                    let x = mat[j][i] * inv % p;
                    for l in i..4 {
                        mat[j][l] = (mat[j][l] - x * mat[i][l]).rem_euclid(p);
                    }
                }
            }
            d.rem_euclid(p)
        };
        let d = det(sel.clone());
        assert_ne!(d, 0);
        let mut neg = sel.clone();
        for r in &mut neg {
            r[2] = -r[2];
        }
        assert_eq!(det(neg), p - d);
        sel[2] = sel[0].clone();
        assert_eq!(det(sel), 0);
        println!("p={p} 21 count-three rows; 56 rank 4, all projections rank 5; det {d}; negative and duplicate controls pass");
    }
}
