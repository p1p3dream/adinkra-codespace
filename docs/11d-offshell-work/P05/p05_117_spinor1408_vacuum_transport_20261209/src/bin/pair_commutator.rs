use serde_json::json;
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap as Map, env, fs};
type Mat = [[i64; 32]; 32];
type Z = (i64, i64);
type Row = Map<u16, Z>;
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
const ETA: [i64; 10] = [1, 1, -1, 1, -1, 1, -1, 1, -1, 4];
fn sha(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn read(p: &str, h: &str) -> Vec<u8> {
    let b = fs::read(p).unwrap();
    assert_eq!(sha(&b), h);
    b
}
fn mul(a: Z, b: Z) -> Z {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}
fn pr(a: Z, n: i64) -> Z {
    (n * a.0, n * a.1)
}
fn ad(a: Z, b: Z) -> Z {
    (a.0 + b.0, a.1 + b.1)
}
fn add(dst: &mut Row, k: u16, z: Z) {
    let n = ad(dst.get(&k).copied().unwrap_or((0, 0)), z);
    if n == (0, 0) {
        dst.remove(&k);
    } else {
        dst.insert(k, n);
    }
}
fn mat(a: &Mat, b: &Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..32).map(|k| a[i][k] * b[k][j]).sum()))
}
fn sg(n: u32) -> i64 {
    if n % 2 == 0 { 1 } else { -1 }
}
fn movebit(k: u16, i: usize, j: usize) -> Option<(u16, i64)> {
    if k >> i & 1 == 0 {
        return None;
    }
    let l = k ^ (1 << i);
    if l >> j & 1 != 0 {
        return None;
    }
    Some((
        l | (1 << j),
        sg((k & ((1 << i) - 1)).count_ones() + (l & ((1 << j) - 1)).count_ones()),
    ))
}
// 4 times [2J,Q_s], with 2J = sum A_{ji} H_i Q_j Q_{dual(i)} /4.
// The actual fixed-reference left Clifford metric is the opposite of the right one.
fn explicit_comm(a: &Mat, s: usize) -> [i64; 32] {
    let mut z = [0; 32];
    let dual = |i: usize| (i / 16) * 16 + 15 - i % 16;
    let anti = |i: usize, j: usize| if dual(i) == j { 2 * H[i % 16] } else { 0 };
    for j in 0..32 {
        for i in 0..32 {
            let x = a[j][i] * H[i % 16];
            z[j] += x * anti(dual(i), s);
            z[dual(i)] -= x * anti(j, s);
        }
    }
    z
}
const P: i64 = 65521;
const C: i64 = 41224;
fn fm(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn inv(mut a: i64) -> i64 {
    let (mut n, mut z) = (P - 2, 1);
    while n > 0 {
        if n & 1 == 1 {
            z = fm(z * a);
        }
        a = fm(a * a);
        n >>= 1;
    }
    z
}
fn abstract_native_frame4() -> [[Z; 10]; 10] {
    let mut c = [[(0, 0); 10]; 10];
    for i in 0..4 {
        c[i][2 * i + 1] = (4, 0);
        c[i][2 * i + 2] = (4, 0);
        c[i + 5][2 * i + 1] = (2, 0);
        c[i + 5][2 * i + 2] = (-2, 0);
    }
    c[4][0] = (4, 0);
    c[4][9] = (0, -2);
    c[9][0] = (2, 0);
    c[9][9] = (0, 1);
    for i in 0usize..10 {
        for j in 0usize..10 {
            assert_eq!(
                (0..10).fold((0, 0), |z, a| ad(z, pr(mul(c[i][a], c[j][a]), ETA[a]))),
                (16 * i64::from(i.abs_diff(j) == 5), 0)
            );
        }
    }
    c
}
fn abstract_gamma4(a: usize) -> [[Z; 32]; 32] {
    let f = abstract_native_frame4();
    let mut out = [[(0, 0); 32]; 32];
    for i in 0..10 {
        let d = (i + 5) % 10;
        let co = pr(f[d][a], ETA[a]);
        let n = i % 5;
        for x in 0usize..32 {
            if (x >> n & 1 != 0) == (i < 5) {
                let k = x ^ (1 << n);
                out[k][x] = ad(
                    out[k][x],
                    pr(
                        co,
                        sg((x & ((1 << n) - 1)).count_ones()) * if i < 5 { 1 } else { 2 },
                    ),
                );
            }
        }
    }
    out
}
fn map_audit(
    frame: &serde_json::Value,
    actual: &Map<(usize, usize), [[Z; 16]; 16]>,
) -> serde_json::Value {
    let chart = &frame["native_charge_conversion"]["charts"][0];
    let mut b = Map::<(usize, usize), Row>::new();
    for e in chart["images"].as_array().unwrap() {
        let [i, j]: [usize; 2] = serde_json::from_value(e[0].clone()).unwrap();
        assert!(i < j && i.count_ones() % 2 == 0 && j.count_ones() % 2 == 0);
        let mut row = Row::new();
        for t in e[1].as_array().unwrap() {
            let [[a, d], [c, f]]: [[String; 2]; 2] = serde_json::from_value(t[1].clone()).unwrap();
            let [a, d, c, f] = [a, d, c, f].map(|s| s.parse::<i64>().unwrap());
            assert!(64 % d == 0 && 64 % f == 0);
            let z = (64 / d * a, 64 / f * c);
            assert_eq!(fm(fm(z.0 + C * z.1) * inv(64)), t[2].as_i64().unwrap());
            add(&mut row, t[0].as_u64().unwrap() as u16, z);
        }
        assert!(b.insert((i, j), row).is_none());
    }
    assert_eq!(b.len(), 120);
    let mut count = 0;
    for (&(i, j), a) in actual {
        let x = abstract_gamma4(i);
        let y = abstract_gamma4(j);
        let l: [[Z; 32]; 32] = std::array::from_fn(|s| {
            std::array::from_fn(|t| (0..32).fold((0, 0), |z, k| ad(z, mul(y[s][k], x[k][t]))))
        });
        // 16*2J on both sides; pair transform is scaled by 64.
        for (&(s, t), u) in &b {
            let mut lhs = Row::new();
            let mut rhs = Row::new();
            for k in 0..32 {
                if k != t && l[k][s] != (0, 0) {
                    let q = if k < t { (k, t) } else { (t, k) };
                    for (&m, &c) in &b[&q] {
                        add(&mut lhs, m, pr(mul(c, l[k][s]), if k < t { 1 } else { -1 }));
                    }
                }
                if s != k && l[k][t] != (0, 0) {
                    let q = if s < k { (s, k) } else { (k, s) };
                    for (&m, &c) in &b[&q] {
                        add(&mut lhs, m, pr(mul(c, l[k][t]), if s < k { 1 } else { -1 }));
                    }
                }
            }
            for (&m, &c) in u {
                for k in 0..16 {
                    for h in 0..16 {
                        if let Some((n, s)) = movebit(m, k, h) {
                            add(&mut rhs, n, pr(mul(c, a[h][k]), 16 * s));
                        }
                    }
                }
            }
            assert_eq!(lhs, rhs, "abstract composite {i},{j} on pair {s},{t}");
            count += 1;
        }
    }
    assert_eq!(count, 5400);
    json!({"exact_gaussian_pair_columns_pass":count,"total_pair_columns":5400,"gaussian_denominator_clear":[16,64],"stored_coefficients_reduced_and_checked":true})
}
fn main() {
    let args: Vec<_> = env::args().collect();
    assert!(
        [4, 5].contains(&args.len()),
        "SQPGATE1 LITERAL_ROOT_CONTROLS E120_TABLE [HOM_FRAME]"
    );
    let raw = read(
        &args[1],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    let logs = read(
        &args[2],
        "10f9d7ea72b31517f6dfdcb566b59ec0f99879360dd77a91624ac8ba00342ef2",
    );
    let ep = read(
        &args[3],
        "3d7e83cc25f394b3e33adcfdac886d24ebb6a8009b83c11d2661d4fadb10e24a",
    );
    let mut old = Map::<(usize, usize), Mat>::new();
    for l in std::str::from_utf8(&logs).unwrap().lines() {
        let [a, b, _grade, i, j, x, d]: [i64; 7] = l
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        assert_eq!(2 % d, 0);
        old.entry((a as usize, b as usize)).or_insert([[0; 32]; 32])[i as usize][j as usize] =
            2 * x / d;
    }
    let mut e = Map::<u16, Row>::new();
    for l in std::str::from_utf8(&ep).unwrap().lines().skip(1) {
        let [m, k, a, b, d, _r]: [i64; 6] = l
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        assert_eq!(8 % d, 0);
        assert_eq!(m.count_ones(), 3);
        assert_eq!(k.count_ones(), 2);
        add(
            e.entry(m as u16).or_default(),
            k as u16,
            (8 * a / d, 8 * b / d),
        );
    }
    assert_eq!(e.len(), 120);
    let gam: [Mat; 11] = std::array::from_fn(|a| {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let n = 72 + 2 * (1024 * a + 32 * i + j);
                i16::from_le_bytes(raw[n..n + 2].try_into().unwrap()) as i64
            })
        })
    });
    let lin = |a: usize, b: usize, x: i64, y: i64| {
        std::array::from_fn(|i| std::array::from_fn(|j| x * gam[a][i][j] + y * gam[b][i][j]))
    };
    let mut native = vec![gam[0]];
    for a in 2..6 {
        native.push(lin(a, a + 5, 1, 1));
        native.push(lin(a, a + 5, 1, -1));
    }
    native.push(lin(1, 6, 2, 2));
    let mut checks = 0;
    let mut creator_checks = 0;
    let mut mismatch = vec![];
    let mut actual = Map::new();
    for a in 0..10 {
        for b in a + 1..10 {
            let l = mat(&native[b], &native[a]); // read independently from the actual gamma convention
            if l != old[&(a, b)] {
                mismatch.push((a, b));
            }
            let mut coeff = [[(0, 0); 16]; 16];
            for j in 0..16 {
                let rr = explicit_comm(&l, j);
                let aa = explicit_comm(&l, j + 16);
                for k in 0..16 {
                    let v = (rr[k], aa[k]);
                    let w = (rr[k + 16], aa[k + 16]);
                    assert_eq!(
                        w,
                        mul((0, 1), v),
                        "creator graph escapes on {a} {b} {k} {j}"
                    );
                    assert_eq!((v.0 % 4, v.1 % 4), (0, 0));
                    coeff[k][j] = (v.0 / 4, v.1 / 4);
                }
                creator_checks += 1;
            }
            for (&k, v) in &e {
                let mut lhs = Row::new();
                let mut rhs = Row::new();
                for (i, j, s) in [(a, b, 2 * ETA[a]), (b, a, -2 * ETA[b])] {
                    if let Some((l, x)) = movebit(k, i, j) {
                        for (&w, &z) in &e[&l] {
                            add(&mut lhs, w, pr(z, s * x));
                        }
                    }
                }
                for (&w, &x) in v {
                    for j in 0..16 {
                        for i in 0..16 {
                            if let Some((z, s)) = movebit(w, j, i) {
                                add(&mut rhs, z, pr(mul(x, coeff[i][j]), s));
                            }
                        }
                    }
                }
                if lhs != rhs {
                    println!(
                        "{}",
                        json!({"status":"FAIL","generator":[a,b],"triple":k,"lhs":lhs,"rhs":rhs,"root_matrix_mismatches_before_failure":mismatch,"seed_reads":0})
                    );
                    return;
                }
                checks += 1;
            }
            actual.insert((a, b), coeff);
        }
    }
    assert_eq!(checks, 5400);
    let abstract_audit = args.get(4).map(|path| {
        map_audit(
            &serde_json::from_slice(&read(
                path,
                "4abca63f08af8fd36ef2160acd0e7a0e696ddfadcd568bf5525a8a3ecc9f70c9",
            ))
            .unwrap(),
            &actual,
        )
    });
    println!(
        "{}",
        json!({"status":"DIRECT_E_PASS","table_sha":sha(&ep),"literal_root_archive_sha":sha(&logs),"generator_count":45,"creator_graph_columns":creator_checks,"exact_pair_generator_columns":checks,"independent_raw_gamma_vs_literal_root_mismatches":mismatch,"abstract_composed_bridge":abstract_audit,"seed_reads":0})
    );
}
