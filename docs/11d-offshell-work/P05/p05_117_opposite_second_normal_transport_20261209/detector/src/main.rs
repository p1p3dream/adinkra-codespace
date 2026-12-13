use num_bigint::BigInt;
use num_rational::BigRational as Q;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap as Map, env, fs, process::Command};
type Mat = [[i64; 32]; 32];
type K = (u8, u8, u16);
type Local = [i64; 4];
fn pin(p: &str, h: &str) -> Vec<u8> {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    b
}
fn mat(f: impl Fn(usize, usize) -> i64) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| f(i, j)))
}
fn mul(a: &Mat, b: &Mat) -> Mat {
    mat(|i, j| (0..32).map(|k| a[i][k] * b[k][j]).sum())
}
fn sg(x: u32) -> i64 {
    1 - 2 * (x % 2) as i64
}
fn sign_i(x: i64) -> i64 {
    match x.rem_euclid(4) {
        0 => 1,
        2 => -1,
        _ => panic!("not real"),
    }
}
fn qr(a: &str, b: &str) -> Q {
    Q::new(a.parse::<BigInt>().unwrap(), b.parse::<BigInt>().unwrap())
}
fn op(v: Local, i: usize, h: i64, left: bool) -> Local {
    let mut out = [0; 4];
    for (m, x) in v.into_iter().enumerate() {
        let j = 1 - i;
        let a = 1 << i;
        let b = 1 << j;
        if m & a != 0 {
            out[m ^ a] += x * sg((m & (a - 1)).count_ones());
        }
        if m & b == 0 {
            out[m ^ b] += x * sg((m & (b - 1)).count_ones()) * h * if left { 1 } else { -1 };
        }
    }
    out
}
fn vacuum(b: usize, u: usize, h: i64) -> Local {
    let mut v = [1, 0, 0, h];
    if u != 0 {
        v = op(v, 1, h, false)
    }
    if b != 0 {
        v = op(v, 0, h, true)
    }
    v
}
fn oppnum(s: &str, phase: i64) -> String {
    if phase == 1 {
        s.into()
    } else if let Some(a) = s.strip_prefix('-') {
        a.into()
    } else {
        format!("-{s}")
    }
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 4);
    let g = pin(
        &a[1],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    let gamma = |x: usize| {
        mat(|i, j| {
            let p = 72 + 2 * (1024 * x + 32 * i + j);
            i16::from_le_bytes(g[p..p + 2].try_into().unwrap()) as i64
        })
    };
    let (k, l) = (gamma(1), gamma(6));
    let x = mul(&k, &l);
    let y = mul(&l, &k);
    let chi = |i: usize| if i < 16 { 1i64 } else { -1 };
    assert_eq!(
        mat(|i, j| x[i][j] - y[i][j]),
        mat(|i, j| if i == j { chi(i) } else { 0 })
    );
    let levy = mat(|i, j| if i == j { chi(i) } else { 0 });
    for a in 0..11 {
        let ga = gamma(a);
        assert_eq!(
            mul(&mul(&levy, &ga), &levy),
            mat(|i, j| if a == 1 || a == 6 {
                -ga[i][j]
            } else {
                ga[i][j]
            })
        );
    }
    let mut metric = 0;
    let mut metric_mut = 0;
    for (a, phase_block) in [(1, 1), (6, -1)] {
        let x = gamma(a);
        for i in 0..32 {
            for j in 0..32 {
                let c = x[31 - i][j] * sg((i & 21).count_ones());
                if c == 0 {
                    continue;
                }
                assert_eq!(i >= 16, phase_block == 1);
                assert_eq!(j >= 16, phase_block == 1);
                assert_eq!(sign_i(chi(i) + chi(j)) * c, -c);
                metric += 1;
                // Spin inversion keeps derivative paired with its original lambda label;
                // dropping the active phase makes the k multiplication block no longer reverse.
                if sign_i(if i >= 16 { 0 } else { 2 }) * c != -c {
                    metric_mut += 1;
                }
            }
        }
    }
    assert_eq!((metric, metric_mut), (32, 16));
    let mut edgechecks = 0;
    for (a, b, t) in
        std::iter::once((0, 0, 0)).chain((2..=5).flat_map(|j| [(j, j + 5, -2), (j, j + 5, 2)]))
    {
        let x = gamma(a);
        let y = gamma(b);
        let w = |i: usize, j: usize| x[i][j] + t * y[i][j];
        for (di, dj) in [(0, 16), (16, 0)] {
            for i in 0..16 {
                for j in 0..16 {
                    assert_eq!(chi(i + di) * w(i, j) * chi(j + dj), -w(i, j));
                    edgechecks += 1;
                }
            }
        }
    }
    assert_eq!(edgechecks, 4608);

    let mut vac = 0;
    let mut vac_mut = 0;
    for h in [-1, 1] {
        for b in 0..=1 {
            for u in 0..=1 {
                let x = vacuum(b, u, h);
                let y = vacuum(b, u, -h);
                for m in 0..4usize {
                    let d = (m as u32).count_ones() as i64;
                    for j in 0..2 {
                        let phase = |e: i64| {
                            let k = e.rem_euclid(4);
                            if k % 2 == j {
                                1 - 2 * (k / 2)
                            } else {
                                0
                            }
                        };
                        let lhs = x[m] * phase(-d);
                        let rhs = y[m] * phase((b + u) as i64);
                        assert_eq!(lhs, rhs);
                        let wrong = x[m] * phase((b + u) as i64);
                        vac_mut += usize::from(lhs != wrong);
                        vac += 1;
                    }
                }
            }
        }
    }
    let det: Value = serde_json::from_slice(&pin(
        &a[3],
        "526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b",
    ))
    .unwrap();
    let mut row = Map::<K, Q>::new();
    for t in det["literal_read"].as_array().unwrap() {
        let key = (
            t[0].as_u64().unwrap() as u8,
            t[1].as_u64().unwrap() as u8,
            t[2].as_u64().unwrap() as u16,
        );
        assert!(row
            .insert(key, qr(t[3].as_str().unwrap(), t[4].as_str().unwrap()))
            .is_none());
    }
    assert_eq!(row.len(), 44);
    let mut seed_address = Map::new();
    pin(
        &a[2],
        "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796",
    );
    let r = Command::new("gzip").args(["-cd", &a[2]]).output().unwrap();
    assert!(r.status.success());
    let (_, entries) = std::str::from_utf8(&r.stdout)
        .unwrap()
        .split_once("\"entries\":[[")
        .unwrap();
    let mut hash = Sha256::new();
    let mut source_n = 0;
    let mut maskchecks = 0;
    let mut wrong_normal = 0;
    let mut wrong_vac = 0;
    let mut distribution = [0; 2];
    for l in entries.strip_suffix("]]}").unwrap().split("],[") {
        let (hd, v) = l.split_once(",[").unwrap();
        let k: Vec<u8> = hd.split(',').map(|x| x.parse().unwrap()).collect();
        let (word, c) = v.split_once("],").unwrap();
        let (num, den) = c.split_once(',').unwrap();
        let m = word
            .split(',')
            .filter(|x| !x.is_empty())
            .fold(0u16, |m, x| m | (1 << x.parse::<u8>().unwrap()));
        let len = i64::from(m.count_ones());
        let ulen = i64::from(k[2].count_ones());
        let rad = i64::from(k[1]);
        assert_eq!(rad + 16 - len, 5 + 2 * i64::from(k[0]));
        assert_eq!((len + ulen) % 2, 0);
        let phase = sign_i(2 * rad - 4 - len + ulen);
        // Every possible raw active degree is ulen+2t from the authenticated local vacuum.
        for t in 0..=8 - ulen {
            let direct = sign_i(2 * rad - 4 + 16 - len - ulen - 2 * t);
            let vac = sg((ulen + t) as u32);
            assert_eq!(direct, phase * vac);
            wrong_vac += usize::from(direct != phase);
            maskchecks += 1;
        }
        if k[0] % 2 == 1 {
            wrong_normal += 1
        }
        hash.update(format!(
            "{}\t{}\t{}\t{}\t{}\t{}\n",
            k[0],
            k[1],
            k[2],
            m,
            oppnum(num, phase),
            den
        ));
        distribution[usize::from(phase < 0)] += 1;
        source_n += 1;
        if k[0] == 0 && row.contains_key(&(k[1], k[2], m)) {
            assert!(seed_address
                .insert((k[1], k[2], m), (qr(num, den), phase))
                .is_none());
        }
    }
    let mut paired = Q::from_integer(0.into());
    let mut bad = paired.clone();
    let mut normal = Vec::new();
    for (k, c) in row {
        let (v, g) = &seed_address[&k];
        let g = Q::from_integer((*g).into());
        let sv = &g * v;
        let sd = &g * &c;
        let dot = &sv * &sd;
        bad += &sv * &c;
        paired += &dot;
        normal.push(json!({"r_u_m":k,"phase":g.to_string(),"opposite_seed":sv.to_string(),"opposite_detector":sd.to_string(),"product":dot.to_string()}));
    }
    assert_eq!(normal.len(), 44);
    assert_eq!(paired, Q::from_integer(1.into()));
    assert_ne!(paired, bad);
    assert_eq!(source_n, 216712);
    println!("{}",serde_json::to_string_pretty(&json!({"schema":"p05-opposite-native-transport-v1","seed_rows":source_n,"raw_active_degree_phase_checks":maskchecks,"local_basis_checks":vac,"local_wrong_vacuum_failures":vac_mut,"normal_metric_checks":metric,"edge_rail_phase_checks":edgechecks,"wrong_active_coordinate_phase_failures":metric_mut,"wrong_normal_flip_rows":wrong_normal,"wrong_same_active_vacuum_failures":wrong_vac,"seed_positive_negative_phase_counts":distribution,"opposite_seed_canonical_tsv_sha":format!("{:x}",hash.finalize()),"detector_pairs":44,"opposite_detector_normalization":paired.to_string(),"wrong_detector_untransported":bad.to_string(),"proof":normal})).unwrap());
}
