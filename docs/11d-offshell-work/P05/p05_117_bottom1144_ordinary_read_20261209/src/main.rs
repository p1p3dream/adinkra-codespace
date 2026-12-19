use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs};
const N: usize = 231;
const PAD: usize = 232;
const EULER: &str = "478137027af1a25e2582b7519317a6786700c3f84e45b12c4f3385320bd14b3e";
const SMITH: &str = "6990913c619d00d0b0c74f7f1c7442bb6a38910addbab9055c39d681253770c0";
const WITT: &str = "931fd29e9880d14a5747dea70ac8353a5ab27fcb47b4512b7abf6e98a4ac6d9e";
fn read(p: &str, h: &str) -> Vec<u8> {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    b
}
type V = [i64; N];
fn sp(x: &V) -> Vec<(usize, i64)> {
    x.iter()
        .enumerate()
        .filter_map(|(s, &x)| (x != 0).then_some((s, x)))
        .collect()
}
fn dot(x: &V, y: &V) -> i64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}
fn rank(v: &[V]) -> usize {
    let mut a = v.to_vec();
    let mut z = 0;
    for j in 0..N {
        if let Some(i) = (z..a.len()).find(|&i| a[i][j] != 0) {
            a.swap(i, z);
            let piv = a[z][j];
            let row = a[z];
            for b in a.iter_mut().skip(z + 1).filter(|b| b[j] != 0) {
                let y = b[j];
                for i in j..N {
                    b[i] = piv * b[i] - y * row[i];
                }
            }
            z += 1;
        }
    }
    z
}
fn run() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 4, "EQSUSYP1 SMITH_JSON WITT_JOIN_JSON");
    let raw = read(&a[1], EULER);
    assert_eq!(&raw[..8], b"EQSUSYP1");
    let sr: Value = serde_json::from_slice(&read(&a[2], SMITH)).unwrap();
    assert_eq!(sr["archive_euler_sha256"], EULER);
    assert_eq!(sr["sectors"][0]["sector"], "Einstein");
    assert_eq!(sr["sectors"][0]["raw_size"], 66);
    let j: Value = serde_json::from_slice(&read(&a[3], WITT)).unwrap();
    let vv = &j["witt_vector_columns_numerators"];
    assert_eq!(j["witt_vector_denominator"], 2);
    assert_eq!(vv[1], json!([[0, 1, 0], [1, -1, 0]]));
    assert_eq!(vv[2], json!([[2, 1, 0], [3, 0, 1]]));
    assert_eq!(vv[6], json!([[0, -2, 0], [1, -2, 0]]));
    let pairs: Vec<_> = (0..11).flat_map(|a| (a..11).map(move |b| (a, b))).collect();
    let ix = |a, b| pairs.binary_search(&(a, b)).unwrap();
    let tr: Vec<_> = (0..11)
        .flat_map(|a| ((a + 1)..11).flat_map(move |b| ((b + 1)..11).map(move |c| [a, b, c])))
        .collect();
    assert_eq!((pairs.len(), tr.len()), (66, 165));
    let kb = |p: usize, i: usize, j: usize| {
        let k = 56 + 2 * (p * PAD * PAD + i * PAD + j);
        i16::from_le_bytes(raw[k..k + 2].try_into().unwrap()) as i64
    };
    let k4 = |i, j| kb(ix(0, 0), i, j) - kb(ix(0, 1), i, j) + kb(ix(1, 1), i, j);
    let k1 = |i, j| 2 * (kb(ix(0, 0), i, j) - kb(ix(1, 1), i, j)); // raw derivative on p=k-2δell
    let act = |m: &dyn Fn(usize, usize) -> i64, x: &V| -> V {
        let q = sp(x);
        std::array::from_fn(|i| q.iter().map(|&(j, v)| m(i, j) * v).sum())
    };
    let k0 = [1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0]; // twice k
    let mut gauges = vec![];
    for i in 0..11 {
        let mut g = [0; N];
        for (q, &(a, b)) in pairs.iter().enumerate() {
            g[q] = k0[a] * i64::from(b == i) + k0[b] * i64::from(a == i);
        }
        gauges.push(g);
    }
    for &(i, j) in &pairs {
        if i == j {
            continue;
        }
        let mut g = [0; N];
        for (q, &[a, b, c]) in tr.iter().enumerate() {
            let y = |p, q| i64::from((p, q) == (i, j));
            g[66 + q] = k0[a] * y(b, c) - k0[b] * y(a, c) + k0[c] * y(a, b);
        }
        gauges.push(g);
    }
    assert_eq!(gauges.len(), 66);
    assert_eq!(rank(&gauges), 56);
    for g in &gauges {
        assert_eq!(act(&k4, g), [0; N]);
        assert_eq!(act(&|i, j| k4(j, i), g), [0; N]);
    }
    let mut tt = vec![];
    for i in 2..11 {
        for j in i + 1..11 {
            let mut e = [0; N];
            e[ix(i, j)] = 1;
            tt.push(e);
        }
    }
    for i in 2..10 {
        let mut e = [0; N];
        e[ix(i, i)] = 1;
        e[ix(10, 10)] = -1;
        tt.push(e);
    }
    assert_eq!(tt.len(), 44);
    assert_eq!(rank(&tt), 44);
    let mut joined = tt.clone();
    joined.extend(gauges.clone());
    assert_eq!(rank(&joined), 100);
    for x in &tt {
        assert_eq!(act(&k4, x), [0; N]);
        assert_eq!(act(&|i, j| k4(j, i), x), [0; N]);
        let normal4 = act(&k1, x);
        let want: V = std::array::from_fn(|i| {
            if i < 66 {
                let (a, b) = pairs[i];
                -4 * x[i] * if a == b { 1 } else { 2 }
            } else {
                0
            }
        });
        assert_eq!(normal4, want);
        assert!(gauges.iter().all(|g| dot(g, &normal4) == 0));
    }
    let i22 = ix(2, 2);
    let i23 = ix(2, 3);
    let i33 = ix(3, 3);
    let mut re = [0; N];
    re[i22] = 1;
    re[i33] = -1;
    let mut im = [0; N];
    im[i23] = 1;
    let phy = |x: &V| -> V {
        let raw = act(&k1, x);
        raw.map(|a| {
            assert_eq!(a % 4, 0);
            -a / 4
        })
    };
    let zr = phy(&re);
    let zi = phy(&im);
    assert_eq!(dot(&re, &zr) + dot(&im, &zi), 4);
    assert_eq!(dot(&re, &zi) - dot(&im, &zr), 0);
    let gg = |v: &V| gauges.iter().all(|g| dot(g, v) == 0);
    assert!(gg(&zr) && gg(&zi));
    println!(
        "{}",
        json!({"schema":"p05-117-bottom1144-ordinary-tt44-v1","EQSUSYP1_sha":EULER,"smith_sha":SMITH,"witt_sha":WITT,"matched_trait":"p=k-2δell, k=(e0-e1)/2, ell=-(e0+e1), p²=-4δ","mark":"V*=(ell wedge x)^2, x=(e2+i e3)/2, y=e2-i e3","coefficient_layout":"231 bosonic slots: 66 lex upper symmetric and 165 sorted triples; archive wire padded to 232; 352 is distinct fermionic block","central_arrow":"E_h=-KB_h/4","field_tt44":{"numerator_re":sp(&re),"numerator_im":sp(&im),"denominator":4},"ordinary_equation_first_normal":{"numerator_re":sp(&zr),"numerator_im":sp(&zi),"denominator":4},"ordinary_equation_detector":{"re":sp(&re),"im":sp(&im.map(|x|-x)),"denominator":1},"normalized_pair":{"re":1,"im":0},"tt_basis":44,"null_gauge_rank":56,"nominal_gauge_columns":66,"boundary_checks_per_side":44*N,"normal_Noether_checks":44*66,"gauge_polynomial_null_checks_per_side":66*N,"physical_reads":0})
    );
}
fn main() {
    run()
}
