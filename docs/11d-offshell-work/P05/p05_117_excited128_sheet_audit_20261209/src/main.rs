use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, env, fs};
const N: usize = 352;
type G = (i64, i64);
const O: G = (0, 0);
const U: G = (1, 0);
const I: G = (0, 1);
fn ga(x: G, y: G) -> G {
    (x.0 + y.0, x.1 + y.1)
}
fn gm(x: G, y: G) -> G {
    (x.0 * y.0 - x.1 * y.1, x.0 * y.1 + x.1 * y.0)
}
fn gn(x: G) -> G {
    (-x.0, -x.1)
}
fn read(p: &str, h: &str) -> Vec<u8> {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    b
}
fn hash(x: &[u8]) -> String {
    format!("{:x}", Sha256::digest(x))
}
fn ss(x: &[G]) -> Vec<(usize, i64, i64)> {
    x.iter()
        .enumerate()
        .filter_map(|(i, &(a, b))| (a != 0 || b != 0).then_some((i, a, b)))
        .collect()
}
fn roster(b: &[u8]) -> Value {
    let mut rows = BTreeMap::<(u8, u8, usize, [i64; 5]), Vec<usize>>::new();
    for line in std::str::from_utf8(b)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("Fock") && l.contains(" grades "))
    {
        let (lhs, rhs) = line.split_once(" grades ").unwrap();
        let foot: Vec<usize> = serde_json::from_str(rhs).unwrap();
        let mut h = lhs.split_ascii_whitespace();
        let sign = h.next().unwrap().as_bytes();
        let kind = h.next().unwrap().parse().unwrap();
        let s = lhs.find('[').unwrap();
        let t = lhs.find(']').unwrap();
        let w: [i64; 5] = serde_json::from_str(&lhs[s..=t]).unwrap();
        assert_eq!(foot.len(), 17);
        assert!(foot.iter().enumerate().all(|(j, &n)| j % 2 == 0 || n == 0));
        assert!(
            rows.insert((sign[4] - b'0', sign[10] - b'0', kind, w), foot)
                .is_none()
        );
    }
    assert_eq!(rows.len(), 32);
    let mut middle = BTreeMap::<(u8, u8, usize, i64), usize>::new();
    let mut totals = [[0usize; 17]; 2];
    let mut check = 0;
    for (&(f, g, d, w), v) in &rows {
        let mut wt = w;
        wt[4] = -wt[4];
        let q = &rows[&(f, 1 - g, d, wt)];
        let other = &rows[&(1 - f, g, d, w)];
        for j in 0..17 {
            assert_eq!(v[j], q[16 - j]);
            assert_eq!(v[j], other[16 - j]);
            totals[f as usize][j] += v[j];
            check += 1;
        }
        middle.insert((f, g, d, w[4]), v[8]);
    }
    assert_eq!(totals[0], totals[1]);
    assert_eq!(
        totals[1],
        [2, 0, 14, 0, 27, 0, 33, 0, 34, 0, 33, 0, 27, 0, 14, 0, 2]
    );
    for f in 0..2 {
        for g in 0..2 {
            assert_eq!(
                middle
                    .iter()
                    .filter(|((a, b, _, _), _)| *a == f && *b == g)
                    .map(|(_, v)| v)
                    .sum::<usize>(),
                17
            );
        }
    }
    let muted: Vec<_> = middle
        .iter()
        .filter(|((f, g, _, _), _)| *f == 1 && *g == 0)
        .filter(|(_, v)| **v != 0)
        .map(|((_, _, d, s), v)| [*d as i64, *s, *v as i64])
        .collect();
    json!({"branch_deck_grade_checks":check,"fixed_graph_odd_sheet_geometry0_middle":[muted],"non_middle_low":2+14+27+33,"middle_per_geometry":17,"deck_plus_dimension":93})
}
fn cm(x: &[[G; 2]; 2], y: &[[G; 2]; 2]) -> [[G; 2]; 2] {
    std::array::from_fn(|i| std::array::from_fn(|j| ga(gm(x[i][0], y[0][j]), gm(x[i][1], y[1][j]))))
}
fn spin_deck() -> Value {
    let day = [[U, O], [O, U]];
    let z = [[gn(I), O], [O, I]];
    let zi = [[I, O], [O, gn(I)]];
    let s = [[O, U], [U, O]];
    assert_eq!(cm(&z, &zi), day);
    assert_eq!(cm(&s, &s), day);
    assert_eq!(cm(&s, &cm(&z, &s)), zi);
    let mut c = U;
    for _ in 0..8 {
        c = gm(c, gn(I));
    }
    assert_eq!(c, U);
    let mut p = vec![];
    for e in [1, -1] {
        let b =
            std::array::from_fn(|i| std::array::from_fn(|j| ga(day[i][j], gm((0, e), z[i][j]))));
        let square = cm(&b, &b);
        let twice = std::array::from_fn(|i| std::array::from_fn(|j| ga(b[i][j], b[i][j])));
        assert_eq!(square, twice);
        p.push(b);
    }
    assert_eq!(cm(&s, &cm(&p[0], &s)), p[1]);
    let gs: Vec<_> = (-5i32..=5)
        .step_by(2)
        .map(|m| {
            let base = (m - 5) / 2;
            let top: Vec<_> = (0..16)
                .filter(|d| (d + base) % 2 == 0 && d + base < 0)
                .collect();
            json!([m, top])
        })
        .collect();
    assert_eq!(
        gs,
        json!([
            [-5, [1, 3]],
            [-3, [0, 2]],
            [-1, [1]],
            [1, [0]],
            [3, []],
            [5, []]
        ])
        .as_array()
        .unwrap()
        .to_vec()
    );
    json!({"creator_center_phase_power8":[c.0,c.1],"projector_numerators":p,"normalizer":"S Z S = Z^-1; switch epsilon on degree 8","raw_exponent":"d+mu-5/2+2n","negative_count_grid_doubled_mu":gs,"at_mark_A":-1})
}
fn ordinary(e: &[u8], j: Value) -> Value {
    assert_eq!(&e[..8], b"EQSUSYP1");
    assert_eq!(j["witt_vector_denominator"], 2);
    let v: Vec<[i64; 3]> =
        serde_json::from_value(j["reference_image_vector_numerator"].clone()).unwrap();
    let s: Vec<[i64; 3]> = serde_json::from_value(j["reference_image_spinor"].clone()).unwrap();
    assert_eq!(v, [[2, 1, 0], [3, 0, 1]]);
    assert_eq!(s, [[0, 1, 0], [1, 0, -1]]);
    assert_eq!(
        j["witt_vector_columns_numerators"][1],
        json!([[0, 1, 0], [1, -1, 0]])
    );
    assert_eq!(
        j["witt_vector_columns_numerators"][6],
        json!([[0, -2, 0], [1, -2, 0]])
    );
    let mut u = [O; N];
    for [a, x, y] in v {
        for &[b, c, d] in &s {
            u[(32 * a + b) as usize] = gm((x, y), (c, d));
        }
    }
    let m = |p: usize, i: usize, j: usize| {
        let k = 7104824 + 2 * (p * N * N + i * N + j);
        i64::from(i16::from_le_bytes(e[k..k + 2].try_into().unwrap()))
    };
    let r = multip(&u, |i, j| m(0, i, j) - m(1, i, j));
    let l = multip(&u, |i, j| m(0, j, i) - m(1, j, i));
    assert_eq!(r, [O; N]);
    assert_eq!(l, [O; N]);
    let z = multip(&u, |i, j| m(0, i, j) + m(1, i, j));
    assert_eq!(z, u.map(|x| gm(x, (2, 0))));
    // h=u/2. Matched d/delta is 2(KF0+KF1); the 2 from derivative cancels h's denominator.
    let conj = u.map(|(x, y)| (x, -y));
    let det = conj.iter().zip(&z).map(|(&x, &y)| gm(x, y)).fold(O, ga);
    assert_eq!(det, (8, 0));
    for a in 0..32 {
        let mut g = [O; N];
        g[a] = U;
        g[32 + a] = gn(U); // twice k_i epsilon_a
        assert_eq!(multip(&g, |i, j| m(0, i, j) - m(1, i, j)), [O; N]);
        assert_eq!(multip(&g, |i, j| m(0, j, i) - m(1, j, i)), [O; N]);
        assert_eq!(z[a], z[32 + a]);
    }
    assert!(ss(&u).iter().all(|(j, _, _)| *j >= 64));
    json!({"layout":"H1760 352 vector-major ordinary fermionic equation slots","mark":"i_k of added vector leg gives +1 at all delta; same field as bottom 128","trait":"p=((1+4δ)/2,(-1+4δ)/2,0,..), E=KF","field_numerator":ss(&u),"field_denominator":2,"matched_equation":ss(&z),"equation_detector_numerator":ss(&conj),"equation_detector_denominator":8,"pair":[det.0/8,det.1/8],"null_boundaries_checked":352,"nominal_gauge_checks":32})
}
fn multip(x: &[G; N], m: impl Fn(usize, usize) -> i64) -> [G; N] {
    let q = ss(x);
    std::array::from_fn(|i| {
        q.iter()
            .map(|&(j, x, y)| gm((x, y), (m(i, j), 0)))
            .fold(O, ga)
    })
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(
        a.len(),
        6,
        "EQSUSYP1 WITT_JOIN ROSTER ROSTER_SHA DECK_PROOF_SHA"
    );
    let e = read(
        &a[1],
        "478137027af1a25e2582b7519317a6786700c3f84e45b12c4f3385320bd14b3e",
    );
    let j = read(
        &a[2],
        "931fd29e9880d14a5747dea70ac8353a5ab27fcb47b4512b7abf6e98a4ac6d9e",
    );
    let r = read(&a[3], &a[4]);
    assert_eq!(a[5].len(), 64);
    println!(
        "{}",
        json!({"schema":"p05-excited128-sheet-and-ordinary-audit-v1","euler_sha":hash(&e),"witt_sha":hash(&j),"roster_sha":hash(&r),"deck_analogue_sha":a[5],"roster":roster(&r),"middle_and_scaling":spin_deck(),"ordinary":ordinary(&e,serde_json::from_slice(&j).unwrap()),"physical_reads":0})
    );
}
