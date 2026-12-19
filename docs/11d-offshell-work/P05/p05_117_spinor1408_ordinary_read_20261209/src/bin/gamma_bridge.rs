use serde_json::json;
use sha2::{Digest, Sha256};
use std::{env, fs};
type S = [i64; 32];
type G = [[i64; 32]; 32];
const DIM: usize = 352;
fn read(p: &str, h: &str) -> Vec<u8> {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    b
}
fn mul(g: &G, x: &S) -> S {
    std::array::from_fn(|i| (0..32).map(|j| g[i][j] * x[j]).sum())
}
fn lin(a: &G, b: &G, x: i64, y: i64) -> G {
    std::array::from_fn(|i| std::array::from_fn(|j| x * a[i][j] + y * b[i][j]))
}
fn mat(g: &G, h: &G) -> G {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..32).map(|k| g[i][k] * h[k][j]).sum()))
}
fn eta(a: usize) -> i64 {
    if a == 0 { -1 } else { 1 }
}
fn sparse(x: &[i64]) -> Vec<(usize, i64)> {
    x.iter()
        .enumerate()
        .filter(|&(_, c)| *c != 0)
        .map(|(i, &c)| (i, c))
        .collect()
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3, "H1760_ARCHIVE EQSUSYP1_ARCHIVE");
    let b = read(
        &a[1],
        "9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044",
    );
    let e = read(
        &a[2],
        "478137027af1a25e2582b7519317a6786700c3f84e45b12c4f3385320bd14b3e",
    );
    let gamma: [G; 11] = std::array::from_fn(|v| {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| b[16392 + 1024 * v + 32 * i + j] as i8 as i64)
        })
    });
    let c: G = std::array::from_fn(|i| std::array::from_fn(|j| b[27656 + 32 * i + j] as i8 as i64));
    let eye: G = std::array::from_fn(|i| std::array::from_fn(|j| i64::from(i == j)));
    for i in 0..11 {
        for j in 0..11 {
            assert_eq!(
                lin(&mat(&gamma[i], &gamma[j]), &mat(&gamma[j], &gamma[i]), 1, 1),
                lin(&eye, &eye, 2 * eta(i) * i64::from(i == j), 0)
            );
        }
    }
    let db = |p: usize, i: usize, j: usize| {
        let k = 7104824 + 2 * (p * DIM * DIM + i * DIM + j);
        i16::from_le_bytes(e[k..k + 2].try_into().unwrap()) as i64
    };
    let p2 = [1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0]; // doubled null covector k
    let ell = [-1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0]; // ell relative to k, k dot ell = +1
    let k2 = lin(&gamma[0], &gamma[1], 1, -1);
    let l = lin(&gamma[0], &gamma[1], -1, -1);
    assert_eq!(
        lin(&mat(&k2, &l), &mat(&l, &k2), 1, 1),
        lin(&eye, &eye, 4, 0)
    );
    // Bind the spinor basis and all Euler signs against the full first two archive slots.
    for p in [0, 1] {
        for v in 0..11 {
            for w in 0..11 {
                let m = if p == v || p == w || v == w {
                    [[0; 32]; 32]
                } else {
                    mat(&c, &mat(&gamma[v], &mat(&gamma[p], &gamma[w])))
                };
                for i in 0..32 {
                    for j in 0..32 {
                        assert_eq!(m[i][j], db(p, 32 * v + i, 32 * w + j), "slot {p}:{v}:{w}");
                    }
                }
            }
        }
    }
    let mut u = [[0; 32]; 11];
    u[2][1] = -1;
    u[3][0] = 1;
    let trace = |x: &[S; 11]| -> S {
        std::array::from_fn(|i| (0..11).map(|a| mul(&gamma[a], &x[a])[i]).sum())
    };
    assert_eq!(trace(&u), [0; 32]);
    assert!(u.iter().all(|s| mul(&k2, s) == [0; 32]));
    let w = std::array::from_fn::<_, 11, _>(|i| mul(&l, &u[i]));
    assert_eq!(trace(&w), [0; 32]);
    assert!(w.iter().all(|s| mul(&l, s) == [0; 32]));
    // Numerator V = ell wedge Gamma(ell) u; final chosen v=V/2.
    let vs: [[S; 11]; 11] = std::array::from_fn(|i| {
        std::array::from_fn(|j| std::array::from_fn(|s| ell[i] * w[j][s] - ell[j] * w[i][s]))
    });
    for j in 0..11 {
        let slot = std::array::from_fn(|i| vs[i][j]);
        assert_eq!(trace(&slot), [0; 32]);
    }
    let pk: [S; 11] = std::array::from_fn(|j| {
        std::array::from_fn(|s| (0..11).map(|i| eta(i) * p2[i] * vs[i][j][s]).sum())
    }); // 2 i_k V
    assert_eq!(pk, w.map(|s| s.map(|x| 2 * x)));
    for i in 0..11 {
        assert_eq!(mul(&k2, &pk[i]), u[i].map(|x| 8 * x));
    } // 4 i_k slash(k) V; v=V/2 => u
    let n: Vec<_> = u.into_iter().flatten().collect();
    let dot = |p: usize, i: usize| (0..DIM).map(|j| db(p, i, j) * n[j]).sum::<i64>();
    for i in 0..DIM {
        assert_eq!(dot(0, i) - dot(1, i), 0);
    }
    let normal: Vec<_> = (0..DIM).map(|i| dot(0, i) + dot(1, i)).collect();
    assert_eq!(sparse(&normal), [(65, -2), (96, 2)]);
    // Real half of the transported Witt highest, in numerator scale.
    let mut real = [0; DIM];
    real[64] = 1;
    real[97] = 1;
    let real_rs = |p, i| (0..DIM).map(|j| db(p, i, j) * real[j]).sum::<i64>();
    for i in 0..DIM {
        assert_eq!(real_rs(0, i) - real_rs(1, i), 0);
    }
    let real_normal: Vec<_> = (0..DIM).map(|i| real_rs(0, i) + real_rs(1, i)).collect();
    assert_eq!(real_normal[96] - real_normal[65], 0);
    // Independent gamma-coordinate equation conversion: on this transverse traceless family,
    // Γ^{a p b} u_b=Γ(p)u_a by contraction. For opposite normal slash E[0]+E[1], use C(Γ0+Γ1).
    for i in 0..11 {
        assert_eq!(
            mul(&mat(&c, &lin(&gamma[0], &gamma[1], 1, 1)), &u[i]),
            normal[32 * i..32 * i + 32]
        );
    }
    let mut wedge = vec![];
    for i in 0..11 {
        for j in i + 1..11 {
            for (s, x) in sparse(&vs[i][j]) {
                wedge.push((i, j, s, x));
            }
        }
    }
    println!(
        "{}",
        json!({"gamma_Euler_exact_entries":2*DIM*DIM,"input_wedge_numerator":wedge,"input_divisor":2,"field":sparse(&n),"ordinary_equation_comparator":sparse(&normal),"detector_value":1,"transported_complex_highest_equation_real_numerator":sparse(&real_normal),"transported_complex_highest_equation_imaginary_numerator":sparse(&normal),"transported_complex_highest_common_divisor":2,"transported_complex_highest_detector":"i/2","physical_reads":0})
    );
}
