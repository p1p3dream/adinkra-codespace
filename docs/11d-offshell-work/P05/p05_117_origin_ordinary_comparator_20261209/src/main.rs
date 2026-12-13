use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap as M;
const E: &str = "478137027af1a25e2582b7519317a6786700c3f84e45b12c4f3385320bd14b3e";
const G: &str = "9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044";
const R: &str = "ab348218138d9817bc7a35a4d2b41ae5172853f8cc5567d389e57205d612c5cc";
const C: &str = "a870f335fa2c83061d0b8a2a63864e56fdbf3bbbe46a0ee6ad7dab6efdae98e2";
fn pin(path: &str, sha: &str) -> Vec<u8> {
    let b = std::fs::read(path).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), sha, "{path}");
    b
}
fn u32le(b: &[u8], p: usize) -> u32 {
    u32::from_le_bytes(b[p..p + 4].try_into().unwrap())
}
fn sym(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}
fn mul<const N: usize>(a: [usize; N]) -> [usize; N] {
    let mut a = a;
    a.sort_unstable();
    a
}
fn check_cliff(raw: &[u8]) -> usize {
    assert_eq!(&raw[..8], b"H1760MJ1");
    let g: [[[i32; 32]; 32]; 11] = std::array::from_fn(|a| {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| i32::from(raw[16392 + 1024 * a + 32 * i + j] as i8))
        })
    });
    let mut n = 0;
    for a in 0..11 {
        for b in a..11 {
            for i in 0..32 {
                for j in 0..32 {
                    let q = (0..32)
                        .map(|k| g[a][i][k] * g[b][k][j] + g[b][i][k] * g[a][k][j])
                        .sum::<i32>();
                    assert_eq!(
                        q,
                        if a == b && i == j {
                            if a == 0 { -2 } else { 2 }
                        } else {
                            0
                        }
                    );
                    n += 1;
                }
            }
        }
    }
    // The gamma trace followed by the normalized gamma insertion is identity.
    for i in 0..32 {
        for j in 0..32 {
            let q = (0..11)
                .map(|a| {
                    (if a == 0 { -1 } else { 1 })
                        * (0..32).map(|k| g[a][i][k] * g[a][k][j]).sum::<i32>()
                })
                .sum::<i32>();
            assert_eq!(q, if i == j { 11 } else { 0 });
        }
    }
    n
}
fn dim(w: [i128; 5]) -> i128 {
    let r = [9i128, 7, 5, 3, 1];
    let (mut a, mut b) = (1i128, 1i128);
    for i in 0..5 {
        a *= w[i] + r[i];
        b *= r[i];
        for j in i + 1..5 {
            a *= (w[i] + r[i]).pow(2) - (w[j] + r[j]).pow(2);
            b *= r[i].pow(2) - r[j].pow(2);
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(
        a.len(),
        5,
        "EQSUSYP1 H1760MJ1 EXPLICIT_RESOLUTION CURVED_LIFT"
    );
    let e = pin(&a[1], E);
    let g = pin(&a[2], G);
    let rr: Value = serde_json::from_slice(&pin(&a[3], R)).unwrap();
    let cr: Value = serde_json::from_slice(&pin(&a[4], C)).unwrap();
    assert_eq!(rr["passed"], true);
    assert_eq!(cr["passed"], true);
    assert_eq!(
        rr["resolution_exactness_proved_using_published_betti"],
        true
    );
    assert_eq!(rr["external_completeness_premise_recomputed"], false);
    assert_eq!(
        cr["zero_momentum_resolution_identified_by_constant_block_rescaling"],
        true
    );
    assert_eq!(&e[..8], b"EQSUSYP1");
    assert_eq!(u32le(&e, 8), 0);
    assert_eq!(e.len(), 56 + 2 * (66 * 232 * 232 + 11 * 352 * 352));
    let read = |p| i32::from(i16::from_le_bytes(e[p..p + 2].try_into().unwrap()));
    let eb = |q: usize, i: usize, j: usize| read(56 + 2 * ((q * 232 + i) * 232 + j));
    let ef =
        |q: usize, i: usize, j: usize| read(56 + 2 * (66 * 232 * 232 + (q * 352 + i) * 352 + j));
    let sy = (0..11)
        .flat_map(|i| (i..11).map(move |j| (i, j)))
        .collect::<Vec<_>>();
    let sk = sy
        .iter()
        .copied()
        .enumerate()
        .map(|(i, k)| (k, i))
        .collect::<M<_, _>>();
    let pa = (0..11)
        .flat_map(|i| (i + 1..11).map(move |j| (i, j)))
        .collect::<Vec<_>>();
    let pt = pa
        .iter()
        .copied()
        .enumerate()
        .map(|(i, k)| (k, i))
        .collect::<M<_, _>>();
    let tr = (0..11)
        .flat_map(|i| (i + 1..11).flat_map(move |j| (j + 1..11).map(move |k| [i, j, k])))
        .collect::<Vec<_>>();
    let tk = tr
        .iter()
        .copied()
        .enumerate()
        .map(|(i, k)| (k, i))
        .collect::<M<_, _>>();
    // The archived forward gauge coordinates: symmetric gradient, wedge, spinor derivative.
    let k = |p: usize, j: usize| -> Option<(usize, i32)> {
        if j < 11 {
            Some((sk[&sym(p, j)], 1 + i32::from(p == j)))
        } else if j < 66 {
            let (x, y) = pa[j - 11];
            if p == x || p == y {
                None
            } else {
                Some((
                    66 + tk[&mul([p, x, y])],
                    if x < p && p < y { -1 } else { 1 },
                ))
            }
        } else {
            Some((231 + 32 * p + j - 66, 1))
        }
    };
    let r = |p: usize, j: usize| -> Option<(usize, i32)> {
        if p == j {
            None
        } else {
            Some((11 + pt[&sym(p, j)], if p < j { 1 } else { -1 }))
        }
    };
    // Prove s r and r K compositions coefficientwise by exact polynomial accumulators.
    let mut rs = M::<([usize; 2], usize), i32>::new();
    let mut kr = M::<([usize; 2], usize, usize), i32>::new();
    for p in 0..11 {
        for q in 0..11 {
            if let Some((u, x)) = r(q, p) {
                *rs.entry((mul([p, q]), u)).or_default() += x;
            }
            for g in 0..11 {
                if let Some((u, x)) = r(p, g) {
                    if let Some((v, y)) = k(q, u) {
                        *kr.entry((mul([p, q]), v, g)).or_default() += x * y;
                    }
                }
            }
        }
    }
    assert!(rs.values().all(|&x| x == 0));
    assert!(kr.values().all(|&x| x == 0));
    // Verify ordinary transpose, pad removal, block structure, and all EK monomials.
    for q in 0..66 {
        for i in 0..232 {
            for j in 0..232 {
                assert_eq!(eb(q, i, j), eb(q, j, i));
                if i == 231 || j == 231 || (i < 66) != (j < 66) {
                    assert_eq!(eb(q, i, j), 0);
                }
            }
        }
    }
    for q in 0..11 {
        for i in 0..352 {
            for j in 0..352 {
                assert_eq!(ef(q, i, j), ef(q, j, i));
            }
        }
    }
    let cub = (0..11)
        .flat_map(|i| (i..11).flat_map(move |j| (j..11).map(move |k| [i, j, k])))
        .collect::<Vec<_>>();
    let ck = cub
        .iter()
        .copied()
        .enumerate()
        .map(|(i, k)| (k, i))
        .collect::<M<_, _>>();
    let mut ebk = vec![0i32; cub.len() * 231 * 66];
    let mut efk = vec![0i32; 66 * 352 * 32];
    for (q, &(u, v)) in sy.iter().enumerate() {
        for p in 0..11 {
            let b = ck[&mul([u, v, p])];
            for x in 0..66 {
                if let Some((y, c)) = k(p, x) {
                    for i in 0..231 {
                        ebk[(b * 231 + i) * 66 + x] += c * eb(q, i, y);
                    }
                }
            }
        }
    }
    for q in 0..11 {
        for p in 0..11 {
            let b = sk[&sym(q, p)];
            for x in 0..32 {
                let (y, c) = k(p, x + 66).unwrap();
                for i in 0..352 {
                    efk[(b * 352 + i) * 32 + x] += c * ef(q, i, y - 231);
                }
            }
        }
    }
    assert!(ebk.iter().chain(&efk).all(|&x| x == 0));
    let clr = check_cliff(&g);
    for (x, d) in [
        ([0, 0, 0, 0, 0], 1),
        ([2, 0, 0, 0, 0], 11),
        ([2, 2, 0, 0, 0], 55),
        ([4, 0, 0, 0, 0], 65),
        ([2, 2, 2, 0, 0], 165),
        ([1, 1, 1, 1, 1], 32),
        ([3, 1, 1, 1, 1], 320),
    ] {
        assert_eq!(dim(x), d);
    }
    let labels = [
        vec![1],
        vec![11],
        vec![11, 55, 32],
        vec![1, 65, 165, 32, 320],
        vec![1, 65, 165, 32, 320],
        vec![11, 55, 32],
        vec![11],
        vec![1],
    ];
    let spin = [
        vec![false],
        vec![false],
        vec![false, false, true],
        vec![false, false, false, true, true],
        vec![false, false, false, true, true],
        vec![false, false, true],
        vec![false],
        vec![false],
    ];
    let betti = rr["graded_betti"].as_array().unwrap();
    assert_eq!(cr["graded_betti"], rr["graded_betti"]);
    let mut coho = vec![0; 8];
    let mut theta = vec![];
    for (i, b) in betti.iter().enumerate() {
        for p in b.as_array().unwrap() {
            let d = p[0].as_u64().unwrap() as usize;
            let n = p[1].as_i64().unwrap();
            let j = d - i;
            coho[j] += n;
            theta.push(json!({"homological_index":i,"internal_degree":d,"lambda_degree":j,"theta_degree":i,"dimension":n}));
        }
    }
    let dims = [1, 11, 98, 583, 583, 98, 11, 1];
    assert_eq!(coho, dims);
    let mut spectra = vec![];
    for i in 0..8 {
        let sum: i64 = labels[i].iter().sum();
        assert_eq!(sum, dims[i]);
        let mut ev = 0;
        let mut od = 0;
        for (&n, &s) in labels[i].iter().zip(&spin[i]) {
            // Actual BV coordinate parity in the archived convention; dual shifted by one.
            let odd = if i < 4 {
                ((3 - i) % 2 == 1) ^ s
            } else {
                (((3 - (7 - i)) % 2 == 1) ^ s) ^ true
            };
            if odd { od += n } else { ev += n }
        }
        spectra.push(json!({"cochain_degree":i,"bv_coordinate_ghost":3-i as i64,"dimension":sum,"spin11_irreducible_dimensions":labels[i],"spinorial_flags":spin[i],"bv_even":ev,"bv_odd":od}));
    }
    let matrices=(0..7).map(|i|json!({"input_degree":i,"shape":[dims[i+1],dims[i]],"at_p0_rank":0,"at_p0_nonzero_entries":0,"momentum_degrees":if i==3{vec![1,2]}else{vec![1]}})).collect::<Vec<_>>();
    println!(
        "{}",
        json!({"schema":"p05-ordinary-component-origin-derived-fibre-v1","Euler_sha":E,"Clifford_sha":G,"resolution_sha":R,"curved_lift_sha":C,"component":"ordinary gravitational and reducibility coefficient complex only","specialization":"literal p=0 free coefficient complex; no p0-unit localization","matrices":matrices,"cohomology":spectra,"pure_spinor_Tor_bigrading":theta,"total_dimension":dims.iter().sum::<i64>(),"checks":{"r_s_slots":rs.len(),"K_r_slots":kr.len(),"bosonic_EK_slots":ebk.len(),"fermionic_EK_slots":efk.len(),"Clifford_anticommutator_entries":clr,"gamma_trace_section_entries":1024},"pure_spinor_comparison_scope":"conditional on bound published Betti completeness and archived finite Koszul polynomial comparison, which specializes without denominators in p"})
    );
}
