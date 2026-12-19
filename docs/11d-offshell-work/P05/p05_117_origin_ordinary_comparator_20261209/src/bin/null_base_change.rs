use serde_json::json;
use sha2::{Digest, Sha256};
use std::collections::BTreeMap as M;
const E: &str = "478137027af1a25e2582b7519317a6786700c3f84e45b12c4f3385320bd14b3e";
const PRIME: i64 = 65521;
fn f(x: i64) -> i64 {
    x.rem_euclid(PRIME)
}
fn inv(mut x: i64) -> i64 {
    assert_ne!(x, 0);
    let (mut n, mut r) = (PRIME - 2, 1);
    while n > 0 {
        if n & 1 == 1 {
            r = f(r * x);
        }
        x = f(x * x);
        n >>= 1;
    }
    r
}
type Sparse = M<(usize, usize), i64>;
fn elt(m: &mut Sparse, i: usize, j: usize, x: i64) {
    let v = m.get(&(i, j)).copied().unwrap_or(0) + x;
    if v == 0 {
        m.remove(&(i, j));
    } else {
        m.insert((i, j), v);
    }
}
fn transpose(a: &Sparse) -> Sparse {
    a.iter().map(|(&(i, j), &x)| ((j, i), x)).collect()
}
fn stack_rank(stacks: &[Sparse], nc: usize) -> (usize, Vec<usize>, Vec<[i64; 3]>) {
    let mut basis = Vec::<Option<Vec<i64>>>::new();
    basis.resize_with(nc, || None);
    let mut piv = vec![];
    let mut witness = vec![];
    for (ai, a) in stacks.iter().enumerate() {
        let mut rows = M::<usize, Vec<i64>>::new();
        for (&(i, j), &x) in a {
            rows.entry(i).or_insert_with(|| vec![0; nc])[j] = f(x);
        }
        for (i, mut row) in rows {
            let mut j = 0;
            while j < nc {
                let x = row[j];
                if x == 0 {
                    j += 1;
                    continue;
                }
                if let Some(q) = &basis[j] {
                    for k in j..nc {
                        row[k] = f(row[k] - x * q[k]);
                    }
                } else {
                    let z = inv(x);
                    for v in &mut row[j..] {
                        *v = f(*v * z);
                    }
                    basis[j] = Some(row);
                    piv.push(j);
                    witness.push([ai as i64, i as i64, x]);
                    break;
                }
                j += 1;
            }
        }
    }
    (piv.len(), piv, witness)
}
fn select(a: &Sparse, r1: usize, r2: usize, c1: usize, c2: usize) -> Sparse {
    a.iter()
        .filter(|&(&(i, j), _)| r1 <= i && i < r2 && c1 <= j && j < c2)
        .map(|(&(i, j), &x)| ((i - r1, j - c1), x))
        .collect()
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 2);
    let b = std::fs::read(&a[1]).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), E);
    assert_eq!(&b[..8], b"EQSUSYP1");
    assert_eq!(b.len(), 56 + 2 * (66 * 232 * 232 + 11 * 352 * 352));
    let get = |off| i64::from(i16::from_le_bytes(b[off..off + 2].try_into().unwrap()));
    let eb = |q: usize, i: usize, j: usize| get(56 + 2 * ((q * 232 + i) * 232 + j));
    let ef =
        |q: usize, i: usize, j: usize| get(56 + 2 * (66 * 232 * 232 + (q * 352 + i) * 352 + j));
    let sym = |x: usize, y: usize| (x.min(y), x.max(y));
    let sy = (0..11usize)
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
    // Normalization factors of each E block are units and do not affect the stacked rank/kernel.
    let coeff = (0..11)
        .map(|p| {
            let s = Sparse::from([((p, 0), 1)]);
            let mut r = Sparse::new();
            let mut k = Sparse::new();
            for j in 0..11 {
                if p != j {
                    elt(&mut r, 11 + pt[&sym(p, j)], j, if p < j { 1 } else { -1 });
                }
            }
            for j in 0..98 {
                if j < 11 {
                    elt(&mut k, sk[&sym(p, j)], j, 1 + i64::from(p == j));
                } else if j < 66 {
                    let (x, y) = pa[j - 11];
                    if p != x && p != y {
                        let mut t = [p, x, y];
                        t.sort_unstable();
                        elt(&mut k, 66 + tk[&t], j, if x < p && p < y { -1 } else { 1 });
                    }
                } else {
                    elt(&mut k, 231 + 32 * p + j - 66, j, 1);
                }
            }
            vec![
                s.clone(),
                r.clone(),
                k.clone(),
                Sparse::new(),
                transpose(&k),
                transpose(&r),
                transpose(&s),
            ]
        })
        .collect::<Vec<_>>();
    let mut axes = vec![];
    let mut full = vec![];
    for i in 1..11 {
        for sign in [-1, 1] {
            // p=(1,+/-e_i), metric diag(-,+^10).
            assert_eq!(-1i64 + sign * sign, 0);
            let mut arr = (0..7)
                .map(|d| {
                    let mut v = coeff[0][d].clone();
                    for (&(a, b), &x) in &coeff[i][d] {
                        elt(&mut v, a, b, sign * x);
                    }
                    v
                })
                .collect::<Vec<_>>();
            for r in 0..231 {
                for c in 0..231 {
                    let v = eb(sk[&(0, 0)], r, c)
                        + eb(sk[&(i, i)], r, c)
                        + sign * eb(sk[&(0, i)], r, c);
                    elt(&mut arr[3], r, c, v);
                }
            }
            for r in 0..352 {
                for c in 0..352 {
                    elt(
                        &mut arr[3],
                        r + 231,
                        c + 231,
                        ef(0, r, c) + sign * ef(i, r, c),
                    );
                }
            }
            full.push(arr);
            axes.push(json!([i, sign]));
        }
    }
    let dims = [1, 11, 98, 583, 583, 98, 11, 1];
    let sector = [
        vec![(0, 1)],
        vec![(0, 11)],
        vec![(0, 11), (11, 66), (66, 98)],
        vec![(0, 66), (66, 231), (231, 583)],
        vec![(0, 66), (66, 231), (231, 583)],
        vec![(0, 11), (11, 66), (66, 98)],
        vec![(0, 11)],
        vec![(0, 1)],
    ];
    let names = [
        vec!["scalar"],
        vec!["vector"],
        vec!["metric_parameter", "form_parameter", "spinor_parameter"],
        vec!["metric_field", "three_form_field", "vector_spinor_field"],
        vec![
            "metric_equation",
            "three_form_equation",
            "vector_spinor_equation",
        ],
        vec!["metric_identity", "form_identity", "spinor_identity"],
        vec!["reducibility_dual"],
        vec!["scalar_dual"],
    ];
    let mut result = vec![];
    let mut collapsed = vec![];
    for d in 0..8 {
        let mut answer = 0;
        let mut sub = vec![];
        let rows = if d < 7 { dims[d + 1] } else { 0 };
        for (n, &(i, j)) in sector[d].iter().enumerate() {
            let data = full
                .iter()
                .map(|a| {
                    if d < 7 {
                        select(&a[d], 0, rows, i, j)
                    } else {
                        Sparse::new()
                    }
                })
                .collect::<Vec<_>>();
            let (r, piv, pair) = stack_rank(&data, j - i);
            let dim = j - i - r;
            // Exact globally constant witnesses: all columns in these sectors vanish,
            // coefficientwise on the polynomial cone (in fact already ambient).
            let mut global = vec![];
            for c in i..j {
                let zero =
                    d == 7 || (d != 3 && coeff.iter().all(|p| !p[d].keys().any(|&(_, j)| j == c)));
                if zero {
                    global.push(c);
                }
            }
            assert_eq!(
                global.len(),
                dim,
                "axis upper rank must match an exact lower bound"
            );
            answer += dim;
            sub.push(json!({"sector":names[d][n],"columns":[i,j],"axis_rank":r,"image_dimension":dim,"constant_global_basis":global,"minor_columns":piv,"minor_stack_axis_target_and_pivot":pair}));
        }
        if d < 7 {
            // Check blockwise ranks add in shared target coordinates, not assumed.
            let data = full.iter().map(|a| a[d].clone()).collect::<Vec<_>>();
            assert_eq!(stack_rank(&data, dims[d]).0, dims[d] - answer);
        }
        collapsed.push(answer);
        result.push(json!({"degree":d,"origin_fibre_dimension":dims[d],"image_dimension":answer,"sectors":sub}));
    }
    assert_eq!(collapsed, [0, 0, 0, 0, 0, 43, 0, 1]);
    println!(
        "{}",
        json!({"schema":"p05-ordinary-null-cohomology-origin-image-v1","euler_sha":E,"prime_for_lower_rank_witness":PRIME,"metric":"diag(-,+,...,+)","axis_indices_and_signs":axes,"cohomology_base_change_image_dimensions":collapsed,"cohomology":result,"rank_scope":"modular minors certify axis rank lower bound in characteristic zero; explicit exact constant polynomial kernel witnesses saturate the bound","tested_object":"ordinary coefficient complex over Q[p]/(p^2); image in zero-differential ordinary fibre, not selected 117 or full source-to-fibre kernel"})
    );
}
