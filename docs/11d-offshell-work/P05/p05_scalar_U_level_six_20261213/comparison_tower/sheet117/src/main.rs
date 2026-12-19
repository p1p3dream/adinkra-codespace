use num_rational::BigRational as Q;
use serde_json::Value;
use std::{
    collections::BTreeMap,
    io::{self, Read},
};
fn vecq(v: &Value) -> Vec<Q> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_str().unwrap().parse().unwrap())
        .collect()
}
fn dot(h: &[Q], y: &[Q]) -> Q {
    assert_eq!(h.len(), y.len());
    h.iter().zip(y).map(|(a, b)| a * b).sum()
}
fn col(v: &Value) -> BTreeMap<String, Q> {
    let mut m = BTreeMap::new();
    for r in v.as_array().unwrap() {
        assert!(m
            .insert(r[0].to_string(), r[1].as_str().unwrap().parse().unwrap())
            .is_none())
    }
    m
}
fn rank(mut m: Vec<Vec<Q>>) -> usize {
    let mut r = 0;
    let zero = Q::default();
    for j in 0..m[0].len() {
        let Some(i) = (r..m.len()).find(|&i| m[i][j] != zero) else {
            continue;
        };
        m.swap(i, r);
        let a = m[r].clone();
        for row in &mut m[r + 1..] {
            if row[j] != zero {
                let c = &row[j] / &a[j];
                for k in j..row.len() {
                    if a[k] != zero {
                        row[k] -= &a[k] * &c;
                    }
                }
            }
        }
        r += 1
    }
    r
}
fn main() {
    let mut raw = vec![];
    io::stdin().read_to_end(&mut raw).unwrap();
    let v = serde_json::Deserializer::from_slice(&raw)
        .into_iter::<Value>()
        .map(Result::unwrap)
        .collect::<Vec<_>>();
    assert_eq!(v.len(), 4);
    let ids = |a: usize| {
        v[a]["ids"]
            .as_array()
            .unwrap()
            .iter()
            .map(Value::to_string)
            .collect::<Vec<_>>()
    };
    let all = ids(0);
    let lo = ids(2);
    assert_eq!((all.len(), lo.len()), (140, 17));
    let idx: BTreeMap<_, _> = all.iter().enumerate().map(|(j, x)| (x, j)).collect();
    assert_eq!(idx.len(), 140);
    let z = col(&v[1]["single117"]);
    let w = col(&v[3]["frame_coefficients_at_native_grade3"]);
    assert_eq!(z.len(), 128);
    assert!(z
        .iter()
        .all(|(id, a)| idx.contains_key(id) && *a != Q::default()));
    let x = all
        .iter()
        .map(|k| z.get(k).cloned().unwrap_or_default())
        .collect::<Vec<_>>();
    let mut mat = v[0]["T"]
        .as_array()
        .unwrap()
        .iter()
        .map(vecq)
        .collect::<Vec<_>>();
    assert_eq!(mat.len(), 140);
    for (j, row) in mat.iter_mut().enumerate() {
        row[j] -= Q::from_integer(32.into());
        assert_eq!(dot(row, &x), Q::default());
    }
    let r = rank(mat.clone());
    assert_eq!(r, 115);
    let mut low = v[2]["Z0_rows"]
        .as_array()
        .unwrap()
        .iter()
        .map(vecq)
        .collect::<Vec<_>>();
    assert_eq!(low.len(), 15);
    let mut one = vecq(&v[2]["Z1_on_first_three"]);
    assert_eq!(one.len(), 3);
    one.resize(17, Q::default());
    low.push(one);
    let mut nz = 0;
    for (j, h) in low.iter().enumerate() {
        assert_eq!(h.len(), 17);
        let mut row = vec![Q::default(); 140];
        let mut rhs = Q::default();
        for (k, id) in lo.iter().enumerate() {
            row[idx[id]] += &h[k];
            if j < 15 {
                if let Some(y) = w.get(id) {
                    rhs += y * &h[k];
                }
            }
        }
        assert_eq!(dot(&row, &x), rhs);
        if rhs != Q::default() {
            nz += 1;
        }
        mat.push(row);
    }
    assert!(nz > 0);
    let r2 = rank(mat);
    assert_eq!(r2 - r, 14);
    println!("single117 support {}; eigen equations 140/140; nullity {}; low equations 16/16, nonzero RHS {}; restricted rank {}",z.len(),140-r,nz,r2-r);
    let mut labels = vec![];
    for a in (1..=11).step_by(2) {
        for b in (1..=a).step_by(2) {
            for c in (1..=b).step_by(2) {
                for d in (1..=c).step_by(2) {
                    for e in (-d..=d).step_by(2) {
                        let l = [a, b, c, d, e];
                        let rho = [8, 6, 4, 2, 0];
                        if (0..5).map(|i| l[i] * (l[i] + 2 * rho[i])).sum::<i32>() != 117 {
                            continue;
                        }
                        let mut q = Q::from_integer(1.into());
                        for i in 0..5 {
                            for j in i + 1..5 {
                                for s in [-1, 1] {
                                    let y = rho[i] + s * rho[j];
                                    q *= Q::new((y + l[i] + s * l[j]).into(), y.into());
                                }
                            }
                        }
                        assert_eq!(q, Q::from_integer(560.into()));
                        labels.push(l);
                    }
                }
            }
        }
    }
    assert_eq!(labels, [[3, 3, 1, 1, -1], [3, 3, 1, 1, 1]]);
    println!(
        "spinorial D5 Casimir 117: {labels:?}; each 560; half {} full {}",
        560 * 65536,
        1120 * 65536
    );
    for h in [0i32, 2, 4] {
        let e = 3.min(h);
        let s = 5.min(h);
        assert_eq!(s - e, if h == 4 { 1 } else { 0 });
        println!(
            "compact plus count {h}: field {e}, target {s}, restricted t order {}",
            s - e
        );
    }
    for k in [-2i32, 2] {
        let mut cases = vec![];
        for m in [0i32, 256] {
            for d in [0i32, 256] {
                if (m == 256 && d != 0) || (m == 0 && d == 0 && [0, k].iter().all(|&l| 2 * l != k))
                {
                    continue;
                }
                assert_eq!((d - m).abs(), 256);
                cases.push((m, d))
            }
        }
        assert_eq!(cases.len(), 2);
        println!("k={k}: ordered rank cases {cases:?}");
    }
    println!(
        "blind lower bounds with intrinsic nullity 583: general {} selected {}",
        935 - 583,
        586663 - 583
    );
}
