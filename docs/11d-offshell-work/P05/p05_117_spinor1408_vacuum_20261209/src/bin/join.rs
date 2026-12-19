use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, env, fs};
const P: i64 = 65521;
fn m(a: i64) -> i64 {
    a.rem_euclid(P)
}
fn pow(mut a: i64, mut n: i64) -> i64 {
    let mut z = 1;
    while n > 0 {
        if n % 2 == 1 {
            z = m(z * a)
        }
        a = m(a * a);
        n /= 2
    }
    z
}
fn rank(x: &[Vec<i64>]) -> (Vec<usize>, Vec<usize>) {
    let mut pivs = vec![];
    let mut cs = vec![];
    let mut b: Vec<Vec<i64>> = vec![];
    for (i, v) in x.iter().enumerate() {
        let mut w = v.clone();
        for (q, &j) in b.iter().zip(&cs) {
            let c: i64 = w[j];
            for (k, &s) in q.iter().enumerate() {
                w[k] = m(w[k] - c * s)
            }
        }
        if let Some(j) = w.iter().position(|&x| x != 0) {
            let iv = pow(w[j], P - 2);
            for v in &mut w {
                *v = m(*v * iv)
            }
            b.push(w);
            pivs.push(i);
            cs.push(j);
        }
    }
    (pivs, cs)
}
// Row determinant by Leibniz subset recurrence, no inverses or pivot searches.
fn det(a: &[Vec<i64>]) -> i64 {
    let n = a.len();
    assert!(n <= 20);
    assert!(a.iter().all(|v| v.len() == n));
    let mut d = vec![0; 1 << n];
    d[0] = 1;
    for mask in 1usize..1 << n {
        let row = mask.count_ones() as usize - 1;
        let mut x = 0;
        for j in 0..n {
            if mask & (1 << j) != 0 {
                let sign = 1 - 2 * ((mask >> (j + 1)).count_ones() as i64 % 2);
                x += sign * a[row][j] * d[mask ^ (1 << j)]
            }
        }
        d[mask] = m(x);
    }
    d[(1 << n) - 1]
}
fn minor(x: &[Vec<i64>], r: &[usize], c: &[usize]) -> Vec<Vec<i64>> {
    r.iter()
        .map(|&i| c.iter().map(|&j| x[i][j]).collect())
        .collect()
}
fn main() {
    let args = env::args().skip(1).collect::<Vec<_>>();
    assert!(
        args.len() > 0 && args.len() % 3 == 0,
        "join GRADE RECEIPT RECEIPT_SHA triples"
    );
    let mut names = vec!["straight".to_owned(), "c center".to_owned()];
    let mut coordinates = None;
    let mut total = Vec::<Vec<i64>>::new();
    let mut parents = vec![];
    let mut grades = BTreeSet::new();
    for a in args.chunks_exact(3) {
        assert!(grades.insert(&a[0]));
        let b = fs::read(&a[1]).unwrap();
        assert_eq!(format!("{:x}", Sha256::digest(&b)), a[2]);
        let v: Value = serde_json::from_slice(&b).unwrap();
        assert_eq!(v["prime"], P);
        assert_eq!(
            v["seed"],
            "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796"
        );
        let x: Vec<Vec<i64>> = serde_json::from_value(v["matrix"].clone()).unwrap();
        let co: Vec<Vec<u8>> = serde_json::from_value(v["source_rows"].clone()).unwrap();
        assert_eq!(co.len(), x.len());
        if let Some(c) = &coordinates {
            assert_eq!(&co, c)
        } else {
            coordinates = Some(co)
        }
        let maps: Vec<String> = serde_json::from_value(v["appended_columns"].clone()).unwrap();
        assert!(
            x.iter()
                .all(|r| r.len() == maps.len() + 2 && r.iter().all(|&x| (0..P).contains(&x)))
        );
        for s in maps {
            names.push(format!("{}:{}", a[0], s));
        }
        let rows: Vec<usize> = serde_json::from_value(v["selected_rows"].clone()).unwrap();
        let cols: Vec<usize> = serde_json::from_value(v["selected_columns"].clone()).unwrap();
        assert_eq!(
            det(&minor(&x, &rows, &cols)),
            v["determinant"].as_i64().unwrap()
        );
        if total.is_empty() {
            total = x
        } else {
            for (t, row) in total.iter_mut().zip(x) {
                assert_eq!(t[..2], row[..2]);
                t.extend(&row[2..]);
            }
        }
        parents.push(&a[2]);
    }
    let (r, c) = rank(&total);
    let z = minor(&total, &r, &c);
    let d = det(&z);
    assert_ne!(d, 0);
    println!(
        "{}",
        json!({"parents":parents,"columns":names,"sites":coordinates,"selected_rows":r,"selected_columns":c,"prime":P,"determinant":d,"minor":z,"constraint_rank_lower_bound":r.len(),"max_regular_directions_in_40":40-r.len(),"scope":"subset determinant on the verified marked lowest input; not a positive ordinary comparison"})
    );
}
