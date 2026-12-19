// Exact residue-field ranks on a supplied rational presentation. No default physical input.
use num_rational::BigRational as Q;
use num_traits::Zero;
use serde_json::{json, Value};
use std::{collections::BTreeMap, env, fs};
type Col = BTreeMap<usize, Q>;
type Mat = Vec<Col>;
fn get(v: &Value, n: &str, rows: usize) -> Mat {
    v[n].as_array()
        .unwrap()
        .iter()
        .map(|column| {
            let mut c = Col::new();
            for a in column.as_array().unwrap() {
                assert_eq!(a.as_array().unwrap().len(), 2);
                let i = a[0].as_u64().unwrap() as usize;
                assert!(i < rows);
                let q = a[1].as_str().unwrap().parse::<Q>().unwrap();
                assert!(!q.is_zero());
                assert!(c.insert(i, q).is_none());
            }
            c
        })
        .collect()
}
fn plus(c: &mut Col, a: &Q, u: &Col) {
    for (i, x) in u {
        let y = c.entry(*i).or_default();
        *y += a * x;
        if y.is_zero() {
            c.remove(i);
        }
    }
}
fn apply(m: &Mat, x: &Col) -> Col {
    let mut y = Col::new();
    for (i, a) in x {
        plus(&mut y, a, &m[*i])
    }
    y
}
fn rk(ms: &[&Mat]) -> usize {
    let mut basis: BTreeMap<usize, Col> = BTreeMap::new();
    for m in ms {
        for x in *m {
            let mut v = x.clone();
            while let Some((&i, q)) = v.first_key_value() {
                let q = q.clone();
                if let Some(u) = basis.get(&i) {
                    plus(&mut v, &(-q), u)
                } else {
                    for a in v.values_mut() {
                        *a /= &q
                    }
                    basis.insert(i, v);
                    break;
                }
            }
        }
    }
    basis.len()
}
fn calc(v: &Value) -> Value {
    let dims: Vec<_> = v["free_dims"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_u64().unwrap() as usize)
        .collect();
    assert_eq!(dims.len(), 3);
    let (u, w, z) = (dims[0], dims[1], dims[2]);
    let (r2, r3, r4) = (get(v, "R2", u), get(v, "R3", w), get(v, "R4", z));
    let (g, h) = (get(v, "G", w), get(v, "H", z));
    assert_eq!(g.len(), u);
    assert_eq!(h.len(), w);
    let im = |m: &Mat, mat: &Mat| -> Mat { mat.iter().map(|x| apply(m, x)).collect() };
    let (a, b, c, d) = (rk(&[&r3]), rk(&[&r3, &g]), rk(&[&r4]), rk(&[&r4, &h]));
    assert_eq!(rk(&[&r3, &im(&g, &r2)]), a, "gauge map does not descend");
    assert_eq!(rk(&[&r4, &im(&h, &r3)]), c, "equation map does not descend");
    assert_eq!(rk(&[&r4, &im(&h, &g)]), c, "HG nonzero on the quotient");
    json!({"rank_field_relations":a,"gauge_image_rank":b-a,"equation_rank":d-c,"h3":w-b-(d-c),"scope":"supplied constant matrix blocks only; not a certificate of provenance or selected-family identification"})
}
fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 2, "supply presentation JSON path");
    println!(
        "{}",
        calc(&serde_json::from_slice(&fs::read(&args[1]).unwrap()).unwrap())
    );
}
#[cfg(test)]
mod tests {
    use super::*;
    fn fixture() -> Value {
        json!({"free_dims":[2,4,2],"R2":[[[0,"1"]]],"R3":[[[0,"2"]]],"R4":[[[0,"1"]]],"G":[[[0,"1/3"]],[[1,"1"]]],"H":[[[0,"3"]],[[0,"1"]],[[1,"1/2"]],[]]})
    }
    #[test]
    fn mixed() {
        assert_eq!(calc(&fixture())["h3"], 1);
    }
    #[test]
    #[should_panic(expected = "HG nonzero")]
    fn wrong() {
        let mut v = fixture();
        v["H"][1] = json!([[1, "1"]]);
        calc(&v);
    }
    #[test]
    fn extra_origin() {
        let mut v = fixture();
        v["free_dims"][1] = json!(5);
        v["H"].as_array_mut().unwrap().push(json!([]));
        assert_eq!(calc(&v)["h3"], 2);
    }
}
