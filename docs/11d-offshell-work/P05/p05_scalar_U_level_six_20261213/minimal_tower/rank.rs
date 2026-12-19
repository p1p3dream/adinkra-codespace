// Direct elimination of the new exterior multiplication map, not of the pure-spinor ring.
#[allow(dead_code)]
mod raw {
    include!("../../p05_117_transverse_restriction_20261212/regular/strict_parent/vertex.rs");
    pub fn translation() -> Vec<Poly> {
        forms()
    }
}
use std::collections::BTreeMap;
const P: i64 = 65521;
type Col = BTreeMap<usize, i64>;
fn put(c: &mut Col, k: usize, n: i64) {
    let v = (c.get(&k).copied().unwrap_or_default() + n).rem_euclid(P);
    if v == 0 {
        c.remove(&k);
    } else {
        c.insert(k, v);
    }
}
fn insert(mut v: Col, b: &mut BTreeMap<usize, Col>) {
    while let Some((&j, &a)) = v.first_key_value() {
        if let Some(w) = b.get(&j) {
            let t = w[&j];
            for x in v.values_mut() {
                *x = *x * t % P
            }
            for (&i, &n) in w {
                put(&mut v, i, -n * a)
            }
        } else {
            b.insert(j, v);
            break;
        }
    }
}
fn dim(x: [i128; 5]) -> i128 {
    let f = |w: [i128; 5]| {
        let mut y = 1i128;
        for j in 0..5 {
            y *= w[j];
            for i in 0..j {
                y *= w[i] * w[i] - w[j] * w[j]
            }
        }
        y
    };
    let rho = [9, 7, 5, 3, 1];
    let r = f(std::array::from_fn(|i| rho[i] + x[i]));
    assert_eq!(r % f(rho), 0);
    r / f(rho)
}
fn main() {
    let f = raw::translation();
    let mut funcs = BTreeMap::new();
    for (j, q) in f.iter().enumerate() {
        for (p, &a) in q {
            let b = if p[0] != p[1] { a / 2 } else { a };
            assert_eq!(b.abs(), 1);
            assert!(funcs.insert((p[0], p[1]), (j, b)).is_none());
        }
    }
    let mut lead = BTreeMap::new();
    let mut l = vec![];
    for i in 0..32 {
        for j in i..32 {
            let mut w = vec![(i, j, 1i64)];
            if let Some(&(label, x)) = funcs.get(&(i, j)) {
                if let Some(&(a, b, z)) = lead.get(&label) {
                    w.push((a, b, -x * z))
                } else {
                    lead.insert(label, (i, j, x));
                    continue;
                }
            }
            l.push(w)
        }
    }
    assert_eq!(l.len(), 517);
    assert_eq!(lead.len(), 11);
    let mut piv = BTreeMap::new();
    for u in 0..32 {
        for w in &l {
            let mut col = Col::new();
            for &(i, j, a) in w {
                for (r, c) in [(i, j), (j, i)] {
                    if u != r {
                        put(
                            &mut col,
                            (32 * u.min(r) + u.max(r)) * 32 + c,
                            if u < r { a } else { -a },
                        )
                    }
                }
            }
            insert(col, &mut piv);
        }
    }
    println!(
        "exterior pivot dimension {} mod {}, upper 32*C(32,2)-C(32,3) = 10912",
        piv.len(),
        P
    );
    assert_eq!(piv.len(), 10912);
    let ds = [dim([3, 3, 1, 1, 1]), dim([3, 3, 3, 3, 3])];
    println!("cubic sizes {ds:?}, total {}", ds[0] + ds[1]);
    assert_eq!(ds[0] + ds[1], 32 * 517 - 10912);
    assert!(ds[0] > 98 && ds[1] > 98);
    // Dimension-only mutation: allowing an extra trivial at the parameter
    // stage invalidates the inference that e is zero or at least eleven.
    assert!(5632 - 518 + 32 - 1 < 5146);
}
