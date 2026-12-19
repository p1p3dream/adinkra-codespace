use std::collections::BTreeMap as M;
type W = [i32; 5];
fn norm(mut w: W) -> (W, i64) {
    let mut s = 1;
    for a in &mut w {
        if *a == 0 {
            return (w, 0);
        }
        if *a < 0 {
            *a = -*a;
            s = -s;
        }
    }
    for i in 0..5 {
        for j in i + 1..5 {
            if w[i] == w[j] {
                return (w, 0);
            }
            if w[i] < w[j] {
                s = -s;
                w.swap(i, j)
            }
        }
    }
    (w, s)
}
fn main() {
    let mut n = 0;
    for i in 0..32 {
        for j in 0..i {
            let r = [9, 7, 5, 3, 1];
            let (w, s) = norm(std::array::from_fn(|b| {
                r[b] + 3 + (2 * ((i >> b) & 1) - 1) + (2 * ((j >> b) & 1) - 1)
            }));
            if w == [12, 10, 6, 4, 2] {
                n += s
            }
        }
    }
    assert_eq!(n, 2);
    println!("B3 x wedge2 to I3 multiplicity {n}");
}
