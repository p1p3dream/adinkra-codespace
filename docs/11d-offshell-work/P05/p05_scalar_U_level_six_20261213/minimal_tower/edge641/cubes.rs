#![allow(dead_code)]
include!("algebra.inc");
fn main() {
    let gs = gamma();
    let p = 65521;
    for grade in [2, 3] {
        let masks = (0u32..65536)
            .filter(|m| m.count_ones() == 3)
            .collect::<Vec<_>>();
        let mut mat = vec![];
        for m in (0u32..512).filter(|m| m.count_ones() == grade) {
            let g = prod(&gs, m);
            for x in 0..16 {
                let mut v = vec![0; 560];
                for j in 0..16 {
                    let i = im(g, j);
                    if i < j && i != x && j != x {
                        let key = (1 << x) | (1 << i) | (1 << j);
                        v[masks.binary_search(&key).unwrap()] =
                            sg(g, j) * sign((1 << i) | (1 << j), x);
                    }
                }
                mat.push(v);
            }
        }
        println!(
            "grade {grade}, {} rows rank {}/560",
            mat.len(),
            reduce(&mut mat, p)
        );
    }
    let mut mat = vec![];
    for g in gs.iter().copied() {
        for i in 0..16 {
            for j in i..16 {
                let mut v = vec![0; 256];
                v[16 * i + im(g, j)] += sg(g, j);
                v[16 * j + im(g, i)] += sg(g, i);
                mat.push(v);
            }
        }
    }
    let r = reduce(&mut mat, p);
    assert_eq!(r, 256);
    println!("vector polarization {} rows rank {r}/256", mat.len());
}
