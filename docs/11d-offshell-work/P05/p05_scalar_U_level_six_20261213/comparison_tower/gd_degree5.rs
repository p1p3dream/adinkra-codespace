include!("gd_linear.rs");
fn main() {
    let f = cover();
    let v = vector();
    println!("rows {} words {}", f.terms.len(), f.words.len());
    let mut corr = Frame::default();
    let mut r = vec![];
    for h in 0..2 {
        let l = low(h, 5, None);
        assert_eq!(l.len(), 1);
        assert!(l[0].keys().all(|&m| m <= MASK));
        let x = emit(&f, h, &l[0], None, Some(&v));
        assert!(x.keys().all(|&m| m >> 32 != 0));
        println!("derivative {h} support {}", x.len());
        r.push(x);
        let z = low(h, 7, Some(&v));
        assert_eq!(z.len(), 2 + h);
        for a in z {
            let x = emit(&f, h, &a, Some(&v), None);
            corr.push(x, corr.0.len());
        }
        println!("rank through h{h}: {}", corr.0.len())
    }
    let t = corr.0.len();
    for (j, v) in r.into_iter().enumerate() {
        let w = corr.project(v.clone());
        println!("residue {j}: {} coords {:?}", w.0.len(), w.1);
        corr.push(v, corr.0.len());
    }
    println!("rank base {t} aug {}", corr.0.len());
}
