include!("j23core.rs");
fn main() {
    let g = vector();
    for r in (0..=4).rev() {
        let v = inputs(1, 21 + 2 * r, r, &g);
        let mut b = Frame::default();
        let mut m = Map::<usize, V>::new();
        for (i, y) in v.iter().enumerate() {
            for (&x, &a) in y {
                inc(m.entry(x).or_default(), i, a);
            }
        }
        let mut q = 0;
        for (x, y) in m {
            if b.push(y, x) {
                println!("probe {r} {x}");
                q += 1;
                if q == v.len() {
                    break;
                }
            }
        }
        assert_eq!(q, v.len());
    }
}
