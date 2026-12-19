// Old-minimal control: one zero-momentum charge, not the kinetic operator.
#[allow(dead_code)]
mod source {
    include!("../../p05_117_transverse_restriction_20261212/regular/controls4/gauge.rs");
    pub fn test() {
        let p = [[0; 2]; 2];
        let mut image = Vec::new();
        let mut fields = Vec::new();
        for i in 0..4 {
            for m in 0..16 {
                let mut x = [[0; 16]; 4];
                x[i] = base(m);
                image.push(old(p, x).into_iter().flatten().collect::<Vec<_>>());
                let mut f = [[0; 16]; 6];
                f[i] = base(m);
                fields.push(f);
            }
        }
        for m in 0..4 {
            let mut x = [[0; 16]; 6];
            x[4] = base(m);
            fields.push(x);
            let mut y = [[0; 16]; 6];
            y[5] = base(4 * m);
            fields.push(y);
        }
        let g = rank(image.clone());
        assert_eq!(g, 40);
        for label in 0..4 {
            let apply = |v| op(p, label, 1, v);
            let mut span = image.clone();
            let mut stable = image.clone();
            for v in &image {
                for block in v.chunks_exact(16) {
                    assert_eq!(block.len(), 16);
                }
                stable.push(
                    v.chunks_exact(16)
                        .flat_map(|s| apply(s.try_into().unwrap()))
                        .collect(),
                );
            }
            assert_eq!(rank(stable), g);
            for f in &fields {
                let w = f.map(apply);
                assert_eq!(w.map(apply), [[0; 16]; 6]);
                span.push(w.into_iter().flatten().collect());
            }
            let q = rank(span) - g;
            let h = fields.len() - g - 2 * q;
            assert_eq!((q, h), (12, 8));
            println!(
                "4D label {label}: origin fields={} charge rank={q} homology={h}",
                fields.len() - g
            );
        }
    }
}
fn main() {
    source::test()
}
