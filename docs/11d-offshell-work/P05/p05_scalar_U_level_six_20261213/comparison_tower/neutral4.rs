// Positive control on the original old-minimal coordinates, graded for Q_0.
#[allow(dead_code)]
mod model {
    include!("../../p05_117_transverse_restriction_20261212/regular/controls4/gauge.rs");
    type F = [V; 6];
    fn hist(xs: &[F]) -> Vec<i32> {
        let mut bins: [Vec<Vec<i128>>; 5] = std::array::from_fn(|_| vec![]);
        for z in xs {
            let mut index = None;
            for (slot, t) in z.iter().enumerate() {
                for (mask, &n) in t.iter().enumerate() {
                    if n == 0 {
                        continue;
                    }
                    let j = 2 + ((mask >> 1) & 1) - (mask & 1);
                    let j = match slot {
                        0 | 1 => j - 1,
                        2 | 3 => j + 1,
                        _ => j,
                    };
                    assert_eq!(*index.get_or_insert(j), j);
                }
            }
            if let Some(j) = index {
                bins[j].push(z.concat());
            }
        }
        bins.into_iter().map(|b| rank(b) as i32).collect()
    }
    fn sub(a: &[i32], b: &[i32]) -> Vec<i32> {
        a.iter().zip(b).map(|(u, v)| u - v).collect()
    }
    pub fn control() {
        let z = [[0; 2]; 2];
        let mut f = vec![];
        let mut g = vec![];
        for i in 0..4 {
            for m in 0..16 {
                let mut t = [[0; 16]; 6];
                t[i] = base(m);
                f.push(t);
                let mut r = [[0; 16]; 4];
                r[i] = base(m);
                g.push(old(z, r));
            }
        }
        for m in 0..4 {
            let mut t = [[0; 16]; 6];
            t[4] = base(m);
            f.push(t);
            let mut t = [[0; 16]; 6];
            t[5] = base(4 * m);
            f.push(t);
        }
        let q = |i, t: F| t.map(|v| op(z, i, 1, v));
        let mut rad = g.clone();
        for i in 0..4 {
            rad.extend(f.iter().map(|&v| q(i, v)));
        }
        let aux = sub(&hist(&f), &hist(&rad));
        let field = sub(&hist(&f), &hist(&g));
        let sym = sub(&hist(&rad), &hist(&g));
        let mut f1 = g.clone();
        f1.extend(f.iter().map(|&t| q(0, t)));
        let mut r1 = g.clone();
        r1.extend(rad.iter().map(|&t| q(0, t)));
        let im = sub(&hist(&f1), &hist(&g));
        let rm = sub(&hist(&r1), &hist(&g));
        let hom = |v: &[i32], a: &[i32]| {
            (0..5)
                .map(|i| v[i] - a[i] - a.get(i + 1).copied().unwrap_or(0))
                .collect::<Vec<_>>()
        };
        let hh = hom(&field, &im);
        let hw = hom(&sym, &rm);
        assert_eq!(aux, [0, 2, 2, 2, 0]);
        assert_eq!(hh.iter().sum::<i32>(), 8);
        let inc = sub(&sym, &im);
        let mut iw = inc.clone();
        for j in 0..4 {
            iw[j] -= rm[j + 1];
        }
        // Verify the sign and degree of the long exact correction at each weight.
        for j in 0..5 {
            assert_eq!(
                aux[j],
                hh[j] - iw[j] + hw.get(j + 1).copied().unwrap_or(0)
                    - iw.get(j + 1).copied().unwrap_or(0)
            );
        }
        println!("4D heights -2..2: field {field:?}, radical {sym:?}; H(field) {hh:?}, H(radical) {hw:?}, image {iw:?}, H(aux) {aux:?}");
    }
}
fn main() {
    model::control();
}
