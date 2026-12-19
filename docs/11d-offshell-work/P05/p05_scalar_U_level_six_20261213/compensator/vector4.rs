// Adapted jet test, not a second run of the superspace rank controls.
#[allow(dead_code)]
mod check {
    include!("../../p05_117_transverse_restriction_20261212/regular/controls4/gauge.rs");
    fn h(m: usize) -> i32 {
        (m & 5).count_ones() as i32 - (m & 10).count_ones() as i32
    }
    fn slot(m: usize) -> bool {
        m & 3 != 0 && m & 12 != 0
    }
    fn mult(masks: &[usize]) -> [i32; 3] {
        let c = |i| masks.iter().filter(|&&m| h(m) == i).count() as i32;
        [c(0) - c(2), c(1), c(2)]
    }
    pub fn test() {
        let zero = [[0; 2]; 2];
        let top = 5;
        let mut a = std::collections::BTreeSet::new();
        for i in [0, 2] {
            for m in 0..16 {
                let t = chir(zero, i, base(m));
                if let Some(k) = t.iter().position(|x| *x != 0) {
                    assert!(t == base(k) || t == base(k).map(|x| -x));
                    a.insert(k);
                }
            }
        }
        let w = (0..16).filter(|i| !a.contains(i)).collect::<Vec<_>>();
        assert_eq!(w, (0..16).filter(|&i| slot(i)).collect::<Vec<_>>());
        let f = |x: [i32; 3]| x[0] - 2 * x[1] + 3 * x[2];
        let one = [2, 1, 0];
        let two = [1, 2, 1];
        assert_eq!((f(one), f(two)), (0, 0));
        let wc = mult(&w);
        let whole = mult(&(0..16).collect::<Vec<_>>());
        let both = mult(&[0, 1, 2, 3, 0, 4, 8, 12]);
        let generic = std::array::from_fn(|j| whole[j] - both[j]);
        assert_eq!(generic, two);
        assert_eq!(wc, [2, 2, 1]);
        assert_eq!(f(wc), 1);
        println!("Spin3 multiplicities by dims 1,2,3: raw {whole:?}, generic {generic:?}, origin {wc:?}, functional 1 = Tor1");
        let mut depth = [[0; 3]; 3];
        let mut parent = [[0; 3]; 3];
        for m in 0usize..16 {
            let i = 2 - (m & 5).count_ones() as usize;
            let j = (m & 10).count_ones() as usize;
            parent[i][j] += 1;
            depth[i][j] += i32::from(slot(m));
        }
        assert_eq!(depth[0][0], 1);
        assert_eq!(depth[1][0], 0);
        assert_eq!(depth[0][1], 2);
        println!("(i holes, j negatives) raw {parent:?}, quotient {depth:?}");
        for i in [0, 2] {
            let x = op(zero, i, 1, base(top));
            assert!(x.iter().enumerate().any(|(i, t)| *t != 0 && a.contains(&i)));
            assert!(x.iter().enumerate().all(|(j, t)| *t == 0 || a.contains(&j)));
        }
        let diff = |p| plus(chir(p, 0, base(3)), chir(p, 2, base(12)), -1);
        assert_eq!(diff(zero), [0; 16]);
        for i in 0..2 {
            for j in 0..2 {
                let p = |t| {
                    let mut q = zero;
                    q[i][j] = t;
                    q
                };
                let idx = (1 << i) | (4 << j);
                let v = diff(p(1));
                assert_eq!(v[idx].abs(), 2);
                assert_eq!(v, base(idx).map(|t| t * v[idx]));
                assert_eq!(diff(p(-1)), v.map(|t| -t));
                let q = |x| plus(op(p(1), i, 1, x), op(p(1), 2 + j, 1, x), 1);
                assert_eq!(q(q(base(idx))), base(idx).map(|t| 2 * t));
                println!(
                    "p{i}{j}: lifted parameter difference {} at mask {idx}; raw square +2",
                    v[idx]
                );
            }
        }
        assert_ne!(
            plus(chir(zero, 0, base(3)), chir(zero, 2, base(12)), 1),
            [0; 16]
        );
        assert_ne!(f(wc), 0);
        println!("Tor omission and chiral sign mutations detected; no scalar obstruction in this control.");
    }
}
fn main() {
    check::test()
}
