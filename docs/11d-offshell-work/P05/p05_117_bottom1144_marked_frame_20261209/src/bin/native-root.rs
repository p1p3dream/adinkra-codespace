mod bind {
    #![allow(dead_code)]
    include!("../../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    type Mat = Map<(usize, usize), QC>;
    type CV = Map<usize, QC>;
    fn times(a: &Mat, b: &Mat) -> Mat {
        let mut r = Mat::new();
        for (&(i, j), &x) in a {
            for (&(_, l), &y) in b.range((j, 0)..=(j, 31)) {
                pc(&mut r, (i, l), x * y);
            }
        }
        r
    }
    fn sum(a: &mut Mat, b: &Mat, c: QC) {
        for (&k, &x) in b {
            pc(a, k, x * c);
        }
    }
    pub fn run() {
        let args: Vec<_> = std::env::args().collect();
        let b = fs::read(&args[1]).unwrap();
        assert_eq!(
            h(&b),
            "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
        );
        let lit = fs::read(&args[2]).unwrap();
        assert_eq!(
            h(&lit),
            "10f9d7ea72b31517f6dfdcb566b59ec0f99879360dd77a91624ac8ba00342ef2"
        );
        let one = QC(I, O);
        let neg = QC(-I, O);
        let mut native = Map::<(usize, usize), Mat>::new();
        for l in std::str::from_utf8(&lit).unwrap().lines() {
            let v: Vec<i128> = l.split_whitespace().map(|s| s.parse().unwrap()).collect();
            assert_eq!(v.len(), 7);
            pc(
                native.entry((v[0] as usize, v[1] as usize)).or_default(),
                (v[3] as usize, v[4] as usize),
                QC(Q::n(v[5], v[6]), O),
            );
        }
        let mut gg = vec![];
        for j in 0..11 {
            let mut x = Mat::new();
            for a in 0..32 {
                for z in 0..32 {
                    let p = 72 + 2 * (j * 1024 + a * 32 + z);
                    pc(
                        &mut x,
                        (a, z),
                        QC(Q::a(2 * i16::from_le_bytes([b[p], b[p + 1]]) as i128), O),
                    );
                }
            }
            gg.push(x);
        }
        let half = QC(Q::n(1, 2), O);
        let mut circle = vec![];
        let mut z = Mat::new();
        sum(&mut z, &gg[0], half);
        circle.push(z);
        for j in 2..=5 {
            for s in [1, -1] {
                let mut z = Mat::new();
                sum(&mut z, &gg[j], half);
                sum(&mut z, &gg[j + 5], QC(Q::n(s, 2), O));
                circle.push(z);
            }
        }
        let mut n = gg[1].clone();
        sum(&mut n, &gg[6], one);
        circle.push(n);
        let mut gp = gg[1].clone();
        sum(&mut gp, &gg[6], neg);
        let mut cl = vec![];
        for a in 0..10 {
            let mut z = Mat::new();
            for (i, c) in corner(a) {
                sum(&mut z, &circle[i], c);
            }
            cl.push(z);
        }
        cl.push(gp);
        let mut check = 0;
        for r in 0..5 {
            for up in [false, true] {
                let (e, f) = root(r, up);
                let mut a = Mat::new();
                for (i, c) in corner(e) {
                    for (j, d) in corner(f) {
                        if i == j {
                            continue;
                        }
                        let (k, l, s) = if i < j { (i, j, neg) } else { (j, i, one) };
                        sum(&mut a, &native[&(k, l)], c * d * s);
                    }
                }
                for v in 0..=10 {
                    let mut q = times(&a, &cl[v]);
                    sum(&mut q, &times(&cl[v], &a), neg);
                    let mut want = Mat::new();
                    if let Some((t, c)) = rs(v, e, f) {
                        sum(&mut want, &cl[t], QC(c, O));
                    }
                    assert_eq!(q, want, "marked root {r}/{up}/{v}");
                    check += 1;
                }
            }
        }
        assert_eq!(check, 110);
        println!(
            "{}",
            json!({"scope":"source-only native-root sign bridge","checks":check,"roots":10,"vector_legs":11,"device_sha":h(&b),"marked_literal_root_sha":h(&lit),"identity":"[actual marked native J,Gamma(v)] = Gamma(rs(v,e,f))","ordering":"same root(index,up) as marked-vstar"})
        );
    }
}
fn main() {
    bind::run();
}
