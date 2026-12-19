#![allow(dead_code)]
include!("../minimal_tower/edge641/nucleus.inc");
fn main() {
    let (gs, omega, _) = seed();
    for i in 0..16 {
        assert_eq!(gs[0][i], (i ^ 8) as i32 + 1);
        assert_eq!(gs[8][i], (i as i32 + 1) * if i < 8 { 1 } else { -1 });
    }
    let vol = omega[&255];
    assert_ne!(vol, 0);
    // X raises by creating in the first half or contracting in the second.
    // Codomain highest vector: filled first half, empty second half.
    for degree in [2, 14] {
        let mut output = vec![];
        for src in (0u32..65536).filter(|x| x.count_ones() == degree) {
            let w = src ^ 255;
            if w.count_ones() != 10 {
                continue;
            }
            let mut x = src;
            let mut s = 1;
            for i in (0..16).rev().filter(|i| w >> i & 1 == 1) {
                assert_eq!(x >> i & 1, if i >= 8 { 1 } else { 0 });
                s *= sign(x, i);
                x ^= 1 << i;
            }
            assert_eq!(x, 255);
            output.push((!w & 65535, s));
        }
        assert_eq!(output.len(), 28);
        assert!(output.iter().all(|(m, _)| m.count_ones() == 6
            && (if degree == 2 {
                m & 255 == 0
            } else {
                m >> 8 == 0
            })));
        println!("level {degree}: {} distinct signed top inputs, all complementary six-words in one octet",output.len());
    }
    // On the fixed e8 axis, do not assume contractions on the other
    // octet vanish. A cross octet cancellation would invalidate the test.
    let mut rows = vec![];
    let mut cross = 0;
    for oct in [255u32, 65280] {
        for mask in (0..65536u32).filter(|x| x.count_ones() == 2 && (x & oct) == *x) {
            let i = mask.trailing_zeros() as usize;
            let j = 31 - mask.leading_zeros() as usize;
            let c = d(&d(&omega, i), j);
            let mut diag = 0;
            let mut radius = 0;
            for (&k, &v) in &c {
                if k == (oct ^ mask) {
                    diag = v.abs();
                } else if k & 255 == 0 || k >> 8 == 0 {
                    radius += v.abs();
                    cross += 1;
                }
            }
            assert_eq!((diag, radius), (14, 8));
            rows.push((diag, radius));
        }
    }
    assert_eq!((rows.len(), cross), (56, 224));
    println!("two-octet restriction 56x56: all |diagonal|=14, all off-diagonal l1=8, {cross} cross entries");
    for s in [1i64, -1] {
        let mut c = [0; 7];
        let mut products = 0;
        let mut lead = std::collections::BTreeSet::new();
        let mut next = std::collections::BTreeSet::new();
        for m in (0u32..256).filter(|x| x.count_ones() == 6) {
            let mut sum = Form::new();
            let mut diff = Form::new();
            for t in [1i64, -1] {
                let mut w = Form::from([(0, 1)]);
                for i in (0..8).filter(|&i| m >> i & 1 == 1) {
                    w = wedge(&w, &Form::from([(1 << i, 1), (1 << (i + 8), s * t)]));
                }
                plus(&mut sum, &w, 1);
                plus(&mut diff, &w, t);
            }
            for (&k, &v) in sum.iter().chain(diff.iter()) {
                let d = (k >> 8).count_ones();
                assert_eq!(v.abs(), 2);
                c[d as usize] += 1;
                if d == 0 {
                    assert!(lead.insert(k));
                }
                if d == 1 {
                    assert!(next.insert(k));
                }
            }
            assert_eq!(sum[&m], 2);
            assert!(!diff.contains_key(&m));
            assert_eq!(
                diff.keys().filter(|&&k| (k >> 8).count_ones() == 1).count(),
                6
            );
            products += 1;
        }
        assert_eq!(lead.len(), 28);
        assert_eq!(next.len(), 168);
        println!("graph orientation {s}, {products} independent supports each parity, words {c:?}, limiting weights 6 and 4");
    }
}
