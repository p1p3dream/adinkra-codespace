// All radical triples on the 120 lifted degree-two generators. Integer identities.
use std::collections::BTreeSet;
fn masks(n: u32) -> Vec<u16> {
    (0..=u16::MAX).filter(|x| x.count_ones() == n).collect()
}
fn z(s: u16, w: u16) -> i64 {
    1 - 2 * ((s & w).count_ones() % 2) as i64
}
fn main() {
    let pairs = masks(2);
    let triples = masks(3);
    let mut terms = BTreeSet::new();
    let mut tests = 0;
    let mut paths = [0u32; 3];
    for &a in &pairs {
        for &b in &triples {
            paths[(a & b).count_ones() as usize] += 1;
            terms.insert(a ^ b);
        }
    }
    assert_eq!(paths, [43680, 21840, 1680]);
    assert_eq!(terms.len(), 16 + 560 + 4368);
    // After cancellations H z_w is needed. Only |w|=5 requires reduction.
    // On a three-negative slice z_w = sum_{u subset w, |u|<=3} product(z_i-1).
    // For |w|=5, collecting gives [-4,3,-2,1] times elementary sign sums.
    let mut detected = [0; 4];
    for &a in &terms {
        if a.count_ones() != 5 {
            continue;
        }
        let mut sums = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
        let mut u = a;
        loop {
            if u.count_ones() <= 3 {
                sums[u.count_ones() as usize].push(u);
            }
            if u == 0 {
                break;
            }
            u = (u - 1) & a;
        }
        for &s in &triples {
            let h = 16 - 2 * (s.count_ones() as i64);
            let e = sums
                .each_ref()
                .map(|v| v.iter().map(|&u| z(s, u)).sum::<i64>());
            // absorb H into odd degrees and replace H^2 by 100 on even degrees
            let contrib = [-40 * e[0], 3 * h * e[1], -20 * e[2], h * e[3]];
            let val = contrib.iter().sum::<i64>();
            assert_eq!(h * z(s, a), val);
            assert_eq!(-h * z(!s, a), val);
            for j in 0..4 {
                if val - contrib[j] != val {
                    detected[j] += 1;
                }
            }
            tests += 2;
        }
    }
    assert!(detected.iter().all(|&d| d > 0));
    assert_eq!(tests, 4368 * 1120);
    for s in pairs.iter().chain(&triples) {
        let h = 16 - 2 * (s.count_ones() as i64);
        let delta_coefficient = h * h - 144;
        assert_eq!(delta_coefficient, if h == 12 { 0 } else { -44 });
        assert_ne!(delta_coefficient, h * h + 144);
    }
    println!(
        "triple/pair products grouped by repeated labels {paths:?}; {} supports",
        terms.len()
    );
    println!("homogeneous reduction: {tests} signed values, all four omissions detected");
    println!("field representative (h^2-144 delta) h y_ij; equation lift -44 h y_ij; radical triples in delta E");
}
