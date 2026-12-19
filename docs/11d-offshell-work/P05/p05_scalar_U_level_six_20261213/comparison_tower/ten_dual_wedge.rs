#![allow(dead_code)]
include!("../minimal_tower/edge641/nucleus.inc");
fn main() {
    let g = gamma();
    let b: Vec<G> = (0u16..512)
        .map(|i| {
            (0..9)
                .filter(|j| i >> j & 1 == 1)
                .fold(eye(), |a, j| mul(a, g[j]))
        })
        .collect();
    for r in [3, 1] {
        let masks: Vec<_> = (0u16..=65535).filter(|i| i.count_ones() == r).collect();
        let mut ix = vec![0; 65536];
        for (j, &m) in masks.iter().enumerate() {
            ix[m as usize] = j;
        }
        for degree in [3, 4] {
            let n = masks.len() * if degree == 3 { 10 } else { 9 };
            let mut done = vec![false; n];
            let mut proofs = vec![];
            let mut counts = vec![];
            loop {
                let start = proofs.len();
                for i in (0u16..512).filter(|i| i.count_ones() == degree) {
                    let mut terms = vec![];
                    for j in 0..10 {
                        if (j == 9 && degree == 3) || (j < 9 && i >> j & 1 == 1) {
                            let blade = b[(if j == 9 { i } else { i ^ (1 << j) }) as usize];
                            for (a, &y) in blade.iter().enumerate() {
                                let c = y.unsigned_abs() as usize - 1;
                                assert_eq!(blade[c], -y.signum() * (a as i32 + 1));
                                if a < c {
                                    terms.push((j, (1u16 << a) | (1u16 << c)))
                                }
                            }
                        }
                    }
                    let out: Vec<_> = (0u16..=65535).filter(|x| x.count_ones() == r + 2).collect();
                    for m in out {
                        let mut unknown = None;
                        for &(j, x) in &terms {
                            if x & m == x {
                                let k = j * masks.len() + ix[(x ^ m) as usize];
                                if !done[k] {
                                    if unknown.is_some() {
                                        unknown = None;
                                        break;
                                    }
                                    unknown = Some(k);
                                }
                            }
                        }
                        if let Some(k) = unknown {
                            done[k] = true;
                            proofs.push((i, m, k / masks.len(), masks[k % masks.len()]));
                        }
                    }
                }
                counts.push(proofs.len() - start);
                if start == proofs.len() || proofs.len() == n {
                    break;
                }
            }
            println!(
                "degree {degree} r {r} coverage {}/{n} gains {counts:?}",
                proofs.len()
            );
            for (i, m, j, x) in proofs {
                println!("pivot {degree} {r} {i} {m} {j} {x}");
            }
        }
    }
}
