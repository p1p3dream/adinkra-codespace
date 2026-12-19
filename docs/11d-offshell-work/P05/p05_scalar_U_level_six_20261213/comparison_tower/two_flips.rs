// Test the highest tensor on the unquotiented symmetric fourth power,
// then build the differentiated equations before antisymmetric reduction.
use std::collections::BTreeMap as M;
type Tensor = M<[u8; 5], i32>;
fn put(t: &mut Tensor, mut y: [u8; 5], a: i32) {
    y[1..].sort();
    *t.entry(y).or_default() += a;
    t.retain(|_, x| *x != 0)
}
fn highest(a: i32, b: i32, d: i32) -> Tensor {
    // hole masks; X_i exterior creation of a hole. 4 and 5 have bits 8,16.
    let mut t = Tensor::new();
    for (p, q, f) in [(24, 0, a), (8, 16, b), (16, 8, -b), (0, 24, d)] {
        put(&mut t, [p, q, 0, 0, 0], f)
    }
    t
}
fn s(n: u32) -> i32 {
    1 - 2 * (n as i32 & 1)
}
fn test(t: &Tensor) -> bool {
    for i in 0..5 {
        let mut v = Tensor::new();
        for (&k, &u) in t {
            for j in 0..5 {
                let mut y = k;
                if i == 4 {
                    if k[j] & 16 == 0 {
                        continue;
                    }
                    y[j] ^= 16;
                    put(&mut v, y, u * s((k[j] & 15).count_ones()))
                } else if (k[j] >> i) & 3 == 1 {
                    y[j] ^= 3 << i;
                    put(&mut v, y, u)
                }
            }
        }
        if !v.is_empty() {
            return false;
        }
    }
    true
}
fn sorted(mut l: Vec<u8>) -> (Vec<u8>, i32) {
    let mut f = 1;
    for i in 0..l.len() {
        for j in 0..i {
            if l[i] == l[j] {
                return (vec![], 0);
            }
            if l[i] < l[j] {
                f = -f
            }
        }
    }
    l.sort();
    (l, f)
}
fn main() {
    assert!(test(&highest(1, 1, -1)));
    for (a, b, d) in [(1, -1, -1), (1, 1, 1), (1, 0, -1), (1, 1, 0)] {
        assert!(!test(&highest(a, b, d)))
    }
    println!("highest on five simple raises; four sign/omission controls rejected");
    for k in 0..=4 {
        let mut n = 0;
        let mut min = i32::MAX;
        for mask in 0u32..16 {
            if mask.count_ones() != k {
                continue;
            }
            let l: Vec<u8> = (0..4).filter(|x| mask & (1 << x) != 0).collect();
            for i in 0..4 {
                for j in i + 1..4 {
                    let h = (vec![i, j], l.clone());
                    let mut row = M::from([(h.clone(), 5i32)]);
                    for (u, v, a) in [(i, j, 1), (j, i, -1)] {
                        let mut seq = l.clone();
                        seq.push(u);
                        for r in 0..seq.len() {
                            let mut tail = seq.clone();
                            let p = tail.remove(r);
                            let (pair, f) = sorted(vec![v, p]);
                            let (t, g) = sorted(tail);
                            if f * g != 0 {
                                *row.entry((pair, t)).or_default() -= a * s(k + r as u32) * f * g
                            }
                        }
                    }
                    let gap = row[&h].abs()
                        - row
                            .iter()
                            .filter(|(z, _)| **z != h)
                            .map(|(_, x)| x.abs())
                            .sum::<i32>();
                    min = min.min(gap);
                    n += 1;
                }
            }
        }
        assert!(min > 0);
        println!("k={k}: {n} rows, minimum diagonal margin {min}");
    }
}
