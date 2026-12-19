// Signed D5 delta on B5 branching boxes. Doubled coordinates.
use std::collections::BTreeMap;
type W = [i32; 5];
fn test(a: W) -> usize {
    let mut out = BTreeMap::<W, i32>::new();
    let mut count = 0;
    for b in (a[1]..=a[0]).step_by(2) {
        for c in (a[2]..=a[1]).step_by(2) {
            for d in (a[3]..=a[2]).step_by(2) {
                for e in (a[4]..=a[3]).step_by(2) {
                    for f in (-a[4]..=a[4]).step_by(2) {
                        count += 1;
                        for m in 0u32..32 {
                            let y: W = std::array::from_fn(|i| {
                                [b, c, d, e, f][i] + 1 - 2 * (((m >> i) & 1) as i32)
                            });
                            if y.windows(2).all(|w| w[0] >= w[1]) && y[3] >= y[4].abs() {
                                *out.entry(y).or_default() +=
                                    if m.count_ones() % 2 == 0 { 1 } else { -1 };
                            }
                        }
                    }
                }
            }
        }
    }
    out.retain(|_, v| *v != 0);
    let u = a.map(|x| x + 1);
    let mut v = u;
    v[4] = -v[4];
    assert_eq!(out, BTreeMap::from([(u, 1), (v, -1)]));
    count
}
fn main() {
    let mut n = 0;
    let mut branches = 0;
    for b in 0..=12 {
        for c in (0..=b).rev().step_by(2) {
            for d in (0..=c).rev().step_by(2) {
                for e in (0..=d).rev().step_by(2) {
                    for f in (0..=e).rev().step_by(2) {
                        n += 1;
                        branches += test([b, c, d, e, f]);
                    }
                }
            }
        }
    }
    assert_eq!(n, 714);
    println!("{n} B5 weights checked, {branches} D5 branches, signed endpoints exact");
}
