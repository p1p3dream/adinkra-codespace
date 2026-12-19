//! Ordered compact-word planner for the standalone 117 C35 Ward map.
//! Inputs are the tangent factors for each nonempty subset at each node;
//! this module does not derive those factors, act on fields, or apply the output gate.
use std::collections::BTreeMap;
pub const P: u32 = 65521;
pub type Factors = Vec<Vec<(u8, u32)>>; // indexed by subset mask, not by generator label
pub type Plan = BTreeMap<(u8, u8, Vec<u8>), u32>; // spin subset, target degree, compact word
fn mul(a: u32, b: u32) -> u32 {
    ((a as u64 * b as u64) % P as u64) as u32
}
fn pow(mut a: u32, mut n: u32) -> u32 {
    let mut x = 1;
    while n != 0 {
        if n & 1 == 1 {
            x = mul(x, a)
        }
        a = mul(a, a);
        n >>= 1;
    }
    x
}
/// Weights extracting [s^r] from Laurent support [-n,4+n].
pub fn weights(n: u8, r: u8) -> Vec<u32> {
    assert!(n <= 3 && r <= 4);
    let last = 5 + 2 * n as u32;
    (1..=last)
        .map(|s| {
            let mut poly = vec![1];
            let mut denom = 1;
            for v in (1..=last).filter(|&v| v != s) {
                let mut q = vec![0; poly.len() + 1];
                for (i, &a) in poly.iter().enumerate() {
                    q[i] = (q[i] + mul(a, P - v)) % P;
                    q[i + 1] = (q[i + 1] + a) % P
                }
                poly = q;
                denom = mul(denom, (s + P - v) % P);
            }
            mul(
                mul(poly[(r + n) as usize], pow(denom, P - 2)),
                pow(s, n as u32),
            )
        })
        .collect()
}
/// `factors` receives the original ordered word and nonzero interpolation node.
/// Euler generators 36,37 scale by 4-t,t respectively. Ordinary labels stay ordered.
pub fn plan(word: &[u8], r: u8, mut factors: impl FnMut(&[u8], u32) -> Factors) -> Plan {
    assert!(word.len() <= 3 && r <= 4);
    let mut out = Plan::new();
    if word.is_empty() {
        out.insert((0, r, vec![]), 1);
        return out;
    }
    let mask = (1u8 << word.len()) - 1;
    fn visit(
        rem: u8,
        spin: u8,
        t: u8,
        fs: &Factors,
        depth: usize,
        c: u32,
        seq: &mut Vec<u8>,
        out: &mut Plan,
    ) {
        if c == 0 {
            return;
        }
        if rem == 0 {
            const INV_FACT: [u32; 4] = [1, 1, 32761, 54601];
            let v = out.entry((spin, t, seq.clone())).or_default();
            *v = (*v + mul(c, INV_FACT[depth])) % P;
            return;
        }
        let mut sub = rem;
        while sub != 0 {
            for &(g, a) in &fs[sub as usize] {
                let d = mul(c, a);
                match g {
                    36 => visit(
                        rem ^ sub,
                        spin,
                        t,
                        fs,
                        depth + 1,
                        mul(d, 4 - t as u32),
                        seq,
                        out,
                    ),
                    37 => visit(
                        rem ^ sub,
                        spin,
                        t,
                        fs,
                        depth + 1,
                        mul(d, t as u32),
                        seq,
                        out,
                    ),
                    0..=35 => {
                        seq.push(g);
                        visit(rem ^ sub, spin, t, fs, depth + 1, d, seq, out);
                        seq.pop();
                    }
                    _ => panic!("unknown compact factor {g}"),
                }
            }
            sub = (sub - 1) & rem;
        }
    }
    for (j, w) in weights(word.len() as u8, r).into_iter().enumerate() {
        if w == 0 {
            continue;
        }
        let s = j as u32 + 1;
        let fs = factors(word, s);
        assert_eq!(fs.len(), mask as usize + 1);
        for spin in 0..=mask {
            for t in 0..=4 {
                visit(
                    mask ^ spin,
                    spin,
                    t,
                    &fs,
                    0,
                    mul(w, pow(s, t as u32)),
                    &mut Vec::new(),
                    &mut out,
                )
            }
        }
    }
    out.retain(|_, v| *v != 0);
    out
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn all_laurent_moments() {
        for n in 0..=3 {
            for r in 0..=4 {
                let w = weights(n, r);
                for e in -(n as i32)..=4 + n as i32 {
                    let s = w.iter().enumerate().fold(0, |acc, (i, &v)| {
                        (acc + mul(v, pow(i as u32 + 1, e.rem_euclid((P - 1) as i32) as u32))) % P
                    });
                    assert_eq!(s, (e == r as i32) as u32, "n={n} r={r} e={e}");
                }
            }
        }
    }
    #[test]
    fn identity() {
        assert_eq!(
            plan(&[], 3, |_, _| unreachable!()),
            Plan::from([((0, 3, vec![]), 1)])
        )
    }
    #[test]
    fn signed_euler() {
        let p = plan(&[0], 2, |_, s| {
            vec![vec![], vec![(36, P - pow(s, P - 2)), (37, s)]]
        });
        assert_eq!(
            p,
            Plan::from([
                ((0, 3, vec![]), P - 1),
                ((0, 1, vec![]), 1),
                ((1, 2, vec![]), 1)
            ])
        );
    }
    #[test]
    fn ordered_cubic() {
        for word in [[0, 3, 4], [4, 3, 0]] {
            let p = plan(&word, 3, |w, _| {
                let mut f = vec![vec![]; 8];
                for i in 0..3 {
                    f[1 << i] = vec![(w[i], 1)]
                }
                f[7] = vec![(10, if w[0] == 0 { 7 } else { P - 7 })];
                f
            });
            assert_eq!(p[&(0, 3, vec![10])], if word[0] == 0 { 7 } else { P - 7 });
            assert_eq!(p[&(7, 3, vec![])], 1);
            for a in 0..3 {
                for b in 0..3 {
                    if a != b {
                        assert_eq!(
                            mul(p[&(0, 3, vec![word[a], word[b], word[3 - a - b]])], 6),
                            1
                        )
                    }
                }
            }
            assert_eq!(p.len(), 17);
        }
    }
}
