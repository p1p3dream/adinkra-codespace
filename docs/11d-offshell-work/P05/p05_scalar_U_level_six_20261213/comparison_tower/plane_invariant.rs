// Spin(10) character of the simple Cl(32) module: exterior powers
// of one half-spinor. All coordinates are doubled.
use std::collections::BTreeMap;
type W = [i32; 5];
fn perms(a: &mut W, i: usize, f: &mut impl FnMut(W)) {
    if i == 5 {
        f(*a);
        return;
    }
    for j in i..5 {
        a.swap(i, j);
        perms(a, i + 1, f);
        a.swap(i, j)
    }
}
fn main() {
    let weights: Vec<W> = (0..32usize)
        .filter(|j| j.count_ones() % 2 == 0)
        .map(|j| std::array::from_fn(|i| if j & (1 << i) == 0 { 1 } else { -1 }))
        .collect();
    let mut chars: BTreeMap<W, [i64; 17]> = BTreeMap::new();
    for a in 0..65536usize {
        let mut w = [0; 5];
        for (j, wt) in weights.iter().enumerate() {
            if a >> j & 1 != 0 {
                for i in 0..5 {
                    w[i] += wt[i];
                }
            }
        }
        chars.entry(w).or_insert([0; 17])[a.count_ones() as usize] += 1;
    }
    let rho = [8, 6, 4, 2, 0];
    for t in [[4, 4, 0, 0, 0], [4, 2, 0, 0, 0], [4, 0, 0, 0, 0]] {
        let mut mult = [0; 17];
        perms(&mut [0, 1, 2, 3, 4], 0, &mut |p| {
            let inv: usize = (0..5)
                .map(|i| p[..i].iter().filter(|&&a| a > p[i]).count())
                .sum();
            for m in 0..32usize {
                if m.count_ones() % 2 != 0 {
                    continue;
                }
                let x = std::array::from_fn(|i| {
                    t[i] + rho[i] - rho[p[i] as usize] * (1 - 2 * ((m >> i & 1) as i32))
                });
                if let Some(a) = chars.get(&x) {
                    for i in 0..17 {
                        mult[i] += if inv % 2 == 0 { a[i] } else { -a[i] }
                    }
                }
            }
        });
        println!("{t:?}: {mult:?}");
        assert!(mult.iter().all(|&n| n >= 0));
        if t[1] == 4 {
            assert_eq!(mult[4], 1);
            assert_eq!(mult[12], 1);
        }
    }
}
