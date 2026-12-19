use std::collections::BTreeMap as M;
type W = [i32; 5];
const R: W = [8, 6, 4, 2, 0];
fn orbit(w: W, j: usize, s: i64, m: &mut M<W, i64>) {
    if j == 4 {
        *m.entry(w).or_default() += s;
        return;
    }
    for k in j..5 {
        let mut a = w;
        a.swap(j, k);
        let u = if k == j { s } else { -s };
        orbit(a, j + 1, u, m);
        a[j] *= -1;
        a[4] *= -1;
        orbit(a, j + 1, u, m)
    }
}
fn load(f: &str, i: usize) -> M<W, i64> {
    let mut m = M::new();
    for l in std::fs::read_to_string(f).unwrap().lines() {
        let t: Vec<i32> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        let mut w: W = t[..5].try_into().unwrap();
        m.insert(w, t[i] as i64);
        w[4] *= -1;
        m.insert(w, t[i] as i64);
    }
    m
}
fn sub(w: W, x: W) -> W {
    std::array::from_fn(|i| w[i] - x[i])
}
fn main() {
    let a = load("g_char.txt", 5);
    let x = load("mix_support.txt", 6);
    let mut weights = M::<W, i64>::new();
    let b: Vec<_> = (0usize..32).filter(|j| j.count_ones() % 2 == 1).collect();
    for k in 0usize..65536 {
        let mut r = [0; 5];
        for (j, &l) in b.iter().enumerate() {
            if k >> j & 1 == 1 {
                for i in 0..5 {
                    r[i] += 2 * ((l >> i) & 1) as i32 - 1
                }
            }
        }
        *weights.entry(r).or_default() += 1;
    }
    let mut nums = M::new();
    for j in [-3, -1, 1, 3] {
        orbit([11, 9, 7, 5, j], 0, 1, &mut nums)
    }
    let mut tot = [0; 3];
    let mut defects = vec![];
    for t in [[4, 0, 0, 0], [2, 2, 2, 0], [3, 1, 1, 1]] {
        let mut local = [0; 3];
        for i in (t[0]..=11).step_by(2) {
            for j in (t[1]..=t[0]).step_by(2) {
                for k in (t[2]..=t[1]).step_by(2) {
                    for l in (t[3]..=t[2]).step_by(2) {
                        for m in (-t[3]..=t[3]).step_by(2) {
                            let w = [i, j, k, l, m];
                            let u = std::array::from_fn(|p| w[p] + R[p]);
                            let b: i64 = nums
                                .iter()
                                .map(|(&v, n)| n * weights.get(&sub(u, v)).copied().unwrap_or(0))
                                .sum();
                            let line = [b, *a.get(&w).unwrap_or(&0), *x.get(&w).unwrap_or(&0)];
                            let d = b - line[1] + line[2];
                            assert!(d >= 0, "{w:?} {line:?}");
                            if d > 0 {
                                defects.push((w, d));
                                println!("{t:?} {w:?} {line:?} {d}")
                            }
                            for p in 0..3 {
                                local[p] += line[p];
                                tot[p] += line[p]
                            }
                        }
                    }
                }
            }
        }
        println!("{t:?}: {local:?}");
    }
    println!("check {tot:?} defects {defects:?}");
    assert_eq!(tot, [448, 795, 350]);
    assert_eq!(defects, vec![([6, 2, 2, 2, 0], 2), ([8, 2, 2, 2, 0], 1)]);
}
