use std::collections::BTreeMap as M;
type W = [i32; 5];
fn norm(mut w: W) -> (W, i64) {
    let mut s = 1;
    for a in &mut w {
        if *a == 0 {
            return (w, 0);
        }
        if *a < 0 {
            *a = -*a;
            s = -s;
        }
    }
    for i in 0..5 {
        for j in i + 1..5 {
            if w[i] == w[j] {
                return (w, 0);
            }
            if w[i] < w[j] {
                s = -s;
                w.swap(i, j)
            }
        }
    }
    (w, s)
}
fn main() {
    let mut tab = vec![M::new(); 17];
    tab[0].insert([0; 5], 1i64);
    for x in (0..32).rev() {
        for i in (1..=16).rev() {
            let (u, b) = tab.split_at_mut(i);
            for (w, &n) in &u[i - 1] {
                let k: W = std::array::from_fn(|a| w[a] + 1 - 2 * ((x >> a) & 1));
                *b[0].entry(k).or_default() += n;
            }
        }
    }
    let rho = [9, 7, 5, 3, 1];
    let mut table = M::new();
    for t in 0..=16 {
        for j in 0..=7 {
            let mut v = [0i64; 12];
            for (w, n) in &tab[t] {
                let (y, s) = norm(std::array::from_fn(|i| rho[i] + w[i] + j));
                if s != 0 && y[1..] == rho[1..] && y[0] >= rho[0] {
                    let a = y[0] - rho[0];
                    assert_eq!(a % 2, 0);
                    v[(a / 2) as usize] += s * n;
                }
            }
            assert!(v.iter().all(|x| *x >= 0));
            table.insert((t, j), v);
            table.insert((32 - t, j), v);
        }
    }
    for j in 3usize..=13 {
        let t = 5 + 2 * j;
        for k in (j % 2..=j.min(11)).step_by(2) {
            let d: Vec<_> = (0i32..=7)
                .map(|l| table.get(&(t + 3 - l as usize, l)).map_or(0, |z| z[k]))
                .collect();
            if d[3] + d[4] + d[2] == 0 {
                continue;
            }
            let upper = d[3] - d[2] + d[1] - d[0];
            let y = table[&(t - 2, 3)][k];
            let r = table[&(t - 4, 3)][k];
            println!("order {j} k{k} theta{t} {d:?} D {y} shortB {r} BrawAlt {upper}");
        }
    }
}
