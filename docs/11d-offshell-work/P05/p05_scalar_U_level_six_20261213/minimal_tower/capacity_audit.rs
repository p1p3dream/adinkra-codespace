// Fold alternants by adding spin weights successively to the Weyl numerator,
// keeping only one regular orbit coefficient after the full product.
use std::collections::BTreeMap;
type W = [i16; 4];
const R: W = [7, 5, 3, 1];
fn plus(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn spin(i: usize) -> W {
    std::array::from_fn(|j| if i >> j & 1 == 0 { -1 } else { 1 })
}
fn fold(mut w: W) -> Option<(W, i64)> {
    let mut s = 1;
    for x in &mut w {
        if *x == 0 {
            return None;
        }
        if *x < 0 {
            *x = -*x;
            s = -s
        }
    }
    for i in 0..4 {
        for j in 0..i {
            if w[i] == w[j] {
                return None;
            }
            if w[i] > w[j] {
                w.swap(i, j);
                s = -s
            }
        }
    }
    Some((plus(w, R.map(|n| -n)), s))
}
fn dim(w: W) -> i64 {
    let d = |x: W| {
        let mut n = 1i128;
        for j in 0..4 {
            n *= x[j] as i128;
            for i in 0..j {
                n *= i128::from(x[i] * x[i] - x[j] * x[j]);
            }
        }
        n
    };
    (d(plus(R, w)) / d(R)) as i64
}
fn main() {
    let mut h = vec![BTreeMap::new(); 9];
    let mut totals = [0; 9];
    for mask in 0usize..65536 {
        let k = mask.count_ones() as usize;
        if k > 8 {
            continue;
        }
        let mut w = R;
        for i in 0..16 {
            if mask >> i & 1 != 0 {
                w = plus(w, spin(i))
            }
        }
        for j in 0..16 {
            if let Some((q, s)) = fold(plus(w, spin(j))) {
                *h[k].entry(q).or_insert(0i64) += s;
            }
        }
        totals[k] += 16;
    }
    for (a, t) in h.iter_mut().zip(totals) {
        a.retain(|_, m| *m != 0);
        assert!(a.values().all(|&x| x > 0));
        assert_eq!(a.iter().map(|(&w, &m)| dim(w) * m).sum::<i64>(), t);
    }
    assert_eq!(h[8][&[1; 4]], 4);
    let mut tests = 0;
    for (j, line) in include_str!("shadow.log")
        .lines()
        .filter(|l| l.starts_with("r="))
        .enumerate()
    {
        let mut left = BTreeMap::new();
        for rec in line.split('(').skip(1) {
            let (tag, m) = rec.split_once(')').unwrap().0.split_once(", ").unwrap();
            let label = format!("{tag:0>4}");
            let w = std::array::from_fn(|i| i16::from(label.as_bytes()[i] - 48));
            left.insert(w, m.parse::<i64>().unwrap());
        }
        let mut tight = 0;
        for (&w, &m) in &h[8 - j] {
            if let Some(&n) = h[j].get(&w) {
                let cap = n.min(2 * m);
                assert!(cap <= left[&w]);
                tests += 1;
                if cap == left[&w] {
                    tight += 1;
                }
            }
        }
        println!("degree {j}: {tight} equal capacities");
    }
    let expected: usize = include_str!("capacity.log")
        .lines()
        .skip(1)
        .map(|s| {
            s.split("types=")
                .nth(1)
                .unwrap()
                .split(",")
                .next()
                .unwrap()
                .parse::<usize>()
                .unwrap()
        })
        .sum();
    assert_eq!(tests, expected);
    println!("{tests} joint tests, all capacities sufficient for the face alone");
}
