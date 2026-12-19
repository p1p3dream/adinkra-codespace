// Flat L39, whole-box necessity with K=0 and full bracket rank.
use std::collections::{BTreeMap, BTreeSet};
type V = [i32; 2];
type Table = BTreeMap<V, i64>;
fn shift(f: &Table, g: &mut Table, [a, b]: V, c: i64) {
    for (&[x, y], &k) in f {
        if k != 0 {
            *g.entry([x + a, y + b]).or_default() += k * c
        }
    }
}
fn main() {
    let w: [V; 5] = [[1, 0], [0, 1], [-1, -1], [-1, 1], [-1, -3]];
    let mut f = [Table::new(), Table::new()];
    let mut weights = vec![];
    for bits in 0..32u32 {
        if bits.count_ones() % 2 != 0 {
            continue;
        }
        let a: V = std::array::from_fn(|j| {
            (0..5)
                .map(|i| w[i][j] * (1 - 2 * ((bits >> i) & 1) as i32))
                .sum()
        });
        assert!(a.iter().all(|x| x % 2 == 0));
        weights.push(a.map(|x| x / 2))
    }
    assert!(weights.contains(&[0, 0]));
    for mask in 0..65536u32 {
        let a: V = std::array::from_fn(|j| {
            (0..16)
                .filter(|i| mask >> i & 1 != 0)
                .map(|i| weights[i][j])
                .sum()
        });
        *f[(mask.count_ones() % 2) as usize].entry(a).or_default() += 1
    }
    assert_eq!(f[0], f[1]);
    let mut pts = BTreeSet::new();
    for n in 2..=4 {
        for a in 0..n {
            for b in 0..n {
                if a == 0 && b == 0 || n == 4 && a % 2 == 0 && b % 2 == 0 {
                    continue;
                }
                let cnt = w.iter().filter(|[x, y]| (a * x + b * y) % n == 0).count();
                if cnt < 2 {
                    continue;
                }
                let mut trace = vec![0; n as usize];
                for (&[x, y], &v) in &f[0] {
                    trace[(a * x + b * y).rem_euclid(n) as usize] += v
                }
                println!("intersection {a},{b} mod {n} walls {cnt} residues {trace:?}");
                assert!(trace[1..].iter().all(|u| *u == trace[1]));
                assert_eq!((trace[0] - trace[1]).abs(), if n == 3 { 8 } else { 0 });
                pts.insert((n, a, b));
            }
        }
    }
    assert_eq!(pts.len(), 5);
    let mut p = f[0].clone();
    for [x, y] in w {
        let last = std::mem::take(&mut p);
        shift(&last, &mut p, [0, 0], 2);
        shift(&last, &mut p, [x, y], -1);
        shift(&last, &mut p, [-x, -y], -1)
    }
    let mut pol = vec![Table::new(); 23];
    pol[0] = p.clone();
    pol[1] = p;
    for [x, y] in w {
        for v in [[x, y], [-x, -y]] {
            for i in 1..pol.len() {
                let (l, r) = pol.split_at_mut(i);
                shift(&l[i - 1], &mut r[0], v, 1);
            }
        }
    }
    let mut ok = BTreeSet::new();
    for (&[x, y], &v) in &f[0] {
        let seq: Vec<_> = pol
            .iter()
            .map(|a| *a.get(&[-x, -y]).unwrap_or(&0))
            .collect();
        if seq.iter().any(|m| *m < 0) {
            continue;
        }
        // Only a prefix. A nonnegative completion cannot exceed the Abel total.
        assert!(seq.iter().sum::<i64>() <= 2 * v);
        if x > 0 || x == 0 && y >= 0 {
            println!("twist {x},{y} copies {v} p {seq:?}")
        }
        ok.insert([x, y]);
    }
    println!("support {} remaining {} signed", f[0].len(), ok.len());
    assert_eq!(ok.len(), 11);
}
