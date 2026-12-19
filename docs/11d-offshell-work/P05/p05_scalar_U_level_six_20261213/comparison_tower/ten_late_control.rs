// Direct integer evaluation on specified arguments before modular elimination.
use std::collections::BTreeMap;
type List = Vec<u8>;
type Table = BTreeMap<List, usize>;
fn sort(v: &mut List) -> i64 {
    let mut a = 1;
    for i in 0..v.len() {
        for j in 0..i {
            if v[i] == v[j] {
                return 0;
            }
            if v[j] > v[i] {
                a = -a;
            }
        }
    }
    v.sort();
    a
}
fn sign(w: u8) -> i64 {
    if w.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn toggle(w: &mut u8, i: usize) -> i64 {
    let m = 1 << i;
    let a = sign(*w & (m - 1));
    *w ^= m;
    a
}
fn descend(x: u8, tail: &[u8], a: i64, roots: &[i64], tab: &Table, row: &mut [i64]) {
    if a == 0 {
        return;
    }
    if roots.is_empty() {
        let mut arg = tail.to_vec();
        arg.push(x);
        let b = sort(&mut arg);
        if b != 0 {
            if let Some(&p) = tab.get(&arg) {
                row[p] += b * a;
            }
        }
        return;
    }
    let rest = &roots[1..];
    descend(
        x,
        tail,
        a * (6 * (2 * x.count_ones() as i64 - 5) - roots[0]),
        rest,
        tab,
        row,
    );
    for i in 0..5 {
        for j in i..5 {
            let bits = 1 << i | 1 << j;
            if x & bits != 0 {
                continue;
            }
            let mut raised = x;
            let b = if i == j {
                4 * sign(x) * toggle(&mut raised, i)
            } else {
                8 * toggle(&mut raised, j) * toggle(&mut raised, i)
            };
            for k in 0..=tail.len() {
                let mut ys = tail.to_vec();
                ys.push(raised);
                let y = &mut ys[k];
                if *y & bits != bits {
                    continue;
                }
                let c = if i == j {
                    toggle(y, i) * sign(*y)
                } else {
                    toggle(y, i) * toggle(y, j)
                };
                descend(ys.pop().unwrap(), &ys, -a * b * c, rest, tab, row);
            }
        }
    }
}
type Sparse = BTreeMap<usize, i64>;
fn insert(mat: &mut BTreeMap<usize, Sparse>, mut row: Sparse) {
    while let Some((&i, &a)) = row.last_key_value() {
        if let Some(p) = mat.get(&i) {
            let b = p[&i];
            for m in row.values_mut() {
                *m = *m * b % 65521;
            }
            for (&j, &x) in p {
                let v = (row.get(&j).copied().unwrap_or_default() - a * x) % 65521;
                if v == 0 {
                    row.remove(&j);
                } else {
                    row.insert(j, v);
                }
            }
        } else {
            mat.insert(i, row);
            return;
        }
    }
}
fn gen(t: &mut Table, x: &mut List, i: u8, left: u32, counts: [u32; 5]) {
    if counts.iter().any(|&a| a > left) {
        return;
    }
    if left == 0 {
        t.insert(x.clone(), t.len());
        return;
    }
    for j in i..32 {
        if j.count_ones() > 3 || (0..5).any(|k| counts[k] == 0 && j >> k & 1 == 1) {
            continue;
        }
        x.push(j);
        gen(
            t,
            x,
            j + 1,
            left - 1,
            std::array::from_fn(|k| counts[k] - ((j as u32 >> k) & 1)),
        );
        x.pop();
    }
}
fn run(r: u32, high: bool) {
    let mut t = Table::new();
    let mut c = [(r + 1) / 2; 5];
    if high {
        c[4] -= 1;
    }
    gen(&mut t, &mut vec![], 0, r, c);
    let mut mat = BTreeMap::new();
    for i in 0..4 {
        let mut z = BTreeMap::new();
        for (v, &p) in &t {
            for j in 0..v.len() {
                let mut w = v.clone();
                if w[j] >> i & 3 != (if high && i == 3 { 2 } else { 1 }) {
                    continue;
                }
                w[j] ^= 3 << i;
                let a = sort(&mut w);
                if a != 0 {
                    z.entry(w).or_insert_with(Sparse::new).insert(p, a);
                }
            }
        }
        for (_, row) in z {
            insert(&mut mat, row);
        }
    }
    let n = mat.len();
    if !high {
        for line in include_str!("ten_late_ranks.log")
            .lines()
            .filter(|l| l.starts_with("pivot "))
        {
            let v: Vec<u32> = line
                .split_whitespace()
                .skip(1)
                .map(|s| s.parse().unwrap())
                .collect();
            if v[0] != r {
                continue;
            }
            let tail: Vec<u8> = (0..32).filter(|&j| v[2] >> j & 1 == 1).collect();
            assert_eq!(tail.len(), r as usize - 1);
            let mut row = vec![0; t.len()];
            descend(v[1] as u8, &tail, 1, &[-82, -42, -10], &t, &mut row);
            let mut a = Sparse::new();
            for (j, x) in row.into_iter().enumerate() {
                if x % 65521 != 0 {
                    a.insert(j, x % 65521);
                }
            }
            let k = mat.len();
            insert(&mut mat, a);
            assert_eq!(mat.len(), k + 1);
        }
    }
    println!(
        "high={high} r={r} columns={} Levi={} augmented={}",
        t.len(),
        n,
        mat.len()
    );
    assert_eq!(t.len(), mat.len());
}
fn main() {
    for r in [1, 3, 5] {
        run(r, true);
    }
    for r in [8, 10, 12, 14, 16] {
        run(r, false);
    }
}
