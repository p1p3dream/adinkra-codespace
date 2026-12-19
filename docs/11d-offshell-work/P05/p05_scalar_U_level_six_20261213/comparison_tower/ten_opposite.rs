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
fn rank(mut mat: Vec<Vec<i64>>) -> usize {
    let mut h = 0;
    for j in 0..mat[0].len() {
        if let Some(k) = (h..mat.len()).find(|&i| mat[i][j] != 0) {
            mat.swap(h, k);
            for i in h + 1..mat.len() {
                if mat[i][j] != 0 {
                    for b in (j..mat[i].len()).rev() {
                        mat[i][b] = (mat[i][b] * mat[h][j] - mat[i][j] * mat[h][b]) % 65521;
                    }
                }
            }
            h += 1;
        }
    }
    h
}
fn main() {
    let mut t = Table::new();
    // Total bit deficit 3 below eleven triples. Enumerate total deficits, not spin weights.
    fn gen(i: u8, left: u32, arg: &mut List, t: &mut Table) {
        if arg.len() == 11 {
            if left == 0 && (0..5).all(|j| arg.iter().filter(|&&w| w >> j & 1 == 1).count() == 6) {
                t.insert(arg.clone(), t.len());
            }
            return;
        }
        for j in i..32 {
            if j.count_ones() <= 3 && 3 - j.count_ones() <= left {
                arg.push(j);
                gen(j + 1, left + j.count_ones() - 3, arg, t);
                arg.pop();
            }
        }
    }
    gen(0, 3, &mut vec![], &mut t);
    assert_eq!(t.len(), 181);
    let mut rr = BTreeMap::new();
    for (w, &p) in &t {
        for i in 0..4 {
            for k in 0..w.len() {
                if w[k] >> i & 3 == 1 {
                    let mut target = w.clone();
                    target[k] += 1 << i;
                    let b = sort(&mut target);
                    if b != 0 {
                        rr.entry((i, target)).or_insert(vec![0; t.len()])[p] += b;
                    }
                }
            }
        }
    }
    let mut mat = rr.into_values().collect::<Vec<_>>();
    assert_eq!(rank(mat.clone()), 179);
    for tail in [
        [11, 13, 14, 15, 19, 20, 21, 22, 25, 26],
        [7, 11, 13, 14, 19, 21, 22, 25, 26, 28],
    ] {
        let mut row = vec![0; t.len()];
        descend(0, &tail, 1, &[-82, -42, -10], &t, &mut row);
        println!(
            "tail {tail:?} nnz {}",
            row.iter().filter(|&&x| x != 0).count()
        );
        mat.push(row);
        println!("rank {}", rank(mat.clone()));
    }
    assert_eq!(rank(mat.clone()), 181);
    mat.remove(mat.len() - 2);
    assert_eq!(rank(mat), 180);
    println!("omitted row rejected");
}
