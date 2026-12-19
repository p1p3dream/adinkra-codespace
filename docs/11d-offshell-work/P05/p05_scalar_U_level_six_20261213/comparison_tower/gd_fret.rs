include!("gd_linear.rs");
fn read(file: &str) -> Vec<V> {
    std::fs::read_to_string(file)
        .unwrap()
        .lines()
        .map(|l| {
            l.split_whitespace()
                .map(|a| {
                    let (x, n) = a.split_once(':').unwrap();
                    (x.parse::<usize>().unwrap(), n.parse::<i64>().unwrap())
                })
                .collect()
        })
        .collect()
}
use std::collections::HashMap as H;
fn step(a: H<u32, i64>, out: &mut H<u32, i64>, j: usize) -> usize {
    let mask = if j == 4 { 16 } else { 3 << j };
    let mut ticks = 0;
    for (m, n) in a {
        if n == 0 {
            continue;
        }
        let mut w = m;
        while w != 0 {
            let i = w.trailing_zeros() as usize;
            w &= w - 1;
            if i & mask != 1 << j {
                continue;
            }
            let r = i ^ mask;
            if m >> r & 1 == 1 {
                continue;
            }
            let sign = s((m as usize) & ((1 << r.max(i)) - (2 << r.min(i))));
            let y = m ^ (1 << i) ^ (1 << r);
            let e = out.entry(y).or_default();
            *e = (*e + n * sign) % P;
            ticks += 1
        }
    }
    ticks
}
struct Layer {
    to: usize,
    j: usize,
    op: Vec<(usize, i64)>,
}
fn tree(c: i64) -> Vec<Layer> {
    let mut t = Map::from([(vec![], 0)]);
    let mut tree = vec![Layer {
        to: 0,
        j: 0,
        op: vec![],
    }];
    let mut ops = Map::new();
    for l in std::fs::read_to_string("gd_return.tsv").unwrap().lines() {
        let v: Vec<_> = l
            .split_whitespace()
            .map(|c| c.parse::<i64>().unwrap())
            .collect();
        let mut path = vec![];
        let mut at = 0;
        for &j in &v[3..] {
            path.push(j);
            if !t.contains_key(&path) {
                t.insert(path.clone(), tree.len());
                tree.push(Layer {
                    to: at,
                    j: j as usize,
                    op: vec![],
                })
            }
            at = t[&path];
        }
        let e = ops.entry((at, v[1] as usize)).or_insert(0);
        *e = (*e + v[2] * if v[0] == 0 { 1 } else { c }) % P;
    }
    for ((t, p), n) in ops {
        if n != 0 {
            tree[t].op.push((p, n))
        }
    }
    tree
}
fn applytrans(tree: &[Layer], v: &[(usize, i64)]) -> (H<u32, i64>, usize, usize) {
    let mut stack: Vec<_> = (0..tree.len()).map(|_| H::new()).collect();
    let (mut maximum, mut total) = (0, 0);
    for i in (0..tree.len()).rev() {
        let layer = &tree[i];
        let mut n = 0;
        for &(pair, c) in &layer.op {
            let low = pair & pair.wrapping_neg();
            let high = pair ^ low;
            assert!(high.is_power_of_two());
            for &(x, w) in v {
                if x & pair != pair {
                    continue;
                }
                let sign = s(x & (high - 2 * low));
                let e = stack[i].entry((x ^ pair) as u32).or_insert(0);
                *e = (*e + c * w % P * sign) % P;
                n += 1;
            }
        }
        if i != 0 {
            let b = std::mem::take(&mut stack[i]);
            n += step(b, &mut stack[layer.to], layer.j);
        }
        assert!(n < 15000000);
        total += n;
        maximum = maximum.max(n)
    }
    (std::mem::take(&mut stack[0]), maximum, total)
}
fn main() {
    let mut args = std::env::args().skip(1);
    let tmp = args.next().unwrap();
    let param: i64 = args.next().unwrap().parse().unwrap();
    let tree = tree(param);
    for k in args {
        let v = read(&format!("{tmp}/gdfb{k}.txt"));
        let mut b = Frame::default();
        let mut prod = 1;
        use std::io::Write;
        let mut out = std::io::BufWriter::new(
            std::fs::File::create_new(format!("{tmp}/fr{k}_{param}.txt")).unwrap(),
        );
        for l in std::fs::read_to_string(format!("{tmp}/gdfdec{k}.txt"))
            .unwrap()
            .lines()
        {
            let mut z = l.split_whitespace();
            let m = z.next().unwrap();
            let x: Vec<_> = z
                .map(|w| {
                    let (i, n) = w.split_once(':').unwrap();
                    (i.parse().unwrap(), n.parse().unwrap())
                })
                .collect();
            let (y, mx, work) = applytrans(&tree, &x);
            let mut r = V::new();
            write!(out, "{m}").unwrap();
            for (i, a) in v.iter().enumerate() {
                let c = y.iter().fold(0, |n, (&q, &s)| {
                    (n + s * a.get(&(q as usize)).copied().unwrap_or(0)) % P
                });
                inc(&mut r, i, c);
                write!(out, " {c}").unwrap();
            }
            writeln!(out).unwrap();
            out.flush().unwrap();
            if let Some((&j, &u)) = b.project(r.clone()).0.first_key_value() {
                prod = prod * u % P;
                b.push(r, j);
            }
            println!("{k} m={m} max={mx} work={work} rank={}", b.0.len())
        }
        println!(
            "k{k} param {param} rank {} of {} pivots {}",
            b.0.len(),
            v.len(),
            prod.rem_euclid(P)
        )
    }
}
