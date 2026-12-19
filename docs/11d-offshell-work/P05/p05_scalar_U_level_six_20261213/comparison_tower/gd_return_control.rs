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
    let tmp = std::env::args().nth(1).unwrap();
    let b = read(&format!("{tmp}/gdfb6.txt"));
    let mut v = V::new();
    for (i, r) in b.iter().enumerate() {
        ax(&mut v, r, ((i + 3) * (i + 3)) as i64);
    }
    let mut cache = Map::from([(vec![], v)]);
    let mut w = V::new();
    let mut signed = 0;
    for l in std::fs::read_to_string("gd_return.tsv").unwrap().lines() {
        let data: Vec<i64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        let mut path = vec![];
        for &j in &data[3..] {
            let mut next = path.clone();
            next.push(j);
            if !cache.contains_key(&next) {
                let v = apply(&cache[&path], |m| tr(m, j as usize, None));
                cache.insert(next.clone(), v);
            }
            path = next;
        }
        let pair = data[1] as usize;
        let c = data[2] * if data[0] == 0 { 1 } else { 7 } % P;
        for (&x, &n) in &cache[&path] {
            if x & pair == 0 {
                let i = pair.trailing_zeros();
                let j = pair.ilog2();
                let sign = s(x & ((1 << j) - 1)) * s(x & ((1 << i) - 1));
                inc(&mut w, x | pair, n * c % P * sign);
                signed += 1;
            }
        }
    }
    for j in [0, 6, 7, 8, 9] {
        assert!(apply(&w, |x| tr(x, j, None)).is_empty());
    }
    let refdata = std::fs::read_to_string(format!("{tmp}/fr6_7.txt")).unwrap();
    let mut count = 0;
    let mut nonzero = 0;
    for (l, r) in std::fs::read_to_string(format!("{tmp}/gdfdec6.txt"))
        .unwrap()
        .lines()
        .zip(refdata.lines())
    {
        let mut z = l.split_whitespace();
        let mut a = r.split_whitespace();
        assert_eq!(z.next(), a.next());
        let v = z.fold(0, |s, t| {
            let (x, n) = t.split_once(':').unwrap();
            (s + n.parse::<i64>().unwrap()
                * w.get(&x.parse::<usize>().unwrap()).copied().unwrap_or(0))
                % P
        });
        let predicted = a.enumerate().fold(0, |s, (i, n)| {
            (s + n.parse::<i64>().unwrap() * ((i + 3) * (i + 3)) as i64) % P
        });
        assert_eq!((v - predicted) % P, 0);
        count += 1;
        if (v + predicted) % P != 0 {
            nonzero += 1;
        }
    }
    println!("forward path count {} signed terms {signed} output {} probes {count} reversed-wedge rejections {nonzero}",cache.len(),w.len());
    assert!(nonzero > 0 && count == 7);
}
