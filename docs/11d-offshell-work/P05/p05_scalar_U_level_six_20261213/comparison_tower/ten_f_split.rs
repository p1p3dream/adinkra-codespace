use std::collections::BTreeMap as M;
type W = [i32; 4];
const P: i64 = 998244353;
fn inv(x: i64) -> i64 {
    let mut t = x;
    let mut y = 1;
    let mut n = P - 2;
    while n != 0 {
        if n % 2 != 0 {
            y = y * t % P;
        }
        n /= 2;
        t = t * t % P;
    }
    y
}
fn sg(m: u32) -> i64 {
    if m.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn sgn(m: u32, i: u32) -> i64 {
    sg(m % (1 << i))
}
fn op(i: u32, h: u32) -> (u32, i64) {
    if h == 8 {
        return (i, sg(i));
    }
    let j = h % 4;
    if (i >> j & 1 == 1) != (h >= 4) {
        return (i, 0);
    }
    (i ^ 1 << j, sgn(i, j))
}
fn wt(x: u32) -> W {
    std::array::from_fn(|i| if x >> i & 1 == 1 { 1 } else { -1 })
}
fn plus(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn axis(i: u32) -> W {
    std::array::from_fn(|j| {
        if j as u32 == i {
            2
        } else if j as u32 + 4 == i {
            -2
        } else {
            0
        }
    })
}
fn weight(m: u32, f: fn(u32) -> W) -> W {
    let mut x = m;
    let mut w = [0; 4];
    while x != 0 {
        let j = x.trailing_zeros();
        x &= x - 1;
        w = plus(w, f(j))
    }
    w
}
fn dom(w: W) -> bool {
    w[3] >= 0 && w.windows(2).all(|z| z[0] >= z[1])
}
type Row = M<(u32, u32), i64>;
fn lc(r: &Row) -> Row {
    let mut out = Row::new();
    for (&(s, f), &x) in r {
        for i in 0..9 {
            if f >> i & 1 == 0 {
                continue;
            }
            let (a, d) = op(s, i);
            let h = f ^ (1 << i);
            for j in 0..9 {
                if h >> j & 1 != 0 {
                    continue;
                }
                let (b, e) = op(a, if j == 8 { 8 } else { j ^ 4 });
                *out.entry((b, h | (1 << j))).or_default() +=
                    x * d * e * sgn(f, i) * sgn(h, j) * if j == 8 { 1 } else { 2 };
            }
        }
    }
    out.retain(|_, x| *x != 0);
    out
}
fn residual(r: &Row, roots: &[i64]) -> Row {
    let mut z = r.clone();
    for &t in roots {
        let mut d = lc(&z);
        for (&i, &x) in &z {
            *d.entry(i).or_default() -= t * x;
        }
        d.retain(|_, x| *x != 0);
        z = d;
    }
    z
}

fn orbit(w: W) -> i64 {
    let mut d = 1;
    for i in 0..4 {
        d *= if w[i] == 0 { 1 } else { 2 };
    }
    let mut g = 1;
    for i in 0..4 {
        g *= 1 + (0..i).filter(|&j| w[j] == w[i]).count() as i64;
    }
    d * 24 / g
}

type Sparse = M<usize, i64>;
fn insert(piv: &mut M<usize, Sparse>, mut col: Sparse, v: &mut usize) -> bool {
    col.retain(|_, x| *x != 0);
    while let Some((&i, &x)) = col.first_key_value() {
        if let Some(y) = piv.get(&i) {
            *v += y.len();
            assert!(*v < 200000000);
            for (&j, &t) in y {
                let u = col.entry(j).or_default();
                *u = (*u - x * t) % P;
                if *u == 0 {
                    col.remove(&j);
                }
            }
        } else {
            let a = inv(x);
            for t in col.values_mut() {
                *t = *t * a % P;
            }
            piv.insert(i, col);
            return true;
        }
    }
    false
}
fn up(x: &Row) -> Row {
    let mut out = Row::new();
    for (&(a, f), &v) in x {
        for i in 0..9 {
            if f >> i & 1 == 0 {
                let (b, c) = op(a, if i == 8 { 8 } else { i ^ 4 });
                if c != 0 {
                    let t = out.entry((b, f | (1 << i))).or_default();
                    *t = (*t + v * c * sgn(f, i) * if i == 8 { 1 } else { 2 }) % P;
                }
            }
        }
    }
    out.retain(|_, x| *x != 0);
    out
}
fn main() {
    let mut pool = M::<W, Vec<(u32, u32, Vec<Row>)>>::new();
    for ch in 0..=4 {
        let roots: Vec<_> = (0..ch).map(|j| ((ch - j) * (10 - ch - j)) as i64).collect();
        let mut piv = M::new();
        let mut visits = 0;
        for f in 0u32..512 {
            if f.count_ones() != ch {
                continue;
            }
            for a in 0..16 {
                let v = residual(&Row::from([((a, f), 1)]), &roots);
                if !insert(
                    &mut piv,
                    v.iter()
                        .map(|(&(a, f), &x)| ((a * 512 + f) as usize, x % P))
                        .collect(),
                    &mut visits,
                ) {
                    continue;
                }
                let mut chain = vec![v];
                for _ in ch..4 {
                    chain.push(up(chain.last().unwrap()));
                }
                for b in 0..16 {
                    let w = plus(wt(b), plus(wt(a), weight(f, axis)));
                    if dom(w) {
                        pool.entry(w).or_default().push((b, ch, chain.clone()));
                    }
                }
            }
        }
        assert_eq!(piv.len(), [16, 128, 432, 768, 672][ch as usize]);
    }
    let mut support = 0;
    let mut space = vec![];
    let mut bank = vec![vec![]; 5];
    for l in include_str!("ten_f_bank.log").lines().chain(["support 0"]) {
        let mut words = l.split_whitespace();
        match words.next().unwrap() {
            "support" => {
                if support == 31 {
                    for mask in [11, 7] {
                        let mut keep = bank.clone();
                        for i in 0..5 {
                            if mask >> i & 1 == 0 {
                                keep[i].clear();
                            }
                        }
                        run(mask, &space, &keep, &pool);
                    }
                }
                support = words.next().unwrap().parse::<usize>().unwrap();
                space.clear();
                bank = vec![vec![]; 5];
            }
            "space" => {
                let i = words.next().unwrap().parse::<usize>().unwrap();
                assert_eq!(i, space.len());
                space.push(words.next().unwrap().parse::<u32>().unwrap());
            }
            "u" => {
                let ch = words.next().unwrap().parse::<usize>().unwrap();
                let mut r = vec![];
                while let Some(k) = words.next() {
                    let i = k.parse::<usize>().unwrap();
                    let x = words.next().unwrap().parse::<i64>().unwrap();
                    r.push((i, x));
                }
                bank[ch].push(r);
            }
            _ => {}
        }
    }
}
fn run(
    s: usize,
    space: &[u32],
    bank: &[Vec<Vec<(usize, i64)>>],
    pool: &M<W, Vec<(u32, u32, Vec<Row>)>>,
) {
    let mut sum = 0;
    let mut dim = 0;
    for (&w, letters) in pool.iter().rev() {
        let mut cols = vec![];
        let mut visits = 0;
        for (b, ch, chain) in letters {
            for coeff in &bank[*ch as usize] {
                let mut col = Sparse::new();
                for &(ix, val) in coeff {
                    for (&(a, f), &x) in &chain[(space[ix] - ch) as usize] {
                        let key = (((ix * 512 + f as usize) * 16 + a.min(*b) as usize) * 16
                            + a.max(*b) as usize);
                        let t = col.entry(key).or_default();
                        *t = (*t + val * x) % P;
                    }
                }
                cols.push(col);
            }
        }
        cols.sort_by_key(|c| c.len());
        let n = cols.len();
        let mut piv = M::new();
        let mut freq = M::<usize, usize>::new();
        for x in &cols {
            for i in x.keys() {
                *freq.entry(*i).or_default() += 1
            }
        }
        let mut order: Vec<_> = freq.keys().copied().collect();
        order.sort_by_key(|i| freq[i]);
        for (ix, i) in order.iter().enumerate() {
            freq.insert(*i, ix);
        }
        let cols: Vec<Sparse> = cols
            .into_iter()
            .map(|x| x.into_iter().map(|(i, v)| (freq[&i], v)).collect())
            .collect();
        let mut qs = M::<usize, Vec<Sparse>>::new();
        for col in cols {
            if let Some((&i, _)) = col.first_key_value() {
                qs.entry(i).or_default().push(col)
            }
        }
        while let Some((i, mut lines)) = qs.pop_first() {
            let a = lines
                .iter()
                .enumerate()
                .min_by_key(|(_, x)| x.len())
                .unwrap()
                .0;
            let mut y = lines.swap_remove(a);
            let d = inv(y[&i]);
            for x in y.values_mut() {
                *x = *x * d % P;
            }
            for mut col in lines {
                let x = col[&i];
                visits += y.len();
                assert!(visits < 200000000);
                for (&j, &v) in &y {
                    let t = col.entry(j).or_default();
                    *t = (*t - x * v) % P;
                    if *t == 0 {
                        col.remove(&j);
                    }
                }
                if let Some((&j, _)) = col.first_key_value() {
                    assert!(j > i);
                    qs.entry(j).or_default().push(col);
                }
            }
            piv.insert(i, y);
        }
        let r = n - piv.len();
        let orbit = orbit(w);
        println!("s{s} {w:?} n {n} null {r} orbit {orbit} visits {visits}");
        sum += r as i64 * orbit;
        dim += n as i64 * orbit;
    }
    let full = bank
        .iter()
        .zip([16, 128, 432, 768, 672])
        .map(|(x, y)| 16 * x.len() as i64 * y)
        .sum::<i64>();
    assert_eq!(dim, full);
    println!("bound {s}: pairs {sum} of {full}");
}
