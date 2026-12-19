// Independent audit: use cubic Cartan words to address output, evaluate
// highest functionals by pushing actual input monomials upwards.
use std::collections::{BTreeMap as M, HashMap};
type Triple = [u8; 3];
type Tensor = [u8; 5];
type W = [i8; 5];
type Pair = [i64; 2];
type State = (Triple, u32);
fn plus(mut a: W, b: W) -> W {
    for i in 0..5 {
        a[i] += b[i]
    }
    a
}
fn wt(k: &[u8]) -> W {
    std::array::from_fn(|j| {
        k.iter()
            .map(|i| if i & (1 << j) != 0 { 1 } else { -1 })
            .sum()
    })
}
fn exterior(mut m: u32) -> W {
    let mut w = [0; 5];
    while m != 0 {
        w = plus(w, wt(&[m.trailing_zeros() as u8]));
        m &= m - 1
    }
    w
}
fn raising(i: u8, j: u8) -> Option<u8> {
    if j == 4 {
        (i < 16).then_some(i | 16)
    } else {
        ((i >> j) & 3 == 2).then_some(i ^ (3 << j))
    }
}
fn gcd(x: i64, y: i64) -> i64 {
    if y == 0 {
        x.abs()
    } else {
        gcd(y, x % y)
    }
}
fn words() -> Vec<(W, Vec<u8>)> {
    let mut mon = vec![];
    for a in 0..32 {
        for b in a..32 {
            for c in b..32 {
                let k = [a, b, c];
                if wt(&k)[..3].iter().sum::<i8>() >= 7 {
                    mon.push(k)
                }
            }
        }
    }
    let mut span = M::<Triple, M<Triple, i64>>::new();
    let mut ans = vec![];
    let mut todo = vec![(vec![], M::from([([31; 3], 1i64)]))];
    while let Some((word, col)) = todo.pop() {
        let mut r = col.clone();
        while let Some((&k, &a)) = r.first_key_value() {
            if let Some(q) = span.get(&k) {
                for v in r.values_mut() {
                    *v *= q[&k]
                }
                for (&l, &b) in q {
                    *r.entry(l).or_default() -= a * b
                }
                r.retain(|_, z| *z != 0);
                let g = r.values().copied().fold(0, gcd);
                for v in r.values_mut() {
                    *v /= g
                }
            } else {
                span.insert(k, r);
                ans.push((wt(&k), word.clone()));
                for j in 0..5 {
                    let mut sub = M::new();
                    for &t in &mon {
                        let mut v = 0;
                        for i in 0..3 {
                            if let Some(b) = raising(t[i], j) {
                                let mut l = t;
                                l[i] = b;
                                l.sort();
                                v += col.get(&l).copied().unwrap_or(0);
                            }
                        }
                        if v != 0 {
                            sub.insert(t, v);
                        }
                    }
                    if !sub.is_empty() {
                        let mut p = word.clone();
                        p.push(j);
                        todo.push((p, sub));
                    }
                }
                break;
            }
        }
    }
    println!(
        "first-three grading: {} independent Cartan words in {} symmetric slots",
        ans.len(),
        mon.len()
    );
    ans
}
fn eval(
    k: Tensor,
    w: &[u8],
    bank: &M<Tensor, Pair>,
    memo: &mut HashMap<(Tensor, Vec<u8>), Pair>,
) -> Pair {
    if w.is_empty() {
        return bank.get(&k).copied().unwrap_or_default();
    }
    if let Some(&v) = memo.get(&(k, w.to_vec())) {
        return v;
    }
    let mut out = [0; 2];
    for i in 0..5 {
        if let Some(u) = raising(k[i], *w.last().unwrap()) {
            let mut a = k;
            a[i] = u;
            a[1..].sort();
            let p = eval(a, &w[..w.len() - 1], bank, memo);
            for j in 0..2 {
                out[j] += p[j]
            }
        }
    }
    memo.insert((k, w.to_vec()), out);
    out
}
fn sign(m: u32) -> i64 {
    if m.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn op(m: u32, i: u8) -> Vec<(u32, i64)> {
    let mut y = vec![];
    let a = 1u32 << i;
    let b = 1u32 << (31 - i);
    if m & a != 0 {
        y.push((m ^ a, sign(m & (a - 1))))
    }
    if m & b == 0 {
        y.push((m ^ b, -sign((i & 10) as u32) * sign(m & (b - 1))))
    }
    y
}
fn raise((k, m): State) -> Vec<(State, i64)> {
    let mut y = vec![];
    for i in 0..3 {
        if k[i] < 16 {
            let mut a = k;
            a[i] |= 16;
            a.sort();
            y.push(((a, m), 1));
        }
    }
    for j in 0..16 {
        let a = 1 << j;
        let b = a << 16;
        if m & a != 0 && m & b == 0 {
            let z = m ^ a;
            y.push(((k, z | b), sign(m & (a - 1)) * sign(z & (b - 1))));
        }
    }
    y
}
fn matrix(bad: bool) -> Vec<Vec<Pair>> {
    let mut bank = M::<Tensor, Pair>::new();
    for j in 0..2 {
        for l in std::fs::read_to_string(format!("row4224_{j}.tsv"))
            .unwrap()
            .lines()
        {
            let a = l
                .split_whitespace()
                .map(|x| x.parse::<i64>().unwrap())
                .collect::<Vec<_>>();
            bank.entry(std::array::from_fn(|i| a[i] as u8)).or_default()[j] = a[5];
        }
    }
    let mut masks = vec![];
    let b = (0..32u32)
        .filter(|i| (i & 7).count_ones() >= 2)
        .fold(0u32, |v, j| v | (1 << j));
    masks.push(b);
    for i in 0..32 {
        if (i & 7u32).count_ones() % 3 != 0 {
            for j in 0..i {
                if (j & 7u32).count_ones() % 3 != 0 {
                    masks.push(b ^ (1 << i) ^ (1 << j));
                }
            }
        }
    }
    let words = words();
    let mut out = M::new();
    let mut cols = vec![];
    let mut projections = M::<W, Vec<usize>>::new();
    for (i, (w, _)) in words.iter().enumerate() {
        for &m in &masks {
            if matches!(plus(*w, exterior(m)), [11, 11, 9, 1, 1 | 3]) {
                out.insert((m, i), out.len());
                projections.entry(*w).or_default().push(i);
            }
        }
    }
    for x in projections.values_mut() {
        x.dedup();
    }
    for a in 0..32 {
        for b in a..32 {
            for c in b..32 {
                let k = [a, b, c];
                let w = wt(&k);
                if w[..3].iter().sum::<i8>() < 7 {
                    continue;
                }
                for &m in &masks {
                    match plus(w, exterior(m)) {
                        [11, 11, 9, 1, 1] => {
                            let mut v = vec![((k, m), 1)];
                            if m.count_ones() == 14 && !bad {
                                v.extend(raise((k, m)))
                            }
                            cols.push(v)
                        }
                        [11, 11, 9, 1, 3] if m.count_ones() > 14 => cols.push(vec![((k, m), 1)]),
                        _ => {}
                    }
                }
            }
        }
    }
    println!("pencil {} x {}", out.len(), cols.len());
    assert_eq!((out.len(), cols.len()), (166, 152));
    let mut mat = vec![vec![[0, 0]; cols.len()]; out.len()];
    let mut memo = HashMap::new();
    for (col, v) in cols.into_iter().enumerate() {
        for ((k, m), s) in v {
            for j in 0..32 {
                for (n, t) in op(m, j) {
                    for i in 0..32 {
                        let mut z = [i, j, k[0], k[1], k[2]];
                        z[1..].sort();
                        if let Some(ids) = projections.get(&wt(&z)) {
                            for (h, u) in op(n, i) {
                                for &q in ids {
                                    let Some(&r) = out.get(&(h, q)) else { continue };
                                    let pair = eval(z, &words[q].1, &bank, &mut memo);
                                    for l in 0..2 {
                                        mat[r][col][l] += s * t * u * pair[l];
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    mat
}
// Compress by eliminating constant rows in the reciprocal parameter.
// If original pencil is (B-zA), a dependency against B gives
// a necessary constant equation against A at every z != 0.
const P: i64 = 32003;
fn inv(x: i64) -> i64 {
    let mut a = x;
    let mut v = 1;
    let mut k = P - 2;
    while k != 0 {
        if k % 2 == 1 {
            v = v * a % P
        }
        a = a * a % P;
        k /= 2;
    }
    v
}
fn reduce(a: &mut [Vec<i64>], n: usize) -> Vec<usize> {
    let mut piv = vec![];
    for j in (0..n).rev() {
        let h = piv.len();
        let Some(i) = (h..a.len()).find(|&i| a[i][j] != 0) else {
            continue;
        };
        a.swap(h, i);
        let u = inv(a[h][j]);
        for e in &mut a[h] {
            *e = *e * u % P
        }
        for i in 0..a.len() {
            if i == h {
                continue;
            }
            let b = a[i][j];
            if b == 0 {
                continue;
            }
            for k in 0..a[i].len() {
                a[i][k] = (a[i][k] - b * a[h][k]) % P
            }
        }
        piv.push(j);
    }
    piv
}
fn audit(m: &[Vec<Pair>]) -> usize {
    let mut a = m
        .iter()
        .rev()
        .map(|r| {
            r.iter()
                .map(|v| v[0] % P)
                .chain(r.iter().map(|v| v[1] % P))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut n = 152;
    loop {
        let p = reduce(&mut a, n);
        if p.len() != n {
            return 999;
        }
        let mut constraints = a[n..].iter().map(|r| r[n..].to_vec()).collect::<Vec<_>>();
        let q = reduce(&mut constraints, n);
        print!(" {n}");
        if q.len() == 0 {
            println!();
            return n;
        }
        for r in &mut a[..n] {
            for j in [0, n] {
                for (i, &h) in q.iter().enumerate() {
                    let b = r[j + h];
                    for l in 0..n {
                        r[j + l] = (r[j + l] - b * constraints[i][l]) % P;
                    }
                }
            }
        }
        a.truncate(n);
        for r in &mut a {
            for h in [n, 0] {
                for &i in &q {
                    r.remove(i + h);
                }
            }
        }
        n -= q.len();
    }
}
fn common(mut x: i128, mut y: i128) -> i128 {
    while y != 0 {
        (x, y) = (y, x % y)
    }
    x.abs()
}
fn local(m: &[Vec<Pair>], x: i64, y: i64, k: usize) -> usize {
    let mut b = vec![vec![0i128; 166 * k]; 152 * k];
    for i in 0..152 {
        for j in 0..166 {
            let [a, c] = m[j][i];
            for d in 0..k {
                b[i + d * 152][j + d * 166] = (x * a + y * c) as i128;
                if d + 1 < k {
                    b[i + d * 152][j + (d + 1) * 166] = if x == 0 { a } else { c } as i128
                }
            }
        }
    }
    let mut h = 0;
    for j in 0..166 * k {
        let Some(p) = (h..b.len())
            .filter(|&i| b[i][j] != 0)
            .min_by_key(|&i| b[i][j].abs())
        else {
            continue;
        };
        b.swap(h, p);
        for i in h + 1..b.len() {
            let (a, c) = (b[h][j], b[i][j]);
            if c == 0 {
                continue;
            }
            let g = common(a, c);
            let mut d = 0;
            for l in j..166 * k {
                b[i][l] = b[i][l] * (a / g) - b[h][l] * (c / g);
                d = common(d, b[i][l]);
            }
            if d > 1 {
                for v in &mut b[i][j..] {
                    *v /= d;
                }
            }
        }
        h += 1;
    }
    b.len() - h
}
fn main() {
    let m = matrix(false);
    let mut total = 0;
    for (x, y, k) in [(0, 1, 2), (1, 56, 1), (1, 32, 1), (1, 20, 1), (1, 8, 2)] {
        let r = local(&m, x, y, k);
        println!("({x},{y}) order {k} : {r}");
        total += r;
    }
    assert_eq!(total, 63);
    assert_eq!(audit(&m), total);
    let b = matrix(true);
    assert_ne!(audit(&b), 63);
    println!("omitted raise rejected at base");
}
