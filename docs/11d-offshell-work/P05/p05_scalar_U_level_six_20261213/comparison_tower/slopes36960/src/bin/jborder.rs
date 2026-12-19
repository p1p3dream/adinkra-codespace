use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::Zero;
use std::collections::BTreeMap as Map;
type Row = Map<usize, BigInt>;
type W = [usize; 5];
fn parse(s: &str) -> Row {
    let mut row = Row::new();
    for entry in s
        .trim_matches(['{', '}'])
        .split(", ")
        .filter(|e| !e.is_empty())
    {
        let (i, y) = entry.split_once(": ").unwrap();
        assert!(row.insert(i.parse().unwrap(), y.parse().unwrap()).is_none());
    }
    row
}
fn ints(s: &str) -> Vec<usize> {
    s.split(|c: char| !c.is_ascii_digit())
        .filter(|k| !k.is_empty())
        .map(|k| k.parse().unwrap())
        .collect()
}
#[derive(Default)]
struct Bank {
    rows: [Vec<Row>; 12],
    raw: [Vec<[Row; 2]>; 2],
    n: usize,
    d: Vec<usize>,
}
fn load() -> Map<W, Bank> {
    let mut m = Map::<W, Bank>::new();
    for line in std::fs::read_to_string("jlow.log").unwrap().lines() {
        if !(line.starts_with("pencil ")
            || line.starts_with("row ")
            || line.starts_with("deficits "))
        {
            continue;
        }
        let (a, s) = line.split_once("] ").unwrap();
        let w = ints(a).try_into().unwrap();
        let b = m.entry(w).or_default();
        if line.starts_with("row ") {
            let (i, r) = s.split_once(' ').unwrap();
            b.rows[i.parse::<usize>().unwrap()].push(parse(r))
        } else if line.starts_with("pencil ") {
            let (k, r) = s.split_once(" [").unwrap();
            let (x, y) = r.strip_suffix(']').unwrap().split_once("}, {").unwrap();
            b.raw[(ints(k)[0] - 8) / 2].push([parse(x), parse(y)])
        } else {
            let d = ints(s);
            assert_eq!(d.len(), 14);
            assert!(b.d.is_empty());
            b.n = d[0];
            b.d = d[1..13].to_vec();
            assert!(d[13] < 15000000)
        }
    }
    assert_eq!(m.len(), 19);
    m
}
const P: i64 = 2147483647;
fn rank(a: &[Vec<BigInt>], meter: &mut usize) -> usize {
    let mut p: Vec<Vec<i64>> = vec![vec![]; a[0].len()];
    for row in a.iter().rev() {
        let mut x: Vec<_> = row
            .iter()
            .map(|v| i64::try_from(v.mod_floor(&P.into())).unwrap())
            .collect();
        for j in (0..x.len()).rev() {
            if x[j] == 0 {
                continue;
            }
            if p[j].is_empty() {
                p[j] = x;
                break;
            }
            *meter += j + 1;
            assert!(*meter < 15000000);
            let l = x[j];
            for i in 0..=j {
                x[i] = (p[j][j] * x[i] - l * p[j][i]).rem_euclid(P);
            }
        }
    }
    p.iter().filter(|x| !x.is_empty()).count()
}
fn main() {
    let mut meter = 0;
    let b = load().remove(&[4, 2, 0, 0, 0]).unwrap();
    let get = |key: &'static str| {
        include_str!("../../../jlink.log")
            .lines()
            .filter_map(move |s| s.strip_prefix(&format!("{key} [4, 2, 0, 0, 0] ")))
    };
    let slots = ints(get("piv").next().unwrap());
    assert_eq!(slots.len(), 28);
    let dense = |x: &Row, ii: &[usize]| {
        ii.iter()
            .map(|i| x.get(i).cloned().unwrap_or_default())
            .collect::<Vec<BigInt>>()
    };
    let cols: Vec<_> = (0..28).collect();
    let mut cs = vec![];
    let mut ds = vec![];
    for line in get("pair") {
        let (c, d) = line.trim_matches(['[', ']']).split_once("}, {").unwrap();
        cs.push(dense(&parse(c), &cols));
        ds.push(dense(&parse(d), &cols));
    }
    let mut idx = vec![];
    for i in 0..28 {
        idx.push(i);
        let test: Vec<Vec<BigInt>> = cs
            .iter()
            .map(|r| idx.iter().map(|&i| r[i].clone()).collect())
            .collect();
        if rank(&test, &mut meter) < idx.len() {
            idx.pop();
        }
        if idx.len() == 2 {
            break;
        }
    }
    assert_eq!(idx.len(), 2);
    let form = |x: i64, y: i64| {
        let mut a = vec![];
        for [u, v] in &b.raw[0] {
            let mut r = dense(u, &slots);
            for (s, t) in r.iter_mut().zip(dense(v, &slots)) {
                *s = &*s * x + t * y
            }
            r.resize(30, BigInt::zero());
            a.push(r)
        }
        for (c, d) in cs.iter().zip(&ds) {
            let mut r = d.clone();
            r.extend(idx.iter().map(|&i| c[i].clone()));
            a.push(r)
        }
        a
    };
    let m = form(1, 63);
    let mut h = m.clone();
    let mut piv = vec![];
    for j in 0..30 {
        let k = piv.len();
        let Some(i) = (k..h.len())
            .filter(|&i| !h[i][j].is_zero())
            .min_by_key(|&i| h[i][j].bits())
        else {
            continue;
        };
        h.swap(i, k);
        for i in 0..h.len() {
            if i == k || h[i][j].is_zero() {
                continue;
            }
            let (x, y) = (h[k][j].clone(), h[i][j].clone());
            for c in 0..30 {
                h[i][c] = &h[i][c] * &x - &h[k][c] * &y;
            }
            meter += 30;
            assert!(meter < 15000000);
            let g = h[i].iter().fold(BigInt::zero(), |a, b| a.gcd(b));
            if !g.is_zero() {
                for v in &mut h[i] {
                    *v /= &g;
                }
            }
        }
        piv.push(j);
    }
    let l = (0..30).find(|q| !piv.contains(q)).unwrap();
    let mut z = vec![BigInt::zero(); 30];
    z[l] = 1.into();
    for (i, &j) in piv.iter().enumerate() {
        let g = z[l].clone();
        for t in &mut z {
            *t *= &h[i][j];
        }
        z[j] = -&h[i][l] * g;
        let d = z.iter().fold(BigInt::zero(), |a, x| a.gcd(x));
        for t in &mut z {
            *t /= &d
        }
    }
    let dot = |r: &[BigInt]| r.iter().zip(&z).map(|(x, y)| x * y).sum::<BigInt>();
    assert!(m.iter().all(|r| dot(r).is_zero()));
    let mut border = m.clone();
    for (i, r) in border.iter_mut().enumerate() {
        r[l] = if i < b.raw[0].len() {
            dot(&dense(&b.raw[0][i][1], &slots))
        } else {
            BigInt::zero()
        }
    }
    let ranks = [
        rank(&form(2063815453, 1), &mut meter),
        rank(&m, &mut meter),
        rank(&border, &mut meter),
    ];
    println!(
        "C cols {idx:?} rows {} exact {} modular {ranks:?} replace {l} z {z:?} costs {meter}",
        m.len(),
        piv.len()
    );
    assert_eq!(ranks, [30, 29, 30]);
    assert_eq!(piv.len(), 29);
}
