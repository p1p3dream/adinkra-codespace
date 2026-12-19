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
fn norm(a: &mut Row) {
    a.retain(|_, v| !v.is_zero());
    if a.is_empty() {
        return;
    }
    let d = a.values().fold(BigInt::zero(), |g, v| g.gcd(v));
    for v in a.values_mut() {
        *v /= &d;
    }
}
#[derive(Default, Clone)]
struct Hull(Map<usize, Row>);
impl Hull {
    fn insert(&mut self, mut a: Row, cost: &mut usize) -> bool {
        norm(&mut a);
        while let Some((&j, x)) = a.last_key_value() {
            let Some(b) = self.0.get(&j) else {
                self.0.insert(j, a);
                return true;
            };
            *cost += b.len();
            assert!(*cost < 15000000);
            let l = x.clone();
            for v in a.values_mut() {
                *v *= &b[&j]
            }
            for (&i, y) in b {
                *a.entry(i).or_default() -= y * &l
            }
            norm(&mut a)
        }
        false
    }
    fn add(&mut self, rs: &[Row], cost: &mut usize) -> usize {
        rs.iter()
            .rev()
            .filter(|v| self.insert((*v).clone(), cost))
            .count()
    }
}
fn shift(a: &Row, n: usize) -> Row {
    a.iter().map(|(&i, x)| (i + n, x.clone())).collect()
}
fn extend(h: &mut Hull, t: &mut Hull, n: usize, c: &mut usize) {
    for r in t.0.values() {
        h.insert(r.clone(), c);
        h.insert(shift(r, n), c);
    }
    for v in h.0.range(..n).map(|(_, v)| v) {
        t.insert(v.clone(), c);
    }
}
fn horizontal(mut rr: Vec<Row>, c: &mut usize) -> Hull {
    rr.sort_by_key(|v| v.len());
    let mut h = Hull::default();
    for v in rr {
        h.insert(v, c);
    }
    h
}
fn main() {
    let mut total = 0;
    for (w, b) in load() {
        let mut cost = 0;
        let p = format!("piv {w:?} ");
        let slots = ints(
            include_str!("../../../jlink.log")
                .lines()
                .find_map(|s| s.strip_prefix(&p))
                .unwrap(),
        );
        let n = slots.len();
        let k = n - b.d[0];
        let col = |v: &Row| {
            slots
                .iter()
                .enumerate()
                .filter_map(|(i, j)| v.get(j).map(|x| (i, x.clone())))
                .collect::<Row>()
        };
        let mut u = Hull::default();
        u.add(&b.rows[8].iter().map(&col).collect::<Vec<_>>(), &mut cost);
        assert_eq!(u.0.len(), k);
        let mut h = horizontal(
            b.raw[0]
                .iter()
                .map(|[x, y]| {
                    let mut v = col(y);
                    v.extend(shift(&col(x), n));
                    v
                })
                .collect(),
            &mut cost,
        );
        let mut a = Hull::default();
        let mut dims = vec![];
        loop {
            let old = a.0.len();
            extend(&mut h, &mut a, n, &mut cost);
            dims.push(a.0.len());
            if old == a.0.len() {
                break;
            }
        }
        let d = a.0.len();
        let mut b0 = u.clone();
        let loss = b0.add(&a.0.values().cloned().collect::<Vec<_>>(), &mut cost);
        assert_eq!(h.0.len(), d + k + loss);
        total += cost;
        println!("norm {w:?} n {n} k {k} d {d} loss {loss} lower {} filtration {dims:?} cost {cost} total {total}",n-k-loss);
    }
}
