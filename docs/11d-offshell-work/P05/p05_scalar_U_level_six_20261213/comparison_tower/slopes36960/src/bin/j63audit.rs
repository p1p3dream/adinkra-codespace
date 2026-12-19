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
fn main() {
    let b = load().remove(&[3; 5]).unwrap();
    let slots = [0, 1, 4, 5, 8, 14, 15, 17, 18];
    let col = |a: &Row| {
        slots
            .iter()
            .enumerate()
            .filter_map(|(i, j)| a.get(j).map(|v| (i, v.clone())))
            .collect::<Row>()
    };
    let mut z = vec![];
    for [u, v] in &b.raw[0] {
        let mut t = col(u);
        for (i, x) in col(v) {
            *t.entry(i).or_default() += x * 63;
        }
        norm(&mut t);
        z.push(t);
    }
    let mut cost = 0;
    let mut h = Hull::default();
    assert_eq!(h.add(&z, &mut cost), 8);
    let l = (0..9).find(|j| !h.0.contains_key(j)).unwrap();
    let mut x = Row::from([(l, BigInt::from(1))]);
    for (&i, r) in &h.0 {
        let y: BigInt = r.iter().filter_map(|(j, a)| x.get(j).map(|b| a * b)).sum();
        for t in x.values_mut() {
            *t *= &r[&i]
        }
        x.insert(i, -y);
        norm(&mut x)
    }
    let dot = |r: &Row| {
        r.iter()
            .filter_map(|(j, a)| x.get(j).map(|b| a * b))
            .sum::<BigInt>()
    };
    assert!(z.iter().all(|r| dot(r).is_zero()));
    let g: Vec<_> = b.rows[0].iter().map(|v| dot(&col(v))).collect();
    assert!(g.iter().any(|v| !v.is_zero()));
    let mut flipped = 0;
    for [u, v] in &b.raw[0] {
        let (a, c) = (dot(&col(u)), dot(&col(v)) * 63);
        assert_eq!(&a + &c, BigInt::zero());
        if a != c {
            flipped += 1
        }
    }
    assert!(flipped > 0);
    println!("33333 ordered section {slots:?} witness {x:?} G {g:?} rank 8/9 rows {} sign mutations {flipped} cost {cost}",z.len());
}
