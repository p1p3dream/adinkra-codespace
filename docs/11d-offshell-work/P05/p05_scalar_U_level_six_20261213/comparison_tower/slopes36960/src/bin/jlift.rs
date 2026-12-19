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
fn shift(r: &Row, n: usize) -> Row {
    r.iter().map(|(&i, v)| (n + i, v.clone())).collect()
}
fn main() {
    let mut cost = 0;
    for (w, b) in load() {
        let n = b.n;
        if b.d[10] > 0 {
            assert!(w == [4, 4, 4, 0, 0] || w == [6, 2, 2, 2, 0]);
            continue;
        }
        let mut ps: Vec<_> = b.raw[1]
            .iter()
            .map(|[x, y]| {
                let mut r = shift(x, n);
                r.extend(y.clone());
                r
            })
            .collect();
        ps.sort_by_key(|a| a.len());
        let mut h = Hull::default();
        let mut i = 0;
        let mut r = 0;
        for row in ps {
            if h.insert(row, &mut cost) {
                if h.0.len() - h.0.range(..n).count() == b.rows[10].len() {
                    let mut aux = h.clone();
                    let misses = aux.add(
                        &b.rows[0].iter().map(|x| shift(x, n)).collect::<Vec<_>>(),
                        &mut cost,
                    );
                    if misses == 0 {
                        break;
                    }
                    i += 1;
                }
            }
        }
        assert_eq!(h.0.len() - h.0.range(..n).count(), b.rows[10].len());
        let mut t = h.clone();
        let gs: Vec<_> = b.rows[0].iter().map(|x| shift(x, n)).collect();
        let d = t.add(&gs, &mut cost);
        let mut lvl = vec![d];
        while *lvl.last().unwrap() != 0 && r < 5 {
            let mut next = Hull::default();
            let mut coeff =
                h.0.values()
                    .filter(|a| a.keys().next_back().unwrap() >= &n)
                    .map(|a| {
                        a.iter()
                            .filter(|(k, _)| **k >= n)
                            .map(|(k, v)| (k - n, v.clone()))
                            .collect::<Row>()
                    })
                    .collect::<Vec<_>>();
            let _ = next.add(&coeff, &mut cost);
            // Build a row multiplier on the right such that its X value cancels the previous Y; retain all constraints on final Y.
            let mut z = h.clone();
            for (_, a) in h.0.range(n..) {
                let mut v = Row::new();
                for (&k, x) in a {
                    if k < n {
                        v.insert(k + n * 2, x.clone());
                    } else {
                        v.insert(k - n, x.clone());
                    }
                }
                z.insert(v, &mut cost);
            }
            let mut hh = Hull::default();
            for (_, a) in z.0.range(..n * 2) {
                hh.insert(a.clone(), &mut cost);
            }
            if hh.0.len() == h.0.len() {
                break;
            }
            h = hh;
            r += 1;
            t = h.clone();
            lvl.push(t.add(&gs, &mut cost));
        }
        println!("slope {w:?} iterations {i} gaps {lvl:?} cost {cost}");
    }
}
