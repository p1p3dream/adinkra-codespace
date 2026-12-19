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
    let mut cost = 0;
    for (w, b) in load() {
        let expected = include_str!("../../../j10240.log")
            .lines()
            .filter(|l| l.starts_with(&format!("case {w:?} ")))
            .map(ints)
            .last()
            .unwrap()[7];
        if expected == 0 {
            continue;
        }
        let mut rows: Vec<Row> = b.raw[1]
            .iter()
            .map(|[x, y]| {
                let mut r = x.clone();
                for v in r.values_mut() {
                    *v *= 26
                }
                for (&k, x) in y {
                    *r.entry(k).or_default() -= 75 * x
                }
                r
            })
            .collect();
        rows.sort_by_key(|x| x.len());
        let mut h = Hull::default();
        for v in rows {
            h.insert(v, &mut cost);
        }
        let ch: Vec<_> = include_str!("../../../g_char.txt")
            .lines()
            .map(ints)
            .find(|v| v[..5] == w)
            .unwrap();
        let gauge = ch[7] - ch[8] - ch[5];
        let s = b.n - h.0.len() - gauge;
        let mut t = h.clone();
        let g = t.add(&b.rows[0], &mut cost);
        assert_eq!((s, g), (expected, expected));
        for v in h.0.values() {
            println!("keep {w:?} {v:?}");
        }
        let mut more = vec![];
        for i in [6, 9, 11, 8] {
            let mut t = h.clone();
            if i == 8 {
                let n = b.n;
                for (&j, v) in &h.0 {
                    t.0.insert(j + n, v.iter().map(|(&k, x)| (k + n, x.clone())).collect());
                }
                let mut v: Vec<Row> = b.raw[0]
                    .iter()
                    .map(|[x, y]| {
                        let mut r = x.clone();
                        r.extend(y.iter().map(|(&k, z)| (k + n, z.clone())));
                        r
                    })
                    .collect();
                v.sort_by_key(|r| r.len());
                for r in v {
                    t.insert(r, &mut cost);
                    if t.0.range(..n).count() == b.n - gauge {
                        break;
                    }
                }
            } else {
                t.add(&b.rows[i], &mut cost);
            }
            more.push(t.add(&b.rows[0], &mut cost));
        }
        println!("special {w:?} n {} gauge {gauge} rank {} remaining {s} G {g} extras {more:?} cost {cost}",b.n,h.0.len());
    }
}
