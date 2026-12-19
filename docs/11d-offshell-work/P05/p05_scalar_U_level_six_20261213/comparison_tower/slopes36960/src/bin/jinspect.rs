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
    let banks = load();
    let mut cost = 0;
    let args: Vec<_> = std::env::args().collect();
    if args.len() == 1 {
        let mut hits = 0;
        let mut mutated = 0;
        for (w, b) in &banks {
            for (j, r) in b.rows.iter().enumerate() {
                assert!(r.iter().all(|a| a.keys().all(|&k| k < b.n)));
                let mut t = Hull::default();
                assert_eq!(t.add(r, &mut cost), r.len());
                if j == 0 {
                    assert_eq!(b.d[j], r.len());
                    continue;
                }
                assert_eq!(t.add(&b.rows[0], &mut cost), b.d[j]);
                hits += 1;
                if b.d[j] == 0 && b.n > r.len() {
                    let k = (0..b.n).find(|k| !t.0.contains_key(k)).unwrap();
                    let mut v = b.rows[0][0].clone();
                    *v.entry(k).or_default() += 1;
                    assert!(t.insert(v, &mut cost));
                    mutated += 1;
                }
            }
        }
        println!("reverse integer audit {hits} deficits; {mutated} planted out-of-span perturbations rejected; cost {cost}");
        return;
    }
    let j = args[1].parse::<usize>().unwrap();
    assert!(j <= 1);
    for (w, b) in banks {
        let mut ps = Vec::<Row>::new();
        for [x, y] in &b.raw[j] {
            let mut v = x.clone();
            v.extend(y.iter().map(|(&k, y)| (k + b.n, y.clone())));
            ps.push(v);
        }
        ps.sort_by_key(|v| std::cmp::Reverse(v.len()));
        let mut h = Hull::default();
        let mut rounds = 0;
        for r in ps.iter().rev() {
            h.insert(r.clone(), &mut cost);
        }
        loop {
            let mut test = h.clone();
            let d = test.add(&b.rows[0], &mut cost);
            let pure = h.0.range(..b.n).count();
            println!("case {w:?} step {rounds} pure {pure} gap {d} cost {cost}");
            if d == 0 {
                break;
            }
            let shifted: Vec<Row> =
                h.0.range(..b.n)
                    .map(|(_, v)| v.iter().map(|(&k, y)| (k + b.n, y.clone())).collect())
                    .collect();
            if h.add(&shifted, &mut cost) == 0 {
                break;
            }
            rounds += 1;
        }
    }
}
