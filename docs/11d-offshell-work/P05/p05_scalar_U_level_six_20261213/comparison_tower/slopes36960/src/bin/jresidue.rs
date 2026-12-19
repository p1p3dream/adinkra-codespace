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
    let mut cost = 0;
    let log = include_str!("../../../jlink.log");
    for (w, b) in load() {
        let p = |key: &str| format!("{key} {w:?} ");
        let pref = p("piv");
        let slots = ints(log.lines().find_map(|l| l.strip_prefix(&pref)).unwrap());
        let n = slots.len();
        let col = |r: &Row| {
            slots
                .iter()
                .enumerate()
                .filter_map(|(i, k)| r.get(k).map(|x| (i, x.clone())))
                .collect::<Row>()
        };
        let proj = |i: usize| b.rows[i].iter().map(&col).collect::<Vec<Row>>();
        let g = proj(0);
        let mut ct = Hull::default();
        ct.add(&g, &mut cost);
        ct.add(&proj(8), &mut cost);
        assert_eq!(ct.0.len(), n);
        let _five = log
            .lines()
            .filter_map(|l| l.strip_prefix(&p("five")).map(parse))
            .collect::<Vec<_>>();
        let d = horizontal(
            log.lines()
                .filter_map(|l| {
                    l.strip_prefix(&p("pair")).map(|s| {
                        let (x, y) = s.trim_matches(['[', ']']).split_once("}, {").unwrap();
                        let mut r = parse(y);
                        r.extend(shift(&parse(x), n));
                        r
                    })
                })
                .collect(),
            &mut cost,
        );
        let u = horizontal(
            b.raw[0]
                .iter()
                .map(|[x, y]| {
                    let mut v = col(x);
                    v.extend(shift(&col(y), n));
                    v
                })
                .collect(),
            &mut cost,
        );
        if ![
            [1; 5],
            [2, 2, 0, 0, 0],
            [4, 0, 0, 0, 0],
            [4, 2, 0, 0, 0],
            [6, 2, 0, 0, 0],
        ]
        .contains(&w)
        {
            continue;
        }
        let mut h = d;
        let mut t = Hull::default();
        let mut uu = u;
        loop {
            let prior = t.0.len();
            extend(&mut h, &mut t, n, &mut cost);
            extend(&mut uu, &mut t, n, &mut cost);
            if prior == t.0.len() {
                break;
            }
        }
        let mut pairs = vec![];
        for [x, y] in &b.raw[0] {
            pairs.push((col(x), col(y)))
        }
        let prime = 2147483647i64;
        for f in [2063815453i64, 2113396605] {
            let mut imposed = t.clone();
            let mut deficits = vec![];
            loop {
                let mut ev = Map::<usize, Vec<i64>>::new();
                let mut eqs = vec![];
                for v in imposed.0.values() {
                    eqs.push((v.clone(), Row::new()));
                }
                eqs.extend(pairs.clone());
                let mut extra = Hull::default();
                for (x, y) in eqs {
                    let mut m = x.clone();
                    for v in m.values_mut() {
                        *v *= f
                    }
                    for (&i, v) in &y {
                        *m.entry(i).or_default() += v
                    }
                    m.retain(|_, v| !v.is_zero());
                    for v in m.values_mut() {
                        *v = v.mod_floor(&BigInt::from(prime));
                    }
                    let mut a = vec![0i64; n];
                    for (i, v) in m {
                        a[i] = i64::try_from(v).unwrap()
                    }
                    for j in 0..n {
                        if a[j] == 0 {
                            continue;
                        }
                        if let Some(b) = ev.get(&j) {
                            let (x, y) = (a[j], b[j]);
                            cost += n - j;
                            assert!(cost < 15000000);
                            for k in j..n {
                                a[k] = (a[k] * y - b[k] * x).rem_euclid(prime);
                            }
                        } else {
                            ev.insert(j, a);
                            break;
                        }
                    }
                    if f == 2113396605 {
                        let mut z = shift(&x, n);
                        for (&i, v) in &y {
                            *z.entry(i + n).or_default() += v * 63
                        }
                        z.extend(y);
                        extra.insert(z, &mut cost);
                    }
                }
                let r = ev.len();
                deficits.push(n - r);
                if r == n || f != 2113396605 {
                    break;
                }
                assert_eq!(63 * f % prime, 1);
                let prior = imposed.0.len();
                for (_, v) in extra.0.range(..n) {
                    imposed.insert(v.clone(), &mut cost);
                }
                if prior == imposed.0.len() {
                    break;
                }
            }
            println!("{w:?} n {n} f {f} missing {deficits:?} cost {cost}");
        }
    }
}
