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
    let mut cost = 0;
    for (w, b) in load() {
        let p = format!("piv {w:?} ");
        let slots = ints(
            include_str!("../../../jlink.log")
                .lines()
                .find_map(|s| s.strip_prefix(&p))
                .unwrap(),
        );
        let n = slots.len();
        let a = |t: i64| {
            b.raw[0]
                .iter()
                .map(|[x, y]| {
                    slots
                        .iter()
                        .map(|i| {
                            x.get(i).cloned().unwrap_or_default()
                                + y.get(i).cloned().unwrap_or_default() * t
                        })
                        .collect::<Vec<BigInt>>()
                })
                .collect::<Vec<_>>()
        };
        let k = n - b.d[0];
        let mut test = vec![];
        for t in [1, 63] {
            test.push(n - rank(&a(t), &mut cost));
        }
        println!("line {w:?} n {n} base {k} remaining {test:?} cost {cost}");
    }
}
