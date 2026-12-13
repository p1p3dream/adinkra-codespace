use std::{collections::BTreeMap, env, fs};
type Row = BTreeMap<u32, i32>;
fn labels(k: u32) -> [u32; 4] {
    assert!(k < 1 << 20);
    [k >> 15, (k >> 10) & 31, (k >> 5) & 31, k & 31]
}
fn grade(k: u32) -> usize {
    let x = labels(k);
    assert!(x.windows(2).all(|a| a[0] <= a[1]));
    x.iter().filter(|&&a| a >= 16).count()
}
fn pack(mut a: [u32; 4]) -> u32 {
    a.sort();
    a.into_iter().fold(0, |s, x| 32 * s + x)
}
fn add(r: &mut Row, k: u32, c: i32) {
    let x = r.entry(k).or_default();
    *x += c;
    if *x == 0 {
        r.remove(&k);
    }
}
fn submon(out: &mut Row, tab: &BTreeMap<u32, Row>, k: u32, c: i32) {
    if let Some(r) = tab.get(&k) {
        for (&j, &x) in r {
            if j != k {
                add(out, j, -c * x)
            }
        }
    } else {
        add(out, k, c)
    }
}
fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3);
    let s = fs::read_to_string(&args[1]).unwrap();
    let mut lines = s.lines();
    assert_eq!(
        lines.next().unwrap(),
        "pivot_packed\tprimitive_relation_packed_index:coefficient"
    );
    let mut tab = BTreeMap::new();
    let mut count = [0; 5];
    let mut terms = 0;
    let mut max = 0;
    let mut prev = None;
    for line in lines {
        let (k, r) = line.split_once('\t').unwrap();
        let k = k.parse::<u32>().unwrap();
        assert!(prev.is_none_or(|j| j < k));
        prev = Some(k);
        let mut row = Row::new();
        for x in r.split_whitespace() {
            let (j, v) = x.split_once(':').unwrap();
            let (j, v) = (j.parse::<u32>().unwrap(), v.parse::<i32>().unwrap());
            assert!(v != 0 && grade(j) == grade(k));
            assert!(row.insert(j, v).is_none());
            max = max.max(v.abs());
            terms += 1;
        }
        assert_eq!(row.first_key_value(), Some((&k, &1)));
        count[grade(k)] += 1;
        assert!(tab.insert(k, row).is_none());
    }
    for (&k, r) in &tab {
        assert!(r.keys().all(|j| *j == k || !tab.contains_key(j)))
    }
    // Graded Sym^4 minus the vector-quadratic multiples plus F2 in internal degree four.
    // F2 = shifted vector and bivector, with two quadratic degrees already consumed.
    let sym2 = [136, 256, 136];
    let rel2 = [1, 9, 1];
    let syz4 = [0, 10, 46, 10, 0];
    let expected: [usize; 5] = std::array::from_fn(|r| {
        (0..3)
            .filter(|&i| i <= r && r - i < 3)
            .map(|i| sym2[i] * rel2[r - i])
            .sum::<usize>()
            - syz4[r]
    });
    assert_eq!(count, expected);
    let mut raw = [0; 5];
    for a in 0..32 {
        for b in a..32 {
            for c in b..32 {
                for d in c..32 {
                    raw[grade(pack([a, b, c, d]))] += 1
                }
            }
        }
    }
    let standard: [usize; 5] = std::array::from_fn(|i| raw[i] - count[i]);
    let f = fs::read(&args[2]).unwrap();
    assert_eq!(&f[..8], b"SQPGATE1");
    let entry = |i: usize, a: usize, b: usize| {
        let z = 72 + 2 * (1024 * i + 32 * (31 - a) + b);
        let x = i16::from_le_bytes(f[z..z + 2].try_into().unwrap()) as i32;
        if (a & 21).count_ones() % 2 == 0 {
            x
        } else {
            -x
        }
    };
    let mut checked = 0;
    let mut mutated = 0;
    let mut q_degrees = [0; 3];
    for i in 0..11 {
        let mut q = Vec::new();
        for a in 0..32 {
            for b in a..32 {
                let n = entry(i, a, b) + if a == b { 0 } else { entry(i, b, a) };
                if n != 0 {
                    q.push((a as u32, b as u32, n))
                }
            }
        }
        assert!(!q.is_empty());
        let cov = |a, b| usize::from(a >= 16) + usize::from(b >= 16);
        let r = cov(q[0].0, q[0].1);
        assert!(q.iter().all(|&(a, b, _)| cov(a, b) == r));
        q_degrees[r] += 1;
        for (x, y) in [(0, 0), (7, 21), (31, 31)] {
            let mut out = Row::new();
            for &(a, b, c) in &q {
                submon(&mut out, &tab, pack([a, b, x, y]), c)
            }
            assert!(out.is_empty());
            checked += 1;
            // Reverse one signed monomial; use a nonzero standard image if available.
            for &(a, b, c) in &q {
                submon(&mut out, &tab, pack([a, b, x, y]), -2 * c);
                if !out.is_empty() {
                    mutated += 1;
                    break;
                }
            }
        }
    }
    assert_eq!(q_degrees, rel2);
    assert_eq!(checked, 33);
    assert_eq!(mutated, 33);
    println!("raw={raw:?} pivot={count:?} standard={standard:?} tuples={terms} max={max} signed_controls={checked} rejected_sign_mutations={mutated}");
}
