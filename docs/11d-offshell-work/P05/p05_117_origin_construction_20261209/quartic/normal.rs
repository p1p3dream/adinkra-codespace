// Exact graded-piece quotient. Column key is four sorted 0-based labels packed in base 32.
use std::{
    collections::BTreeMap,
    env, fs,
    io::{BufWriter, Write},
};
type V = BTreeMap<u32, i128>;
type P = BTreeMap<u32, V>;
fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a
}
fn add(r: &mut V, k: u32, v: i128) {
    let n = r.entry(k).or_default();
    *n += v;
    if *n == 0 {
        r.remove(&k);
    }
}
fn norm(r: &mut V) {
    if r.is_empty() {
        return;
    }
    let mut g = r.values().fold(0, |g, &v| gcd(g, v));
    if *r.first_key_value().unwrap().1 < 0 {
        g = -g;
    }
    if g != 1 {
        for v in r.values_mut() {
            *v /= g
        }
    }
}
fn sub(r: &mut V, u: &V, j: u32) {
    let (a, b) = (r[&j], u[&j]);
    let g = gcd(a, b);
    for x in r.values_mut() {
        *x *= b / g;
    }
    for (k, x) in u {
        add(r, *k, -(a / g) * x);
    }
    norm(r);
}
fn cov(k: u32) -> u32 {
    (0..4).filter(|i| (k >> (5 * i)) & 31 >= 16).count() as u32
}
fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3);
    let f = fs::read(&args[1]).unwrap();
    assert_eq!(&f[0..8], b"SQPGATE1");
    let mut rows = Vec::new();
    for i in 0..11 {
        let mut q = BTreeMap::new();
        for a in 0..32usize {
            for b in 0..32usize {
                let k = 72 + 2 * (1024 * i + 32 * (31 - a) + b);
                let x = i128::from(i16::from_le_bytes([f[k], f[k + 1]]));
                if x != 0 {
                    add(
                        &mut q,
                        (a.min(b) * 32 + a.max(b)) as u32,
                        if (a & 21).count_ones() % 2 == 0 {
                            2 * x
                        } else {
                            -2 * x
                        },
                    );
                }
            }
        }
        norm(&mut q);
        assert!(!q.is_empty());
        for a in 0..32u32 {
            for b in a..32 {
                let mut r = V::new();
                for (k, x) in &q {
                    let mut ids = [a, b, k / 32, k % 32];
                    ids.sort();
                    add(&mut r, ids.iter().fold(0, |y, z| 32 * y + z), *x);
                }
                rows.push(r);
            }
        }
    }
    let mut e = P::new();
    for row in &rows {
        let mut r = row.clone();
        norm(&mut r);
        while let Some((&j, _)) = r.first_key_value() {
            if let Some(u) = e.get(&j) {
                sub(&mut r, u, j);
            } else {
                e.insert(j, r);
                break;
            }
        }
    }
    let mut red = P::new();
    for (&j, u) in e.iter().rev() {
        let mut r = u.clone();
        for k in u
            .keys()
            .filter(|&&k| k != j && red.contains_key(&k))
            .copied()
            .collect::<Vec<_>>()
        {
            sub(&mut r, &red[&k], k);
        }
        assert!(r.keys().all(|&k| k == j || !e.contains_key(&k)));
        assert!(r.keys().all(|&k| cov(k) == cov(j)));
        red.insert(j, r);
    }
    for row in &rows {
        let mut r = row.clone();
        for k in row
            .keys()
            .filter(|k| red.contains_key(k))
            .copied()
            .collect::<Vec<_>>()
        {
            sub(&mut r, &red[&k], k);
        }
        assert!(r.is_empty());
    }
    let mut w = BufWriter::new(fs::File::create(&args[2]).unwrap());
    writeln!(
        w,
        "pivot_packed\tprimitive_relation_packed_index:coefficient"
    )
    .unwrap();
    let mut counts = [0usize; 5];
    let mut maxc = 0;
    let mut nonzero = 0;
    for (j, r) in &red {
        counts[cov(*j) as usize] += 1;
        write!(w, "{j}\t").unwrap();
        for (k, x) in r {
            write!(w, "{k}:{x} ").unwrap();
            nonzero += 1;
            maxc = maxc.max(x.abs());
        }
        writeln!(w).unwrap();
    }
    w.flush().unwrap();
    let mut free = [0; 5];
    for a in 0..32u32 {
        for b in a..32 {
            for c in b..32 {
                for d in c..32 {
                    let k = ((a * 32 + b) * 32 + c) * 32 + d;
                    if !red.contains_key(&k) {
                        free[cov(k) as usize] += 1;
                    }
                }
            }
        }
    }
    println!("{{\"raw_monomials\":52360,\"quadratic_multiples\":{},\"ideal_rank\":{},\"independent_relations_between_multiples\":{},\"quartic_dimension\":{},\"pivots_by_radical_degree\":{:?},\"standard_by_radical_degree\":{:?},\"signed_table_terms\":{},\"max_abs_primitive_coefficient\":{},\"all_generators_reduce_to_zero\":true,\"reduced_tail_has_no_pivots\":true}}",rows.len(),red.len(),rows.len()-red.len(),free.iter().sum::<usize>(),counts,free,nonzero,maxc);
}
