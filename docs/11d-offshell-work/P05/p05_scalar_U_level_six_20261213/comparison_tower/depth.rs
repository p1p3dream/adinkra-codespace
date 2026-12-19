// Character and Bockstein layer audit. No new physical rows.
use std::collections::BTreeMap;
type W = [i32; 4];
type Ch = BTreeMap<W, i64>;
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sum(a: &mut Ch, b: &Ch, n: i64) {
    for (&x, &c) in b {
        *a.entry(x).or_default() += c * n
    }
    a.retain(|_, c| *c != 0);
}
fn mul(a: &Ch, b: &Ch) -> Ch {
    let mut c = Ch::new();
    for (&x, &i) in a {
        for (&y, &j) in b {
            *c.entry(add(x, y)).or_default() += i * j
        }
    }
    c
}
fn unit() -> Ch {
    Ch::from([([0; 4], 1)])
}
fn dim(a: &Ch) -> i64 {
    a.values().sum()
}
fn ext(v: &Ch, d: usize) -> Ch {
    let mut c = vec![Ch::new(); d + 1];
    c[0] = unit();
    for (&x, &n) in v {
        assert_eq!(n, 1);
        for i in (1..=d).rev() {
            let t = mul(&c[i - 1], &Ch::from([(x, 1)]));
            sum(&mut c[i], &t, 1)
        }
    }
    c.pop().unwrap()
}
fn inv(a: &Ch) -> i64 {
    // Constant coefficient against the product over positive B4 roots.
    let mut b = unit();
    for i in 0..4 {
        for j in i..4 {
            for k in -1..=1 {
                if (j == i) != (k == 0) {
                    continue;
                }
                let mut w = [0; 4];
                w[i] = 2;
                if i != j {
                    w[j] = 2 * k
                }
                b = mul(&b, &Ch::from([([0; 4], 1), (w, -1)]));
                b.retain(|_, x| *x != 0);
            }
        }
    }
    a.iter().map(|(x, n)| n * b.get(x).unwrap_or(&0)).sum()
}
fn main() {
    let mut v = unit();
    for i in 0..4 {
        for j in [-2, 2] {
            let mut x = [0; 4];
            x[i] = j;
            v.insert(x, 1);
        }
    }
    let mut s = Ch::new();
    let mut f = unit();
    for a in 0..16 {
        let x = std::array::from_fn(|i| 1 - 2 * ((a >> i) & 1));
        s.insert(x, 1);
        if x[0] > 0 {
            f = mul(&f, &Ch::from([(x, 1), (x.map(|u| -u), 1)]));
        }
    }
    let field: Ch = f
        .into_iter()
        .map(|(x, m)| {
            assert!(x.iter().all(|i| i % 2 == 0));
            (x.map(|i| i / 2), m)
        })
        .collect();
    let two = ext(&v, 2);
    let mut st = mul(&v, &v);
    sum(&mut st, &two, -1);
    sum(&mut st, &unit(), -1);
    let three = ext(&v, 3);
    let mut z = mul(&s, &v);
    sum(&mut z, &s, -1);
    assert_eq!([dim(&st), dim(&three), dim(&z)], [44, 84, 128]);
    let mut model = st.clone();
    sum(&mut model, &three, 1);
    sum(&mut model, &z, 1);
    assert_eq!(model, field);
    let read = include_str!("../../p05_full32_cartan_null_solution_surplus-20261203.json")
        .split_once("source_slots_by_parameter_count_type_then_field_count_type")
        .unwrap()
        .1
        .split_once("P_multiplicity_dimension")
        .unwrap()
        .0;
    let cols: Vec<i64> = read
        .split(|c: char| !c.is_ascii_digit())
        .filter_map(|x| x.parse().ok())
        .collect();
    assert_eq!(
        cols,
        [2, 9, 6, 9, 1, 1, 5, 1, 3, 16, 5, 16, 2, 16, 4, 16, 3, 36, 5, 36]
    );
    let table = BTreeMap::from([(1, unit()), (9, v.clone()), (16, s), (36, two.clone())]);
    let (mut bot, mut top, mut next) = (Ch::new(), Ch::new(), Ch::new());
    for row in cols.chunks_exact(4) {
        let c = mul(&field, &table[&row[1]]);
        sum(&mut top, &c, 1);
        match row[2] - row[0] {
            2 => {}
            4 => sum(&mut bot, &c, 1),
            _ => panic!(),
        }
        if row[2] == 4 {
            sum(&mut next, &c, 1)
        }
    }
    let test = [
        dim(&bot),
        dim(&top),
        inv(&bot),
        inv(&top),
        inv(&mul(&v, &bot)),
        inv(&mul(&two, &field)),
        inv(&mul(&v, &next)),
    ];
    assert_eq!(test, [2560, 19968, 0, 0, 1, 0, 1]);
    assert_eq!(inv(&mul(&two, &two)), 1);
    assert_eq!(inv(&mul(&v, &field)), 0);
    println!(
        "W = 44 + 84 + 128; qS={} S/qS={} invariants=0,0",
        test[0], test[1]
    );
    println!("qS vector multiplicity=1, alternating channel into scalar family=0; S/qS count-four vector=1");
    println!("omit vector and substitute alternating target controls passed");
    let mut pieces = Vec::new();
    for r in cols.chunks_exact(4) {
        if r[2] - r[0] == 4 {
            pieces.push((0, r[0], r[1]));
        }
        pieces.push((1, r[2], r[3]));
    }
    pieces.sort();
    assert_eq!(
        pieces,
        [
            (0, 1, 1),
            (0, 2, 9),
            (1, 4, 16),
            (1, 5, 1),
            (1, 5, 16),
            (1, 5, 36),
            (1, 6, 9)
        ]
    );
    let mut cohom = BTreeMap::new();
    for (&d, factor) in &table {
        let x = mul(&field, factor);
        let row: Vec<_> = (0..=3).map(|i| inv(&mul(&ext(&v, i), &x))).collect();
        assert_eq!(row[0], 0);
        if d == 1 {
            assert_eq!(row, [0, 0, 0, 1]);
        } else {
            assert!(row[1] > 0);
        }
        println!("type {d} H^0..H^3 invariant on simple layer: {row:?}");
        cohom.insert(d, row);
    }
    let mut counts = [0usize; 4];
    // Lower bounds under arbitrary connecting maps, not a count of admissible modules.
    for mask in 0u32..128 {
        let mut lower = [0i64; 4];
        let mut upper = lower;
        for (i, (_, _, d)) in pieces.iter().enumerate() {
            if mask >> i & 1 == 0 {
                continue;
            }
            let layer = &cohom[d];
            let old = lower;
            for j in 0..=3 {
                let incoming = if j == 0 { 0 } else { layer[j - 1] };
                let kernel = if j == 3 {
                    0
                } else {
                    (layer[j] - upper[j + 1]).max(0)
                };
                lower[j] = (old[j] - incoming).max(0) + kernel;
                upper[j] += layer[j];
            }
        }
        if mask == 0 {
            counts[0] += 1;
        } else if lower[1] > 0 {
            counts[1] += 1;
        } else {
            assert!(upper[2] == 0 && upper[3] > 0);
            counts[3] += 1;
        }
    }
    assert_eq!(counts, [1, 124, 0, 3]);
    println!(
        "subset relaxation: empty={}, forced H1={}, pure scalar H3={} (not a realizability count)",
        counts[0], counts[1], counts[3]
    );
}
