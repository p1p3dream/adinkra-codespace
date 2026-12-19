// No character compression: use every sorted triple with both final spinors.
#![allow(dead_code)]
include!("algebra.inc");
include!("extra128.inc");
fn rank(rows: impl Iterator<Item = Form>) -> usize {
    const P: i64 = 32003;
    let mut pivots = Fmap::<u32, Form>::new();
    for mut row in rows {
        while let Some((i, x)) = row.pop_first() {
            let x = x % P;
            if x == 0 {
                continue;
            }
            match pivots.get(&i) {
                None => {
                    let mut f = x;
                    let mut t = 1;
                    let mut a = P - 2;
                    while a != 0 {
                        if a % 2 != 0 {
                            t = t * f % P;
                        }
                        f = f * f % P;
                        a /= 2;
                    }
                    assert_eq!((t * x).rem_euclid(P), 1);
                    pivots.insert(
                        i,
                        row.into_iter()
                            .filter_map(|(k, b)| (b % P != 0).then_some((k, b % P * t % P)))
                            .collect(),
                    );
                    break;
                }
                Some(r) => {
                    for (&j, &b) in r {
                        let h = row.entry(j).or_default();
                        *h = (*h - x * b) % P;
                    }
                }
            }
        }
    }
    pivots.len()
}
fn main() {
    let gs = gamma();
    let mut tests = vec![];
    for m in (0u32..512).rev() {
        let v = match m.count_ones() {
            2 => [0, 1],
            3 => [1, 0],
            4 => [1, -1],
            _ => continue,
        };
        tests.push((prod(&gs, m), v));
    }
    for d in [2, 3] {
        let n = if d == 2 { 3840 } else { 17920 };
        let r = rank(
            (0u32..65536)
                .filter(|m| m.count_ones() == d - 1)
                .flat_map(|m| {
                    tests.iter().map(move |&(g, v)| {
                        let mut row = Form::new();
                        for j in 0..16 {
                            let i = im(g, j);
                            if (m >> i) & 1 == 0 {
                                let key = ((m | (1 << i)) * 16 + j as u32) * 2;
                                for b in 0..2 {
                                    if v[b] != 0 {
                                        row.insert(
                                            key + b as u32,
                                            sg(g, j)
                                                * (-1i64).pow((m >> (i + 1)).count_ones())
                                                * v[b],
                                        );
                                    }
                                }
                            }
                        }
                        row
                    })
                })
                .chain(more(&gs, d)),
        );
        println!(
            "literal Cl9 degree {d} columns {n} rank {r}, dimension at most {}",
            n - r
        );
        assert!(n - r <= if d == 2 { 448 } else { 231 });
    }
}
