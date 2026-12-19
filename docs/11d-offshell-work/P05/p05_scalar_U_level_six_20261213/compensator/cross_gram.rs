#![allow(dead_code)]
include!("shared.inc");
type Gr = std::collections::BTreeSet<Atom>;
// G0 for the spinor has index 8. Other labels 0..7 match the coupled bank.
fn spinor(gs: &[G], v: usize, t: usize) -> Bank {
    let mut b = Bank::new();
    for m in 0u32..512 {
        if m.count_ones() > 4 {
            continue;
        }
        let g = prod(gs, m);
        if im(g, t) == v {
            b.insert(
                Atom {
                    r: if m == 0 {
                        8
                    } else {
                        m.count_ones() as usize - 1
                    },
                    a: 9,
                    m,
                },
                sg(g, t),
            );
        }
    }
    b
}
fn main() {
    let gs = alternate();
    let bv = (0..16).map(|i| spinor(&gs, 0, i)).collect::<Vec<_>>();
    let bz = (0..128)
        .map(|i| bank(&gs, 0, i / 16, i % 16))
        .collect::<Vec<_>>();
    let z = (0..128)
        .map(|i| {
            let m = mul(gs[8], gs[i / 16]);
            Fmap::from([(i, 1i64), (128 + im(m, i % 16), -sg(m, i % 16))])
        })
        .collect::<Vec<_>>();
    for (x, p, scale) in [
        (15u32, 47u32, [0, -12, -28, 21]),
        (15, 79, [0, -12, -28, 21]),
        (262, 222, [0, -3, 1, 0]),
        (262, 174, [0, -3, 1, 0]),
        (262, 182, [0, -3, 1, 0]),
        (262, 190, [0, -3, 1, 0]),
    ] {
        for hv in [true, false] {
            let mut sys = Space::default();
            let out = if hv { &bv } else { &bz };
            for (i, f) in out.iter().enumerate() {
                for av in [true, false] {
                    let mask = if av { x } else { p };
                    for (j, g) in (if av { &bv } else { &bz }).iter().enumerate() {
                        let mut row = vec![0; 19];
                        for (key, c) in f {
                            let a = key.r;
                            if mask >> a & 1 == 0 {
                                continue;
                            }
                            let l = if !av && a < 4 { scale[a] } else { 0 };
                            let k = if av || l != 0 { a } else { 9 + a };
                            row[k] += Num::from(c * g.get(key).unwrap_or(&0))
                                * if l != 0 { l } else { 1 };
                        }
                        row[18] = if hv != av {
                            0
                        } else if hv {
                            (i == j) as Num
                        } else {
                            z[i].iter()
                                .map(|(a, c)| Num::from(c * z[j].get(a).unwrap_or(&0)))
                                .sum()
                        };
                        sys.add(row)
                    }
                }
            }
            println!(
                "{x} {p} return {} consistent={} rank={}",
                if hv { "V" } else { "Z" },
                !sys.rows.contains_key(&18),
                sys.rows.len()
            )
        }
    }
}
