use serde_json::json;
use std::collections::BTreeMap;
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
type Z = (i64, i64);
type Row = BTreeMap<(u8, u16), Z>;
fn sg(n: u32) -> i64 {
    if n % 2 == 0 { 1 } else { -1 }
}
fn s(x: Z, y: i64) -> Z {
    (x.0 * y, x.1 * y)
}
fn a(x: Z, y: Z) -> Z {
    (x.0 + y.0, x.1 + y.1)
}
fn put(o: &mut Row, k: (u8, u16), x: Z) {
    let y = a(o.get(&k).copied().unwrap_or_default(), x);
    if y == (0, 0) {
        o.remove(&k);
    } else {
        o.insert(k, y);
    }
}
fn step(z: Row, i: u8, u: u8, d: bool) -> Row {
    let p = if d { 15 - i } else { i };
    let j = 15 - p;
    let fac = if d { H[i as usize] } else { 1 };
    let mut out = Row::new();
    for ((w, b), v) in z {
        let f = sg(w.count_ones() + u32::from(u));
        let y = s(v, fac);
        if b >> p & 1 == 0 {
            put(
                &mut out,
                (w, b ^ (1 << p)),
                s(y, f * sg((b & ((1 << p) - 1)).count_ones())),
            );
        }
        if b >> j & 1 != 0 {
            put(
                &mut out,
                (w, b ^ (1 << j)),
                s(y, f * H[p as usize] * sg((b & ((1 << j) - 1)).count_ones())),
            );
        }
        let k = p.min(15 - p);
        let occ = (w >> k) & 1;
        if (occ != 0) == (p < 8) {
            let x = sg((w & ((1 << k) - 1)).count_ones())
                * if p < 8 {
                    2 * sg((k & 5).count_ones())
                } else {
                    1
                };
            put(
                &mut out,
                (w ^ (1 << k), b),
                s((-y.1, y.0), x * if d { -1 } else { 1 }),
            );
        }
    }
    out
}
fn pair(k: u8, w: u8, b: u16, u: u8) -> Row {
    let mut z = Row::from([((w, b), (1, 0))]);
    // Forward P = B_k C_k and B_(15−k) C_(15−k). Their blocks commute.
    for i in [k, 15 - k] {
        z = step(step(z, i, u, false), i, u, true);
    }
    z
}
fn main() {
    let mut rec = vec![];
    for k in 0u8..8 {
        let j = 15 - k;
        let mut rows = vec![];
        for u in [0, 1] {
            let bs = [0, 1 << k, 1 << j, (1 << k) | (1 << j)];
            let d: Vec<_> = bs
                .iter()
                .enumerate()
                .map(|(bi, &b)| {
                    let mut sum = vec![];
                    let mut dif = vec![];
                    let z0 = pair(k, 0, b, u);
                    let z1 = pair(k, 1 << k, b, u);
                    for (ci, &c) in bs.iter().enumerate() {
                        let x = z0.get(&(0, c)).copied().unwrap_or_default();
                        let y = z1.get(&(1 << k, c)).copied().unwrap_or_default();
                        let un = a(x, y);
                        let gr = a(x, s(y, -1));
                        assert_eq!(un, (if bi == ci { 8 } else { 0 }, 0));
                        assert_eq!(gr.1, 0);
                        assert_eq!(gr.0.abs(), if ci == [3, 1, 2, 0][bi] { 8 } else { 0 });
                        for v in [0u8, 255 ^ (1 << k)] {
                            for t in (0..16u8).filter(|i| *i != k && *i != j) {
                                let d = 1u16 << t;
                                let side =
                                    if (bi == 0 && ci == 3 || bi == 3 && ci == 0) && k < t && t < j
                                    {
                                        -1
                                    } else {
                                        1
                                    };
                                assert_eq!(
                                    pair(k, v, b | d, u)
                                        .get(&(v, c | d))
                                        .copied()
                                        .unwrap_or_default(),
                                    s(x, side)
                                );
                                assert_eq!(
                                    pair(k, v | (1 << k), b | d, u)
                                        .get(&(v | (1 << k), c | d))
                                        .copied()
                                        .unwrap_or_default(),
                                    s(y, side)
                                );
                            }
                        }
                        sum.push(un);
                        dif.push(gr);
                    }
                    json!([sum, dif])
                })
                .collect();
            rows.push(d);
        }
        rec.push(json!({"pair":k,"den":16,"input_states_0_i_duali_both":rows}));
    }
    println!("{}", json!({"pairs":rec,"synthetic_no_seed":true}));
}
