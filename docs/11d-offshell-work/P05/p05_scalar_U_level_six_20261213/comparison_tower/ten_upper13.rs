mod check {
    include!("ten_sparse.rs");
    fn dimension(w: W) -> i64 {
        let mut n = 1i128;
        let mut d = 1i128;
        for i in 0..5 {
            for j in i + 1..5 {
                for b in [1, -1] {
                    let r = (8 - 2 * i as i64) + b * (8 - 2 * j as i64);
                    n *= (w[i] + b * w[j] + r) as i128;
                    d *= r as i128;
                }
            }
        }
        assert_eq!(n % d, 0);
        (n / d) as i64 * if w[4] > 0 { 2 } else { 1 }
    }
    type V = [i64; 4];
    fn branches(t: V) -> Vec<V> {
        let mut b = vec![];
        for a in (t[1]..=t[0]).step_by(2) {
            for c in (t[2]..=t[1]).step_by(2) {
                for d in (t[3]..=t[2]).step_by(2) {
                    for e in (t[3] % 2..=t[3]).step_by(2) {
                        b.push([a, c, d, e]);
                    }
                }
            }
        }
        b
    }

    fn opts(a: &Table, n: i64) -> Vec<(usize, i64, Vec<usize>)> {
        let mut v = vec![];
        for (i, w) in a.keys.iter().enumerate().filter(|(_, w)| w[0] == n) {
            let t = w[1..].try_into().unwrap();
            let mut ids = vec![];
            for [p, q, r, s] in branches(t) {
                let Ok(id) = a.keys.binary_search(&[n, p, q, r, s]) else {
                    ids.clear();
                    break;
                };
                ids.push(id)
            }
            if !ids.is_empty() {
                let cost = ids.iter().map(|&i| dimension(a.keys[i])).sum::<i64>();
                if cost < LIM {
                    v.push((i, cost, ids));
                }
            }
        }
        v
    }
    const LIM: i64 = 65537;
    fn go(
        a: &Table,
        x: &mut Row,
        i: usize,
        s: i64,
        top: [i64; 4],
        cnt: &mut M<([i64; 4], [i64; 10]), (i64, Vec<i64>)>,
    ) {
        if i < 27 {
            let d = dimension(a.keys[i]);
            for t in 0..=(LIM - 1 - s) / d {
                x[i] = t;
                go(a, x, i + 1, s + d * t, top, cnt);
            }
            x[i] = 0;
            return;
        }
        if x[17..27].iter().sum::<i64>() == 0 {
            return;
        }
        let channels = [4000, 4200, 4220, 4222, 4400, 4420, 4422, 4440, 4442, 4444];
        let kinds = [0b0000001111_i32, 0b0001111110, 0b0111101100, 0b1101001000];
        let d = channels.map(|w| {
            a.rows[&[12, 4, w / 100 % 10, w / 10 % 10, w % 10]][17..27]
                .iter()
                .zip(&x[17..27])
                .map(|(a, b)| a * b)
                .sum::<i64>()
        });
        let feed = std::array::from_fn::<_, 10, _>(|j| {
            std::array::from_fn::<_, 4, _>(|i| top[i] * ((kinds[i] >> j & 1) as i64))
        });
        for j in 0..10 {
            if d[j] < 0 && (channels[j] % 10 != 0 || d[j] + feed[j].iter().sum::<i64>() < 0) {
                return;
            }
            for k in 0..j {
                let diff = (0..4)
                    .map(|h| {
                        ((channels[j] / 10i64.pow(h) % 10) - (channels[k] / 10i64.pow(h) % 10))
                            .abs()
                    })
                    .sum::<i64>();
                if diff == 2 && feed[k] == feed[j] && d[j] + d[k] < 0 {
                    return;
                }
            }
        }
        let v = cnt.entry((top, d)).or_insert((LIM, vec![]));
        if s < v.0 {
            *v = (s, x[17..27].to_vec())
        }
    }
    pub fn run() {
        let a = data();
        let mut cnt = M::new();
        for z in 0..=7 {
            for w in 0..=2 {
                for h in 0..=1 {
                    for l in 0..=2 {
                        if h + l + w == 0 {
                            continue;
                        }
                        let s = z * 8832 + w * 24992 + h * 39776 + l * 32736;
                        if s < LIM {
                            go(&a, &mut [0; N], 17, s, [z, w, h, l], &mut cnt)
                        }
                    }
                }
            }
        }
        for ((t, d), (s, x)) in cnt {
            println!("{t:?} d{d:?} cost {s} x{x:?}")
        }
    }
}
fn main() {
    check::run()
}
