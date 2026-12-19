// Connected SO tori, direct visibility. Doubled exponents.
use std::collections::{BTreeMap as Map, BTreeSet as Set};
type V = [i32; 2];
type Char = Map<V, i64>;
fn shift(f: &Char, g: &mut Char, [a, b]: V, c: i64) {
    for (&[x, y], &n) in f {
        if n != 0 {
            *g.entry([x + a, y + b]).or_default() += c * n
        }
    }
}
fn delta(f: &Char, [x, y]: V) -> Char {
    let mut g = Char::new();
    shift(f, &mut g, [0, 0], 2);
    shift(f, &mut g, [x, y], -1);
    shift(f, &mut g, [-x, -y], -1);
    g.retain(|_, v| *v != 0);
    g
}
fn at(g: &Char, k: V) -> i64 {
    *g.get(&k).unwrap_or(&0)
}

fn main() {
    for (l, mut w) in [
        (39, [[1, 0], [0, 1], [-1, -1], [-1, 1], [-1, -3]]),
        (60, [[1, 0], [0, 1], [1, 1], [-1, 1], [-1, -1]]),
        (34, [[1, 0], [0, 1], [-1, -1], [-1, 1], [-1, 0]]),
    ] {
        let mut spin = Char::new();
        let mut groups = Map::new();
        let mut z = 0;
        for i in 0..32u32 {
            let v: V = std::array::from_fn(|j| {
                (0..5)
                    .map(|k| w[k][j] * (1 - 2 * ((i >> k) & 1) as i32))
                    .sum()
            });
            *spin.entry(v).or_default() += 1;
            if i.count_ones() % 2 == 0 {
                if v == [0, 0] {
                    z += 1
                } else {
                    *groups.entry(v).or_insert(0) += 1
                }
            }
        }
        println!("L{l} z pairs {z} labels {groups:?}");
        for u in &mut w {
            *u = u.map(|a| 2 * a)
        }
        let unit = Char::from([([0, 0], 1)]);
        const D: usize = 26;
        let base = w.iter().fold(unit.clone(), |f, &v| delta(&f, v));
        let mut harmonics = vec![base; D + 1];
        for i in 2..harmonics.len() {
            harmonics[i].clear()
        }
        for [a, b] in w {
            for u in [[a, b], [-a, -b]] {
                for j in 1..harmonics.len() {
                    let (prev, rest) = harmonics.split_at_mut(j);
                    shift(&prev[j - 1], &mut rest[0], u, 1)
                }
            }
        }
        let mut byrank = Map::new();
        let mut masks = 1;
        for m in groups.values() {
            masks *= m + 1
        }
        let mut reps = Set::new();
        for mask in 0..masks {
            let mut t = mask;
            let mut ext = [unit.clone(), Char::new()];
            let mut k = 0;
            for (&v, &m) in &groups {
                let count = t % (m + 1);
                t /= m + 1;
                k += count;
                for _ in 0..count {
                    let [mut e, mut o] = ext.clone();
                    shift(&ext[0], &mut o, v, 1);
                    shift(&ext[1], &mut e, v, 1);
                    ext = [e, o];
                }
            }
            let mut both = ext[0].clone();
            shift(&ext[1], &mut both, [0, 0], 1);
            for choice in 0..if z > 0 { 3 } else { 2 } {
                let (f, other) = if choice == 2 {
                    (&both, &both)
                } else {
                    (&ext[choice], &ext[1 - choice])
                };
                if f.is_empty()
                    || other.is_empty()
                    || !reps.insert((choice == 2, f.clone(), other.clone()))
                {
                    continue;
                }
                let mut ok = f.iter().map(|(&a, &v)| (a, 2 * v)).collect::<Vec<_>>();
                for pass in 0..2 {
                    if ok.is_empty() {
                        break;
                    }
                    let mut g = Char::new();
                    if pass == 0 {
                        g = f.clone()
                    } else {
                        for (&v, &n) in &spin {
                            shift(other, &mut g, v, n)
                        }
                        for (v, b) in &mut ok {
                            *b = 2 * at(&g, *v)
                        }
                    }
                    for a in &harmonics {
                        if ok.is_empty() {
                            break;
                        }
                        ok.retain_mut(|(v, b)| {
                            let sum: i64 = g
                                .iter()
                                .map(|(&[x, y], &n)| n * at(a, [v[0] - x, v[1] - y]))
                                .sum();
                            *b -= sum;
                            sum >= 0 && *b >= 0
                        });
                    }
                }
                let ranks = if choice == 2 {
                    (2 * k + 1)..=(2 * k + 2 * z)
                } else {
                    (2 * k)..=(2 * k)
                };
                for r in ranks {
                    let bins = byrank.entry(r).or_insert([0; 2]);
                    bins[0] += f.len();
                    bins[1] += ok.len();
                }
                if !ok.is_empty() {
                    println!("L{l} k{k} mask {mask} choice {choice} y {ok:?}")
                }
            }
        }
        println!("L{l} harmonic D{D} (rank: [before,after]) {byrank:?}");
    }
}
