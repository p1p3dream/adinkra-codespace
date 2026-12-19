// Additional endpoint tests on saved survivors only.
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
        const D: usize = 32;
        let mut rows = Map::new();
        for line in include_str!("ten_m5torprefix.log")
            .lines()
            .filter(|s| s.starts_with(&format!("L{l} k")))
        {
            let vals: Vec<i32> = line
                .split(|c: char| c != '-' && !c.is_ascii_digit())
                .filter(|s| !s.is_empty())
                .map(|x| x.parse().unwrap())
                .collect();
            assert_eq!(vals.len() % 3, 1);
            let y: Vec<_> = vals[4..]
                .chunks_exact(3)
                .map(|a| ([a[0], a[1]], 0i64))
                .collect();
            assert!(rows.insert((vals[2], vals[3] as usize), y).is_none());
        }
        let mut columns = vec![unit.clone(); 6];
        for j in 1..6 {
            columns[j].clear()
        }
        for [a, b] in w {
            for v in [[a, b], [-a, -b]] {
                for j in (1..6).rev() {
                    let (prev, rest) = columns.split_at_mut(j);
                    shift(&prev[j - 1], &mut rest[0], v, 1);
                }
            }
        }
        for j in (1..6).rev() {
            let (prev, rest) = columns.split_at_mut(j);
            shift(&prev[j - 1], &mut rest[0], [0, 0], 1)
        }
        assert_eq!(columns[5].values().sum::<i64>(), 462);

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

        for mask in 0..masks {
            if !(0..3).any(|c| rows.contains_key(&(mask, c))) {
                continue;
            }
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
                let (f, _other) = if choice == 2 {
                    (&both, &both)
                } else {
                    (&ext[choice], &ext[1 - choice])
                };
                let Some(mut ok) = rows.remove(&(mask, choice)) else {
                    continue;
                };
                let old = ok.len();
                if l == 34 {
                    ok.retain(|([u, v], _)| {
                        let mut tr = Map::new();
                        for (&[a, b], &n) in f {
                            assert_eq!((a - *u) % 2, 0);
                            *tr.entry((b - *v).abs()).or_insert(0i64) +=
                                if (a - *u) % 4 == 0 { n } else { -n };
                        }
                        tr.values().all(|x| *x == 0)
                    });
                }
                for col in columns.iter().skip(1) {
                    if ok.is_empty() {
                        break;
                    }
                    let mut g = Char::new();
                    for (&v, &n) in col {
                        shift(f, &mut g, v, n)
                    }
                    for (v, b) in &mut ok {
                        *b = 2 * at(&g, *v)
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
                    bins[0] += old;
                    bins[1] += ok.len();
                }
                if !ok.is_empty() && k + z == 16 {
                    println!("L{l} k{k} mask {mask} choice {choice} y {ok:?}")
                }
            }
        }
        assert!(rows.is_empty());
        println!("L{l} columns D{D} (rank: [before,after]) {byrank:?}");
    }
}
