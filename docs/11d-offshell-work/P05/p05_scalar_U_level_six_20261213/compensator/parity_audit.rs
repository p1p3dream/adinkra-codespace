use std::collections::BTreeMap;
type W = [i32; 4];
type Ch = BTreeMap<W, i32>;
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn put(c: &mut Ch, w: W, x: i32) {
    *c.entry(w).or_default() += x;
}
fn fold(mut w: W) -> Option<(W, i32)> {
    let mut s = 1;
    for i in 0..4 {
        if w[i] == 0 {
            return None;
        }
        if w[i] < 0 {
            w[i] = -w[i];
            s = -s;
        }
        for j in (1..=i).rev() {
            if w[j] == w[j - 1] {
                return None;
            }
            if w[j] < w[j - 1] {
                break;
            }
            w.swap(j, j - 1);
            s = -s;
        }
    }
    Some((add(w, [-7, -5, -3, -1]), s))
}
fn main() {
    let weights = include_str!("../mixed/sieve.log")
        .lines()
        .filter(|l| l.starts_with("weights"))
        .map(|l| nums(l))
        .collect::<Vec<_>>();
    let vec9: Vec<W> = (0..9)
        .map(|i| {
            std::array::from_fn(|j| {
                if i / 2 == j {
                    2 - 4 * (i % 2) as i32
                } else {
                    0
                }
            })
        })
        .collect();
    let mut part = [vec![], vec![], vec![]];
    for i in 0..9 {
        for j in i..9 {
            if i + j != 16 {
                part[0].push(add(vec9[i], vec9[j]));
            }
            if j > i {
                for k in j + 1..9 {
                    part[1].push(add(add(vec9[i], vec9[j]), vec9[k]));
                }
            }
        }
        if i != 8 {
            for j in 0..16 {
                part[2].push(add(
                    vec9[i],
                    std::array::from_fn(|r| 1 - 2 * ((j >> r) & 1)),
                ));
            }
        }
    }
    let _ = weights;
    let labels = [[4, 0, 0, 0], [2, 2, 2, 0]];
    let mut pieces = [[Ch::new(), Ch::new()], [Ch::new(), Ch::new()]];
    for i in 0..2 {
        for j in 0..2 {
            for w in &part[i] {
                if let Some((a, n)) = fold(add(add(*w, labels[j]), [7, 5, 3, 1])) {
                    put(&mut pieces[i][j], a, n);
                }
            }
        }
    }
    let mut wedge = [Ch::new(), Ch::new()];
    for b in 0u32..65536 {
        let r = match b.count_ones() {
            4 => 0,
            8 => 1,
            _ => continue,
        };
        let mut w = [7, 5, 3, 1];
        for j in 0..16 {
            if b >> j & 1 != 0 {
                for i in 0..4 {
                    w[i] += 1 - 2 * ((j >> i) & 1);
                }
            }
        }
        if let Some((a, n)) = fold(w) {
            put(&mut wedge[r], a, n);
        }
    }
    for (w, want) in [
        ([4, 0, 0, 0], [1, 1, 0]),
        ([4, 2, 0, 0], [0, 0, 1]),
        ([4, 4, 0, 0], [1, 1, 0]),
        ([2, 2, 2, 0], [0, 1, 1]),
    ] {
        let m = [(0, 0), (1, 1), (0, 1)].map(|(i, j)| *pieces[i][j].get(&w).unwrap_or(&0));
        assert_eq!(m, want);
        if want == [1, 1, 0] {
            assert!(wedge.iter().all(|x| x[&w] == 1));
            let c: i32 = w
                .iter()
                .zip([7, 5, 3, 1])
                .map(|(a, r)| a * (a + 2 * r))
                .sum::<i32>()
                / 4;
            // T -> sum gamma_i T gamma_i; include i=j separately.
            let n = 16 + 8 * 9 - 2 * c;
            assert!(n > 0 && n < 64);
            println!(
                "{w:?} triple {m:?}, Clifford norm ratio {n}/64; dropping diagonal gives {}/64",
                n - 16
            );
        } else {
            println!("{w:?} triple {m:?}");
        }
    }
    let mut missed = vec![];
    for l in include_str!("one_side.log")
        .lines()
        .filter(|s| s.starts_with("pass "))
    {
        let z = nums(l);
        if z[15] == 0 || (0..9).any(|i| !(0..15).any(|j| weights[j][5] == i && z[j + 1] > 0)) {
            continue;
        }
        if z[3] == 2 && z[7] == 2 {
            missed.push(z[0]);
        }
    }
    println!("width-eight candidates not cut by 120/770 alone: {missed:?}");
}
fn nums(s: &str) -> Vec<i32> {
    s.split(|c: char| !c.is_ascii_digit())
        .filter_map(|x| x.parse().ok())
        .collect()
}
