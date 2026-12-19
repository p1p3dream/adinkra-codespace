// The finite tests check consequences of the specified arrows, not their existence.
use std::collections::BTreeMap;
fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}
fn rank(rows: &[Vec<i128>]) -> usize {
    let mut piv = BTreeMap::<usize, Vec<i128>>::new();
    for row in rows {
        let mut u = row.clone();
        for j in 0..u.len() {
            if u[j] == 0 {
                continue;
            }
            if let Some(p) = piv.get(&j) {
                let b = u[j];
                for i in j..u.len() {
                    u[i] = u[i] * p[j] - b * p[i]
                }
                let d = u.iter().copied().fold(0, gcd);
                if d > 1 {
                    for x in &mut u {
                        *x /= d
                    }
                }
            } else {
                piv.insert(j, u);
                break;
            }
        }
    }
    piv.len()
}
fn main() {
    // compact-average commutant on Tor3,Tor2,Tor1(form,spinor,vector)
    let rows: Vec<_> = [(0, 1), (1, 2), (2, 3), (3, 4)]
        .iter()
        .map(|&(i, j)| {
            let mut r = vec![0; 5];
            r[i] = 1;
            r[j] = -1;
            r
        })
        .collect();
    assert_eq!(rank(&rows), 4);
    for j in 0..4 {
        let mut sub = rows.clone();
        sub.remove(j);
        assert_eq!(rank(&sub), 3)
    }
    let mut split = rows.clone();
    split.remove(2);
    let cuts: Vec<_> = (0u32..32)
        .filter(|&mask| {
            split.iter().all(|r| {
                r.iter()
                    .enumerate()
                    .map(|(i, &a)| a * i128::from(mask >> i & 1))
                    .sum::<i128>()
                    == 0
            })
        })
        .collect();
    assert_eq!(cuts, [0, 7, 24, 31]);
    let possible: Vec<_> = (0..=1)
        .flat_map(|z| {
            (0..=11).flat_map(move |y| {
                (0..=98).filter_map(move |x| {
                    if y == 11 * z && x == 98 * z {
                        Some((x, y, z))
                    } else {
                        None
                    }
                })
            })
        })
        .collect();
    assert_eq!(possible, [(0, 0, 0), (98, 11, 1)]);
    println!("coupled rank 4; four edge deletions give 3; split masks {cuts:?}; possible ranks {possible:?}");
    // 4D: use archived Tor1 arrows. On V x spinors, retain arbitrary
    // endomorphisms, not only the Spin-equivariant ones.
    let labels = [4, 20, 6, 8, 24, 10, 12, 28];
    let axis = [0usize, 1, 3, 4];
    let mut q = [[[0i128; 8]; 8]; 4];
    for (i, line) in include_str!("old_extension.log")
        .lines()
        .take(8)
        .enumerate()
    {
        let (head, tail) = line.split_once(" Q targets ").unwrap();
        assert_eq!(
            head.split(':').next().unwrap().parse::<i32>().unwrap(),
            labels[i]
        );
        let v: Vec<i32> = tail
            .split(|c: char| !c.is_ascii_digit() && c != '-')
            .filter(|s| !s.is_empty())
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(v.len(), if axis.contains(&i) { 0 } else { 6 });
        for a in v.chunks_exact(3) {
            let k = labels.iter().position(|&x| x == a[1]).unwrap();
            assert!(axis.contains(&k));
            q[a[0] as usize][k][i] = a[2].into();
        }
    }
    let mut eq = vec![];
    for mat in &q {
        for i in 0..8 {
            for j in 0..8 {
                let mut r = vec![0; 64];
                for k in 0..8 {
                    r[8 * i + k] += mat[k][j];
                    r[8 * k + j] -= mat[i][k];
                }
                eq.push(r)
            }
        }
    }
    let mut span = vec![];
    for &i in &axis {
        for j in 0..8 {
            let mut r = vec![0; 64];
            r[8 * j + i] = 1;
            if i == j {
                r[8 * axis[0] + axis[0]] -= 1;
            }
            span.push(r);
        }
    }
    eq.extend(span);
    // The scalar on the metric parameters is forced by preservation of
    // the skew first-symbol kernel: I tensor A preserves exterior square.
    let mut sym = vec![];
    for i in 0..4 {
        for j in 0..i {
            for a in 0..4 {
                for b in a..4 {
                    let mut row = vec![0; 16];
                    for (s, t) in [(a, b), (b, a)] {
                        if s == i {
                            row[4 * t + j] += 1
                        }
                        if s == j {
                            row[4 * t + i] -= 1
                        }
                    }
                    sym.push(row)
                }
            }
        }
    }
    assert_eq!(rank(&sym), 15);
    let h = rank(&eq);
    assert_eq!(h, 47);
    for i in 0..8 {
        let mut r = vec![0; 64];
        r[8 * i + i] = 1;
        r[0] -= 1;
        eq.push(r);
    }
    assert_eq!(rank(&eq), h);
    println!("old-minimal 4D: skew kernel rank 15/16, commutant after symbol constraints rank {h}/64; all eight diagonals equal, possible projector ranks 0,8. No T-free conclusion from this alone.");
}
