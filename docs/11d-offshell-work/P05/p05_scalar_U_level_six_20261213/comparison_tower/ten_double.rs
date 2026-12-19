include!("c1_layer.rs");
fn det(x: &[Vec<i128>]) -> i128 {
    if x.is_empty() {
        return 1;
    }
    (0..x.len())
        .map(|j| {
            let t = x[1..]
                .iter()
                .map(|row| {
                    let mut b = row.clone();
                    b.remove(j);
                    b
                })
                .collect::<Vec<_>>();
            (1 - 2 * (j % 2) as i128) * x[0][j] * det(&t)
        })
        .sum()
}
fn value(w: W, m: usize) -> i128 {
    let num = |w: W| {
        det(&(0..5)
            .map(|i| {
                (0..5)
                    .map(|j| {
                        let a = (w[j] + 9 - 2 * j as i64) as i128;
                        if i < m {
                            (1 - 2 * (a / 2 % 2)) * a.pow(2 * i as u32)
                        } else {
                            a.pow(2 * (i - m) as u32 + 1)
                        }
                    })
                    .collect()
            })
            .collect::<Vec<_>>())
    };
    let d = num([0; 5]);
    assert_eq!(num(w) % d, 0);
    num(w) / d
}
fn main() {
    for l in include_str!("head_ten.log")
        .lines()
        .filter(|s| s.starts_with("head "))
    {
        let c = nums(l)[0];
        let a = nums(
            l.split("types ")
                .last()
                .unwrap()
                .split(" dims")
                .next()
                .unwrap(),
        );
        let mut bags = vec![(0, 0, 0, vec![])];
        for u in a.chunks(6) {
            let h = w(u);
            let b = u[5]
                - if c == 5632 && (h == [2; 5] || h == [2, 2, 0, 0, 0]) {
                    1
                } else {
                    0
                };
            let d = value(h, 0);
            let m = value(h, 2);
            let n = value(h, 3);
            let old = bags.len();
            for i in 1..=b as i128 {
                for j in 0..old {
                    let (x, y, z, ref s) = bags[j];
                    let mut ss = s.clone();
                    ss.extend(vec![d; i as usize]);
                    bags.push((x + i * d, y + i * m, z + i * n, ss));
                }
            }
        }
        let mut step = [0; 5];
        for (d, x, y, s) in &bags {
            let k = *d - 10 * c as i128;
            if k < 0 || k % 220 != 0 {
                continue;
            }
            step[0] += 1;
            if (1024 * c as i128 + 512 * k) % 65536 != 0 {
                continue;
            }
            step[1] += 1;
            if *x == 0 {
                step[2] += 1
            }
            if *y == 0 {
                step[3] += 1
            }
            if *x == 0 && *y == 0 {
                step[4] += 1;
                println!("{d} {s:?}");
            }
        }
        println!("c {c} bags {} step {step:?}", bags.len());
    }
}
