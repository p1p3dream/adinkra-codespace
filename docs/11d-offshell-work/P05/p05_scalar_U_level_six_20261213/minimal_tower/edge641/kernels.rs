fn det(a: &[Vec<i128>]) -> i128 {
    if a.len() == 0 {
        return 1;
    }
    a[0].iter()
        .enumerate()
        .map(|(i, &x)| {
            x * (1 - 2 * (i as i128 % 2))
                * det(&a[1..]
                    .iter()
                    .map(|r| {
                        r.iter()
                            .enumerate()
                            .filter_map(|(j, &y)| (j != i).then_some(y))
                            .collect()
                    })
                    .collect::<Vec<_>>())
        })
        .sum()
}
fn gcd(x: i128, y: i128) -> i128 {
    if y == 0 {
        x.abs()
    } else {
        gcd(y, x % y)
    }
}
fn main() {
    let mut v = vec![];
    let mut all = vec![];
    for l in include_str!("opposite.log")
        .lines()
        .filter(|s| s.starts_with("grade"))
    {
        let k = l
            .split_whitespace()
            .nth(1)
            .unwrap()
            .parse::<usize>()
            .unwrap();
        let a = l[8..]
            .split(|c: char| !c.is_ascii_digit() && c != '-')
            .filter_map(|t| t.parse::<i128>().ok())
            .collect::<Vec<_>>()
            .chunks(4)
            .map(|r| r.to_vec())
            .collect::<Vec<_>>();
        assert_eq!(a.len(), 4);
        all.push(a.clone());
        if k != 2 && k != 4 {
            continue;
        }
        for skip in 0..4 {
            let mut vec = (0..4)
                .map(|i| {
                    (1 - 2 * i as i128 % 4)
                        * det(&a
                            .iter()
                            .enumerate()
                            .filter(|(j, _)| *j != skip)
                            .map(|(_, r)| {
                                r.iter()
                                    .enumerate()
                                    .filter_map(|(j, &x)| (j != i).then_some(x))
                                    .collect()
                            })
                            .collect::<Vec<_>>())
                })
                .collect::<Vec<_>>();
            let z = vec.iter().copied().fold(0, gcd);
            if z == 0 {
                continue;
            }
            for n in &mut vec {
                *n /= z
            }
            for r in &a {
                assert_eq!(r.iter().zip(&vec).map(|(x, y)| x * y).sum::<i128>(), 0)
            }
            println!("grade {k} kernel {vec:?}");
            v.push(vec);
            break;
        }
    }
    for a in all {
        let t = v
            .iter()
            .map(|x| {
                v.iter()
                    .map(|y| {
                        a.iter()
                            .zip(x)
                            .map(|(r, s)| s * r.iter().zip(y).map(|(a, b)| a * b).sum::<i128>())
                            .sum()
                    })
                    .collect()
            })
            .collect::<Vec<Vec<i128>>>();
        println!("pair {t:?} determinant {}", det(&t));
    }
}
