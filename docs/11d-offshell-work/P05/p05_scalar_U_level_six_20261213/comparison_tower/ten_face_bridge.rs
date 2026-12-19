use std::collections::BTreeSet as Set;
fn main() {
    let mut peak = 3;
    let mut count = 0;
    for i in 0..32u32 {
        if (i & 15).count_ones() >= 3 {
            count += 1;
            if i & 1 == 1 {
                peak += 1
            }
        }
    }
    assert_eq!((peak, count), (11, 10));
    println!("head plus positive slots: coordinate one <= {peak}, forbidden 12");
    let mut total = 0;
    for l in include_str!("ten_four_face.log").lines() {
        let r: Vec<i32> = l
            .split(|c: char| !c.is_ascii_digit())
            .filter_map(|x| x.parse().ok())
            .collect();
        assert_eq!(&r[..2], &[45, 44]);
        assert_eq!(r[7], 1);
        assert_eq!(r[2..6].iter().sum::<i32>(), 24);
        total += r[8] * r[9];
    }
    assert_eq!(total, 640);
    let types = [
        (20, [2, 0, 0]),
        (64, [2, 1, 0]),
        (84, [2, 2, 0]),
        (70, [2, 2, 1]),
        (35, [2, 2, 2]),
    ];
    let mut tab = vec![];
    for (d, [a, b, c]) in types {
        let cas = a * (a + 4) + b * (b + 2) + c * c;
        let mut b2 = Set::new();
        for x in b..=a {
            for y in c..=b {
                b2.insert((x, y));
            }
        }
        let dim: i32 = b2
            .iter()
            .map(|&(x, y)| (x - y + 1) * (2 * y + 1) * (x + y + 2) * (2 * x + 3) / 6)
            .sum();
        assert_eq!(d, dim);
        tab.push((d, cas, b2));
    }
    for j in [1, 2] {
        let (p, q) = (&tab[j], &tab[j + 1]);
        let mut n = 0;
        for &(x, y) in p.2.intersection(&q.2) {
            let k = p.1 + q.1 - 2 * (x * (x + 3) + y * (y + 1));
            println!("{} to {} on {x}{y} isolated Casimir {k} vs 5", p.0, q.0);
            assert_ne!(k, 5);
            n += 1
        }
        assert_eq!(n, 2);
    }
    for ((x, y), mut want) in [
        ((2, 2), vec![35, 70, 84]),
        ((2, 0), vec![20, 64, 84]),
        ((2, 1), vec![45, 64, 70, 84]),
    ] {
        let s = include_str!("ten_four_graph.log")
            .lines()
            .find(|l| l.starts_with(&format!("({x}, {y}) :")))
            .unwrap();
        let m: Vec<i32> = s
            .split(|c: char| !c.is_ascii_digit())
            .filter_map(|z| z.parse().ok())
            .collect();
        let mut ds: Vec<_> = m[2..].chunks_exact(2).map(|k| k[0]).collect();
        ds.sort();
        want.sort();
        assert_eq!(ds, want);
        println!("{s}");
    }
}
