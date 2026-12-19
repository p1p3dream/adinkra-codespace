use std::collections::BTreeMap as M;
fn main() {
    let mut rows = M::new();
    for s in ["high18.log", "high17.log", "last17.log"] {
        for l in std::fs::read_to_string(s)
            .unwrap()
            .lines()
            .filter(|l| l.starts_with("w="))
        {
            let (w, t) = l.split_once(']').unwrap();
            let t = t
                .split_whitespace()
                .map(|e| e.split_once('=').unwrap().1.parse::<usize>().unwrap())
                .collect::<Vec<_>>();
            assert_eq!(t[2], t[3]);
            if t.len() > 4 {
                assert_eq!(&t[4..], &[t[2], 4 * t[2], t[2]]);
            }
            let z = w[3..]
                .split(", ")
                .map(|v| v.parse::<i32>().unwrap())
                .collect::<Vec<_>>();
            assert!(rows.insert(z, (t[1], t[2])).is_none());
        }
    }
    assert_eq!(rows.len(), 13);
    let mut total = [0; 2];
    let mut idx = 0;
    for l in std::fs::read_to_string("active17.log")
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("active "))
    {
        let (w, t) = l.split_once(']').unwrap();
        let t = t.split_whitespace();
        let p = t.collect::<Vec<_>>();
        let m = p[2].parse::<usize>().unwrap();
        let c = p[4].parse::<usize>().unwrap();
        let r = p[6].parse::<usize>().unwrap();
        let mut z = w[8..]
            .split(", ")
            .map(|v| v.parse::<i32>().unwrap().abs())
            .collect::<Vec<_>>();
        z[1..].sort_by(|x, y| y.cmp(x));
        match z[0] {
            19 => assert_eq!(r, 0),
            18 => assert_eq!(r, rows[&z].1),
            17 => assert_eq!((m, c, r), (1, 788, 414)),
            _ => unreachable!(),
        }
        total[0] += m * c;
        total[1] += m * r;
        idx += 1;
    }
    assert_eq!(total, [3038, 1028]);
    let mut count = 0;
    for i in (1u32..32).step_by(2) {
        let j = 31 - i;
        let b = |a: u32| {
            if (a & 10).count_ones() % 2 == 0 {
                -1i32
            } else {
                1
            }
        };
        assert_eq!(b(i), b(j));
        let s = b(i);
        let act = [1, s];
        let spec = [1, -s];
        assert_eq!(act[0] * spec[1] - act[1] * spec[0], -2 * s);
        let ann = |x: [i32; 2]| b(j) * x[0] + x[1];
        assert_eq!(ann(act), 2 * s);
        assert_eq!(ann(spec), 0);
        assert_ne!(ann([1, -s]), 2 * s);
        assert_ne!(ann(act), s);
        count += 1;
    }
    println!("direct blocks {} plus {} signed spectator groups: {:?}; all {} CAR pairs, wedge-sign and half-factor mutations detected",rows.len(),idx,total,count);
}
