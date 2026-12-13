use std::{collections::BTreeMap, fs};
type R = BTreeMap<(usize, usize, [i32; 5]), [usize; 17]>;
fn read(file: &str) -> R {
    let mut out = R::new();
    for l in fs::read_to_string(file)
        .unwrap()
        .lines()
        .filter(|s| s.starts_with("Fock1/geom") && s.contains(" grades "))
    {
        let (u, g) = l.split_once(" grades ").unwrap();
        let (h, w) = u.split_once('[').unwrap();
        let mut head = h.split_whitespace();
        let geo = head
            .next()
            .unwrap()
            .strip_prefix("Fock1/geom")
            .unwrap()
            .parse()
            .unwrap();
        let dim = head.next().unwrap().parse().unwrap();
        let parse = |s: &str| {
            s.trim_matches(&['[', ']'][..])
                .split(',')
                .map(str::trim)
                .map(|x| x.parse::<i32>().unwrap())
                .collect::<Vec<_>>()
        };
        let w = parse(w.split_once(']').unwrap().0).try_into().unwrap();
        let g = parse(g)
            .into_iter()
            .map(|x| usize::try_from(x).unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        assert!(out.insert((geo, dim, w), g).is_none());
    }
    out
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 5);
    for (n, old, new) in [(44, &a[1], &a[2]), (84, &a[3], &a[4])] {
        let old = read(old);
        let new = read(new);
        for (k, g) in &old {
            assert_eq!(new.get(k), Some(g));
        }
        let counts = |x: &R| -> [usize; 4] { [1, 3, 5, 7].map(|j| x.values().map(|t| t[j]).sum()) };
        let p = counts(&old);
        let q = counts(&new);
        println!(
            "tower {n}: previous {p:?}, next {q:?}, new {:?}",
            std::array::from_fn::<_, 4, _>(|i| q[i] - p[i])
        );
        assert_eq!(
            std::array::from_fn::<_, 4, _>(|i| q[i] - p[i]),
            [0, 0, 0, 2]
        );
        let mut start = 0;
        for (j, w) in [1, 3, 5, 7].into_iter().zip(q) {
            println!("j{j} ordinal [{start},{})", start + w);
            start += w;
        }
        for ((geo, dim, w), gs) in &new {
            if old.contains_key(&(*geo, *dim, *w)) {
                continue;
            }
            println!(
                "new abstract dim {dim} weight {w:?} g{geo} low {:?}",
                [1, 3, 5, 7].map(|j| gs[j])
            );
        }
    }
}
