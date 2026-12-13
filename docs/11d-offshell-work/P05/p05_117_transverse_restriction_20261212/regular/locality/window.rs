// Necessary support for hypercohomology on punctured eleven-space.
use std::{collections::BTreeSet, env, fs};
fn covers(l: i32, r: i32, k: i32) -> bool {
    [0, 10].into_iter().any(|row| (l..=r).contains(&(k - row)))
}
fn main() {
    let data = fs::read_to_string(env::args().nth(1).unwrap()).unwrap();
    let mut hits = BTreeSet::new();
    for line in data.lines().skip(1) {
        let t: Vec<_> = line.split('\t').collect();
        assert_eq!(t.len(), 5);
        if let Ok(k) = t[4].parse::<i32>() {
            if (1..=8).contains(&k) {
                hits.insert(k);
            }
        }
    }
    assert_eq!(hits, BTreeSet::from([1, 3, 6]));
    // W is a bundle on a divisor with trivial conormal, self-dual as
    // an ungraded bundle. Its derived dual has sheaf degree one.
    let check = |shift: i32| {
        let mut candidates = vec![];
        for a in 1..=7 {
            for b in 0..=7 - a {
                if hits
                    .iter()
                    .all(|&k| covers(-a, b, k) && covers(-b, a, k + shift))
                {
                    candidates.push((-a, b));
                }
            }
        }
        candidates
    };
    assert_eq!(check(1), vec![(-4, 3)]);
    assert_ne!(check(0), check(1));
    println!(
        "Bott degrees {hits:?}; through length seven only {:?}; wrong dual shift rejected",
        check(1)
    );
    // H^0 of the mapping complex extends uniquely when the least
    // internal degree plus the first local cohomology degree is >=2.
    for (s, t) in [((-4, 3), (-6, 5)), ((-6, 5), (-4, 3)), ((-4, 3), (-4, 3))] {
        let bottom = t.0 - s.1;
        assert!(bottom + 11 >= 2);
        println!("{s:?} -> {t:?}: local support begins at {}", bottom + 11);
    }
    assert!(11 + (-7 - 3) < 2);
    let json = fs::read_to_string(env::args().nth(2).unwrap()).unwrap();
    let mut counts = Vec::new();
    for r in json.split("\"cochain_degree\":").skip(1) {
        let degree: usize = r.split(',').next().unwrap().parse().unwrap();
        assert_eq!(degree, counts.len());
        let n: i32 = r
            .split_once("\"dimension\":")
            .unwrap()
            .1
            .split(',')
            .next()
            .unwrap()
            .parse()
            .unwrap();
        counts.push(n);
    }
    assert_eq!(counts, [1, 11, 98, 583, 583, 98, 11, 1]);
    let mut acc = 0;
    let ranks: Vec<_> = counts
        .iter()
        .map(|&n| {
            acc = n - acc;
            assert!(acc >= 0);
            acc
        })
        .collect();
    assert_eq!(ranks, [1, 10, 88, 495, 88, 10, 1, 0]);
    assert_eq!(ranks[3] - 256, 239);
    println!(
        "minimal free slots {counts:?}; generic ranks {:?}; reduced central null rank 239",
        &ranks[..7]
    );
    let clifford = 1 << 16;
    assert!(counts.iter().all(|&n| n % clifford != 0));
    println!(
        "strict degree-zero 32-charge action on minimal terms: excluded; generic simple {clifford}"
    );
}
