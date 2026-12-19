mod join {
    include!("ten_sparse.rs");
    type Support = [usize; 7];
    fn read(s: &str) -> Support {
        let x = nums(s.split(']').next().unwrap());
        let y: Support = x
            .into_iter()
            .map(|i| usize::try_from(i).unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        assert!(y[0] < 166 && y.windows(2).all(|p| p[0] > p[1]));
        y
    }
    fn count(log: &str, tag: &str) -> Set<Support> {
        let mut r = Set::new();
        for s in log.lines().filter(|s| s.starts_with(tag)) {
            assert!(r.insert(read(s)));
        }
        r
    }
    pub fn go() {
        let mut a = data();
        for l in include_str!("ten_integer.log").lines().skip(1) {
            let z = nums(l);
            let i = a.keys.binary_search(&label(&z)).unwrap();
            for t in z[5..].chunks(6) {
                a.pf.entry(label(t)).or_insert([0; N])[i] = t[5];
            }
        }
        let src = std::fs::read(std::env::args().nth(1).unwrap()).unwrap();
        assert_eq!(src.len(), 737696 * 7);
        let keys: Vec<Support> = src
            .chunks(7)
            .map(|v| std::array::from_fn(|j| usize::from(v[j])))
            .collect();
        assert!(keys.windows(2).all(|p| p[0] < p[1]));
        let mut summary = [0; 6];
        let mut local = 0;
        let mut lengths = [0; 4];
        let mut i = 0;
        let rank = include_str!("ten_seven_rank.log");
        for l in rank.lines() {
            if l.starts_with("list ") {
                let id = read(l);
                assert_eq!(keys.binary_search(&id).unwrap() % 4, i);
                local += 1;
            } else if l.starts_with("without ") {
                let v = nums(l);
                assert_eq!(v.len(), 6);
                assert_eq!(v.iter().sum::<i64>(), 184424);
                assert_eq!(local, v[5]);
                lengths[i] = local;
                local = 0;
                for j in 0..6 {
                    summary[j] += v[j];
                }
                i += 1;
            }
        }
        assert_eq!(i, 4);
        assert_eq!(local, 0);
        let live = count(rank, "list ");
        assert_eq!(summary[5] as usize, live.len());
        println!("737696 disjoint in 4 shards; survivors {lengths:?}; bins {summary:?}");
        let mix = count(include_str!("ten_seven_mixed.log"), "open ");
        let hook = count(include_str!("ten_seven_hook.log"), "open ");
        let face = include_str!("ten_seven_face.log");
        let passed = count(face, "pending ");
        let all: Set<_> = face
            .lines()
            .filter(|s| !s.starts_with("verdicts"))
            .map(read)
            .collect();
        assert!(mix.is_subset(&live) && hook.is_subset(&mix));
        assert_eq!(all, hook);
        assert_eq!(face.lines().count(), all.len() + 1);
        println!(
            "rank {} mixed {} hook {} structural {}",
            live.len(),
            mix.len(),
            hook.len(),
            passed.len()
        );
        let lattice = include_str!("ten_seven_lattice.log");
        let surv = count(lattice, "pending ");
        let dead = count(lattice, "empty ");
        assert!(surv.is_disjoint(&dead));
        assert_eq!(&surv | &dead, passed);
        let mut classes = M::new();
        let mut light = i128::MAX;
        let mut best = vec![];
        for l in lattice.lines().filter(|s| s.starts_with("pending ")) {
            let id = read(l);
            let y = nums(l.split("Some(").nth(1).unwrap());
            assert_eq!(y.len(), 7);
            let eval = |p: &Row| -> i128 {
                (0..7)
                    .map(|j| i128::from(p[id[j]]) * i128::from(y[j]))
                    .sum()
            };
            for j in 0..7 {
                assert!(y[j] >= 1 && y[j] <= a.cap[id[j]]);
            }
            assert!(eval(&a.rows[&NAMES[8]]) + eval(&a.rows[&NAMES[9]]) > 0);
            for (w, r) in &a.rows {
                let m = eval(r);
                assert!(m >= 0);
                if m == 0 {
                    if let Some(p) = a.pf.get(w) {
                        assert_eq!(eval(p), 0);
                    }
                }
            }
            let cost = |w: W| -> i128 {
                let q: Vec<i128> = (0..5).map(|i| (w[i] + 8 - 2 * i as i64) as i128).collect();
                let mut u = 1;
                let mut v = 1;
                for i in 0..5 {
                    for j in 0..i {
                        u *= q[j] * q[j] - q[i] * q[i];
                        v *= (8 - 2 * j as i128).pow(2) - (8 - 2 * i as i128).pow(2);
                    }
                }
                assert_eq!(u % v, 0);
                u / v * if w[4] == 0 { 1 } else { 2 }
            };
            let d = (0..7)
                .map(|j| cost(a.keys[id[j]]) * i128::from(y[j]))
                .sum::<i128>();
            assert!(d >= 1121);
            if d < light {
                best.clear();
                light = d;
            }
            if d == light {
                best.push((id, y));
            }
            *classes.entry(id[0]).or_insert(0) += 1;
        }
        println!("no integer {} first witnesses {} smallest observed D {light} at {best:?} (not a minimum proof)",dead.len(),surv.len());
        println!("first ID classes {classes:?}");
    }
}
fn main() {
    join::go()
}
