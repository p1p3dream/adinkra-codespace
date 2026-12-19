mod join {
    include!("ten_sparse.rs");
    type Support = [usize; 7];
    fn read(s: &str) -> Support {
        let x = nums(s.split_once('[').unwrap().1.split(']').next().unwrap());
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
        let face = include_str!("ten_seven_aperture.log");
        let passed = count(face, "pending ");
        assert_eq!(face.lines().count(), 1 + live.len());
        assert_eq!(
            face.lines().take(live.len()).map(read).collect::<Set<_>>(),
            live
        );
        let lat = include_str!("ten_seven_prefix.partial");
        let dead = count(lat, "empty ");
        let witnessed = count(lat, "pending ");
        assert_eq!((dead.len(), witnessed.len()), (94, 958));
        assert!(dead.is_disjoint(&witnessed));
        let mut it = face.lines().filter(|l| l.starts_with("pending ")).map(read);
        for s in lat.lines() {
            assert_eq!(it.next(), Some(read(s)))
        }
        let halt = it.next().unwrap();
        assert_eq!(halt, [77, 45, 30, 29, 28, 10, 9]);
        let ext = include_str!("ten_seven_extension.log");
        assert!(ext.starts_with(include_str!("ten_seven_long.log")));
        let mut acks = ext.lines();
        let mut accept = Set::new();
        let mut out = 0;
        let mut over = 0;
        let mut corrupt = 0;
        let mut hist = M::new();
        for s in rank.lines().filter(|l| l.starts_with("list ")) {
            let id = read(s);
            if !passed.contains(&id) || dead.contains(&id) {
                continue;
            }
            let l = acks.next().unwrap();
            assert_eq!(id, read(l));
            if l.starts_with("pending ") {
                assert!(accept.insert(id));
                *hist.entry(id[0]).or_insert(0) += 1;
                continue;
            }
            let m = a.keys[id[0]][0] + 8;
            assert!(m >= 11);
            let (p, q) = match l.split_whitespace().next().unwrap() {
                "base" => (0, 0),
                "first" => (1, 0),
                "second" => (0, 2),
                "both" => (1, 2),
                _ => unreachable!(),
            };
            let co = nums(
                l.split("row ")
                    .nth(1)
                    .unwrap()
                    .replace("witness-index", " ")
                    .as_str(),
            );
            assert_eq!(co.len(), 8);
            let j = usize::try_from(co[7]).unwrap();
            assert!(j < 7);
            let coeff = |i: usize| -> i64 {
                let v = |d, r, b, c| {
                    a.rows
                        .get(&[m - d, r, b, c, if d == 0 { 1 } else { 0 }])
                        .map_or(0, |row| row[i])
                };
                4 * v(0, 1, 1, 1) + 2 * (p + q) * v(0, 3, 1, 1) + 2 * q * v(0, 3, 3, 1)
                    - v(1, 2, 0, 0)
                    - 2 * v(1, 2, 2, 0)
                    - p * v(1, 4, 0, 0)
                    - q * v(1, 4, 2, 0)
            };
            let w = id.map(coeff);
            assert_eq!(co[..7], w);
            let all = nums(s);
            let rays = &all[7..];
            assert!(rays.len() >= 7 && rays.len() % 7 == 0);
            let pass = |weights: [i64; 7]| -> bool {
                let mut used = false;
                for x in rays.chunks(7) {
                    let dot: i128 = (0..7)
                        .map(|k| i128::from(weights[k]) * i128::from(x[k]))
                        .sum();
                    if dot < 0 || (dot == 0 && x[j] > 0) {
                        return false;
                    }
                    used |= x[j] > 0;
                }
                used
            };
            assert!(pass(w));
            assert!(!pass(w.map(|b| -b)));
            corrupt += 1;
            if id == halt {
                println!("capped support {id:?} rejected by {w:?}");
            }
            over += usize::from(witnessed.contains(&id));
            out += 1;
        }
        assert!(acks.next().unwrap().starts_with("94 earlier"));
        assert!(acks.next().is_none());
        assert_eq!(passed.len(), dead.len() + out + accept.len());
        assert_eq!((out, accept.len()), (2857, 6620));
        println!("face cuts {} integer empty {} new {} (including {} earlier weak witnesses); sign changes rejected {corrupt}; open {}",live.len()-passed.len(),dead.len(),out,over,accept.len());
        println!("open by leading ID {hist:?}");
    }
}
fn main() {
    join::go()
}
