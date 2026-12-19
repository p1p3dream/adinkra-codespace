// Exact B5 vector tensor decomposition, in doubled orthogonal weights.
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
};
type W = [i64; 5];
const RHO: W = [9, 7, 5, 3, 1];
const START: [W; 3] = [[10, 4, 0, 0, 0], [11, 3, 1, 1, 1], [10, 2, 2, 2, 0]];
fn neighbors(w: W) -> BTreeMap<W, i32> {
    let mut d = BTreeMap::new();
    for j in 0..11 {
        let mut u = w;
        for i in 0..5 {
            u[i] += RHO[i]
        }
        if j < 10 {
            u[j / 2] += if j % 2 == 0 { 2 } else { -2 };
        }
        if u.contains(&0) || (0..5).any(|a| (a + 1..5).any(|b| u[a].abs() == u[b].abs())) {
            continue;
        }
        let neg = u.iter().filter(|x| **x < 0).count()
            + (0..5)
                .map(|a| (a + 1..5).filter(|&b| u[a].abs() < u[b].abs()).count())
                .sum::<usize>();
        u = u.map(i64::abs);
        u.sort_unstable_by(|a, b| b.cmp(a));
        for i in 0..5 {
            u[i] -= RHO[i];
        }
        *d.entry(u).or_insert(0) += if neg % 2 == 0 { 1 } else { -1 };
    }
    d.retain(|_, v| *v != 0);
    assert!(d.values().all(|&v| v == 1));
    d
}
fn dim(w: W) -> i128 {
    fn gcd(mut a: i128, mut b: i128) -> i128 {
        while b != 0 {
            (a, b) = (b, a % b)
        }
        a
    }
    let z: W = std::array::from_fn(|i| w[i] + RHO[i]);
    let (mut n, mut d) = (1i128, 1i128);
    let mut push = |x: i64, y: i64| {
        let (mut x, mut y) = (i128::from(x), i128::from(y));
        for (a, b) in [(&mut x, &mut d), (&mut n, &mut y)] {
            let g = gcd(*a, *b);
            *a /= g;
            *b /= g
        }
        let g = gcd(x, y);
        n *= x / g;
        d *= y / g;
    };
    for i in 0..5 {
        push(z[i], RHO[i]);
        for j in i + 1..5 {
            push(z[i] * z[i] - z[j] * z[j], RHO[i] * RHO[i] - RHO[j] * RHO[j])
        }
    }
    assert_eq!(d, 1);
    n
}
fn wt(w: W) -> String {
    w.iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(",")
}
fn tower(w: W) -> Option<(usize, i64)> {
    START.iter().enumerate().find_map(|(i, l)| {
        (l[1..] == w[1..] && w[0] >= l[0] && (w[0] - l[0]) % 2 == 0)
            .then_some((i, (w[0] - l[0]) / 2))
    })
}
fn main() {
    let root = env::args().nth(1).unwrap();
    let mut all = BTreeSet::new();
    let mut need = BTreeSet::new();
    let (mut routes, mut zroutes) = (0, 0);
    let mut unique = BTreeMap::new();
    println!("tower\trelation_mu_doubled\tpreimage_nu_doubled\tnu_dimension\tharmonic_degree_max\tmatched_null_read");
    for (i, &l) in START.iter().enumerate() {
        let label = [44, 128, 84][i];
        let mut top = l;
        top[0] += 2;
        let mut rel = neighbors(l);
        assert!(rel.remove(&top).is_some());
        assert_eq!(rel.len(), [4, 5, 4][i]);
        let archive = fs::read_to_string(&root).unwrap();
        for mu in rel.keys() {
            let enc = format!("\"mu\":[{}]", wt(*mu));
            assert!(archive.contains(&enc));
            let p = neighbors(*mu);
            assert_eq!(p.keys().map(|&v| dim(v)).sum::<i128>(), 11 * dim(*mu));
            for nu in p.keys() {
                let req = tower(*nu);
                routes += 1;
                all.insert(*nu);
                *unique.entry(*nu).or_insert(0) += 1;
                if req.is_some() {
                    need.insert(*nu);
                    zroutes += 1
                }
                let q = req
                    .map(|(s, k)| format!("{}[start+{}]", [44, 128, 84][s], k))
                    .unwrap_or_else(|| "automatic_zero_in_C".into());
                println!(
                    "{}\t{}\t{}\t{}\t{}\t{}",
                    label,
                    wt(*mu),
                    wt(*nu),
                    dim(*nu),
                    nu[0] / 2 + 10,
                    q
                );
            }
        }
    }
    eprintln!("13 relations; {} incidence channels; {} distinct coefficient types; {} incidences in C; {} distinct types needing matched read; other {} are automatic in Y once S-membership holds",routes,all.len(),zroutes,need.len(),all.len()-need.len());
}
