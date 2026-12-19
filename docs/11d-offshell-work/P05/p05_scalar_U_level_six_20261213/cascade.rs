#[allow(dead_code)]
mod base {
    include!("marker.rs");
    pub fn run() {
        let mut layers: Vec<BTreeMap<W, Vec<V>>> = vec![];
        for d in 0..6 {
            let mut todo = vec![([0; 5], 0)];
            while todo.last().unwrap().1 < 5 {
                let mut more = vec![];
                for (a, j) in todo {
                    for v in (d % 2..=d).step_by(2) {
                        if j > 0 && v > a[j - 1] {
                            continue;
                        }
                        let mut b = a;
                        b[j] = v;
                        more.push((b, j + 1));
                    }
                }
                todo = more;
            }
            let mut a = BTreeMap::new();
            for (w, _) in todo {
                let z = hw(d as u32, w);
                if z.is_empty() {
                    continue;
                }
                assert_eq!(z.len(), 1);
                a.insert(w, z);
            }
            let full: C = a.keys().map(|&w| dim(w)).sum();
            assert_eq!(full, [1, 32, 496, 4960, 35960, 201376][d as usize]);
            println!("theta {d}: {full} in {} types", a.len());
            layers.push(a);
        }
        let h = hw(6, L);
        let mut edges = vec![];
        let mut tests = vec![(0i128, 1i128)];
        for (&m, src) in &layers[5] {
            let Some(s) = (0..32).find(|&s| wt(s) == diff(L, m)) else {
                continue;
            };
            let a = wedge(s, &src[0], &h[0]);
            let b = wedge(s, &src[0], &h[1]);
            assert!(a != 0 || b != 0);
            edges.push((m, a, b));
            let k = gcd(a, b) * b.signum();
            tests.push((-b / k, a / k));
        }
        tests.sort_unstable();
        tests.dedup();
        assert_eq!(tests.len(), 8);
        let mut least = 999999;
        for (x, y) in tests {
            let mut here = vec![L];
            let mut total = dim(L);
            let mut dims = vec![];
            for d in (0..=5).rev() {
                let nxt: Vec<W> = if d == 5 {
                    edges
                        .iter()
                        .filter(|(_, a, b)| a * x + b * y != 0)
                        .map(|&(w, _, _)| w)
                        .collect()
                } else {
                    layers[d]
                        .iter()
                        .filter(|(&w, z)| {
                            here.iter().any(|&p| {
                                (0..32).any(|s| {
                                    wt(s) == diff(p, w)
                                        && wedge(s, &z[0], &layers[d + 1][&p][0]) != 0
                                })
                            })
                        })
                        .map(|(&w, _)| w)
                        .collect()
                };
                let n: C = nxt.iter().map(|&w| dim(w)).sum();
                total += n;
                dims.push(n);
                here = nxt;
            }
            let miss = edges
                .iter()
                .filter(|(_, a, b)| a * x + b * y == 0)
                .map(|(w, _, _)| dynk(*w))
                .collect::<Vec<_>>();
            println!("({x}:{y}) missed {miss:?}, levels 5..0 {dims:?}, total incl marker {total}");
            least = least.min(total);
        }
        println!("minimum number of independent components in descent {least}");
    }
}
fn main() {
    base::run();
}
