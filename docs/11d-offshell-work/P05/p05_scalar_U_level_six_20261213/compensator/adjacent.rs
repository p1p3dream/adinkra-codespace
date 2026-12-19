#![allow(dead_code)]
include!("../minimal_tower/edge641/algebra.inc");
include!("alternate.inc");
fn dot(a: G, b: G) -> i64 {
    (0..16)
        .map(|j| {
            if im(a, j) == im(b, j) {
                sg(a, j) * sg(b, j)
            } else {
                0
            }
        })
        .sum()
}
type Tensor = Vec<(usize, G, i64)>;
fn project9(t: &Tensor, gs: &[G]) -> Tensor {
    let mut q = vec![];
    for &(a, u, c) in t {
        q.push((a, u, 9 * c));
        for j in 0..9 {
            q.push((j, mul(mul(u, gs[a]), gs[j]), -c));
        }
    }
    q
}
fn transfer(a: &Tensor, b: &Tensor, g: G) -> i64 {
    let mut out = 0;
    for &(i, u, c) in a {
        for &(j, v, d) in b {
            if i == j {
                out += c * d * dot(u, mul(g, v));
            }
        }
    }
    out
}
fn frame(gs: &[G]) {
    let blades = (0u32..512)
        .filter(|x| x.count_ones() % 2 == 0)
        .map(|x| prod(gs, x))
        .collect::<Vec<_>>();
    assert_eq!(blades.len(), 256);
    for (i, &v) in blades.iter().enumerate() {
        for (j, &w) in blades.iter().enumerate() {
            assert_eq!(dot(v, w), 16 * i64::from(i == j));
        }
    }
    let mut n = 0;
    let mut pos = 0;
    let mut neg = 0;
    for a in 0..9 {
        for b in a + 1..9 {
            let w = mul(gs[b], gs[a]);
            let z = project9(&vec![(a, gs[b], 1), (b, gs[a], -1)], gs);
            for i in 0..9 {
                let y = project9(&vec![(i, eye(), 1)], gs);
                for j in 0..9 {
                    let sign = i64::from((i, j) == (a, b)) - i64::from((i, j) == (b, a));
                    assert_eq!(dot(w, mul(gs[j], gs[i])), 16 * sign);
                    assert_eq!(dot(gs[i], mul(gs[j], w)), 16 * sign);
                    let c = transfer(&z, &y, gs[j]);
                    let d = transfer(&y, &z, gs[j]);
                    assert_eq!((c, d), (1008 * sign, 1008 * sign));
                    if sign != 0 {
                        assert_ne!(c, 1296 * sign);
                        assert_ne!(d, -c);
                    }
                    n += 1;
                    pos += usize::from(sign == 1);
                    neg += usize::from(sign == -1);
                }
            }
        }
    }
    assert_eq!((n, pos, neg), (2916, 36, 36));
    println!("256 orthogonal even blades; {n} ordered tests per transfer each direction, +{pos}, -{neg}, {} zero; Gram 16 and 1008/81",n-pos-neg);
}
fn main() {
    frame(&gamma());
    frame(&alternate());
    let mut kept = vec![];
    let mut count = 0;
    for (i, s) in include_str!("three.log")
        .lines()
        .filter(|s| s.starts_with("types"))
        .enumerate()
    {
        let labels = s
            .split("rays")
            .next()
            .unwrap()
            .split(|x: char| !x.is_ascii_digit())
            .filter_map(|x| x.parse::<i32>().ok())
            .collect::<Vec<_>>();
        assert_eq!(labels.len(), 15);
        let h = [labels[0], labels[5], labels[10]];
        let n = *h.iter().max().unwrap();
        if h.contains(&(n - 1)) {
            kept.push(i + 1);
        }
        if i == 10 {
            assert_eq!(labels, [4, 4, 0, 0, 0, 5, 1, 1, 1, 1, 5, 3, 1, 1, 1]);
        }
        count += 1;
    }
    assert_eq!((count, kept.as_slice()), (14, &[3usize, 7, 11][..]));
    println!("top neighbour: {kept:?} of {count}; lines 3 and 7 previously excluded");
    let rows = [[1, -1, 0, 0], [0, 0, 1, -1], [0, 1, -1, 0], [-1, 0, 0, 1]];
    let sum: [i32; 4] = std::array::from_fn(|j| rows.iter().map(|v| v[j]).sum());
    assert_eq!(sum, [0; 4]);
    for v in rows {
        assert_ne!(v, [0; 4]);
    }
    println!("line 11: multiplicities in order B1,A1,B2,A2; sum {sum:?} <= -a; any missing transfer breaks cancellation");
}
