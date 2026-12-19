use std::collections::BTreeMap as M;
type W = [i128; 5];
fn ints(s: &str) -> Vec<i128> {
    s.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|t| !t.is_empty())
        .map(|c| c.parse().unwrap())
        .collect()
}
fn wt(v: &[i128]) -> W {
    v[..5].try_into().unwrap()
}
fn main() {
    let mut bank = M::new();
    let mut mult = 0;
    for l in include_str!("pencil_exact.log")
        .lines()
        .filter(|s| s.starts_with("["))
    {
        let v = ints(l);
        let mut w = wt(&v);
        w[4] = w[4].abs();
        if let Some(a) = bank.insert(w, v[6]) {
            assert_eq!(a, v[6]);
        }
        mult += v[6];
    }
    assert_eq!((bank.len(), mult), (19, 36));
    let mut prev = M::new();
    for l in include_str!("lower-special36960.log")
        .lines()
        .filter(|s| s.starts_with("weight "))
    {
        let a = ints(l);
        prev.insert(wt(&a), a[7]);
    }
    let n = bank.len();
    let mut ct = 0;
    for log in [include_str!("j369.log"), include_str!("j369_boundary.log")] {
        let mut it = log.lines();
        while let Some(s) = it.next() {
            if !s.starts_with("J ") {
                continue;
            }
            let a = ints(s);
            let w = wt(&a);
            let [cols, r, _, joint, pure, _, dim, _, cost]: [i128; 9] = a[5..].try_into().unwrap();
            assert!(cost < 15000000);
            if w == [2, 2, 2, 2, 0] {
                assert_eq!(r, 0)
            } else {
                assert_eq!(bank.remove(&w), Some(r))
            }
            let ch = include_str!("g_char.txt")
                .lines()
                .map(ints)
                .find(|v| wt(v) == w)
                .unwrap();
            assert_eq!(cols, ch[7] - ch[8] + r);
            assert_eq!(joint - pure, dim);
            assert!(dim <= 2 && dim <= r);
            if dim != 0 {
                let p = it
                    .next()
                    .unwrap()
                    .strip_prefix("patterns {{")
                    .unwrap()
                    .trim_end_matches('}');
                let mut data = vec![];
                for l in p.split("}, {") {
                    let v = ints(l);
                    let mut arr = [0i128; 4];
                    for a in v.chunks_exact(2) {
                        arr[a[0] as usize] = a[1]
                    }
                    for i in [0, 2] {
                        assert_eq!(5 * arr[i] + 6 * arr[i + 1], 0)
                    }
                    data.push([arr[0], arr[2]]);
                }
                if dim == 2 {
                    assert!(data
                        .iter()
                        .any(|x| data.iter().any(|y| x[0] * y[1] != x[1] * y[0])))
                } else {
                    assert!(data.iter().any(|x| x[0] != 0))
                }
                ct += 1;
            }
            if let Some(loss) = prev.remove(&w) {
                assert_eq!(cols - pure, loss);
                println!("{w:?} joint raw loss at 5:1 = {loss}");
            }
        }
    }
    assert!(bank.is_empty() && prev.is_empty());
    let mut b = 1;
    for s in include_str!("join36960.log")
        .lines()
        .filter(|s| s.starts_with("5:1 ["))
    {
        let v = ints(s);
        assert!(v[8] > 0 || s.ends_with("true"));
        b += v[7] * v[8];
    }
    assert_eq!(b, -1);
    println!(
        "{n} nonnegative types, {ct} residual spaces; only factor x-5y, adjoint upper bound {b}"
    );
}
