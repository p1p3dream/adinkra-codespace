// Exact lower bounds for principal determinant terms.
// In each case the two sides of the cut have odd size.
fn rec(h: &[i32], p: &mut [usize], i: usize, cut: i32, no: i32, m: &mut [i32; 4]) {
    if i < p.len() {
        for j in i..p.len() {
            p.swap(i, j);
            rec(h, p, i + 1, cut, no, m);
            p.swap(i, j)
        }
        return;
    }
    let mut cross = false;
    let mut cost = 0;
    for (j, &k) in p.iter().enumerate() {
        let (a, b) = (h[j], h[k]);
        cross |= (a < cut) != (b < cut);
        cost += if a != b {
            (a - b).abs()
        } else if j < k && a != no {
            0
        } else {
            2
        };
    }
    if h.len() == 6 {
        if cross {
            m[3] = m[3].min(cost)
        }
    } else {
        let k = if h[2] < cut {
            0
        } else if h[0] >= cut {
            1
        } else {
            2
        };
        m[k] = m[k].min(cost);
    }
}
fn main() {
    for (d, h, no) in [
        (641, [1, 2, 2, 4, 5, 5], 5),
        (650, [0, 0, 2, 4, 4, 5], -1),
        (641, [1, 2, 2, 4, 5, 5], -1),
    ] {
        let mut m = [99; 4];
        for b in 1..=63u32 {
            if b.count_ones() != 3 && b != 63 {
                continue;
            }
            let w: Vec<_> = (0..6).filter(|j| b >> j & 1 != 0).map(|j| h[j]).collect();
            rec(&w, &mut (0..w.len()).collect::<Vec<_>>(), 0, 4, no, &mut m)
        }
        println!("{d} zero on {no}: low/high/mixed triple, full crossing {m:?}");
    }
}
