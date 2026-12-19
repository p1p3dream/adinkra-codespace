include!("gd_linear.rs");
fn cols9(h: usize, g: &Vector) -> Vec<usize> {
    let mut m = Map::<W, Vec<usize>>::new();
    for i in 1..=11 {
        for j in i..=11 {
            let b = add(g.weight[i - 1], g.weight[j - 1]);
            m.entry(add(HIGH[h], b).map(|v| -v))
                .or_default()
                .push((i << 32) | (j << 36));
        }
    }
    let mut a = Map::<(W, usize), Vec<usize>>::new();
    for x in 0..65536usize {
        let n = x.count_ones() as usize;
        if n <= 9 {
            a.entry((ext(x), n)).or_default().push(x)
        }
    }
    let mut out = vec![];
    let mut counts = Map::new();
    for (w, tags) in m {
        let mut n = 0;
        for y in 0..65536usize {
            let l = y.count_ones() as usize;
            if l > 9 {
                continue;
            }
            let z = add(w, ext(y << 16).map(|v| -v));
            if let Some(xs) = a.get(&(z, 9 - l)) {
                n += xs.len();
                for &t in &tags {
                    for &x in xs {
                        out.push((y << 16) | t | x)
                    }
                }
            }
        }
        let mut a = w;
        if h == 0 {
            a.sort()
        } else {
            a[0..2].sort();
            a[2..5].sort()
        }
        *counts.entry(a).or_insert(0) += n * tags.len();
    }
    println!("h{h} total {} {counts:?}", out.len());
    out
}
fn main() {
    let g = vector();
    println!("{:?}", g.weight);
    for h in 0..2 {
        let _ = cols9(h, &g);
    }
}
