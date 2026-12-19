use std::io::{self, BufRead};
fn main() {
    let p: i64 = std::env::args().nth(1).unwrap().parse().unwrap();
    let mut rows = vec![];
    let mut ns = [0; 6];
    for line in io::stdin().lock().lines() {
        let l = line.unwrap();
        let (k, v) = l.split_once('[').unwrap();
        let a: Vec<u16> = k.split_whitespace().map(|z| z.parse().unwrap()).collect();
        let d = a[0] + 16 - a[2].count_ones() as u16;
        ns[d as usize] += 1;
        if d != 1 && d != 3 {
            assert_eq!(d, 5);
            continue;
        }
        let row: Vec<i64> = v
            .trim_end_matches(']')
            .split(',')
            .take(22)
            .map(|s| s.trim().parse().unwrap())
            .collect();
        assert_eq!(row.len(), 22);
        rows.push((a, row));
    }
    let mut r = 0;
    let mut piv = vec![];
    for col in 0..22 {
        let Some(k) = (r..rows.len()).find(|&k| rows[k].1[col] != 0) else {
            continue;
        };
        rows.swap(r, k);
        piv.push(col);
        for j in 0..rows.len() {
            if j == r {
                continue;
            }
            let x = rows[j].1[col];
            let y = rows[r].1[col];
            for u in 0..22 {
                rows[j].1[u] = (rows[j].1[u] * y - x * rows[r].1[u]).rem_euclid(p)
            }
        }
        r += 1;
    }
    println!("p={p} counts={ns:?} low rank={r} piv={piv:?}");
}
