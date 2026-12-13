use std::{
    fs,
    io::{self, BufRead},
};
fn grp(x: usize) -> usize {
    5 * (x & 1) + (x & 30).count_ones() as usize
}
fn main() {
    let p: i64 = std::env::args().nth(1).unwrap().parse().unwrap();
    let b = fs::read(std::env::args().nth(2).unwrap()).unwrap();
    let mut ix = 0;
    let mut labels = vec![];
    let u = |i| u32::from_le_bytes(b[i..i + 4].try_into().unwrap()) as usize;
    assert_eq!(u(0), 22);
    ix += 4;
    for _ in 0..22 {
        let n = u(ix);
        ix += 4;
        let g = grp(b[ix + 1] as usize);
        for _ in 0..n {
            assert_eq!(g, grp(b[ix + 1] as usize));
            ix += 6;
        }
        labels.push(g);
    }
    assert_eq!(ix, b.len());
    println!("{labels:?}");
    let mut rows = vec![];
    for line in io::stdin().lock().lines() {
        let line = line.unwrap();
        let (k, v) = line.split_once('[').unwrap();
        let a: Vec<u16> = k.split_whitespace().map(|s| s.parse().unwrap()).collect();
        let d = a[0] + 16 - a[2].count_ones() as u16;
        if d <= 3 {
            assert_eq!(d, 3);
            let row: Vec<i64> = v
                .trim_end_matches(']')
                .split(',')
                .take(22)
                .map(|s| s.trim().parse().unwrap())
                .collect();
            assert_eq!(row.len(), 22);
            rows.push(row)
        }
    }
    assert_eq!(rows.len(), 21);
    let mut ok = vec![];
    for mask in 1..1024 {
        let ids: Vec<usize> = (0..22).filter(|&i| mask & (1 << labels[i]) != 0).collect();
        if ids.len() > 11 {
            continue;
        }
        let mut r = 0;
        let mut v = rows.clone();
        for &c in &ids {
            let Some(k) = (r..v.len()).find(|&k| v[k][c] != 0) else {
                break;
            };
            v.swap(r, k);
            for j in r + 1..v.len() {
                let x = v[j][c];
                let y = v[r][c];
                for &d in &ids {
                    v[j][d] = (v[j][d] * y - v[r][d] * x).rem_euclid(p)
                }
            }
            r += 1;
        }
        if r == ids.len() {
            let dim = (0usize..256)
                .filter(|&x| x.count_ones() % 2 == 0 && mask & (1 << grp(x)) != 0)
                .count();
            ok.push((dim, mask));
        }
    }
    let mut ids: Vec<_> = ok.iter().map(|x| x.1).collect();
    ids.sort();
    println!("hits {ids:?}");
    ok.sort();
    println!(
        "p {p} {} full: top {:?}",
        ok.len(),
        ok.iter().rev().take(6).collect::<Vec<_>>()
    );
    println!(
        "splits {:?}",
        ok.iter()
            .filter(|&&(n, m)| m < 512 && ok.contains(&(128 - n, 1023 - m)))
            .take(10)
            .collect::<Vec<_>>()
    );
    println!(
        "singles {:?}",
        ok.iter()
            .filter(|&&(_, m): &&(usize, i32)| m.count_ones() == 1)
            .collect::<Vec<_>>()
    );
}
