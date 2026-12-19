fn d5(w: &[i64]) -> i128 {
    let mut a = 1i128;
    let mut b = 1i128;
    let rho = [8i128, 6, 4, 2, 0];
    for i in 0..5 {
        for j in i + 1..5 {
            let x = rho[i] + w[i] as i128;
            let y = rho[j] + w[j] as i128;
            a *= x * x - y * y;
            b *= rho[i] * rho[i] - rho[j] * rho[j];
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
fn read(row: &str) -> Vec<i64> {
    row.replace(['[', ']', ','], "")
        .split_whitespace()
        .filter_map(|x| x.parse().ok())
        .collect()
}
fn main() {
    let mut upper = std::collections::BTreeMap::new();
    for l in std::fs::read_to_string("mix_support.txt").unwrap().lines() {
        let a = read(l);
        if a[6] > 0 {
            assert!(upper.insert(a[..5].to_vec(), a[6]).is_none())
        }
    }
    let u = upper
        .iter()
        .map(|(w, m)| d5(w) * (*m as i128) * if w[4] == 0 { 1 } else { 2 })
        .sum::<i128>();
    assert_eq!((u, upper.len()), (12912594, 79));
    let mut n = 0;
    let mut s = 0;
    for l in std::fs::read_to_string("last63.log")
        .unwrap()
        .lines()
        .filter(|x| x.starts_with("exact "))
    {
        let a = read(l);
        let w = &a[..5];
        let k = a[7] - a[6];
        assert!(k > 0 && k <= upper[w] && w != [8, 0, 0, 0, 0] && a[8] == a[7]);
        let b = d5(w) * if w[4] == 0 { 1 } else { 2 } * k as i128;
        println!("{w:?} multiplicity >= {k} dim {} signed total {b}", d5(w));
        n += b;
        s += 1;
    }
    assert_eq!(s, 2);
    assert_eq!(d5(&[8, 0, 0, 0, 0]), 660);
    println!(
        "outside scalar {n}..{}; all {}..{u} per simple",
        u - 660,
        n + 660
    );
}
