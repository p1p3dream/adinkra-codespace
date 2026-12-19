// Exact first Bocksteins of the ordinary gauge tower, stacked over momentum directions.
use std::collections::BTreeMap;
type Col = BTreeMap<(usize, usize), i64>;
fn wedge(i: usize, b: usize) -> Option<(usize, i64)> {
    let k = 1 << i;
    if b & k != 0 {
        return None;
    }
    Some((b | k, (-1i64).pow((b & (k - 1)).count_ones())))
}
fn labels(n: u32) -> Vec<usize> {
    (0usize..2048).filter(|x| x.count_ones() == n).collect()
}
fn add(c: &mut Col, index: (usize, usize), v: i64) {
    assert!(c.insert(index, v).is_none());
}
fn gram(cs: &[Col]) -> BTreeMap<i64, usize> {
    let mut out = BTreeMap::new();
    for (i, x) in cs.iter().enumerate() {
        for (j, y) in cs.iter().enumerate() {
            let z: i64 = x.iter().map(|(k, v)| v * y.get(k).unwrap_or(&0)).sum();
            if i == j {
                *out.entry(z).or_default() += 1;
            } else {
                assert_eq!(z, 0);
            }
        }
    }
    out
}
fn main() {
    let one = labels(1);
    let two = labels(2);
    let mut a = vec![Col::new(); 98];
    let mut b = vec![Col::new(); 11];
    let mut c = Col::new();
    for i in 0..11 {
        for j in 0..11 {
            add(
                &mut a[j],
                (i, 11 * i.min(j) + i.max(j)),
                if i == j { 2 } else { 1 },
            );
            if let Some((u, s)) = wedge(i, one[j]) {
                add(&mut b[j], (i, 11 + two.binary_search(&u).unwrap()), s)
            }
        }
        for (j, &m) in two.iter().enumerate() {
            if let Some((u, s)) = wedge(i, m) {
                add(&mut a[11 + j], (i, 121 + u), s)
            }
        }
        for j in 0..32 {
            add(&mut a[66 + j], (i, 3000 + i * 32 + j), 1)
        }
        add(&mut c, (i, i), 1);
    }
    let (ga, gb, gc) = (gram(&a), gram(&b), gram(&[c]));
    println!("integer Gram diagonal multiplicities: K {ga:?}, r {gb:?}, s {gc:?}");
    assert_eq!(ga, BTreeMap::from([(14, 11), (9, 55), (11, 32)]));
    assert_eq!(gb, BTreeMap::from([(10, 11)]));
    assert_eq!(gc, BTreeMap::from([(11, 1)]));
    let mut wrong = a.clone();
    wrong[11].clear();
    assert_eq!(gram(&wrong)[&0], 1);
    let mut one_direction = a;
    for x in &mut one_direction {
        x.retain(|&(i, _), _| i == 0)
    }
    assert_eq!(gram(&one_direction)[&0], 10);
    println!("one-direction K loses 10 columns; omitted full column loses 1; all-direction injectivities 98,11,1");
}
