use std::collections::{BTreeMap as Map, BTreeSet as Set};
type W = [i32; 5];
fn main() {
    let rho: W = [9, 7, 5, 3, 1];
    let mut seen = Map::from([(rho, 0)]);
    for i in 0..25 {
        let new: Vec<_> = seen
            .iter()
            .filter(|(_, j)| **j == i)
            .map(|(v, _)| *v)
            .collect();
        for mut u in new {
            for k in 0..5 {
                let v = u;
                if k == 4 {
                    u[k] *= -1;
                } else {
                    u.swap(k, k + 1);
                }
                seen.entry(u).or_insert(i + 1);
                u = v;
            }
        }
    }
    assert_eq!(seen.len(), 3840);
    let mut rows = Set::new();
    for (&u, &j) in &seen {
        if u[0] < u[1] || u[2] < u[3] || u[3] < u[4] || u[4] < 0 {
            continue;
        }
        let offset = (u[0] + u[1] - 16) / 2 + j;
        let dom = u[0] + u[1] >= 0;
        rows.insert((j, u, offset, dom));
    }
    assert_eq!(rows.len(), 40);
    for (j, u, offset, dom) in rows {
        println!("{j} {u:?} {offset} {dom}");
    }
}
