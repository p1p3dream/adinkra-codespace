include!("c1_lib.rs");
fn main() {
    let mut plan = M::new();
    for s in include_str!("t_tail.log").lines() {
        let a = nums(s);
        let w: W = a[..5].try_into().unwrap();
        let q = nums(s.split_once("gcd ").unwrap().1.split(']').next().unwrap());
        let (id, c, d) = match &q[..] {
            [1] => continue,
            [75, 26] | [5625, 3900, 676] => (26, 75, 26),
            [15, 14] => (14, 15, 14),
            [-15, 8] => (8, -15, 8),
            _ => panic!(),
        };
        let s = -c * power(d, P - 2) % P;
        plan.insert(w, (id, s));
    }
    each(|w, n, m, r| {
        if let Some((i, t)) = plan.remove(&w) {
            bound(i, w, n, m, &single(&r[9], n, Some(t)), &r[0]);
        }
    });
    assert!(plan.is_empty());
}
