include!("c1_lib.rs");
fn main() {
    each(|w, n, m, r| {
        for j in 1..=7 {
            bound(j, w, n, m, &r[j], &r[0]);
        }
        for j in 8..10 {
            for (a, t) in [Some(0), None].into_iter().enumerate() {
                bound(2 * j + a, w, n, m, &single(&r[j], n, t), &r[0]);
                bound(2 * j + a + 4, w, n, m, &single(&r[0], n, t), &r[j]);
            }
        }
    });
}
