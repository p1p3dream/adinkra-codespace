include!("j21core.rs");
fn main() {
    let g = vector();
    for (r, dims) in [[2, 1], [2, 3], [4, 7], [4, 6], [0, 3], [0, 0]]
        .into_iter()
        .enumerate()
    {
        for (h, n) in dims.into_iter().enumerate() {
            let vv = inputs(h, 21 + 2 * r, r, &g);
            assert_eq!(n, vv.len());
            for v in vv {
                println!("vec {r} {h} {v:?}")
            }
        }
    }
}
