include!("j23core.rs");
fn main() {
    let g = vector();
    for (r, dims) in [[1, 1], [2, 3], [3, 5], [0, 3], [0, 0]]
        .into_iter()
        .enumerate()
    {
        for (h, n) in dims.into_iter().enumerate() {
            let vv = inputs(h, 23 + 2 * r, r, &g);
            assert_eq!(n, vv.len());
            for v in vv {
                println!("vec {r} {h} {v:?}")
            }
        }
    }
}
