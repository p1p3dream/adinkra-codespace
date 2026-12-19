include!("j21core.rs");
fn main() {
    let g = vector();
    for (r, dims) in [[2,2],[4,4]]
        .into_iter()
        .enumerate()
    {
        for (h, n) in dims.into_iter().enumerate() {
            let vv = inputs(h, 19 + 2 * r, r, &g);
            assert_eq!(n, vv.len());
            for v in vv {
                println!("vec {r} {h} {v:?}")
            }
        }
    }
}
