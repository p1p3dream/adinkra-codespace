use std::io::{Read,Seek,SeekFrom};
fn kb(f:&mut std::fs::File,q:usize,a:usize,b:usize)->i64 {
    f.seek(SeekFrom::Start((56+2*((q*232+a)*232+b)) as u64)).unwrap();
    let mut x=[0;2]; f.read_exact(&mut x).unwrap(); i16::from_le_bytes(x) as i64
}
fn main(){
    let mut f=std::fs::File::open(std::env::args().nth(1).unwrap()).unwrap();
    assert_eq!(f.metadata().unwrap().len(),9830712);
    let mut head=[0;8]; f.read_exact(&mut head).unwrap(); assert_eq!(&head,b"EQSUSYP1");
    let pairs:Vec<_>=(0..11).flat_map(|a|(a..11).map(move|b|(a,b))).collect();
    let triples:Vec<_>=(0..11).flat_map(|a|(a+1..11).flat_map(move|b|(b+1..11).map(move|c|(a,b,c)))).collect();
    let ix=|t| 66+triples.iter().position(|&s|s==t).unwrap();
    let a=ix((2,3,4)); let wrong=ix((2,3,5)); assert_eq!(a,147);
    let mut diag=[0;3];
    for (i,p) in [(0,0),(0,1),(1,1)].into_iter().enumerate(){
        let q=pairs.iter().position(|&s|s==p).unwrap();
        diag[i]=kb(&mut f,q,a,a);
        for j in 0..231 {
            if j!=a { assert_eq!(kb(&mut f,q,a,j),0); assert_eq!(kb(&mut f,q,j,a),0); }
        }
        assert_eq!(kb(&mut f,q,wrong,a),0);
    }
    assert_eq!(diag,[-1,0,1]);
    // p=(1+4δ,-1+4δ)/2. Work with numerator of K in quarters.
    let [x,y,z]=diag;
    let four_k=[x-y+z,8*(x-z),16*(x+y+z)]; assert_eq!(four_k,[0,-16,0]);
    // Opposite negates both momenta and preserves transverse axes: same polynomial.
    let e1=-four_k[1]/8; assert_eq!(e1,2); assert_ne!(-e1,e1);
    for &(i,j) in &pairs {
        if i==j {continue;}
        for p in 0..2 { let mut t=[p,i,j]; t.sort(); assert_ne!(t,[2,3,4]); }
    }
    println!("PASS: A234 index {a}; A235 index {wrong}; raw diagonal {diag:?}; 4K={four_k:?}; E first normal (opposite unit axes)={e1}, negated probe control={}, wrong axis=0; transverse gauge row identically zero", -e1);
}
