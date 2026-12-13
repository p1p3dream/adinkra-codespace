// Actual normal model in its active Morita frame: jets store the constant and
// linear coefficients in delta. Different lift slopes must give the same class.
#[derive(Clone,Copy,Default,Debug,Eq,PartialEq)]
struct J(i32,i32);
impl J{fn delta(self)->Self{J(0,self.0)}}
fn main(){
    let mut independent=0;
    for i in 0usize..256{
        let unit = J(0,3); // unit equation image vanishes in the selected cokernel
        for slope in [-2,0,5]{
            let field:Vec<_>=(0..256).map(|j|J(i32::from(i==j),if j==(i^3){slope}else{0})).collect();
            let result:Vec<_>=field.iter().map(|v|v.delta()).collect();
            assert!(result.iter().all(|j|j.0==0)); // cycles at null
            // In a split unit pair a lift contributes an arbitrary unit equation to the
            // divided normal. The cokernel projection discards it, not a new field gauge.
            let lift=std::iter::once(unit).chain(result.iter().copied());
            let c:Vec<_>=lift.skip(1).map(|j|j.1).collect();
            assert_eq!(c.iter().filter(|&&v|v!=0).count(),1);assert_eq!(c[i],1);
            assert!(result.iter().map(|&v|v.delta()).all(|j|j==J(0,0))); // double zero loses the read
            independent+=1;
        }
    }
    println!("256 distinct connecting-class pivots, {independent} two-jet lift checks, unit equation projected; delta-squared mutation loses every first-normal pivot");
}
