fn sign(n:u32)->i64{if n%2==0{1}else{-1}}
fn h(i:usize)->i64{sign((i&5).count_ones())}
fn q(i:usize,x:u8)->Option<(u8,i64)>{
 let j=i.min(15-i);let b=1<<j;
 if (x&b!=0)==(i<8){return None}
 Some((x^b,sign((x&(b-1)).count_ones())*if i<8{1}else{2*h(i)}))
}
fn qword(w:&[usize],x:u8)->Option<(u8,i64)>{
 let(mut x,mut a)=(x,1);for &i in w.iter().rev(){let (y,b)=q(i,x)?;x=y;a*=b;}Some((x,a))
}
fn ph(c:i64,n:i64)->(i64,i64){match n.rem_euclid(4){0=>(c,0),1=>(0,c),2=>(-c,0),_=>(0,-c)}}
fn pair(x:u8,y:u8,shift:i64)->(i64,i64){
 if x^y!=255{return (0,0)}
 let n=(0..8).filter(|i|x>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum::<u32>();
 // Constant shift dependent global scale does not affect even adjoints.
 ph(sign(n),(3+2*shift)*x.count_ones() as i64)
}
fn mult((r,i):(i64,i64),a:i64)->(i64,i64){(r*a,i*a)}
fn main(){
 let w=[1,2,12,15];assert_eq!(qword(&w,9),Some((6,-4)));
 let mut mutation=0;let mut cases=0;
 for site in 0..=4{
 let v=|x:u8|qword(&w,x).map(|(y,a)|{
  let z=if site==0{1}else{let j=site+3; h(j)*if x>>j&1!=0{1}else{-1}};
  (y,a*z)
 }); // W4 times (S_j S_bar(j)−h_j) in grade6.
 let grad=if site==0{4}else{6};let sg=if grad==4{1}else{-1};
 for sh in 0..2{for x in 0..=255u8{for y in 0..=255u8{
  let lhs=v(x).map(|(z,c)|mult(pair(z,y,sh),c)).unwrap_or((0,0));
  let rhs=v(y).map(|(z,c)|mult(pair(x,z,sh),c)).unwrap_or((0,0));
  assert_eq!(lhs,mult(rhs,sg));if grad==6&&lhs!=rhs{mutation+=1;}
  cases+=1;
 }}}
 assert_eq!(v(9),Some((6,if site==0{-4}else{4*h(site+3)})));
 }
 assert!(mutation>0);
 let mut grade=[0usize;7];let mut forms=vec![];
 for mask in 0u16..=65535{
 let k=mask.count_ones()as usize;if k>6||k%2!=0{continue}
 // PBW exterior word diagonal pairs are antisymmetrized. They preserve a Fock slot,
 // multiplying occupied/empty by opposite h; singleton labels act once.
 let mut v=9u8;let mut nz=true;
 for i in 0..8{
  let hi=mask>>(15-i)&1;let lo=mask>>i&1;
  if hi!=lo {if let Some((x,_))=q(if lo==1{i}else{15-i},v){v=x;}else{nz=false;break;}}
 }
 if nz&&v==6{grade[k]+=1;forms.push(mask);}
 }
 assert_eq!(grade,[0,0,0,0,1,0,4]);
 println!("row [6,9] contributing counts by grade {grade:?}; left label masks {forms:?}; W4 entry=-4");
 println!("PASS {cases} marked bilinear comparisons; treating grade6 as self-adjoint rejected at {mutation} nonzero cells");
}
