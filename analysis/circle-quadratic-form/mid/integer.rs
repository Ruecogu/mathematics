// No floating point. Compile with -C overflow-checks=yes.
use std::{cmp::{max,min},io::{self,Read}};
type I=i128;
const X:I=1<<54;
const S:I=1<<26;
const R:I=1<<30;
fn ceil(a:I,b:I)->I {assert!(a>=0 && b>0);(a+b-1)/b}
fn cr(a:I)->I {if a==0 {0} else {(a-1).isqrt()+1}}

struct Table(Vec<[I;5]>);
impl Table {
 fn read()->Self {
    let mut buf=Vec::new(); io::stdin().read_to_end(&mut buf).unwrap();
    let mut v=Vec::new();
    for row in buf.chunks(40) {
        let r:[I;5]=std::array::from_fn(|k|u64::from_le_bytes(row[8*k..8*k+8].try_into().unwrap()) as I);
        assert!(r[1]<=r[2] && r[3]<=r[4]);
        v.push(r);
    }
    assert!(v[0][0]==0 && v.last().unwrap()[0]==8*X && v.windows(2).all(|w|w[0][0]<w[1][0]));
    Self(v)
 }
 fn get(&self,z:I,k:usize)->I {
    let z=z.clamp(0,if k>=3 {X}else{8*X});
    let i=self.0.partition_point(|a|a[0]<z);
    self.0[if k%2==1 && self.0[i][0]!=z {i-1}else{i}][k]
 }
}
fn mesh(k:usize,fine:usize,tail:usize)->Vec<I> {
    let coarse=k>0;
    let mut v=if coarse {vec![0]} else {(0..32).map(|j|j*(X>>41)).collect()};
    for j in (if coarse{-12i32}else{-36i32})..2 {
        let step=1i128<<(54+j);
        let count=if coarse {max(4,k>>((-j).max(0)/2))} else {max(tail,((fine as I*step)/X) as usize)};
        assert_eq!(step%count as I,0);
        for i in 0..count {v.push(step*i as I/count as I+step);}
    }
    let n=v.len(); v.push(4*X);
    for i in (0..n).rev(){v.push(8*X-v[i]);}
    assert!(v.windows(2).all(|w|w[1]>w[0]));
    v
}
#[derive(Clone,Copy)]
struct Cell {a:I,b:I,l:I,h:I,num:I,den:I,group:usize}
fn cell(tab:&Table,a:I,b:I,group:usize)->Cell {
    let l=tab.get(min(a,6*(8*X-b)),1);
    let h=tab.get(min(b,6*(8*X-a)),2);
    // num >= X*H*w, den >= X/w. Both used only inside the checked domain.
    let aa=if a==0 {b} else {a};
    let p=b/8;
    let q=a/8;
    assert!(a%8==0 && b%8==0);
    let up=X+ceil(8*ceil(p*p,X)*p,5*X);
    let down=X+8*(q*q/X)*q/(5*X);
    let num=if b==8*X {0} else {ceil(h*up,(aa*(8*X-b)).isqrt())};
    let den=ceil(X*cr(b*(8*X-a)),down);
    Cell{a,b,l,h,num,den,group}
}
fn aroot(d:I,h:I,up:bool)->I {
    let v=d*d+4*d*h;
    if up {(cr(v)-d+1)/2} else {(v.isqrt()-d)/2}
}
// Unweighted amplitude endpoints and lower diagonal, scale S.
fn geom(tab:&Table,t:Cell,u:Cell)->(I,I,I,I,I) {
    let s=t.a+u.a; let ss=t.b+u.b;
    let d=(8*X-ss).max(0); let dd=8*X-s;
    assert!(s>0 && dd>0);
    let zl=(s*d+4*t.a*u.a)/X;
    let zh=ceil(ss*dd+4*t.b*u.b,X);
    let kl=S*X/ceil(cr(ss*X)*cr(zh*X),X);
    let kh=ceil(S*X,(s*X).isqrt()*(zl*X).isqrt()/X);
    let al=aroot(d,t.a*u.a/s,false);
    let ah=aroot(dd,ceil(t.b*u.b,ss),true);
    let bl=u.l+tab.get(min(d+al,6*(s-ah)),1)-tab.get(ah,4);
    let bh=u.h+tab.get(min(dd+ah,6*(ss-al)),2)-tab.get(al,3);
    let wm=max(max(t.l,u.l),max(t.l+bl,tab.get(min(d+al,6*(s-ah)),1)));
    let wp=t.h+bh;
    assert!(wm>0 && wp>=wm && kh>=kl);
    let diag=max(kl/301,kl*max(bl,0)/(t.h+max(bl,0)));
    (diag,kl,kh,wm,wp)
}
// X-coordinates in the supported coarse rectangles have 26 fractional bits or fewer.
fn twice(t:I,u:I,up:bool)->I {
    let div=X>>26; assert!(t%div==0 && u%div==0);
    let a=t/div;let b=u/div;let p=a+b-2*S;
    let v=p*p*R;let q=2*(S+a)*(S+b);
    (if up {ceil(v,q)}else{v/q})-R
}
fn phase(t:Cell,u:Cell)->(i64,i64,i64) {
    let a=t.a;let b=t.b;let c=u.a;let e=u.b;
    let l=if a+c>=2*X {twice((c-4*X).clamp(a,b),(a-4*X).clamp(c,e),false)}
          else if b+e<=2*X {twice(b,e,false)} else {-R};
    let h=max(max(twice(a,c,true),twice(a,e,true)),max(twice(b,c,true),twice(b,e,true)));
    assert!(l>=-R && h<=R && l<=h);
    let z=max(l.abs(),h.abs());
    let x=(h+l)/2;let width=max(x-l,h-x);
    let root=(R*R-z*z).isqrt();
    let slope=if root==0 {512*width} else {ceil(width*R,root)};
    (x as i64,width as i64,i64::try_from(slope).unwrap())
}
// cos(2k gamma) approximated by Chebyshev recurrence at center x/R.
fn series(x:i64,lo:usize,hi:usize,out:&mut [i64]){
    let mut a=R as i64; let mut b=x;
    for k in 2..=hi {
        let y=((2*x*b)>>30)-a;
        a=b; b=y;
        if k>=lo {out[k-lo]=b;}
    }
}

struct Proposal {idx:Vec<usize>, data:Vec<i64>}
fn proposal(tab:&Table,c:&[I],start:usize,end:usize)->Proposal {
    let n=c.len()-1;
    let nc=end-start+1;
    let mut idx=vec![0;n*n];let mut data=vec![0i64;nc];
    let point:Vec<Cell>=c.windows(2).map(|w|{let x=(w[0]+w[1])/2;cell(tab,x,x,0)}).collect();
    let mut out=vec![0i64;nc];
    for i in 1..n/2 {
        for j in i..=n-2-i {
            let t=point[i];let u=point[j];
            let (_,kl,_,_,wp)=geom(tab,t,u);
            let amp=(2*kl*X/wp)*X/((8*X-t.a-u.a)*X).isqrt();
            series(phase(t,u).0,start,end,&mut out);
            idx[i*n+j]=data.len();idx[j*n+i]=data.len();
            for &x in &out {data.push(i64::try_from(amp*x as I/R).unwrap());}
        }
    }
    Proposal{idx,data}
}

// Certificate by exact integer residual, no real-valued Cholesky required.
fn matrix(p:&Proposal,l:&[I],k:usize)->Result<(I,I),String> {
    let size=l.len();let n=size-2;
    assert!(n<=2000);
    let scale=1i64<<22;
    let mut rows=vec![0i32;n*n];
    let a:Vec<I>=l.iter().map(|&x|cr(x)).collect();
    let mut minp=scale;
    let mut worst=0i64;
    for i in 0..n {
        for j in 0..=i{
            let pv=p.data[p.idx[(i+1)*size+j+1]+k] as I;
            let target=(if i==j {(1i128<<44)-(1i128<<34)}else{0})+((-pv*a[i+1]*a[j+1])>>34);
            let mut sum=0i64;
            let v=&rows[i*n..i*n+j]; let w=&rows[j*n..j*n+j];
            for (&x,&y) in v.iter().zip(w){sum+=(x as i64)*(y as i64);}
            let d=i64::try_from(target-sum as I).unwrap();
            if i==j && d<=0 {return Err(format!("pivot {}",i));}
            let x=if i==j {d.isqrt()} else {d/(rows[j*n+j] as i64)};
            if x.abs()>2*scale {return Err(format!("large {}",i));}
            rows[i*n+j]=x as i32;
            if i==j {minp=min(minp,x);}
            worst=max(worst,(d-x*(rows[j*n+j] as i64)).abs()+1);
        }
    }
    assert!((worst as I)*(n as I)<(1i128<<34));
    Ok((minp as I,worst as I))
}

fn main(){
    let args:Vec<usize>=std::env::args().skip(1).map(|s|s.parse().unwrap()).collect();
    let [first,last,k,fine,tail]:[usize;5]=args.try_into().unwrap();
    assert!(first>=16 && first<=last && last<=382 && first%2==0 && last%2==0);
    let start=first/2;let end=last/2;let nc=end-start+1;
    let tab=Table::read();
    let c=mesh(k,0,0);let n=c.len()-1;
    let e=mesh(0,fine,tail);let m=e.len()-1;
    assert!(c.iter().all(|x|e.binary_search(x).is_ok()));
    assert!(e[32]==X>>36 && c[1]==X>>12);
    let t:Vec<Cell>=e.windows(2).map(|w|cell(&tab,w[0],w[1],c.partition_point(|&x|x<=w[0])-1)).collect();
    let p=proposal(&tab,&c,start,end);
    eprintln!("D={}..{} n={} m={}",first,last,n,m);
    let mut mass=vec![vec![0i128;n];nc];
    let mut worst=vec![0i128;nc];let mut min_den=vec![S*R;nc];
    let mut wave=vec![0i64;nc];
    let mut mindiag=S*R;
    for i in 32..m-32 {
        let v=t[i];
        let mut bd=0i128; let mut prev=0i128;
        let mut err=vec![0i128;nc];let mut old=vec![0i128;nc];
        for &u in &t[..m-i] {
            let (diag,kl,kh,wm,wp)=geom(&tab,v,u);
            let dl=max(0,8*X-v.b-u.b);
            let du=8*X-v.a-u.a;
            let low=(dl*(R*R/X)).isqrt(); let high=cr(du*(R*R/X));
            let yl=2*((8*X-v.b-u.a)*X).isqrt();
            let yh=2*cr(du*X);
            bd+=(diag-prev)*(if diag>=prev {yl}else{yh});
            prev=diag;
            let fac=ceil(u.num*v.den,X);
            let amp_h=ceil(2*kh*fac,wm);
            let idx=p.idx[v.group*n+u.group];
            if idx==0 {
                for j in 0..nc {
                    let dif=amp_h-old[j];
                    err[j]+=dif*(if dif>=0 {yh}else{yl});
                    old[j]=amp_h;
                }
                continue;
            }
            let amp_l=2*kl*fac/wp;
            let pl=low*fac/X; let ph=ceil(high*fac,X);
            let (z,width,slope)=phase(v,u);
            series(z,start,end,&mut wave);
            for j in 0..nc {
                let deg=(j+start) as i64;
                let rad=(deg*min(deg*width,slope)+deg*deg) as I;
                let cl=max(-R,wave[j] as I-rad);
                let ch=min(R,wave[j] as I+rad);
                let pv=p.data[idx+j] as I;
                let left=cl*(if cl>=0 {amp_l}else{amp_h})-pv*(if pv>=0 {ph}else{pl});
                let right=ch*(if ch>=0 {amp_h}else{amp_l})-pv*(if pv>=0 {pl}else{ph});
                let val=ceil(max(right,-left),R);
                let dif=val-old[j];
                err[j]+=dif*(if dif>=0 {yh}else{yl});
                old[j]=val;
            }
        }
        assert!(bd>0,"row {} bd {}",i,bd);
        bd/=X/R;
        mindiag=min(mindiag,bd);
        for j in 0..nc {
            assert!(err[j]>=0);
            err[j]=ceil(err[j],X/R);
            worst[j]=max(worst[j],ceil(err[j]*1000000,bd));
            let den=bd*999/1000-err[j];
            min_den[j]=min(min_den[j],den);
            if den>0 {
                mass[j][v.group]+=ceil((v.b-v.a)*v.h,den);
            }
        }
    }
    for j in 0..nc {
        let d=(j+start)*2;
        if min_den[j]<=0 {
            println!("FAIL {} row {}",d,worst[j]);continue;
        }
        assert!(mass[j][1..n-1].iter().all(|x|*x>0));
        match matrix(&p,&mass[j],j) {
            Ok((pivot,res))=>println!("PASS {} {} {} {} {} {} {} {}",d,n,m,mindiag,worst[j],min_den[j],pivot,res),
            Err(msg)=>println!("FAIL {} {} {}",d,msg,worst[j]),
        }
    }
}
