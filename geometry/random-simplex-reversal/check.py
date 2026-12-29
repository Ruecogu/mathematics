"""Offline proof checks. Run python -B -S check.py with assertions enabled."""
from pathlib import Path
from moments import Q,free,anchor
from lower import B,certify,score
from anchor import valid,integral
from geometry import constants


if not __debug__:
    raise RuntimeError("Enable assertions. Do not use -O or -OO.")

def checked_data():
    def read(name, count):
        rows = [list(map(int, line.split())) for line in
                Path(__file__).with_name(name).read_text("ascii").splitlines()]
        if len(rows) != count:
            raise ValueError(name + ": row count")
        return rows

    free_rows = read("witness.txt", 14)
    anchor_rows = read("anchor.txt", 20)
    cuts = [0, 1000, 1500, 2000, 2500, 3500, 5000, 8500, 12000, 15000, 20000]
    knots = [700, 1250, 1800, 2250, 3000, 4300, 6950, 10000, 13500, 17500]
    endpoints = cuts[1:] + [25000, 34000, 50000, 80000]
    for i, row in enumerate(free_rows):
        if not 3 <= len(row)-1 <= 12 or len(row)-1 != (12 if i<6 else 10):
            raise ValueError("witness.txt: coefficient count")
        if row[0] != endpoints[i] or row[1] > 0:
            raise ValueError("witness.txt: threshold or inverse coefficient")
    lengths = [47, 47, 51, 53, 51, 37, 24, 19, 13, 11]
    for i, row in enumerate(anchor_rows):
        j, side = divmod(i, 2)
        if not 1 <= len(row)-2 <= 53 or len(row)-2 != lengths[j]:
            raise ValueError("anchor.txt: coefficient count")
        if row[:2] != [knots[j], cuts[j+side]] or not cuts[j] < knots[j] < cuts[j+1]:
            raise ValueError("anchor.txt: incomplete or mismatched pair")
    return free_rows, anchor_rows

def check():
    free_rows, a = checked_data()
    constants()
    print("Cone slope ratio 1994/2079. Half-ball slope ratio > 1.003.")
    z={}
    for h,*r in free_rows:
        assert h not in z and 0<h<=B and 3<=len(r)<=12 and certify(h,r)
        z[h]=score(r)
    print(len(z),"free lower bounds")
    u={h:(1-z[h])*B/h for h in z}
    u[0]=12*81*Q(355,113)*Q(3988,535815)
    assert len(a)==20
    prev=0
    for i in range(0,len(a),2):
        h,left,*r=a[i]
        j,right,*w=a[i+1]
        assert h==j and left==prev and left<h<right<=20000
        gaps=[]
        for k,c in [(left,r),(right,w)]:
            assert 1<=len(c)<=53 and valid(h,k,c)
            gap=integral(c)-u[k]
            assert gap>Q(4,1000)
            gaps.append(int(gap*10**6))
        print(left,right,h,*gaps)
        prev=right
    assert prev==20000
    for a,b,j in [(20000,25000,2),(25000,34000,3),(34000,50000,4),
                  (50000,80000,7),(80000,100000,24)]:
        if b==B:
            t=Q(11,10)
            diff=free(6)-t**2*free(5)
            assert diff>0
            z[b]=(1-1/t)**3*diff**2/free(12)
        top=anchor(j)*Q((2*j)**(2*j)*27,(2*j+3)**(2*j+3))*Q(B,a)**(2*j)
        assert z[b]>top
        print(a,b,j,int((z[b]-top)*10**12))
    print("All checks passed.")

if __name__=='__main__':
    check()