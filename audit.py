"""Recompose every row in integers. Feed only the sums to the kernel."""
from pathlib import Path
import sys

BAD = 227830
U, V, Z = 10**6, 10**12, 480000000000
if not __debug__:
    raise SystemExit("integer audit requires Python assertions")

def read(path, up):
    results = {}
    total = 0
    with Path(path).open() as f:
        for line in f:
            name, *ints = line.split()
            assert name == "B"
            l,r,cy,cl,ch,clock,n,nt,ymid,yend = map(int, ints)
            if up:
                assert 683950<=l<r<=930000 and cy==min(666050, r-167900)
                assert 9500000<=cl<ch<=10500000
            else:
                assert l==r==720000+BAD//2 and cy==780000-BAD//2 and cl==ch==10500000
            assert 0<clock<=30*V and n>0 and nt>0
            x, y, limit = 0, 10000*U, 0
            pre, post = 0, 0
            prev_l = prev_r = 520000
            for i in range(n+nt):
                t,w,rate,rise,xl,xr=map(int,next(f).split())
                assert 0<rate<10**13 and 0<=xl<xr<=800000
                if i<n:
                    assert t==x==xl and xr==x+w and 0<w<=4000
                    x=xr
                    num,den=rate*w,U
                    pre+=num
                else:
                    assert t==i-n and 520000<=xl<xr and (not limit or w==limit)
                    assert (t or xl==520000) and t<w
                    assert prev_l<=xl<=prev_r<=xr
                    prev_l,prev_r=xl,xr
                    limit=w
                    num,den=rate*2,w
                    post+=num
                assert rise==(num+(den-1 if up else 0))//den and rise>0
                assert 0<num<2**63-den
                assert abs(rise*den-num)<den
                y+=rise
                if i==n-1:
                    assert x==520000 and y==ymid
                if up or i<n+nt-1:
                    assert y<Z
            assert min(Z,y)==yend
            if up:
                assert nt==limit and yend<Z
            else:
                assert (nt,limit)==(24998,25000) and y>=Z
            cut=ymid+(n if up else -n)
            val=(cl,ch,clock,n,pre,cut,nt,post,limit)
            assert (cl,ch) not in results.setdefault((l,r,cy),{})
            results[l,r,cy][cl,ch]=(val,y)
            total+=n+nt
    assert results
    return results,total

def record(v):
    return "⟨"+", ".join(map(str,v))+"⟩"

def make(good,bad):
    rows,n=read(good,True)
    witness,k=read(bad,False)
    assert len(witness)==1
    fail,raw=next(iter(next(iter(witness.values())).values()))
    print("last lower front (pV)",raw,"saturated observation",Z)
    assert fail[5]*U+fail[3]*U<=10000*U*U+fail[4]
    assert Z*fail[8]+fail[6]*fail[8]<=fail[5]*fail[8]+fail[7]
    body=[]
    left=683950
    worst,latest,count=0,0,0
    for (l,r,cy), caps in sorted(rows.items()):
        assert left==l
        left=r
        literals=[]
        ci=9500000
        for (cl,ch),(v,y) in sorted(caps.items()):
            assert ci==cl
            ci=ch
            assert 10000*U*U+v[4]+v[3]*U<=v[5]*U
            assert v[5]*v[8]+v[7]+v[6]*v[8]<Z*v[8]
            latest=max(latest,v[2])
            worst=max(worst,y)
            count+=1
            literals.append(record(v))
        assert ci==10500000
        body.append(f"⟨{l}, {r}, {cy}, ["+", ".join(literals)+"]⟩")
    assert left==930000
    table="def table : List Band := [\n  "+",\n  ".join(body)+"]\n"
    table+="def witness : Limit := "+record(fail)+"\n"
    print("gate bands",len(rows),"load cases",count,"good steps",n,"bad steps",k)
    print("clock upper (1e-12 ps)",latest,"min slack (pV)",Z-worst,"failure by",2*fail[6],"/",fail[8],"ps")
    return table

if __name__=="__main__":
    data=make("pass.rows","fail.rows")
    template=Path(__file__).with_name("Race.lean").read_text(encoding="utf8")
    assert template.count("-- LEDGER")==1
    source=template.replace("-- LEDGER",data)
    Path("Checked.lean").write_text(source,encoding="utf8")
