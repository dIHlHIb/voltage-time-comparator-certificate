// Separate DC check outside the evaluation theorem. Uses the package's
// unchanged device layer with the origin and license in ORIGIN.md.
#include "law.hpp"
#include "pace.hpp"
#include <iomanip>
B range_uV(int lo,int hi) {
    B l=B(lo)/1e6, h=B(hi)/1e6;
    return B(l.lo,h.hi);
}
B envelope(int type, int lower, int upper) {
    B ans;
    bool first=true;
    for(int step=0;step<10000;step+=500) {
        B d=type?range_uV(step,step+500):range_uV(990000+step,990500+step);
        for(int g=lower;g<upper;g+=1000){
            pace();
            Box b{d,range_uV(g,min(upper,g+1000)),0};
            auto o=center(b);
            Four f=eval(type,b,o,false);
            B interval=current(f,0,full(f.core,b,o));
            ans=first?interval:hull(ans,interval);
            first=false;
        }
    }
    require(!first,"empty");
    return ans;
}
int main() {
    B n=envelope(0,683950,930000);
    B p=envelope(1,970000,1030000);
    B net=n-p;
    cout<<setprecision(12)<<"DC reset test, mA, min n lower "<<n.lo<<" max p upper "<<p.hi
        <<" net lower "<<net.lo<<" boxes "<<calls<<endl;
    require(net.lo>dec(.644).hi,"DC reset bound");
}
