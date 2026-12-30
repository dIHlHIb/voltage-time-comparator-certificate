// Numerical regression test for the separate drain transcription.
#include "scalar.hpp"
#include "law.hpp"
#include "pace.hpp"
#include <random>
#include <iomanip>
int main() {
    mt19937_64 rng(8171);
    for (int p : {0,1}) {
        scalar::FET fet(!p);
        double qi=0,ii=0,ci=0;
        int covered=0;
        for(int j=0;j<4096;j++) {
            pace();
            auto unit=[&](int k){return j<4 ? double((j>>k)&1) : (rng()>>11)*0x1p-53;};
            double d=(p?0.:.2)+.8*unit(0),g=(p?-.03:.42)+(p?.06:.51)*unit(1);
            Point o{d,g,0};
            auto a=eval(p,{d,g,0},o,false);
            double q=fet.charge(d,g),i=fet.current(d,g),c=fet.capacitance(d,g);
            require(isfinite(q)&&isfinite(i)&&isfinite(c),"nonfinite point check");
            qi=max(qi,abs(q-a.q[0].c.mid()));
            ii=max(ii,abs(i-current(a,0,a.core.c).mid()));
            ci=max(ci,abs(c-a.q[0].p[0].mid()));
            // Each sample also lies in a small physical rectangle.
            Box b{B(max(0.,d-.00003),d+.00003),B(g-.00002,g+.00002),0};
            auto z=eval(p,b,center(b),false);
            auto in=[](double v,B r){return r.lo<=v && v<=r.hi;};
            require(in(q,z.q[0].v) && in(i,current(z,0,full(z.core,b,center(b)))) &&
                    in(c,z.q[0].p[0]),"point outside small box");
            covered++;
        }
        cout<<setprecision(6)<<(p?"p":"n")<<" probes "<<covered<<" max point differences Q I C "
            <<qi<<" "<<ii<<" "<<ci<<endl;
        require(qi<1e-10 && ii<1e-10 && ci<1e-7,"scalar mismatch");
    }
}
