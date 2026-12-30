// Counterexample search. Doubles and interpolation are only used here.
#include "law.hpp"
#include "pace.hpp"
#include <random>
#include <iomanip>
struct Term { double i,c; };
Term point(int p,double x,double g) {
    pace();double d=p?x:1-x;
    auto f=eval(p,{d,g,0},{d,g,0},false);
    return {(p?-1:1)*current(f,0,f.core.c).mid(),f.q[0].p[0].mid()};
}
Term mix(Term a,Term b,double w){
    return {a.i+(b.i-a.i)*w,a.c+(b.c-a.c)*w};
}
struct Table {
    double start,step;
    int size;
    vector<Term> t;
    Table(int p):start(p?-.03:.42),step(p?.01:.005),size(p?7:103){
        for(int j=0;j<=90;j++) for(int k=0;k<size;k++)
            t.push_back(point(p,j*.01,start+k*step));
    }
    Term get(double x,double g) const {
        double u=x*100,v=(g-start)/step;
        require(u>=-1e-8 && u<=90.00001 && v>=-1e-8 && v<size-1+1e-7,"interpolation domain");
        int j=min(int(u),89),k=min(int(v),size-2),a=j*size+k;
        return mix(mix(t[a],t[a+1],v-k),mix(t[a+size],t[a+size+1],v-k),u-j);
    }
};
struct Run {
    double m,n1,n2,p1,p2,C1,C2,x0,y0,X,Y; // p1,p2 physical offsets, X,Y trip drops
};
struct Vec { double a,b; };
Vec operator+(Vec a,Vec b){return {a.a+b.a,a.b+b.b};}
Vec operator*(double k,Vec a){return {k*a.a,k*a.b};}
template<class F> Vec step4(Vec q,double h,F f){
    Vec a=f(q),b=f(q+(.5*h)*a),c=f(q+(.5*h)*b),d=f(q+h*c);
    return q+(h/6)*(a+2*b+2*c+d);
}
struct Sim {
    Table n{0},p{1};
    Vec flow(const Run &r,double d,Vec z,bool direct=false)const{
        double gx=r.m+.5*d+r.n1,gy=r.m-.5*d+r.n2;
        auto branch=[&](double x,double g,double e,double C){
            auto a=direct?point(0,x,g):n.get(x,g);
            auto b=direct?point(1,x,-e):p.get(x,-e);
            return Term{a.i+b.i,C+a.c+b.c+1};
        };
        auto l=branch(z.a,gx,r.p1,r.C1),h=branch(z.b,gy,r.p2,r.C2);
        double det=l.c*h.c-1;
        return {(h.c*l.i+h.i)/det,(l.c*h.i+l.i)/det};
    }
    // Numerical stop when either crossing occurs. If A won, continue 2 ps.
    bool ok(const Run &r,double d) const {
        Vec z{r.x0,r.y0};double t=0;
        auto f=[&](Vec q){return flow(r,d,q);};
        while(t<30){
            double h=min(.25,30-t);
            Vec w=step4(z,h,f);
            if(w.a>=r.X){
                double u=(r.X-z.a)/(w.a-z.a);
                z={r.X,z.b+u*(w.b-z.b)};
                for(int k=0;k<8 && z.b<r.Y;k++)z=step4(z,.25,f);
                return z.b<r.Y;
            }
            if(w.b>=r.Y)return false;
            z=w;t+=h;
        }
        return false;
    }
    double boundary(const Run &r)const{
        pace();double lo=0,hi=.3;if(ok(r,0))return 0;
        require(ok(r,hi),"fails 300 mV");
        for(int j=0;j<18;j++) {
            double d=.5*(lo+hi);
            (ok(r,d)?hi:lo)=d;
        }
        return lo;
    }
    // Independent numerical reduction, directly evaluate jets at RK stages.
    // Integrate (time, other drop) in x, then (time, first drop) in y.
    Vec trip(const Run &r,double d,int count)const{
        auto segment=[&](double x,double end,Vec z,bool rev){
            double h=(end-x)/count;
            for(int k=0;k<count;k++){
                auto f=[&](double a,Vec q){
                    auto w=flow(r,d,rev?Vec{q.b,a}:Vec{a,q.b},true);
                    if(rev)swap(w.a,w.b);
                    return Vec{1/w.a,w.b/w.a};
                };
                Vec a=f(x,z),b=f(x+h/2,z+(h/2)*a),c=f(x+h/2,z+(h/2)*b),e=f(x+h,z+h*c);
                z=z+(h/6)*(a+2*b+2*c+e);x+=h;
            }
            return z;
        };
        Vec u=segment(r.x0,r.X,{0,r.y0},false);
        auto v=segment(u.b,r.Y,{0,r.X},true);
        return {u.a,v.a};
    }
};
void show(const Run &r,double d,const char* name){
    cout<<name<<" estimated requirement mV "<<d*1000<<" case";
    for(double a:{r.m,r.n1,r.n2,r.p1,r.p2,r.C1,r.C2,r.x0,r.y0,r.X,r.Y}) cout<<" "<<a;
    cout<<endl;
}
int main(){
    Sim s;
    cout<<setprecision(11);
    mt19937_64 rng(122430);
    auto uniform=[&](){return (rng()>>11)*0x1p-53;};
    auto off=[&](){return .06*uniform()-.03;};
    Run best{};double high=-1;
    for(int i=0;i<4096;i++){
        Run r{.6+.15*uniform(),off(),off(),off(),off(),9.5+uniform(),9.5+uniform(),
              .01*uniform(),.01*uniform(),.48+.04*uniform(),.48+.04*uniform()};
        double z=s.boundary(r);
        if(z>high){best=r;high=z;}
    }
    show(best,high,"uniform4096");
    for(int i=0;i<1024;i++){
        int bits=i;
        auto pick=[&](double a,double b){double v=(bits&1)?b:a;bits>>=1;return v;};
        Run r{.75,pick(-.03,.03),pick(-.03,.03),pick(-.03,.03),pick(-.03,.03),
              pick(9.5,10.5),pick(9.5,10.5),pick(0,.01),pick(0,.01),pick(.48,.52),pick(.48,.52)};
        for(double m:{.6,.675,.75}){
            r.m=m;double z=s.boundary(r);if(z>high){best=r;high=z;}
        }
    }
    show(best,high,"corners3072");
    Run r=best;
    for(int i=0;i<=150;i++){
        r.m=.6+.001*i;double z=s.boundary(r);
        if(i%25==0)cout<<"mean "<<r.m<<" requirement mV "<<1000*z<<endl;
        if(z>high){best=r;high=z;}
    }
    show(best,high,"adversarial");
    double d=high;
    for(int count:{12,24,48}){
        auto t=s.trip(best,d,count),v=s.trip(best,d+.00001,count);
        d+=.00001*(2-t.b)/(v.b-t.b);
        auto w=s.trip(best,d,count);
        cout<<"direct "<<count<<" mV "<<1000*d<<" first_ps "<<w.a<<" lead_ps "<<w.b<<endl;
    }
    for(double z:{.1,floor(1000*d)*.001,ceil(1000*d)*.001}){
        auto w=s.trip(best,z,48);
        cout<<"edge mV "<<1000*z<<" first_ps "<<w.a<<" lead_ps "<<w.b<<endl;
    }
    stats("search");
}
