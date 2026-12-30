// Independent numerical check. Solve for terminal CHARGE, never use q.p.
// Both threshold crossings are located inside a trapezoidal time step.
#include "law.hpp"
#include "pace.hpp"
#include <iomanip>
struct Pair {double x,y;};
struct Sample {Pair q,i;};
struct Branch {double q,i;};
Branch evalBranch(double drop,double gate,double pGate,double cap){
    pace();
    double d=1-drop;
    auto n=eval(0,{d,gate,0},{d,gate,0},false);
    auto p=eval(1,{drop,pGate,0},{drop,pGate,0},false);
    return {cap*d+n.q[0].c.mid()-p.q[0].c.mid(),
            current(n,0,n.core.c).mid()-current(p,0,p.core.c).mid()};
}
Sample readAt(Pair z,double diff){
    auto a=evalBranch(z.x,diff==0?.684:.720+.5*diff,.03,10.5);
    auto b=evalBranch(z.y,diff==0?.666:.780-.5*diff,-.03,9.5);
    return {{a.q+z.y-z.x,b.q+z.x-z.y},{a.i,b.i}};
}
double lead(double d,double dt){
    Pair z{0,.01},t{-1,-1};
    Sample prev=readAt(z,d);
    for(int k=0;k<2500;k++){
        Pair w=z;
        Sample v{};
        int iter=0;
        for(;;){
            v=readAt(w,d);
            double a=v.q.x-prev.q.x+.5*dt*(prev.i.x+v.i.x);
            double b=v.q.y-prev.q.y+.5*dt*(prev.i.y+v.i.y);
            if(max(abs(a),abs(b))<1e-12)break;
            require(++iter<=12,"charge residual");
            // Constant preconditioner from the nominal capacitance budgets.
            w.x+=(12.5*a+b)/(13.5*12.5-1);
            w.y+=(13.5*b+a)/(13.5*12.5-1);
        }
        if(z.x<.52 && w.x>=.52)t.x=dt*(k+(.52-z.x)/(w.x-z.x));
        if(z.y<.48 && w.y>=.48)t.y=dt*(k+(.48-z.y)/(w.y-z.y));
        if(t.x>=0 && t.y>=0)return t.y-t.x;
        z=w;prev=v;
    }
    throw runtime_error("no crossing");
}
int main(){
    cout<<setprecision(11);
    double fake=lead(0,.05);
    require(fake<0,"correlation control");
    cout<<"relaxed gate pair (684,666) mV, simulated lead "<<fake<<" ps"<<endl;
    for(double h:{.05,.025,.0125}){
        double a=lead(.22783,h),b=lead(.2279,h);
        require(a<2 && b>2,"charge check");
        cout<<"charge dt "<<h<<" ps, lead at 227.83 and 227.9 mV "<<a<<" "<<b
            <<" ps, interpolated threshold "<<227.83+.07*(2-a)/(b-a)<<" mV"<<endl;
    }
}