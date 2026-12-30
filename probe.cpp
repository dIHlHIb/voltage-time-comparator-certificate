// Falsification only. No use of the certificate, its jets, search tables or solver.
#include "scalar.hpp"
#include "pace.hpp"
#include <array>
#include <random>
#include <vector>
#include <iomanip>
#include <iostream>
using namespace std;

struct Pair { double a,b; };
Pair operator+(Pair x, Pair y){return {x.a+y.a,x.b+y.b};}
Pair operator*(double k, Pair v){return {k*v.a,k*v.b};}
Pair lerp(Pair x,Pair y,double t){return (1-t)*x+t*y;}

struct Surface {
    scalar::FET fet;
    double low;
    int cols;
    vector<Pair> grid;
    Surface(bool n):fet(n),low(n?.42:-.03),cols(n?205:25) {
        for(int j=0;j<=320;j++){
            pace();
            for(int k=0;k<cols;k++)
                grid.push_back(point(j/400.,low+k/400.));
        }
    }
    Pair point(double drop,double gate)const{
        double d=fet.nmos?1-drop:drop;
        return {fet.current(d,gate),fet.capacitance(d,gate)};
    }
    Pair at(double s,double g,bool direct)const{
        double u=s*400, v=(g-low)*400;
        if(!(u>=0 && u<=320 && v>=-1e-10 && v<=cols-1+1e-10))
            throw runtime_error("outside search grid");
        if(direct)return point(s,g);
        int i=min(319,int(u)),j=min(cols-2,int(v)),index=i*cols+j;
        auto row=[&](int l){return lerp(grid[l],grid[l+1],v-j);};
        return lerp(row(index),row(index+cols),u-i);
    }
};

// Integer nanovolts and 10^-9 fF. The last coordinate strictly exceeds
// the proposed bound by at least 1 nV in every search trial.
using Test=array<long long,12>;
constexpr Test lo{600000000,-30000000,-30000000,-30000000,-30000000,
                  9500000000,9500000000,990000000,990000000,480000000,480000000,227900001};
constexpr Test hi{750000000,30000000,30000000,30000000,30000000,
                  10500000000,10500000000,1000000000,1000000000,520000000,520000000,300000000};

struct Result {double margin,time,lead;};
struct Solver {
    Surface n{true},p{false};
    Result run(const Test &x,double h,bool direct)const {
        pace();
        auto value=[&](int j){return x[j]*1e-9;};
        auto branch=[&](double voltage,int k) {
            double input=value(0)+(k?-.5:.5)*value(11);
            auto f=n.at(1-voltage,input+value(1+k),direct);
            auto r=p.at(1-voltage,-value(3+k),direct);
            return Pair{r.a-f.a,value(5+k)+f.b+r.b};
        };
        auto derivative=[&](Pair z) {
            auto a=branch(z.a,0),b=branch(z.b,1);
            // Physical falling voltages. Eliminate the link current first.
            double link=(a.a/a.b-b.a/b.b)/(1+1/a.b+1/b.b);
            return Pair{(a.a-link)/a.b,(b.a+link)/b.b};
        };
        Pair z{value(7),value(8)},k1=derivative(z);
        double ta=-1, tb=-1, margin=-1;
        // Bogacki-Shampine order three with a cubic Hermite interpolant.
        for(int step=0;step*h<30;step++){
            double t=step*h;
            Pair k2=derivative(z+(.5*h)*k1),k3=derivative(z+(.75*h)*k2);
            Pair w=z+(h/9)*(2*k1+3*k2+4*k3), k4=derivative(w);
            if(!(w.a<z.a && w.b<z.b))throw runtime_error("unexpected rise");
            auto dense=[&](double f){
                double a=1-f;
                return (a*a*(1+2*f))*z+(f*f*(1+2*a))*w+
                       (h*f*a*a)*k1+(-h*f*f*a)*k4;
            };
            auto hit=[&](bool other) {
                double l=0,r=1;
                for(int j=0;j<44;j++){
                    double m=(l+r)*.5;
                    Pair y=dense(m);
                    if((other?y.b:y.a)>value(9+other))l=m;
                    else r=m;
                }
                return t+r*h;
            };
            if(ta<0 && w.a<=value(9))ta=hit(false);
            if(tb<0 && w.b<=value(10))tb=hit(true);
            if(tb>=0 && ta<0)return {-1,31,-1};
            if(ta>=0 && t+h>=ta+2) {
                if(t<=ta+2)margin=dense((ta+2-t)/h).b-value(10);
                if(!direct || tb>=0 || t+h>=ta+2.1)return {margin,ta,tb>=0?tb-ta:1e3};
            }
            z=w;k1=k4;
        }
        return {-1,31,-1};
    }
};

int main(){
    cout<<setprecision(13);
    Solver sim;
    mt19937_64 rng(735102);
    vector<pair<double,Test>> finalists;
    double last=0; int trials=0, flagged=0;
    auto attempt=[&](const Test &x) {
        for(int j=0;j<12;j++)if(x[j]<lo[j] || x[j]>hi[j])throw runtime_error("illegal input");
        auto a=sim.run(x,.125,false);
        trials++; last=max(last,a.time);
        if(a.time>30 || !(a.margin>0)) {
            ++flagged;
            auto b=sim.run(x,.005,true);
            if(b.time>30 || !(b.margin>0)) {
                for(auto v:x)cout<<v<<" ";
                cout<<endl;
                throw runtime_error("possible counterexample");
            }
        }
        if(finalists.size()<48 || a.margin<finalists.back().first){
            pair<double,Test> item{a.margin,x};
            auto at=lower_bound(finalists.begin(),finalists.end(),item);
            if(at==finalists.end() || *at!=item){
                finalists.insert(at,item);
                if(finalists.size()>48)finalists.pop_back();
            }
        }
        return a.margin;
    };
    for(int mask=0;mask<1024;mask++){
        Test x=lo;
        for(int j=1;j<=10;j++)if(mask & (1<<(j-1)))x[j]=hi[j];
        for(int m=0;m<=4;m++){
            x[0]=lo[0]+m*37500000;
            for(auto d:{227900001LL,228000000LL,256700000LL,300000000LL}){
                x[11]=d;
                attempt(x);
            }
        }
    }
    cout<<"endpoint trials "<<trials<<endl;
    auto draw=[&](int j){return lo[j]+(long long)(rng()%(hi[j]-lo[j]+1));};
    for(int i=0;i<32768;i++){
        Test x;
        for(int j=0;j<12;j++) x[j]=draw(j);
        if(i%2)x[11]=lo[11]+rng()%100000;
        attempt(x);
    }
    // Evolve all coordinates from random points without using a corner seed.
    array<Test,96> population;
    array<double,96> scores;
    for(int i=0;i<96;i++){
        for(int j=0;j<12;j++)population[i][j]=draw(j);
        scores[i]=attempt(population[i]);
    }
    for(int gen=0;gen<96;gen++)for(int i=0;i<96;i++){
        auto a=population[rng()%96],b=population[rng()%96],c=population[rng()%96],x=population[i];
        int k=rng()%12;
        for(int j=0;j<12;j++)if(j==k || rng()%4)
            x[j]=clamp(a[j]+7*(b[j]-c[j])/10,lo[j],hi[j]);
        double s=attempt(x);
        if(s<=scores[i]){population[i]=x;scores[i]=s;}
    }
    auto seed=finalists.front().second;
    for(int i=0;i<16384;i++){
        Test x=seed;
        for(int j=0;j<12;j++)if(rng()%2){
            int power=1+rng()%24;
            x[j]+=(draw(j)-x[j])/(1LL<<power);
        }
        attempt(x);
    }
    cout<<"strictly above 227.9 mV trials "<<trials<<" flagged "<<flagged
        <<" latest screened A ps "<<last<<endl;
    double least=1;
    Test worst{};
    for(auto item:finalists){
        auto w=sim.run(item.second,.01,true);
        if(!(w.margin>0 && w.time<=30 && w.lead>2))throw runtime_error("finalist failure");
        if(w.margin<least){least=w.margin;worst=item.second;}
    }
    cout<<"direct finalists "<<finalists.size()<<", smallest margin case (nV, nano-fF)"<<endl;
    for(auto v:worst)cout<<v<<" ";
    cout<<endl;
    for(double dt:{.04,.02,.01,.005}){
        auto w=sim.run(worst,dt,true);
        cout<<"step "<<dt<<" ps, A "<<w.time<<" ps, lead "<<w.lead<<" ps, margin "<<w.margin*1e6<<" uV"<<endl;
    }
    auto edge=[&](long long d){
        worst[11]=d;
        return sim.run(worst,.005,true).lead;
    };
    cout<<"same other parameters, lead ps at 227.83 and 227.9 mV "<<edge(227830000)<<" "<<edge(227900000)<<endl;
    long long l=227800000,r=228000000;
    if(!(edge(l)<2 && edge(r)>2))throw runtime_error("numerical bracket");
    while(r-l>1){
        auto m=(l+r)/2;
        if(edge(m)>2)r=m;else l=m;
    }
    cout<<"simulated local crossing mV "<<l/1e6<<" to "<<r/1e6<<endl;
}
