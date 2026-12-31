// One certificate for the clocked race. Numeric enclosures, never point estimates.
#include "law.hpp"
#include "pace.hpp"
#include <algorithm>
#include <fstream>
#include <set>
#include <iomanip>
#include <memory>
#include <sys/statvfs.h>
using I=long long;
constexpr I U=1000000, V=1000000000000LL; // gate/drop grid in uV, fronts in pV
constexpr int endX=520000,endY=480000,limitX=800000;
constexpr I startY=10000*U,goal=endY*U;
B unit(I v){return B(double(v))/double(U);}
B span(int l,int h){return B(unit(l).lo,unit(h).hi);}
I rounded(B v,bool hi){
    v=v*double(V);
    require(v.mag()<9e15,"integer rounding");
    return hi?I(ceil(v.hi)):I(floor(v.lo));
}
void space(){
    struct statvfs s{};
    require(!statvfs(".",&s) && double(s.f_bavail)*s.f_frsize>1.1e9,"disk");
}
struct LC{B i,c;};
LC both(LC a,LC b){return {hull(a.i,b.i),hull(a.c,b.c)};}
LC operator+(LC a,LC b){return {a.i+b.i,a.c+b.c};}
long splits=0;
// At a launch exactly on the rail, rule out even immediate excursions
// above supply. Only this auxiliary check uses pMOS reverse mode.
void rail(){
    auto sweep=[](int p,int left,int right) {
        LC all;
        for(int k=left;k<right;k+=1000){
            B d=p?span(-1,0):span(1000000,1000001);
            Box b{d,span(k,k+1000),0};
            Point o=center(b);
            auto f=eval(p,b,o,p==1);
            B i=current(f,0,full(f.core,b,o));
            LC row{p?-i:i,f.q[0].p[0]};
            all=k==left?row:both(row,all);
        }
        return all;
    };
    auto n=sweep(0,420000,930000),p=sweep(1,-30000,30000);
    LC z=n+p;
    B diagonal=B(10.5,11.5)+z.c;
    require(z.i.lo>0 && diagonal.lo>1,"rail direction");
    cout<<"rail boxes "<<calls<<" current lower mA "<<hexfloat<<z.i.lo
        <<" diagonal lower fF "<<diagonal.lo<<defaultfloat<<endl;
    calls=0;
}
LC device(int p,B drop,B g,int depth=0){
    pace();
    B d=p?drop:B(1)-drop;
    d.lo=max(0.,d.lo);
    Box b{d,g,0};Point o=center(b);
    try{
        auto f=eval(p,b,o,false);
        B i=current(f,0,full(f.core,b,o));
        return {p?-i:i,f.q[0].p[0]};
    }catch(const runtime_error&){
        if(depth>=10)throw;
        ++splits;
        if(width(drop)>width(g))
            return both(device(p,{drop.lo,drop.mid()},g,depth+1),device(p,{drop.mid(),drop.hi},g,depth+1));
        return both(device(p,drop,{g.lo,g.mid()},depth+1),device(p,drop,{g.mid(),g.hi},depth+1));
    }
}
// Each strip covers all discharges in its chart. Endpoints are shared.
struct Strip{
    int lo,hi,h,stop;
    vector<LC> rows;
    LC all;
    Strip(int l,int r,int step,int end):lo(l),hi(r),h(step),stop(end){}
    void add(LC a,int i){
        rows.push_back(a);
        all=i?both(all,a):a;
    }
    LC get(int l,int r)const{
        require(0<=l && l<=r && r<=stop,"chart");
        int i=min(l/h,int(rows.size())-1),j=max(i,(r-1)/h);
        auto t=rows[i];for(i++;i<=j;i++)t=both(t,rows[i]);
        return t;
    }
};
Strip reset(int h,int mode){ // mode 0 universal, +1/-1 normalized fixed offset
    Strip s(-30000,30000,h,limitX);
    vector<int> edges{-30000,-29750,-29400,-29000,-27000,-23000,-16000,-8000,0,8000,16000,23000,27000,29000,29400,29750,30000};
    if(mode)edges={mode*30000,mode*30000};
    for(int i=0;i<limitX;i+=h){
        if(i%200000==0 && mode==0)cout<<"reset at "<<i<<" calls "<<calls<<endl;
        B x=span(i,min(i+h,limitX));
        LC a;
        for(int j=1;j<int(edges.size());j++){
            LC z=device(1,x,span(edges[j-1],edges[j]));
            a=j==1?z:both(a,z);
        }
        s.add(a,i);
    }
    return s;
}
Strip leg(int l,int r,int h,int end,const Strip&pm){
    Strip s(l,r,h,end);
    for(int i=0;i<end;i+=h){
        int j=min(end,i+h);
        auto n=device(0,span(i,j),span(l,r));
        s.add(n+pm.get(i,j),i);
    }
    return s;
}
struct Chart{
    const Strip& x;
    vector<const Strip*> y;
    bool up;
    B ca,cb;
    LC broad;
    Chart(const Strip& a,vector<const Strip*> b,bool good,int cl,int ch):
        x(a),y(b),up(good),ca(1+span(cl,ch)),cb(good?B(10.5,11.5):B(10.5)){
        require(y.size()>0,"empty");
        broad=y.front()->all;
        for(auto t:y)broad=both(broad,t->all);
    }
    B A(LC a)const{return ca+a.c;}
    B D(LC b)const{return cb+b.c;}
    B dx(LC a,LC b)const{
        auto j=inv(D(b));
        return (a.i+j*b.i)/(A(a)-j);
    }
    // x and y both increase throughout. One-sided extrema of the exact
    // point formula, preserving repeated terms in the velocity ratio.
    double slope(LC a,int l,int r,bool post)const{
        double s=up?0:1e9;
        B u=up?a.i.lo:a.i.hi, cap=up?A(a).hi:A(a).lo;
        if(post){u=up?a.i.hi:a.i.lo;cap=up?A(a).lo:A(a).hi;}
        for(const Strip* t:y){
            LC b=t->get(l,r);
            B v=up?b.i.hi:b.i.lo, beta=up?D(b).lo:D(b).hi;
            B z=post?(v+u/cap)/(beta-inv(cap)):(cap*v+u)/(beta*u+v);
            s=up?max(s,z.hi):min(s,z.lo);
        }
        return s;
    }
};
struct Result{
    I y,pre,dl;int steps,post;vector<array<I,6>> lines;
};
struct NoPass{};
Result flow(const Chart& c,int h,int count){
    auto a=c.x.all,b=c.broad;
    require(a.i.lo>0 && b.i.lo>0 && c.A(a).lo>1 && c.D(b).lo>1,"positive chart");
    B speed=c.dx(c.x.get(0,endX),b);
    I dl=rounded(unit(endX)/speed,true);
    require(dl<=30*V,"deadline");
    B late=c.dx(c.x.get(endX,limitX),b);
    require((unit(endX)+2*late).hi<unit(limitX).lo,"tail length");
    I y=startY;
    Result out{0,0,dl,0,0,{}};
    auto bound=[&](LC av,B dt,bool tail,I t,I w,I xl,I xr){
        pace();
        // Upward barrier. If the trace starts below y, integrate from its
        // last contact with y. Downward barrier uses positivity up to target.
        int l=int(y/U);
        I guess=min(goal,y+rounded(dt*(tail?.08:1.),true));
        for(int j=0;;++j){
            require(j<5,"tube");
            int r=int((guess+U-1)/U);
            double v=c.slope(av,l,r,tail);
            I rate=rounded(v,c.up);
            require(rate>0 && rate<10000000000000LL && (tail || w<=4000),"scale");
            I den=tail?w:U;
            I product=rate*(tail?2:w);
            I change=(product+(c.up?den-1:0))/den;
            I next=y+change;
            if(next>guess && guess<goal){guess=min(goal,next+max(I(1),change/5));continue;}
            if(c.up && next>=goal)throw NoPass{};
            require(change>0,"advance");
            require(min(goal,next)<=guess,"uncovered contact interval");
            // Keep the raw increment, including any overshoot on the
            // last lower step. Only the physical stopping test clips.
            out.lines.push_back({t,w,rate,change,xl,xr});
            y=min(goal,next);return;
        }
    };
    try{
        for(int i=0;i<endX;i+=h){
            int w=min(endX-i,h);
            bound(c.x.get(i,i+w),unit(w),false,i,w,i,i+w);
            ++out.steps;
            if(y==goal)break;
        }
        out.pre=y;
        // The second part starts at the virtual latest A crossing. x is
        // enclosed for every y still before its earliest allowable trip.
        B dt=B(2)/count,x=unit(endX);
        for(int k=0;k<count && y<goal;k++){
            int l=max(endX,int(floor((x*double(U)).lo)));
            int r=int(ceil(((x+late*dt)*double(U)).hi));
            LC av=c.x.get(l,r);
            LC bv=c.up?b:c.y.front()->get(int(y/U),endY);
            B speedHere=c.dx(av,bv);
            bound(av,dt,true,k,count,l,r);
            x=x+dt*speedHere;
            ++out.post;
        }
        out.y=y;
    }catch(NoPass&){out.y=goal;}
    return out;
}

ofstream ledger;
void emit(int l,int r,int cap,int cl,int ch,const Result&o){
    if(!ledger.is_open())return;
    space();
    ledger<<"B "<<l<<" "<<r<<" "<<cap<<" "<<cl<<" "<<ch<<" "<<o.dl<<" "
          <<o.steps<<" "<<o.post<<" "<<o.pre<<" "<<o.y<<"\n";
    for(auto a:o.lines)
        ledger<<a[0]<<' '<<a[1]<<' '<<a[2]<<' '<<a[3]<<' '<<a[4]<<' '<<a[5]<<'\n';
    ledger.flush();
    require(bool(ledger),"writing");
}

void print(int l,int r,int Y,int cl,int ch,int h,const Result&o){
    cout<<l<<" "<<r<<" "<<Y<<" C "<<cl<<" "<<ch<<" h "<<h
        <<" deadline_1e-12_ps "<<o.dl<<" pre_pV "<<o.pre<<" spare_pV "<<(goal-o.y)
        <<" steps "<<o.steps<<"+"<<o.post<<" calls "<<calls<<endl;
}
void bad(int d,int h){
    int gx=720000+d/2,gy=780000-d/2;
    auto px=reset(h,1),py=reset(h,-1);
    auto x=leg(gx,gx,h,limitX,px),y=leg(gy,gy,h,endY,py);
    Chart c(x,{&y},false,10500000,10500000);
    Result o=flow(c,h,25000);
    print(gx,gx,gy,10500000,10500000,h,o);
    require(o.steps*h>=endX && o.pre<goal && o.y==goal && o.post<=24998,"witness");
    emit(gx,gx,gy,10500000,10500000,o);
}
vector<int> dist(int n){
    vector<int> a{0};
    while(a.back()<n){
        int t=a.back();
        a.push_back(min(n,t+min(8000,max(10,t/3))));
    }
    return a;
}
int mesh(int d,int h){return max(h,min(4000,d/3));}
void good(int d,int h,int ph){
    int X=720000+d/2,Y=780000-d/2;
    auto px=reset(ph,0);
    cout<<"reset cells "<<calls<<endl;
    vector<Strip> yy;
    auto w=dist(Y-420000);
    for(int j=1;j<int(w.size());j++){
        auto r=Y-w[j-1],l=Y-w[j];
        yy.emplace_back(leg(l,r,mesh(w[j-1],h),endY,px));
        if(j%10==0)cout<<"Y strip "<<j<<" calls "<<calls<<endl;
    }
    cout<<"reset and Y cells "<<calls<<endl;
    auto run=[&](int l,int r,int delta){
        int cap=Y-max(0,X-r);
        int step=mesh(delta,h);
        Strip x=leg(l,r,step,limitX,px);
        vector<const Strip*> ys;
        for(auto& b:yy)if(b.lo<cap)ys.push_back(&b);
        require(!ys.empty() && ys.front()->hi==cap,"gate boundary");
        int next=cap;
        for(auto t:ys){
            require(next==t->hi && t->lo<t->hi,"continuous Y coverage");
            next=t->lo;
        }
        require(next==420000,"Y floor");
        auto tryone=[&](auto&& self,int cl,int ch,int depth)->bool{
            Chart c(x,ys,true,cl,ch);
            Result o=flow(c,step,max(100,80000/step));
            if(o.y<goal){
                print(l,r,cap,cl,ch,step,o);
                emit(l,r,cap,cl,ch,o);
                return true;
            }
            if(depth>=5){
                print(l,r,cap,cl,ch,step,o);
                return false;
            }
            int mid=ch-(ch-cl)/5;
            return self(self,mid,ch,depth+1)&&self(self,cl,mid,depth+1);
        };
        return tryone(tryone,9500000,10500000,0);
    };
    bool pass=true;
    for(int side:{1,-1}){
        auto a=dist(side>0?930000-X:150000);
        for(int j=1;j<int(a.size());j++){
            int l=X+side*a[j-1],r=X+side*a[j];if(l>r)swap(l,r);
            if(!run(l,r,a[j-1]))pass=false;
        }
    }
    cout<<(pass?"success":"open")<<" evals "<<calls<<" extra splits "<<splits<<endl;
    require(pass,"unproved");
}
int main(int argc,char**argv){
    space();
    cout<<setprecision(10);
    rail();
    require(argc>=4,"args");
    int d=atoi(argv[2]),h=atoi(argv[3]);
    require(d%2==0 && 200000<=d && d<=300000 && 10<=h && h<=1000,"arguments");
    if(const char* path=getenv("RACE_OUT")){
        ledger.open(path);
        require(ledger.good(),"ledger");
    }
    if(string(argv[1])=="bad")bad(d,h);
    else {
        require(string(argv[1])=="good" && argc==5 && atoi(argv[4])>=20 && atoi(argv[4])<=4000,"arguments");
        good(d,h,atoi(argv[4]));
    }
}
