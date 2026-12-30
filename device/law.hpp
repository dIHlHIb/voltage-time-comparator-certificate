#pragma once
#include "jet.hpp"
// The four-terminal transistor law. Each call covers the box intersected with
// ONE closed exchange half-space (drain above or below source). Center o
// belongs to this intersection. Clip/drop only after preserving the inputs.
inline Four eval(int pol,Box box,Point o,bool rev){
    ++calls;
    const auto &c=card[pol];
    using T=J;
    T y[3];
    for(int i=0;i<3;++i){
        require(box[i].lo<=o[i]&&o[i]<=box[i].hi,"center");
        y[i]=J(box[i],o[i],{});y[i].p[i]=1;
    }
    const T Dn=y[0],Gn=y[1],Sn=y[2];
    T x=Dn-Sn,gate=Gn-Sn;
    auto tight=[&](J a){
        B z=a.c;for(int i=0;i<3;++i)z=z+a.p[i]*(box[i]-o[i]);
        a.v=meet(a.v,z);
        return a;
    };
    const B h=dec(.001),eps=dec(.02);
    T d=rev?-x:x,body=rev?-Dn:-Sn;
    require(rev?o[0]<=o[2]:o[0]>=o[2],"exchange center");
    d.v=meet(d.v,B(0,d.v.hi));d.c=positive(d.c);
    T g=tight(depleted(Gn+body,c));
    T j=body+30-h;
    T lower=2*body*30/(60-j+root(sq(j)+120*h));
    T top=dec(.95)*c.phi-lower-h;
    T b=2*dec(.95)*c.phi*lower/(dec(1.9)*c.phi-top+root(sq(top)+4*h*dec(.95)*c.phi));
    T r=root(c.phi-b), dep=c.xd*r/c.sphi;
    T n=1+c.nfactor*epsSi/(dep*c.cox),swing=n*thermal;
    require(range(1+c.dvt2*b).lo>.5 && range(1+c.pdiblcb*b).lo>.1,"body branch");
    T shortShift=(c.vb-c.phi)*theta(c.dvt1*c.scale*root(c.xd/dep)/(1+c.dvt2*b));
    T threshold=c.shift+c.k1*(r-c.sphi)-c.k2*b-shortShift-c.eta*d
              +swing*ln(1+c.dvtp0/c.L*(1+ex(-c.dvtp1*d)));
    auto effective=[&](B m,B offset){
        T raw=g-threshold;
        T l=m*raw/swing, e=checkedExp(l);
        T loge=ln(1+e);
        loge=un(l,loge.v,inv(1+inv(e.v)),loge.c);
        return tight(swing*loge/(m+n*(c.cox*c.xd/epsSi)*checkedExp((offset-(1-m)*raw)/swing)));
    };
    T u=effective(c.m,c.voff),v=effective(.5,c.voffcv);
    T geom=c.L/(c.L+2*root(c.xj*dep)), k=.5*c.k1/r+c.k2;
    T bulk0=1+k*geom,den=1+c.keta*b;
    T bulk=(bulk0-k*c.ags*cube(geom)*u)/den,acv=bulk0*c.bulkCV/den;
    require(range(bulk0).lo>.1 && range(acv).lo>1 && range(bulk).lo>.1 && range(den).lo>.1,"bulk smoothing");
    // CTM, XPART=0. Accumulation and substrate terms cancel in Qg+Qb.
    T a=tight(v-thermal*ln(1+v*(2*c.k1*c.sphi+v)/(c.moin*thermal*sq(c.k1)))-h);
    T dr=root(sq(a)+4*h*v);
    T drive=tight(range(a).lo>=0?(a+dr)*.5:2*h*v/(dr-a));
    require(range(drive).lo>0,"CV drive");
    T sc=tight(drive/acv);
    T t=satFrac(d,sc,eps);
    B det=root(sq(sc.v-d.v-eps)+4*eps*sc.v);
    t.v=meet(t.v,B(0,1));
    B td=(1-t.v)/det;
    for(int i=0;i<3;i++)t.p[i]=td*(d.p[i]-t.v*sc.p[i]);
    t=tight(t);
    T z=1-.5*t;
    T source=.5*(1+t*(B(-4)/3+t*(B(2)/3-B(2)/15*t)))/sq(z);
    T unit=1-.5*t+sq(t)/(12*z);
    // Express each partition derivative directly in t. Use u=1-t.
    B y1=1-t.v;
    B a1=sq(1+y1);
    B us=-(2*B(1)/3)*y1*(2+y1)/a1;
    B ss=-(B(4)/15)*y1*(1+3*y1+sq(y1))/(a1*(1+y1));
    unit=un(t,unit.v,us,unit.c);
    source=un(t,source.v,ss,source.c);
    T drain=un(t,unit.v-source.v,us-ss,unit.c-source.c);
    T area=c.W*c.L*centroid(c,v);
    T factor=-area*drive;
    auto ovlp=[&](T gd){
        T ov=gd+eps;
        T rt=root(sq(ov)+4*eps);
        T neg=range(ov).lo>0?-2*eps/(ov+rt):.5*(ov-rt);
        T k=root(1-4*neg/c.ckappad);
        T q=c.W*((c.cgdo+c.fringe+c.cgdl)*gd-c.cgdl*(neg+.5*c.ckappad*(k-1)));
        B slope=c.W*(c.cgdo+c.fringe+c.cgdl-c.cgdl*(1-inv(k.v))*.5*(1-ov.v/rt.v));
        return un(gd,q.v,slope,q.c);
    };
    T gd=Gn-Dn,overlap=ovlp(gd),overS=ovlp(gate);
    const B sBot=dec(1.1e-13)*c.cjs,sSide=dec(.2e-6)*c.cjsws+c.width*c.cjswgs;
    auto junction=[&](T y,B bot,B side){
        auto value=[&](B v){
            auto low=[&](B w){return w*(bot+side-.5*w*(.5*bot+c.mjswd*side));};
            auto high=[&](B w){return 2*bot*(root(1+w)-1)+side*(power(1+w,1-c.mjswd)-1)/(1-c.mjswd);};
            if(v.hi<=0)return low(v);
            if(v.lo>=0)return high(v);
            return hull(low(B(v.lo,0)),high(B(0,v.hi)));
        };
        auto slope=[&](double v){
            if(v<=0)return bot+side-v*(.5*bot+c.mjswd*side);
            return bot/root(1+B(v))+side*power(1+B(v),-c.mjswd);
        };
        return un(y,value(y.v),hull(slope(y.v.lo),slope(y.v.hi)),value(y.c));
    };
    T jd=junction(Dn,c.bot,c.side),js=junction(Sn,sBot,sSide);
    T q=factor*(rev?source:drain)-overlap+jd;
    T qs=factor*(rev?drain:source)-overS+js;
    // Gate, CTM. For forward body bias Phis=phi-b. VbseffCV=b.
    T fb=c.flat-g+b-eps;
    T drop=tight(.5*(fb+root(sq(fb)-4*eps*c.flat)));
    T u0=g-b-c.flat;
    T h0=checkedExp(c.ac*u0)*c.debye;
    B link=h*c.toxp;
    T l=c.debye-h0-link, r0=root(sq(l)+4*link*c.debye);
    T thick=tight(c.debye-2*link*c.debye/(r0-l));
    T area0=c.W*c.L*c.cp/(1+(c.cp/epsSi)*thick);
    T psi0=tight(u0+drop-v);
    require(psi0.v.lo>0,"qsub");
    T sub0=c.k1*(root(.25*sq(c.k1)+psi0)-.5*c.k1);
    T qg=area0*(sub0-drop)+area*drive*(1-(1-unit)/acv)
        +overlap+overS+c.cgbo*c.L*Gn;

    T qb=area*drive*(1-acv)*(1-unit)/acv-area0*(sub0-drop)-c.cgbo*c.L*Gn-jd-js;
    // Extrinsic saturation, positive root via the smaller quadratic solution.
    T field=(u+2*threshold)/c.toxe,mu=c.u0/(1+field*(c.ua+c.ub*field));
    T e=2*c.vsat*c.L/mu,w=u+2*thermal;
    T lin=w+bulk*e+3*c.vel*bulk*w, free=w*(e+2*c.vel*w);
    T sat=2*free/(lin+root(sq(lin)-4*c.vel*sq(bulk)*free));
    require(range(sat).lo>0 && range(mu).lo>0,"saturation");
    T ds=tight(sat*satFrac(d,sat,c.delta));
    T delta=sat-d-c.delta;
    T diff=range(delta).lo>-.01?2*c.delta*d/(delta+root(sq(delta)+4*c.delta*sat)+2*c.delta):d-ds;
    diff.v=positive(diff.v);
    T va=(e+sat+2*c.vel*u*(1-.5*bulk*sat/w))/(1+bulk*c.vel);
    T gc=mu*centroid(c,u)*(c.W/c.L)*u*(1-.5*ds*bulk/w)/(1+ds/e);
    T gl=gc/(1+gc*c.rs),pocket=w/(w+c.fprout*root(c.L)),pv=1+c.pvag*u/e;
    T clm=pocket*pv*(1+c.rs*gl)*c.L*(1+sat/e)/(c.pclm*c.lit);
    T cl=ln(1+clm*diff/va)/clm;
    // Keep the unclipped core continuous. Add a correction on boxes meeting the cut.
    B clfix=0;
    if(diff.v.lo<=dec(1e-10).hi)
        clfix=hull(B(0),ln(1+large/va.v)/large-ln(1+clm.v*B(0,dec(1e-10).hi)/va.v)/clm.v);
    T dibl=sq(w)*pv/((w+bulk*sat)*c.out*(1+c.pdiblcb*b));
    T dits=(1+(1+c.pditsl*c.L)*ex(c.pditsd*d))*pocket/c.pdits;
    T base=ds*gl*(1+diff/dibl)*(1+diff/dits);
    T main=tight(base*(1+cl));
    B fix=base.v*clfix;
    auto tail=[&](B arg,B floor){
        if(diff.v.hi<(arg/34).lo)return floor;
        B e=ex(-arg/meet(diff.v,B((arg/34).lo,diff.v.hi)));
        return diff.v.lo>(arg/34).hi?e:hull(floor,e);
    };
    B idfix=fix+(main.v+fix)*diff.v*(c.pscbe2/c.L)*tail(c.pscbe1*c.lit,inv(large));
    B sub=(main.v+fix)*diff.v*(c.alpha0/c.L+c.alpha1)*tail(c.beta0,tiny);
    T psi=tight(u0+drop-u);
    require(psi.v.lo>0,"oxide branch");
    B vox=u.v+c.k1*(root(.25*sq(c.k1)+psi.v)-.5*c.k1);
    B ig=c.pre*c.L*g.v*thermal*ln(1+clipExp((g.v-c.shift)/thermal))*
         clipExp(c.barrier*(c.aigc-c.bigc*vox)*(1+c.cigc*vox));
    // Integral identities for the two tunnel fractions:
    // 1-(1+d)exp(-d)=int_0^d t exp(-t) dt
    // exp(-d)-1+d=int_0^d (d-t) exp(-t) dt.
    B dd=ds.v,ed=ex(-dd),dd2=sq(dd);
    B num=rev?ed-1+dd:1-(1+dd)*ed;
    B igd=ig*(meet(num,.5*dd2*hull(ed,B(1)))+dec(.0001))/(dd2+dec(.0002));
    B igsum=ig*(dd*(1-ed)+dec(.0002))/(dd2+dec(.0002));
    auto tunnel=[&](B y){
        B ee=root(sq(y-c.edge)+dec(.0001));
        return c.pre*c.lint*y*ee*clipExp(c.barrier*(c.aigsd-c.bigsd*ee)*(1+c.cigsd*ee));
    };
    B leak=tunnel(gd.v);
    auto soft=[](B val,B n){
        B arg=val/(thermal*n);
        B r=n*thermal*ln(1+clipExp(arg));
        return arg.hi<=34?r:arg.lo>34?val:hull(r,val);
    };
    B ba=-dec(7.45669e11)*c.toxe, acc=drop.v;
    B igb=dec(4.97232e-7)*c.W*c.L/sq(c.toxe)*(g.v-b.v)*
      (soft(-u0.v,c.nigbacc)*clipExp(ba*(c.aigbacc-c.bigbacc*acc)*(1+c.cigbacc*acc))+
       dec(.75610)*soft(vox-c.eigbinv,c.nigbinv)*clipExp(ba*dec(1.31724)*(c.aigbinv-c.bigbinv*vox)*(1+c.cigbinv*vox)));
    B fg=leak+tunnel(gate.v)+igsum+igb;
    B snum=rev?1-(1+dd)*ed:ed-1+dd;
    B igs=ig*(meet(snum,.5*dd2*hull(ed,B(1)))+dec(.0001))/(dd2+dec(.0002));
    auto gidl=[&](B fieldG,B junction){
        if(fieldG.hi<=0||junction.hi<=0)return B(0);
        B factor=dec(3.720075976e-44),cut=c.bgidl/100;
        if(fieldG.hi>=cut.lo){
            B e=ex(-c.bgidl/B(max(fieldG.lo,cut.lo),fieldG.hi));
            factor=fieldG.lo>cut.hi?e:hull(factor,e);
        }
        B z=cube(positive(junction)),cc=dec(.0002);
        B mult=hull(B(z.lo)/(cc+z.lo),B(z.hi)/(cc+z.hi));
        return c.width*c.agidl*positive(fieldG)*factor*mult;
    };
    B gdLeak=gidl((x.v-depleted(gate,c).v-c.egidl)/(3*c.toxe),Dn.v);
    B gsLeak=gidl((-x.v-depleted(gd,c).v-c.egidl)/(3*c.toxe),Sn.v);
    const B isS=dec(1.1e-13)*c.jsd+dec(.2e-6)*c.jswd+c.width*c.jswgd;
    // DIOMOD=1. Stay strictly below the card's two 0.01 A
    // forward limiting currents and exponential cutoff.
    for(int j:{0,2}){
        B arg= -y[j].v/thermal;
        require(arg.hi<34 && ((j==0?c.is:isS)*(ex(arg)-1)).hi<dec(.01).lo,
                "diode forward limit");
    }
    B di=c.is*(1-clipExp(-Dn.v/thermal)),si=isS*(1-clipExp(-Sn.v/thermal));
    B rd=(rev?-idfix:idfix)+(rev?B(0):sub)+gdLeak+di-igd-leak;
    B rs=(rev?idfix:-idfix)+(rev?sub:B(0))+gsLeak+si-igs-tunnel(gate.v);
    B rb=-sub-gdLeak-gsLeak-di-si-igb;
    return {{1e15*q,1e15*qg,1e15*qs,1e15*qb},1000*(rev?-main:main),{1000*rd,1000*fg,1000*rs,1000*rb}};
}

// Box helpers.
inline Box operator+(Box a,Box b){for(int i=0;i<3;i++)a[i]=a[i]+b[i];return a;}
inline B full(const J& a,Box b,Point o){
    B v=a.c;for(int i=0;i<3;i++)v=v+a.p[i]*(b[i]-o[i]);
    return meet(v,a.v);
}
inline Point center(Box b){return {b[0].mid(),b[1].mid(),b[2].mid()};}
inline B current(const Four& f,int j,B core){
    return f.rest[j]+(j==0?core:j==2?-core:B(0));
}
template<class F> void pieces(int k,Box b,F& visit){
    for(bool rev:{false,true}){
        int a=rev?2:0,h=2-a;
        if(b[a].hi<b[h].lo)continue;
        Box v=b;
        v[a].lo=max(v[a].lo,v[h].lo);
        v[h].hi=min(v[h].hi,v[a].hi);
        auto o=center(v);
        visit(eval(k,v,o,rev),v,o);
    }
}
