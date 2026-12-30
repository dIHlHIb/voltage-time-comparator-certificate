#pragma once
// Separate floating-point implementation for falsification only.
// Real drain formulas specialized to S = bulk = 0 after normalization.
// Derived from the model in device/ (see ORIGIN.md and device/LICENSE).
// Uses the generated card values, no interval or derivative implementation.
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace scalar {
using namespace std;
constexpr double T=300.15*8.617087e-5, Si=1.03594e-10, q=1.60219e-19;
constexpr double small=1.713908431e-15, big=5.834617425e14;
inline double square(double a){return a*a;}
inline double clipped(double x){return x < -34 ? small : x > 34 ? big : exp(x);}
inline double roll(double x){return 1/(2*(cosh(x)-1+small));}
inline double fraction(double d,double s,double e) {
    return (s+d+e-sqrt(square(s+d+e)-4*s*d))/(2*s);
}

struct FET {
    bool nmos;
    using B=double;
    static double dec(double x){return x;}
    #include "params.inc"
    double length=45e-9+xl-2*lint, width=1e-6-2*wint;
    double eps=epsrox*8.85418e-12, ox=eps/toxe;
    double Eg=1.16-.000702*square(300.15)/(300.15+1108);
    double ni=1.45e10*exp(21.5565981-Eg/(2*T));
    double phi=.4+T*log(ndep/ni), start=phi+vfb;
    double xd=sqrt(2*Si*phi/(q*1e6*ndep)), scale=length*sqrt(ox/(Si*xd));
    double th0=abs(vth0), shift=th0-roll(dvt1*scale)*(T*log(nsd*ndep/square(ni))-phi);
    double fb=shift-phi-k1*sqrt(phi), eta=eta0*roll(dsub*scale);
    double sw=T*(1+nfactor*Si/(xd*ox)), polyk=q*Si*1e6*ngate/square(ox);
    double geom=length/(length+2*sqrt(xj*xd)), body=k2+k1/(2*sqrt(phi));
    double acv=(1+geom*body)*(1+pow(1e-7/length,.6));
    double R=.5*rdsw*(1+sqrt(1.01)), alpha=width*vsat*ox*R;
    double out=pdiblc1*roll(drout*scale)+pdiblc2, lit=sqrt(3*xj*toxe);
    double fringe=2*eps/acos(-1.)*log1p(.4e-6/toxe);
    double tunnelScale=(nmos?4.97232e-7:3.42537e-7)*width/square(toxe);
    double exponent=-(nmos?7.45669e11:1.16645e12)*toxe, edge=T*log(ngate/nsd);
    explicit FET(bool n):nmos(n){}
    double gate(double G) const {
        double p=max(0.,G-start);
        double loss=.5*polyk*square(sqrt(1+2*p/polyk)-1);
        return G-1.12+.5*(1.07-loss+hypot(1.07-loss,sqrt(.224)));
    }
    double threshold(double D) const {
        return shift-eta*D+sw*log1p(dvtp0*(1+exp(-dvtp1*D))/length);
    }
    double drive(double diff,double m,double offset) const {
        return sw*log1p(exp(m*diff/sw))/(m+sw/T*ox*xd/Si*exp((offset+(m-1)*diff)/sw));
    }
    double centroid(double u) const {
        double g=u+4*max(0.,th0-start);
        return 1/(toxp/eps+1.9e-9/(Si*(1+pow(g/(2e8*toxp),.7))));
    }
    // Q_D in fC, including the junction and overlap.
    double charge(double D,double G) const {
        double cv=drive(gate(G)-threshold(D),.5,voffcv);
        double b=cv-T*log1p(cv*(2*k1*sqrt(phi)+cv)/(moin*T*k1*k1))-.001;
        double eff=.5*(b+sqrt(b*b+.004*cv));
        double t=fraction(D,eff/acv,.02), z=1-t/2;
        double partition=z+t*t/(12*z)-(15-20*t+10*t*t-2*t*t*t)/(30*z*z);
        double intrinsic=-width*length*centroid(cv)*eff*partition;
        double gd=G-D, a=gd+.02, w=.5*(a-sqrt(a*a+.08));
        double overlap=width*((cgdo+fringe+cgdl)*gd-cgdl*(w+ckappad*.5*(sqrt(1-4*w/ckappad)-1)));
        double junction=2e-13*cjd*(sqrt(1+D)-1)+(3e-7*cjswd+1e-6*cjswgd)*expm1((1-mjswd)*log1p(D))/(1-mjswd);
        return 1e15*(intrinsic+junction-overlap);
    }
    double capacitance(double D,double G) const {
        constexpr double h=2e-5;
        auto Q=[&](int k){return charge(D+k*h,G);};
        if(D<2*h) return (-25*Q(0)+48*Q(1)-36*Q(2)+16*Q(3)-3*Q(4))/(12*h);
        if(D>1-2*h) return (25*Q(0)-48*Q(-1)+36*Q(-2)-16*Q(-3)+3*Q(-4))/(12*h);
        return (Q(-2)-8*Q(-1)+8*Q(1)-Q(2))/(12*h);
    }
    // I_D in mA. Only the drain terminal is needed.
    double current(double D,double G) const {
        double g=gate(G), vt=threshold(D), m=.5+atan(minv)/acos(-1.);
        double u=drive(g-vt,m,voff), field=(u+2*vt)/toxe;
        double mu=u0/(1+ua*field+ub*field*field);
        double E=2*vsat*length/mu, W=u+2*T;
        double bulk=1+geom*body*(1-ags*geom*geom*u);
        double linear=W+bulk*E+3*alpha*bulk*W, free=W*(E+2*alpha*W);
        double sat=2*free/(linear+sqrt(square(linear)-4*alpha*bulk*bulk*free));
        double ds=sat*fraction(D,sat,delta), dif=max(0.,D-ds);
        double va=(E+sat+2*alpha*u*(1-.5*bulk*sat/W))/(1+bulk*alpha);
        double gc=mu*centroid(u)*width/length*u*(1-.5*ds*bulk/W)/(1+ds/E);
        double conduct=gc/(1+R*gc);
        double p=W/(W+fprout*sqrt(length)), pv=1+pvag*u/E;
        double clm=p*pv*(1+R*conduct)*length*(1+sat/E)/(pclm*lit);
        double mod=dif<=1e-10?log1p(big/va)/big:log1p(clm*dif/va)/clm;
        double dibl=W*W*pv/((W+bulk*sat)*out);
        double dits=(1+(1+pditsl*length)*exp(pditsd*D))*p/pdits;
        auto tail=[&](double v,double floor){return dif<v/34?floor:exp(-v/dif);};
        double id=ds*conduct*(1+dif/dibl)*(1+dif/dits)*(1+mod);
        id*=1+dif*(pscbe2/length*tail(pscbe1*lit,1/big)+(alpha0/length+alpha1)*tail(beta0,small));
        double x=fb-g-.02, psi=g-fb+.5*(x+sqrt(x*x-.08*fb))-u;
        double vo=u+k1*(sqrt(k1*k1/4+psi)-k1/2);
        auto tunnel=[&](double a,double b,double c,double v){return clipped(exponent*(a-b*v)*(1+c*v));};
        double ig=tunnelScale*length*g*T*log1p(clipped((g-th0)/T))*tunnel(aigc,bigc,cigc,vo);
        double igd=ig*(.0001+1-(1+ds)*exp(-ds))/(ds*ds+.0002);
        double w=hypot(G-D-edge,.01);
        double leak=tunnelScale*lint*(G-D)*w*tunnel(aigsd,bigsd,cigsd,w);
        double fg=(D-g-egidl)/(3*toxe), gid=0;
        if(fg>0 && D>0) gid=1e-6*agidl*fg*(fg<bgidl/100?3.720075976e-44:exp(-bgidl/fg))*D*D*D/(.0002+D*D*D);
        double diode=(1e-13*jsd+3e-7*jswd+1e-6*jswgd)*(1-clipped(-D/T));
        return 1000*(id+gid+diode-igd-leak);
    }
};
} // namespace scalar
