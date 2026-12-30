#pragma once
// Outward-rounded interval arithmetic over IEEE binary64. Compile with
// -ffp-contract=off -fno-fast-math.
#include <algorithm>
#include <cfloat>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <limits>
#include <stdexcept>
static_assert(FLT_EVAL_METHOD==0 && std::numeric_limits<double>::is_iec559,
              "needs IEEE binary64 evaluated in binary64");
using std::max;
using std::min;
using std::abs;
inline void require(bool b,const char *why){if(!b)throw std::runtime_error(why);}
// Ordered before construction of all interval device constants.
static const bool checkedEnvironment=[]{
    static_assert(sizeof(double)==8 && std::numeric_limits<double>::digits==53);
    volatile double x=std::numeric_limits<double>::min(), y=x/2;
    require(fegetround()==FE_TONEAREST && y>0 && y+y==x,"rounding or subnormals");
    return true;
}();
// IEEE round-to-nearest with gradual underflow and no contraction. Step one
// representable number outwards, including either sign of zero.
inline double up(double a){
    if(a==0)return std::numeric_limits<double>::denorm_min();
    require(std::isfinite(a),"arithmetic overflow");
    uint64_t u; memcpy(&u,&a,8); u+=a>0?1:-1; memcpy(&a,&u,8); return a;
}
inline double down(double a){return -up(-a);}
struct B {
    double lo,hi;
    B(double a=0):lo(a),hi(a){}
    B(double a,double b):lo(a),hi(b){require(a<=b,"empty interval");}
    double mag()const{return max(abs(lo),abs(hi));}
    bool zero()const{return lo==0 && hi==0;}
    bool has0()const{return lo<=0 && hi>=0;}
    double mid()const{return .5*(lo+hi);}
};
inline B range(B a){return a;}
inline B dec(double a){return B(down(a),up(a));}
inline B sym(double r){return B(-r,r);}
inline B hull(B a,B b){return {min(a.lo,b.lo),max(a.hi,b.hi)};}
inline B operator-(B a){return B(-a.hi,-a.lo);}
inline B operator+(B a,B b){
    if(a.zero())return b;
    if(b.zero())return a;
    return {down(a.lo+b.lo),up(a.hi+b.hi)};
}
inline B operator-(B a,B b){return a+(-b);}
inline B operator*(B a,B b){
    if(a.zero()||b.zero())return 0;
    double x=a.lo*b.lo,y=a.lo*b.hi,z=a.hi*b.lo,w=a.hi*b.hi;
    require(std::isfinite(x)&&std::isfinite(y)&&std::isfinite(z)&&std::isfinite(w),"product");
    return {down(min(min(x,y),min(z,w))), up(max(max(x,y),max(z,w)))};
}
inline B inv(B a){
    require(!a.has0(),"division by zero");
    return {down(1/a.hi),up(1/a.lo)};
}
inline B operator/(B a,B b){return a*inv(b);}
inline B root(B a){
    require(a.lo>0,"sqrt domain");
    return {down(std::sqrt(a.lo)),up(std::sqrt(a.hi))};
}
inline B sq(B x){B s=x*x; if(x.has0())s.lo=0;return s;}
const B ln2(0x1.62e42fefa39eep-1,0x1.62e42fefa39f0p-1);
inline B expPoint(double x){
    require(abs(x)<400,"exp domain");
    int n=int(std::round(x/.6931471805599453));
    B r=B(x)-B(n)*ln2;
    require(r.mag()<.35,"reduction");
    B y=1;
    for(int i=16;i;i--)y=1+(r*y)/i;
    return (y+sym(1e-21))*std::ldexp(1.,n); // 2 * .35^17/17! < 1e-21
}
inline B ex(B a){return {expPoint(a.lo).lo,expPoint(a.hi).hi};}
inline B lnPoint(double x){
    require(x>0 && std::isfinite(x),"log domain");
    int n; double m=std::frexp(x,&n);
    if(m<.707){m*=2;--n;}
    B z=(B(m)-1)/(B(m)+1),z2=sq(z);require(z.mag()<.18,"log reduction");
    B a=0;
    for(int i=25;i>=1;i-=2)a=inv(i)+a*z2;
    return n*ln2+2*z*a+sym(1e-20);
}
inline B ln(B a){return {lnPoint(a.lo).lo,lnPoint(a.hi).hi};}
template<class T> T sq(const T& a){return a*a;}
template<class T> T power(const T& a,B b){return ex(b*ln(a));}
template<class T> T cube(const T& a){return a*a*a;}
