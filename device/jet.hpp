#pragma once
#include "device.h"
#include <array>
#include <map>
#include <tuple>
#include <vector>
#include <chrono>
#include <iostream>
using namespace std;
inline double width(B a){return a.hi-a.lo;}
inline bool inside(B a,B b){return a.lo>b.lo&&a.hi<b.hi;}
template<class V> using Triple=array<V,3>;
using Box=Triple<B>;
using Point=Triple<double>;
static const Device card[2]={Device(true),Device(false)};
struct J{
    B v,c;
    Box p{};
    J(B z=0):v(z),c(z){}
    J(double a):J(B(a)){}
    J(B z,B t,Box q):v(z),c(t),p(q){}
};
inline B range(J a){return a.v;}
inline J operator+(J a,J b){
    J z(a.v+b.v,a.c+b.c,{});
    for(int i=0;i<3;i++)z.p[i]=a.p[i]+b.p[i];
    return z;
}
inline J operator-(J a){return {-a.v,-a.c,{-a.p[0],-a.p[1],-a.p[2]}};}
inline J operator-(J a,J b){return a+(-b);}
inline J operator*(J a,J b){
    J z(a.v*b.v,a.c*b.c,{});
    for(int i=0;i<3;i++)z.p[i]=a.p[i]*b.v+a.v*b.p[i];
    return z;
}
inline J operator/(J a,J b){
    B w=inv(b.v);J z(a.v*w,a.c/b.c,{});
    for(int i=0;i<3;i++)z.p[i]=(a.p[i]-z.v*b.p[i])*w;
    return z;
}
inline J un(J a,B v,B s,B c){
    return {v,c,{s*a.p[0],s*a.p[1],s*a.p[2]}};
}
inline J sq(J a){return un(a,sq(a.v),2*a.v,sq(a.c));}
inline J root(J a){B r=root(a.v);return un(a,r,.5/r,root(a.c));}
inline J ex(J a){B r=ex(a.v);return un(a,r,r,ex(a.c));}
inline J ln(J a){return un(a,ln(a.v),inv(a.v),ln(a.c));}
inline B positive(B x){return B(max(0.,x.lo),max(0.,x.hi));}
inline J pos(J a){return a.v.lo>=0?a:a.v.hi<=0?J(0):un(a,positive(a.v),B(0,1),positive(a.c));}
struct Four {
    // order D,G,S,B. The three controls are normalized terminal potentials
    // relative to bulk. Terminal S is evaluated after symbolic cancellation
    // in -(D+G+B), so we do not pay the same inversion charge twice.
    array<J,4> q;
    J core;
    array<B,4> rest;
};
long calls=0;
inline void stats(const char* name){printf("%s box_evals %ld\n",name,calls);}
