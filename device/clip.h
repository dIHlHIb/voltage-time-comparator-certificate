#pragma once
// Interval intersection, and the exponential with the compact model's clipping.
#include "interval.h"
inline B meet(B a,B b){return {max(a.lo,b.lo),min(a.hi,b.hi)};}
inline B clipExp(B x){
    if(x.hi< -34)return dec(1.713908431e-15);
    if(x.lo>34)return dec(5.834617425e14);
    B v=ex(x);
    if(x.lo<=-34)v=hull(v,dec(1.713908431e-15));
    if(x.hi>=34)v=hull(v,dec(5.834617425e14));
    return v;
}
