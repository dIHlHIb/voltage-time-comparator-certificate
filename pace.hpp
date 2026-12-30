#pragma once
#include <chrono>
#include <cstdlib>
#include <unistd.h>
// Use a small fraction of one core in short bursts on a contended host.
inline void pace() {
    using namespace std::chrono;
    static auto start=steady_clock::now();
    auto dt=duration_cast<microseconds>(steady_clock::now()-start).count();
    if(dt<5000)return;
    double load=0;
    if(getloadavg(&load,1)==1 && load>9) usleep(55000);
    start=steady_clock::now();
}
