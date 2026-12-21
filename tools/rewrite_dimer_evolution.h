#pragma once
// The same atom and growth clocks drive both passive observations.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <string>
#include <iostream>
#include <random>
#include <vector>

using namespace std;
using Rule = array<int,9>;
using Counts = array<int64_t,2>;

// twin[d] pairs the two occurrences of an atom. Reusing the deleted
// diagonal's two slots is exactly fresh naming modulo atom relabeling.
// No atom ID is available to the measurements.
struct State {
    vector<int> twin = {5,3,4,1,2,0};
    int rows() const { return int(twin.size()/3); }
    void join(int a, int b) { twin[a]=b; twin[b]=a; }
    void exchange(int a, int b) {
        int x=twin[a], y=twin[b];
        if (x!=b) { join(a,y); join(b,x); }
    }
    void grow(int r, const Rule& rule) {
        int end=twin.size(), start=3*r;
        twin.resize(end+6);
        // Every rule has the old parent on output zero. Reuse its row
        // slot to follow the surviving parent. Handle self-pairings locally.
        int dst[3], fresh[3]={-1,-1,-1}, old[3]={twin[start],twin[start+1],twin[start+2]};
        for (int j=0;j<9;j++) {
            int d=j<3 ? start+j : end+j-3, a=rule[j];
            if (a<3) dst[a]=d;
            else if (fresh[a-3]<0) fresh[a-3]=d;
            else join(d,fresh[a-3]);
        }
        for (int k=0;k<3;k++) {
            int e=old[k];
            join(dst[k], e/3==r ? dst[e%3] : e);
        }
    }
    void flip(int a, int b) {
        // Exact ordered replacements from rewrite_cycle_persistence.apply.
        // Relabeling only the diagonal lets us implement them as permutations.
        int i=a-a%3, j=b-b%3;
        if (a%3==0 && b%3==0) {
            exchange(i+1,i+2); exchange(i+2,j+1); exchange(j+1,j+2);
        } else if (a%3 && b%3) {
            exchange(i+3-a%3,j+3-b%3);
            exchange(i+1,i+2); exchange(j+1,j+2);
        } else {
            if (a%3==0) {swap(a,b); swap(i,j);}
            if (a%3==1) {
                exchange(i+1,j+1); exchange(i+2,j+1); exchange(j+1,j+2);
            } else {
                exchange(i+1,i+2); exchange(i+2,j+2); exchange(j+1,j+2);
            }
        }
    }
    int partner(int i) const { return twin[3*i]/3; }
    int dimer(int i) const {
        return twin[3*i]%3==0 ? min(i,partner(i)) : -1;
    }
    array<int,4> legs(int i) const {
        int j=partner(i);
        return {3*i+1,3*i+2,3*j+1,3*j+2};
    }
    // 0 absent, 1 blocked on one row, 2 blocked across rows, 3 enabled.
    int memory(int i) const {
        for (int a:legs(i)) {
            int b=twin[a];
            if (b/3==i || b/3==partner(i))
                return a/3==b/3 ? 1 : (a%3==b%3 ? 3 : 2);
        }
        return 0;
    }
    int links(int i, int j, bool active=false) const {
        int n=0;
        for (int a:legs(i)) {
            int b=twin[a];
            if ((b/3==j || b/3==partner(j)) && (!active || a%3==b%3)) n++;
        }
        return n;
    }
    // Shortest detour between the dimers across outside *rows*, without
    // contracting any other pairs. Return 5 if no route of length <=4.
    int detour(int i,int j) const {
        int dist=5;
        for (int a:legs(i)) for (int b:legs(j)) {
            int x=twin[a]/3,y=twin[b]/3;
            if (dimer(x)==i || dimer(x)==j || dimer(y)==i || dimer(y)==j) continue;
            if (x==y) return 2;
            for(int k=0;k<3;k++) {
                int z=twin[3*x+k]/3;
                if (z==y) dist=3;
                if (z==i || z==partner(i) || z==j || z==partner(j)) continue;
                for(int h=0;h<3;h++) if(twin[3*y+h]/3==z) dist=min(dist,4);
            }
        }
        return dist;
    }
};

template<class T>
void evolve(T& h,int n,uint64_t seed,int rate,const array<Rule,49>& bank) {
    mt19937_64 rng(seed);
    auto draw=[&](uint64_t bound) {
        uint64_t x;
        do { x=rng(); } while(x<(-bound)%bound);
        return x%bound;
    };
    while(h.graph.rows()<n) {
        uint64_t m=h.graph.rows();
        // Each atom has two darts. Give every row two tickets and
        // every dart r tickets to vary just the relative clock rate.
        uint64_t k=draw(2*m+3*m*rate);
        if(k<2*m) h.growth(k/2,bank[draw(49)]);
        else h.flip((k-2*m)/rate);
    }
}
