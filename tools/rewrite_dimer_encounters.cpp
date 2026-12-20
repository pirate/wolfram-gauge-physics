// One unconditioned history of the paired rewrite rules. Called by
// rewrite_dimer_encounters.py. Statistics never feed into event selection.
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


// A connection is frustrated if no choice of the two resolutions at
// each parent can simultaneously block all the child links inside.
int frustration(const State& g,int p,int q) {
    int k=g.links(p,q), h=g.links(p,q,true);
    return g.memory(p)==3 || g.memory(q)==3 || (h && h<k);
}

// The following variables are read-only annotations on past events.
// They never enter State, change a clock or select a move.
struct Record {
    int64_t event=-1;
    int writer=-1, outside=-1;
    bool replaced=false, read=false;
    bool sensed() const { return outside>=0; }
};
struct Pair {
    int p,q,slot,initial,dist;
    // The first uninterrupted encounter can either end or acquire a
    // second link. Monitor EVERY such acquisition until outside contact.
    // stage 0 is a blank pair, 1 an acquired loop, -1 an exit
    // without acquisition, -2 external interruption after acquisition.
    int stage=0, bit=-1, internal=0, localized=0, used=0, renewed=0;
    int separated=0, reset=0, second=-1, ready=0, arcs=-1;
    int links=0, memory=0, detour=0, active=0, parity=0;
    int next=-1;
};
struct Interaction {
    int p,q,bit;
    int replaced=0;
    bool met=false, disjoint=false, distinct=false;
};
// At the middle snapshot, also ask the question without knowing whether
// the two pairs were ever blank neighbors. For ALL present double links,
// retain how the most recent uninterrupted double link began. The only
// encoder available to the putative observer is the four current rows.
// Slot zero of each parent pair indexes the passive audit, not the rules.
struct Joint {
    int i,j;
    bool single;
    int straight=-1, slots=-1;
};
struct Nearby {
    array<Joint,8> edges;
    int size=0;
    // At most one imported leg per side of the selected edge. A receiver
    // already holding a self-link is excluded from the blank census.
    struct Return { int i,j,bit,straight; };
    array<Return,2> arrivals;
    int loaded=0;
    void add(const State& graph,int i,int skip=-1,int incoming=-1) {
        if(i<0 || graph.memory(i)) return;
        for(int a:graph.legs(i)) {
            int b=graph.twin[a], j=graph.dimer(b/3);
            if(j<0 || j==skip) continue;
            int old=graph.memory(j);
            int k=graph.links(i,j);
            if(k==1) {
                if(!old) edges[size++]={min(i,j),max(i,j),true};
                // Look OUTSIDE before the event. Which leg of j returns
                // to the row across the selected leg of i? An import
                // requires the old link to survive on i's other row.
                if(incoming<0 || incoming%3==0 || a/3==incoming/3) continue;
                int x=graph.twin[incoming];
                if(graph.dimer(x/3)==i || graph.dimer(x/3)==j) continue;
                int other=x%3 ? 3*(x/3)+3-x%3 : x+incoming%3;
                int t=graph.twin[other];
                if(graph.dimer(t/3)!=j) continue;
                // In a dimer's cyclic order, opposite legs occupy equal
                // slots. Only the exterior wiring singles out t.
                if(old) {
                    // The old loop uses the other two legs. A pair of
                    // opposite legs has an opposite complement.
                    assert((b%3==t%3)==(old==3));
                    arrivals[loaded++]={i,j,old==3,a%3==incoming%3};
                    continue;
                }
                auto& e=edges[size-1];
                e.straight=(a%3==incoming%3)+(b%3==t%3);
                e.slots=8*(x%3==0)+4*(a%3-1)+2*(b%3-1)+(incoming%3-1);
            }
            if(k==2 && !old) {
                // Only the first shared dart enumerates this neighborhood.
                for(int b:graph.legs(i)) if(graph.dimer(graph.twin[b]/3)==j) {
                    if(b==a) edges[size++]={min(i,j),max(i,j),false};
                    break;
                }
            }
        }
    }
    int find(int i,int j) const {
        for(int k=0;k<size;k++) if(edges[k].i==i && edges[k].j==j)
            return edges[k].single ? 1 : 2;
        return 0;
    }
};

// Classify the four legs leaving the loop by the sides of the curve
// on which they start. Only the two pairs' current cyclic orders matter.
array<int,3> shape(const State& graph,int i,int j) {
    auto L=graph.legs(i),R=graph.legs(j);
    int k=0, a[2], b[2];
    for(int u=0;u<4;u++) for(int v=0;v<4;v++) if(graph.twin[L[u]]==R[v]){
        a[k]=u;b[k]=v;k++;
    }
    int x=(a[1]-a[0]+4)%4-1, y=(b[0]-b[1]+4)%4-1;
    int arcs=min(x+y,4-x-y);
    int m=x==1?2:(a[0]/2==a[1]/2?0:1);
    int n=y==1?2:(b[0]/2==b[1]/2?0:1);
    return {arcs,m,n};
}

struct Origin {
    // A dimer has four legs, so at most two double links at once.
    struct Tag { int peer=-1, cause=0, outside=-1; int64_t event=-1; };
    vector<array<Tag,2>> tags;
    int64_t straight[3]={}, event=0;
    Counts contexts[16]={}, localized={}, loaded[2]={}, successive[2]={}, different[2]={};
    explicit Origin(int n):tags(n) {}
    void update(const Nearby& before,const Nearby& after,bool growth,
                const State& g,int p,int q,vector<Record>& record) {
        event++;
        for(int k=0;k<before.loaded;k++) {
            auto [i,j,bit,turn]=before.arrivals[k];
            assert(g.links(i,j)==2 && (g.memory(j)==3)==bit && g.memory(j));
            assert(g.links(i,j,true)%2==(bit^turn));
            assert(frustration(g,i,j)==(bit|turn));
            loaded[bit][turn]++;
            if(record[j].sensed()) {
                successive[bit][turn]++;
                if(record[j].writer!=i) different[bit][turn]++;
            }
        }
        // Remove vanished double links before reusing their two slots.
        // Codes distinguish growth (1), uninterrupted imports
        // (2 even, 3 odd), other flips (4) and interrupted imports (5).
        for(int k=0;k<before.size;k++) {
            auto [i,j,single,n,s]=before.edges[k];
            int now=after.find(i,j);
            if(single) {
                assert((n>=0)==(now==2));
                if(n>=0) {
                    assert(frustration(g,i,j)==n%2);
                    straight[n]++;
                    contexts[s][n%2]++;
                }
                continue;
            }
            auto &t=tags[i];
            auto& z=t[0].peer==j?t[0]:t[1];
            assert(z.peer==j);
            int code=z.cause;
            if(code==2 || code==3) {
                if(growth || (p!=i && p!=j) || (q!=i && q!=j)) z.cause=5;
                else {
                    assert(frustration(g,i,j)==code-2);
                    if(now!=2) {
                        int owner=g.memory(i)?i:j;
                        assert(g.links(i,j)==1 && g.memory(owner) && (g.memory(owner)==3)==(code-2));
                        assert(record[owner].writer>=0);
                        record[owner].outside=z.outside;
                        record[owner].event=z.event;
                        localized[code-2]++;
                    }
                }
            }
            if(now!=2) z=Tag{};
        }
        for(int k=0;k<after.size;k++) {
            auto [i,j,single,n,s]=after.edges[k];
            int old=before.find(i,j);
            if(single || old==2) continue;
            // A new pair has no prior link. For an existing blank pair,
            // only an external flip can import a second shared neighbor.
            int cause=growth ? 1 : old==1 ? 2+frustration(g,i,j) : 4;
            assert(!growth || old!=1);
            auto& z=tags[i][0].peer<0 ? tags[i][0] : tags[i][1];
            assert(z.peer<0);
            z={j,cause,(p==i || p==j) ? q : p,event};
            if(old==1) assert(z.outside>=0 && z.outside!=i && z.outside!=j);
        }
    }
    void report(const State& graph) {
        // Two parallel links form a closed curve. Count spare legs
        // along each side using only the cyclic orders of the two pairs.
        int64_t counts[3][3][3][3][4]={};
        for(int i=0;i<int(tags.size());i++) for(auto z:tags[i]) if(z.peer>=0) {
            int j=z.peer;
            assert(graph.links(i,j)==2 && !graph.memory(i) && !graph.memory(j));
            auto [arcs,m,n]=shape(graph,i,j);
            int on=graph.links(i,j,true);
            assert((arcs%2)==(on%2));
            int code=z.cause;
            counts[arcs][min(m,n)][max(m,n)][on][code==1?1:code==4?3:2]++;
        }
        for(int s=0;s<3;s++)for(int m=0;m<3;m++)for(int n=m;n<3;n++)for(int on=0;on<3;on++){
            auto a=counts[s][m][n][on];
            if(a[1]+a[2]+a[3])
                cout<<"origin "<<s<<" "<<m<<" "<<n<<" "<<on<<" "<<a[1]<<" "<<a[2]<<" "<<a[3]<<"\n";
        }
    }
};

struct History {
    State graph;
    vector<Record> record;
    vector<int> active;
    vector<Interaction> interactions;
    vector<Pair> pairs;
    vector<array<int,4>> watched;
    int cut;
    Origin origin;
    bool after_snapshot=false;
    int64_t growths=0, accepted=0, blocked=0;
    int64_t table[4][4]={};
    Counts writes={}, turnover={}, reads={}, sent={}, after_turnover={},
           lost={}, other={}, stored={}, encounters={}, replaced={}, met={}, interrupted={},
           sensed_read={}, sensed_sent={}, sensed_combined={}, both_sensed={}, sensed_renewed={},
           distinct={}, met_distinct={}, replaced_distinct={},
           disjoint={}, met_disjoint={}, replaced_disjoint={};
    int64_t inputs[3]={}, separate_inputs[3]={};

    History(int n):record(n),active(n,-1),cut(n/4),origin(n) {
        graph.twin.reserve(3*n);
    }
    void sample() {
        // Take the entire eligible population at one cut. A unique
        // seam, two empty dimers and its two slot numbers specify the
        // four rows completely up to atom names and permutations.
        watched.resize(cut,{-1,-1,-1,-1});
        for (int i=0;i<cut;i++) if(graph.dimer(i)==i) {
            for(int a:graph.legs(i)) {
                int b=graph.twin[a], j=graph.dimer(b/3);
                if(j<=i || graph.links(i,j)!=1) continue;
                int x=graph.memory(i),y=graph.memory(j);
                Pair t={i,j,a%3+b%3,4*min(x,y)+max(x,y),graph.detour(i,j)};
                if(!x && !y) {
                    for(int p:{i,j}) {
                        auto& w=watched[p];
                        auto it=find(w.begin(),w.end(),-1);
                        assert(it!=w.end());
                        *it=int(pairs.size());
                    }
                } else t.stage=-1;
                pairs.push_back(t);
            }
        }
    }
    void snapshot() {
        after_snapshot=true;
        origin.report(graph);
        // No minimum lifetime, return event or later outcome conditions
        // inclusion at either cut. Separated pairs remain in the counts.
        for(auto& t:pairs) {
            t.links=graph.links(t.p,t.q);
            t.detour=graph.detour(t.p,t.q);
            int a=graph.memory(t.p),b=graph.memory(t.q);
            t.memory=4*min(a,b)+max(a,b);
            t.parity=frustration(graph,t.p,t.q);
            t.active=graph.links(t.p,t.q,true);
        }
    }
    void observe(int p,int q,bool grow,bool child=false) {
        // No replay of a preferred word: accept any number and order
        // of internal flips. Stop attributing retention to this encounter
        // on the first growth or external interaction.
        // If q=-1 or p=-1 the other participating row was unpaired.
        if(watched.empty()) return;
        for(int z=0;z<2;z++) {
            int v=z?q:p;
            if(v<0 || v>=cut || (z && v==p)) continue;
            for(int i:watched[v]) {
                if(i<0) break;
                auto& t=pairs[i];
                if(z && (t.p==p || t.q==p)) continue;
                bool inside=!grow && (t.p==p || t.q==p) && (t.p==q || t.q==q);
                if(after_snapshot && t.next<0) t.next=inside && p!=q;
                if(t.bit>=0 && !t.separated && t.second<0) {
                    // Did the SAME pair spontaneously become blank again
                    // without separating, then detect another detour?
                    int k=graph.links(t.p,t.q);
                    if(k==0) t.separated=1;
                    bool blank=!graph.memory(t.p) && !graph.memory(t.q);
                    if(k==2 && blank && t.ready) {
                        assert(!inside && !grow);
                        t.second=frustration(graph,t.p,t.q);
                    }
                    t.ready=(k==1 && blank);
                    if(t.ready) t.reset=1;
                }
                if(t.stage<0) continue;
                if(t.stage==0) {
                    int k=graph.links(t.p,t.q);
                    if(k==2) {
                        assert(!grow && !inside && !graph.memory(t.p) && !graph.memory(t.q));
                        t.bit=frustration(graph,t.p,t.q);
                        t.arcs=shape(graph,t.p,t.q)[0];
                        assert(t.arcs%2==t.bit);
                        t.stage=1;
                    } else if(k!=1 || graph.memory(t.p) || graph.memory(t.q)) t.stage=-1;
                } else if(!inside) {
                    t.stage=-2;
                } else {
                    assert(frustration(graph,t.p,t.q)==t.bit);
                    t.internal++;
                    if(p==q) {
                        if(t.localized && child && graph.memory(p)==3) t.used=1;
                        if(t.localized && graph.memory(p)) t.renewed=1;
                    }
                    if(graph.links(t.p,t.q)==1) {
                        int m=max(graph.memory(t.p),graph.memory(t.q));
                        assert(t.arcs!=2 && m && (m==3)==t.bit);
                        t.localized=1;
                    }
                }
            }
        }
    }
    // A two-memory encounter remains one episode through any number of
    // internal events. It ends when either participant meets the exterior.
    void end(int p) {
        if(p<0 || active[p]<0) return;
        auto &e=interactions[active[p]];
        interrupted[e.bit]++;
        active[e.p]=active[e.q]=-1;
    }
    void forget(int p) {
        if(p<0 || record[p].writer<0) return;
        lost[graph.memory(p)==3]++;
        record[p]=Record{};
    }
    void growth(int i,const Rule& rule) {
        int p=graph.dimer(i);
        end(p); forget(p);
        Nearby before,after;
        int new_row=graph.rows();
        before.add(graph,p);
        graph.grow(i,rule);
        int q=graph.dimer(new_row);
        after.add(graph,p);
        if(q>=0) after.add(graph,q,p);
        origin.update(before,after,true,graph,p,q,record);
        observe(p,-1,true);
        growths++;
        if(graph.rows()==cut) sample();
        if(graph.rows()==2*cut) snapshot();
    }
    void flip(int a) {
        int b=graph.twin[a];
        if (a/3==b/3 || (a%3 && b%3 && a%3!=b%3)) {blocked++;return;}
        accepted++;
        int p=graph.dimer(a/3), q=graph.dimer(b/3);
        Nearby before,after;
        before.add(graph,p,-1,a);
        if(q!=p) before.add(graph,q,p,b);
        bool together=p>=0 && q>=0 && active[p]>=0 && active[p]==active[q];
        if(!together) {end(p);end(q);}
        int x=p>=0 ? graph.memory(p) : 0, y=q>=0 ? graph.memory(q) : 0;
        if(p<0 || q<0) {
            forget(p);forget(q);
            graph.flip(a,b);
        } else if(p==q) {
            if (record[p].writer>=0) {
                auto& r=record[p];
                if(!r.replaced) {
                    turnover[x==3]++;
                    if(r.sensed()) sensed_renewed[x==3]++;
                }
                r.replaced=true;
                if(a%3 && !r.read) {
                    reads[x==3]++;
                    if(r.sensed()) sensed_read[x==3]++;
                    r.read=true;
                }
            }
            graph.flip(a,b);
            int now=graph.memory(p);
            assert((x==0)==(now==0) && (x==3)==(now==3));
        } else {
            int mult=graph.links(p,q);
            table[min(x,y)][max(x,y)]++;
            graph.flip(a,b);
            int u=graph.memory(p),v=graph.memory(q);
            if(x && y) {
                assert(mult==1 && graph.links(p,q)==1+(x>=2)+(y>=2));
                assert(graph.links(p,q,true)==1+(x==2)+(y==2));
                if(!together) {
                    int bit=x==3 || y==3;
                    active[p]=active[q]=int(interactions.size());
                    interactions.push_back({p,q,bit});
                    encounters[bit]++;
                    if(record[p].sensed() || record[q].sensed()) sensed_combined[bit]++;
                    if(record[p].sensed() && record[q].sensed()) {
                        both_sensed[bit]++;
                        // A single flip can import one leg on each side.
                        // Count separate acquisition events before asking
                        // the stronger question of spatial overlap.
                        if(record[p].event!=record[q].event) {
                            interactions.back().distinct=true;
                            distinct[bit]++;
                            separate_inputs[(x==3)+(y==3)]++;
                        }
                        // Exclude two readings of the same patch or even
                        // the same exchange. The outside site includes the
                        // whole dimer if the intervening row was paired.
                        bool apart=true;
                        for(int i:{p,record[p].writer,record[p].outside})
                            for(int j:{q,record[q].writer,record[q].outside}) if(i==j) apart=false;
                        if(apart) {
                            assert(interactions.back().distinct);
                            interactions.back().disjoint=true;
                            disjoint[bit]++;
                            inputs[(x==3)+(y==3)]++;
                        }
                    }
                    assert(frustration(graph,p,q)==bit);
                }
            }
            auto visit=[&](int self,int peer,int old,int adjacent,int now) {
                auto& r=record[self];
                int bit=old==3;
                if(r.writer>=0) {
                    assert(old);
                    if(r.writer!=peer && old>=2 && !adjacent && mult==1) {
                        sent[bit]++;
                        if(r.sensed()) sensed_sent[bit]++;
                        if(r.replaced) after_turnover[bit]++;
                        assert(graph.links(p,q)==2 && graph.links(p,q,true)==2-bit);
                    } else other[bit]++;
                    r=Record{};
                }
                // Count only writes to physically empty sites. The other
                // contact participant is a possible source of a new loop.
                if(!old && now) {
                    assert(mult>=2 && now>=2);
                    writes[now==3]++;
                    r.writer=peer;
                }
            };
            visit(p,q,x,y,u);visit(q,p,y,x,v);
        }
        after.add(graph,p);
        if(q!=p) after.add(graph,q,p);
        // Each unpaired parent persists in its own row slot. No unpaired
        // site can share an index with a dimer at a later observation.
        origin.update(before,after,false,graph,p<0?a/3:p,q<0?b/3:q,record);
        if(together) {
            auto& e=interactions[active[p]];
            assert(frustration(graph,e.p,e.q)==e.bit);
            if(p==q && e.replaced!=3) {
                e.replaced|=(p==e.p ? 1 : 2);
                if(e.replaced==3) {
                    replaced[e.bit]++;
                    if(e.distinct) replaced_distinct[e.bit]++;
                    if(e.disjoint) replaced_disjoint[e.bit]++;
                }
            }
            if(p!=q && !e.met) {
                e.met=true;
                met[e.bit]++;
                if(e.distinct) met_distinct[e.bit]++;
                if(e.disjoint) met_disjoint[e.bit]++;
            }
        }
        observe(p,q,false,a%3 && b%3);
    }
    void report() {
        for(int i=0;i<graph.rows();i++) if(record[i].writer>=0)
            stored[graph.memory(i)==3]++;
        cout<<"events "<<growths<<" "<<accepted<<" "<<blocked<<"\n";
        for(int i=0;i<4;i++)for(int j=i;j<4;j++)
            cout<<"contact "<<i<<" "<<j<<" "<<table[i][j]<<"\n";
        auto show=[](const char* key,Counts v) {
            cout<<key<<" "<<v[0]<<" "<<v[1]<<"\n";
        };
        show("writes",writes);show("turnover",turnover);show("reads",reads);
        show("sent",sent);show("after_turnover",after_turnover);
        show("lost",lost);show("other",other);show("stored",stored);
        show("encounters",encounters);show("both_replaced",replaced);
        show("met_again",met); show("interrupted",interrupted);
        cout<<"straight "<<origin.straight[0]<<" "<<origin.straight[1]<<" "<<origin.straight[2]<<"\n";
        for(auto& c:origin.contexts) show("slots",c);
        for(auto& c:origin.loaded) show("loaded",c);
        for(auto& c:origin.successive) show("successive",c);
        for(auto& c:origin.different) show("different",c);
        show("sensed_localized",origin.localized); show("sensed_renewed",sensed_renewed);
        show("sensed_read",sensed_read); show("sensed_sent",sensed_sent);
        show("sensed_combined",sensed_combined); show("both_sensed",both_sensed);
        show("distinct",distinct); show("met_distinct",met_distinct);
        show("replaced_distinct",replaced_distinct);
        cout<<"separate_inputs "<<separate_inputs[0]<<" "<<separate_inputs[1]<<" "<<separate_inputs[2]<<"\n";
        show("disjoint",disjoint); show("met_disjoint",met_disjoint);
        show("replaced_disjoint",replaced_disjoint);
        cout<<"inputs "<<inputs[0]<<" "<<inputs[1]<<" "<<inputs[2]<<"\n";
        for(auto t:pairs) {
            // Keep only the features of the four rows and their outcomes,
            // never their persistent addresses, in the resulting table.
            cout<<"pair "<<t.initial<<" "<<t.slot<<" "<<t.dist<<" "<<t.links<<" "
                <<t.memory<<" "<<t.parity<<" "<<t.active<<" "<<t.detour<<" "<<t.next<<" "
                <<t.bit<<" "<<t.internal<<" "<<t.localized<<" "<<t.renewed<<" "<<t.used<<" "<<t.stage<<" "<<t.reset<<" "<<t.second<<" "<<t.arcs<<"\n";
        }
    }
};

// The two contracted parents have eight darts. Trace the boundary
// permutation sigma*alpha, leaving exterior darts unpaired. For two
// vertices and three internal edges one boundary means genus one.
bool handle(const State& g,int p,int q) {
    int x[8],next[8],inside=0;
    for(int side=0;side<2;side++) {
        auto a=g.legs(side?q:p);
        copy(a.begin(),a.end(),x+4*side);
    }
    for(int d=0;d<8;d++) {
        int b=int(find(x,x+8,g.twin[x[d]])-x);
        if(b==8) b=d; else inside++;
        next[d]=4*(b/4)+(b+1)%4;
    }
    int length=1;
    for(int d=next[0];d;d=next[d]) length++;
    return inside==6 && length==8;
}

struct Surface {
    State graph;
    int size=0, cause=0, left=-1, right=-1, renewed=0, snapshots=0;
    bool stopped=false, met=false, fired=false, one=false;

    // Read just the current rows. The next growth has hazard m,
    // independent of the wiring. No earlier hit selects a snapshot.
    bool present() const {
        for(int i=0;i<graph.rows();i++) if(graph.dimer(i)==i && graph.memory(i)==3) {
            for(int a:graph.legs(i)) {
                int j=graph.dimer(graph.twin[a]/3);
                if(j>=0 && j!=i && graph.links(i,j)==2) return true;
            }
        }
        return false;
    }

    // The first enabled self-link with a two-link return path is
    // recognizable without reconstructing the surrounding surface.
    // Only a dimer touched by the update can create a new instance.
    void observe(int p,int q,int kind,bool child=false) {
        if(!one) one=(p>=0 && graph.memory(p)==3) || (q>=0 && graph.memory(q)==3);
        if(stopped) return;
        if(!size) {
            for(int i:{p,q}) if(i>=0) for(int a:graph.legs(i)) {
                int j=graph.dimer(graph.twin[a]/3);
                if(j<0 || i==j || graph.links(i,j)!=2) continue;
                if(graph.memory(i)!=3 && graph.memory(j)!=3) continue;
                assert(handle(graph,i,j));
                size=graph.rows(); cause=kind;
                left=i; right=j;
                return;
            }
            return;
        }
        bool l=p==left || p==right, r=q==left || q==right;
        if(!l && !r) return;
        if(!kind || !l || !r) { stopped=true; return; }
        // An internal flip can remove the visible self-link. The genus
        // is still determined by the very same four current rows.
        assert(handle(graph,left,right) && frustration(graph,left,right));
        if(p==q) {
            renewed|=p==left?1:2;
            if(child) fired=true;
        } else met=true;
    }
    void growth(int i,const Rule& rule) {
        int p=graph.dimer(i), m=graph.rows();
        if(m>=8 && !(m&(m-1)) && present()) snapshots|=m;
        graph.grow(i,rule);
        observe(p,graph.dimer(m),0);
    }
    void flip(int a) {
        int b=graph.twin[a];
        if(a/3==b/3 || (a%3 && b%3 && a%3!=b%3)) return;
        int p=graph.dimer(a/3),q=graph.dimer(b/3);
        int kind=1;
        if(!size) {
            Nearby before;
            before.add(graph,p,-1,a);
            if(q!=p) before.add(graph,q,p,b);
            for(int k=0;k<before.loaded;k++) if(before.arrivals[k].bit) kind=2;
        }
        graph.flip(a,b);
        observe(p,q,kind,a%3 && b%3);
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

int main(int argc,char**argv) {
    ios::sync_with_stdio(false);
    array<Rule,49> bank;
    for(auto& rule:bank) { for(auto& x:rule) cin>>x; assert(cin && rule[0]==0); }
    if(argc==2 && string(argv[1])=="surface") {
        // A topological bound limits simultaneous witnesses. Count
        // histories reaching one, never postselect a trajectory.
        for(int r:{1,4,16,64}) for(int seed=0;seed<16384;seed++)
        for(int planar=0;planar<=(r==64 && seed>=8192);planar++) {
            Surface s;
            // The same parent links and proposal stream, reversing the
            // order of one seed row's two children changes the genus.
            if(planar) s.graph.exchange(4,5);
            evolve(s,256,seed,r,bank);
            cout<<r<<" "<<seed<<" "<<s.size<<" "<<s.cause<<" "<<s.met<<" "
                <<(s.renewed==3)<<" "<<s.fired<<" "<<planar<<" "<<s.one<<" "<<s.snapshots<<"\n";
        }
        return 0;
    }
    if(argc!=4) return 1;
    int n=stoi(argv[1]), rate=stoi(argv[3]);
    if(n<16 || n%8 || n>(1<<28) || rate<1) return 1;
    History h(n);
    evolve(h,n,stoull(argv[2]),rate,bank);
    h.report();
    return 0;
}
