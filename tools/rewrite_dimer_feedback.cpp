// Forecast the next exterior return using the two rows of a dimer.
// All records are passive. No history, score or intervention enters State.
#include "rewrite_dimer_evolution.h"

struct Site {
    bool clear=false, traced=false, sampled=false;
    int source=0, decisions=0, group=-1;
    int correct=0;
    int score[3]={};
    int next=0;
    // A mark follows the two boundary occurrences of the previous
    // scored return. The two incident legs start at mark and mark+1.
    int mark=-1, last=0;
    unsigned int first=0;
};

struct Feedback {
    State graph;
    vector<Site> sites;
    int end, oldest=-1;
    int64_t born=0, windows[5]={}, releases[3][4]={}, writes[2]={};
    int64_t source[5][2][2]={}, paired[6][2][2]={}, blocks[6][4]={};
    int64_t eligible[2][4]={}, later[2][3][3][2]={};
    int64_t cohort=0, phases[3][4]={}, change[3]={};
    int64_t clocks[2][3]={}, initial[2][3]={}, repeat[2][4]={};
    string first_history;
    Feedback(int n):sites(n),end(n) { graph.twin.reserve(3*n); }

    bool clear(int p) const {
        auto d=graph.legs(p);
        int v[4];
        for(int k=0;k<4;k++) {
            v[k]=graph.twin[d[k]]/3;
            if(v[k]==p || v[k]==graph.partner(p)) return false;
            for(int j=0;j<k;j++) if(v[j]==v[k]) return false;
        }
        return true;
    }

    // A return is counted only through the row on the other side of
    // the releasing flip or one of the two *new* growth rows. A tie
    // through three legs contributes to both possible resolutions.
    void release(int p,int kind,int x) {
        auto d=graph.legs(p);
        bool same=false,cross=false;
        for(int k=0;k<4;k++) {
            int y=graph.twin[d[k]]/3,z=graph.twin[d[(k+1)%4]]/3;
            if(y!=z || (y!=x && (!kind || y!=x+1))) continue;
            if(k%2) cross=true; else same=true;
        }
        if(kind==0) assert(cross);
        releases[kind][same+2*cross]++;
        sites[p].traced=false;
    }

    void finish(int p,int cause,bool written,int old,int x) {
        if(p<0) return;
        auto& s=sites[p];
        if(old) {
            if(cause==3 && !graph.memory(p)) release(p,old,x);
            // A split loop exports one end on any boundary flip.
            // A new loop may be imported simultaneously. It is no
            // longer the same record even if the loop bits agree.
            if(cause==2 && old==2) release(p,0,x);
            if(s.traced) {
                int m=graph.memory(p);
                assert(m==1 || m==2);
                assert(m==(cause==1?3-old:old));
            }
        }
        if(written) {
            assert(!s.traced && graph.memory(p)==2);
            s.traced=true;
            writes[0]++;
        }
        s.source=cause;
        s.clear=clear(p);
    }

    // After the last incident proposal no leg of this dimer has
    // moved. The graph outside it has been free to evolve. Read the
    // result BEFORE giving the current proposal a chance to act.
    bool observe(int p,int dart,int cause) {
        if(p<0) return false;
        auto& s=sites[p];
        // The first new row is the persistent index of the dimer.
        // At birth m=p+2. Follow all born in a fixed population band
        // through three doublings, even if they never see a return.
        int birth=p+2, m=graph.rows(), age=-1;
        if(birth>=end/16 && birth<end/8 && m<8*birth) {
            age=m<2*birth?0:m<4*birth?1:2;
            phases[age][0]++;
        }
        if(!s.clear) return false;
        if(age>=0) phases[age][1]++;
        auto d=graph.legs(p);
        int v[4];
        for(int k=0;k<4;k++) v[k]=graph.twin[d[k]];
        int a=-1, shared=0;
        for(int k=0;k<4;k++) if(v[k]/3==v[(k+1)%4]/3) {
            a=k; shared++;
        }
        bool opposite=v[0]/3==v[2]/3 || v[1]/3==v[3]/3;
        if(!shared || shared>1 || opposite) {
            windows[!shared?int(opposite):2]++;
            return false;
        }
        int b=(a+1)%4;
        int hit=a%2==0;
        windows[3+hit]++;
        if(age>=0) {
            phases[age][2+hit]++;
            s.score[age]+=2*hit-1;
        }
        source[s.source][s.decisions!=0][hit]++;
        if(s.decisions) {
            bool same_inputs=s.mark==a;
            repeat[s.last][2*same_inputs+hit]++;
        }
        s.mark=a;
        s.sampled=true;
        s.last=hit;
        if(p==oldest) first_history+=hit?'1':'0';

        // Register all outcomes in order. Compare equal blocks from
        // the same sites, reporting how many reach each block length.
        if(s.decisions<32) s.first|=unsigned(hit)<<s.decisions;
        s.decisions++;
        s.correct+=hit;
        for(int j=0;j<6;j++) if(s.decisions==(2<<j)) {
            paired[j][s.first&1][hit]++;
            int early=s.decisions==64?__builtin_popcount(s.first):
                      __builtin_popcount(s.first&((1u<<(1<<j))-1));
            int late=s.correct-early;
            blocks[j][0]+=early; blocks[j][1]+=late;
            blocks[j][2]+=late>early; blocks[j][3]+=late<early;
        }
        if(s.group>=0 && s.group%4<3 && s.next<3)
            later[s.group/4][s.group%4][s.next++][hit]++;

        // One exterior parent and one blocked child give two competing
        // atom clocks with identical rates. The dimer's own parent is a
        // third clock at that same rate. Bin the first eligible case
        // per site, including all other draws and all missing follow-ups.
        int u=v[a]%3==0?a:b, w=u==a?b:a;
        if(v[u]%3==0 && v[w]%3 && v[w]%3!=d[w]%3 && s.group<0 && graph.rows()<=end/2) {
            int arm=dart==d[u]?0:dart==d[w]?1:cause==1?2:3;
            s.group=4*hit+arm;
            eligible[hit][arm]++;
        }
        if(hit || cause!=2 || (dart!=d[a] && dart!=d[b])) return false;
        int z=graph.twin[dart];
        // CC imports the other child. A neutral contact imports
        // child s of the outside row. Only an import of the other
        // returning leg writes this miss into a self-link.
        int other=z%3 ? 3*(z/3)+3-z%3 : z+dart%3;
        bool write=graph.twin[other]==(dart==d[a]?d[b]:d[a]);
        if(v[u]%3==0 && v[w]%3 && v[w]%3!=d[w]%3) assert(write);
        return write;
    }

    // Marking an input is an audit, never a change to a rule. A
    // boundary flip on a marked row consumes one child and exports
    // the other. Growth retains only children left at the old parent.
    // Neither can switch the grouping of two surviving inputs.
    void transport(int p,int row,int cause,const Rule* rule=nullptr) {
        if(p<0 || sites[p].mark<0) return;
        auto& s=sites[p];
        int k=s.mark, hit=1-k%2;
        assert(!graph.memory(p));
        auto d=graph.legs(p);
        assert(graph.twin[d[k]]/3!=p && graph.twin[d[k]]/3!=graph.partner(p));
        auto& clocks_here=clocks[hit];
        clocks_here[0]++;
        if(cause==1) {
            assert(row==p || row==graph.partner(p));
            // With adjacent exposed legs the other two are adjacent
            // too, so an internal child flip is impossible.
            assert(graph.memory(p)!=3);
            clocks_here[1]++;
            s.mark=(k+3)%4;
        } else if(cause==2 || cause==3) {
            for(int j:{k,(k+1)%4}) {
                int leg=d[j], slot=leg%3;
                if(leg/3==row && (!rule || (*rule)[slot]!=slot)) {
                    s.mark=-1;
                    break;
                }
            }
        }
        if(s.mark<0) clocks_here[2]++;
        if(s.sampled) {
            initial[hit][0]++;
            initial[hit][1]+=cause==1;
            initial[hit][2]+=s.mark<0;
            s.sampled=false;
        }
    }

    void check_legs(int p) {
        if(p<0 || sites[p].mark<0) return;
        auto d=graph.legs(p);
        int k=sites[p].mark;
        // If the far end entered the site the port is no longer
        // exterior, even if the marked end itself stayed here.
        for(int j:{k,(k+1)%4}) if(graph.dimer(graph.twin[d[j]]/3)==p) {
            sites[p].mark=-1;
            clocks[1-k%2][2]++;
            break;
        }
        assert(sites[p].mark<0 || !graph.memory(p));
    }

    int prior(int p) const { return p>=0 && sites[p].traced ? graph.memory(p) : 0; }

    void growth(int row,const Rule& rule) {
        int m=graph.rows(), p=graph.dimer(row), old=prior(p);
        observe(p,-1,3);
        transport(p,row,3,&rule);
        graph.grow(row,rule);
        check_legs(p);
        finish(p,3,false,old,m);
        int q=graph.dimer(m);
        if(q>=0) {
            assert(q==m);
            if(m+2>=end/16 && m+2<end/8) cohort++;
            born++;
            if(oldest<0) oldest=q;
            finish(q,4,false,0,m);
        }
    }
    void flip(int a) {
        int b=graph.twin[a],p=graph.dimer(a/3),q=graph.dimer(b/3);
        bool act=a/3!=b/3 && (!((a%3)&&(b%3)) || a%3==b%3);
        int kind=!act?0:p==q?1:2;
        int old=prior(p), other=prior(q);
        bool write_p=observe(p,a,kind), write_q=q!=p && observe(q,b,kind);
        transport(p,a/3,kind);
        if(q!=p) transport(q,b/3,kind);
        if(act) graph.flip(a,b);
        check_legs(p);
        if(q!=p) check_legs(q);
        finish(p,kind,write_p,old,b/3);
        if(q!=p) finish(q,kind,write_q,other,a/3);
    }
    void report() {
        for(auto& s:sites) {
            writes[1]+=s.traced;
            if(s.score[2]!=s.score[0]) change[s.score[2]>s.score[0]?2:0]++;
        }
        change[1]=cohort-change[0]-change[2];
        cout<<"born "<<born<<"\n";
        cout<<"first "<<first_history<<"\n";
        auto show=[](const char* key,auto& row) {
            cout<<key;
            for(auto n:row)cout<<" "<<n;
            cout<<"\n";
        };
        show("cohort",change); for(auto& row:phases) show("phase",row);
        for(auto& row:clocks) show("clock",row);
        for(auto& row:initial) show("initial",row);
        for(auto& row:repeat) show("repeat",row);
        show("windows",windows); show("writes",writes);
        for(auto& row:releases) show("release",row);
        for(auto& x:source) for(auto& row:x) show("source",row);
        for(auto& x:paired) for(auto& row:x) show("paired",row);
        for(auto& row:blocks) show("block",row);
        for(auto& row:eligible) show("eligible",row);
        for(auto& x:later) for(auto& y:x) for(auto& row:y) show("later",row);
    }
};

int main(int argc,char**argv) {
    if(argc!=4) return 1;
    array<Rule,49> bank;
    for(auto& rule:bank) { for(auto& x:rule) cin>>x; assert(cin && rule[0]==0); }
    int n=stoi(argv[1]), rate=stoi(argv[3]);
    if(n<256 || n%16 || n>(1<<26) || rate<1) return 1;
    Feedback h(n);
    evolve(h,n,stoull(argv[2]),rate,bank);
    h.report();
}
