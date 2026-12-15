// Second checker. Immutable clause bodies and full-scan unit tests.
// Takes DIMACS on stdin and an uncompressed BRUP proof as the sole command line argument.
// Watch positions only select which clauses to ask the full-scan oracle about.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>
#include "trace_input.hpp"
using std::vector;

static void demand(bool test, const char *message) {
    if (!test) throw std::runtime_error(message);
}
struct Trace {
    TraceInput file;
    explicit Trace(const char *path) : file(TraceInput(path, "rb")) {
        demand(file.is_open(), "proof open failed");
    }
    int byte() { int x = file.get(); demand(x>=0,"truncated proof"); return x; }
    int integer() {
        uint64_t decoded=0;
        for (int shift=0;shift<=28;shift+=7) {
            int c=byte();
            decoded += uint64_t(c & 127) << shift;
            if (c<128) {
                demand((!shift || c>0) && decoded!=1 && decoded<=0xffffffffULL,
                       "invalid varint");
                int val=int(decoded/2);
                return (decoded&1)?-val:val;
            }
        }
        throw std::runtime_error("long varint");
    }
    void close() {
        int c=file.get();
        demand(c<0 && file.eof() && file.close_ok(), "trailing or corrupt data");
    }
};
struct Clause {
    vector<int> body;
    int pos[2]={-1,-1};
    bool active=true;
};
struct Proof {
    vector<Clause> clauses;
    vector<vector<int>> wake;
    vector<int> forced;
    vector<int8_t> assignment;
    int width;
    uint64_t scanned=0,units=0,clashes=0;
    bool inconsistent=false;
    explicit Proof(int n) : wake(2*n+1), assignment(n+1), width(n) {}
    int truth(int x) const {
        return x>0?assignment[x]:-assignment[-x];
    }
    bool assume(int x) {
        int s=truth(x);
        if (s) return s==1;
        assignment[std::abs(x)]=(x>0?1:-1);
        forced.push_back(x);
        return true;
    }
    // The only oracle for inferring a literal or a contradiction from clauses.
    // All bodies are sorted and duplicate-free; none are simplified at the root.
    bool infer(const Clause& c) {
        ++scanned;
        int last=0;
        for (int lit : c.body) {
            int s=truth(lit);
            if (s>0) return true;
            if (s==0) {
                if (last!=0) return true;
                last=lit;
            }
        }
        if (!last) { ++clashes; return false; }
        ++units;
        demand(assume(last), "unassigned literal expected");
        return true;
    }
    bool saturate(size_t head) {
        while (head<forced.size()) {
            const int falsified=-forced[head++];
            auto& queue=wake[width+falsified];
            for (size_t k=0;k<queue.size();) {
                int id=queue[k];
                Clause& c=clauses[id];
                if (c.active) {
                    int side=(c.body[c.pos[0]]==falsified?0:1);
                    int keep=c.pos[1-side];
                    demand(c.body[c.pos[side]]==falsified,"inconsistent watches");
                    if (truth(c.body[keep])>0) {++k; continue;}
                    int next=-1;
                    for (int i=0;i<int(c.body.size());++i) {
                        if (i!=keep && truth(c.body[i])>=0) { next=i; break; }
                    }
                    if (next<0) {
                        if (!infer(c)) return false;
                        ++k; continue;
                    }
                    c.pos[side]=next;
                    demand(c.body[next]!=falsified,"watch loop");
                    wake[width+c.body[next]].push_back(id);
                }
                queue[k]=queue.back();
                queue.pop_back();
            }
        }
        return true;
    }
    void require_refutation(const vector<int>& claim) {
        if (inconsistent) return;
        const size_t checkpoint=forced.size();
        bool consistent=true;
        for (int literal:claim)
            if (!assume(-literal)) { consistent=false; break; }
        if (consistent) consistent=saturate(checkpoint);
        demand(!consistent,"no RUP conflict");
        while (forced.size()>checkpoint) {
            assignment[std::abs(forced.back())]=0;
            forced.pop_back();
        }
    }
    void install(vector<int> list) {
        std::sort(list.begin(),list.end());
        list.erase(std::unique(list.begin(),list.end()),list.end());
        int id=int(clauses.size());
        clauses.emplace_back();
        Clause& c=clauses.back();
        c.body=std::move(list);
        if (inconsistent) return;
        int count=0;
        for (int i=0;i<int(c.body.size()) && count<2;++i)
            if (truth(c.body[i])>=0) c.pos[count++]=i;
        if (count==2) {
            for (int i:c.pos) wake[width+c.body[i]].push_back(id);
        } else {
            size_t saved=forced.size();
            if (!infer(c) || !saturate(saved)) inconsistent=true;
        }
    }
};
static void check(int argc, char** argv) {
    demand(argc==2,"supply trace file");
    Trace stream(argv[1]);
    int n,m;
    demand(std::scanf("p cnf %d %d",&n,&m)==2 && n>0 && n<=10000000 &&
           m>0 && m<=100000000,"bad DIMACS");
    demand(stream.byte()=='i',"missing axiom header");
    vector<int> indices;
    for (int i;(i=stream.integer());) {
        demand(i>0 && i<=m && (indices.empty() || indices.back()<i),"axiom indices");
        indices.push_back(i);
    }
    demand(!indices.empty(),"empty input selection");
    Proof checker(n);
    size_t ix=0;
    for (int i=1;i<=m;++i) {
        bool chosen=ix<indices.size() && indices[ix]==i;
        vector<int> line;
        for (;;) {
            int literal;
            demand(std::scanf("%d",&literal)==1 && literal>=-n && literal<=n,"bad clause");
            if (!literal) break;
            if (chosen) line.push_back(literal);
        }
        if (chosen) {checker.install(std::move(line)); ++ix;}
    }
    char extra;
    demand(ix==indices.size() && std::scanf(" %c",&extra)==EOF,"CNF extent");
    int deletions=0,steps=0;
    for (;;) {
        int op=stream.byte();
        if (op=='d') {
            for (int i;(i=stream.integer());) {
                demand(i>0 && i<=steps,"invalid deletion");
                Clause& c=checker.clauses[ix+i-1];
                demand(c.active,"duplicate deletion");
                c.active=false;
                ++deletions;
            }
            continue;
        }
        demand(op=='a' && steps<100000000,"bad operation");
        vector<int> line;
        for (int l;(l=stream.integer());) {
            demand(l>=-n && l<=n,"extension literal");
            line.push_back(l);
        }
        ++steps;
        checker.require_refutation(line);
        if (line.empty()) break;
        checker.install(std::move(line));
    }
    stream.close();
    std::cout<<"ACCEPT n="<<n<<" m="<<m<<" axioms="<<ix<<" RUP="<<steps
             <<" deletions="<<deletions<<" full_tests="<<checker.scanned
             <<" units="<<checker.units<<" conflicts="<<checker.clashes<<std::endl;
}
int main(int argc,char** argv) {
    try {check(argc,argv);} catch(const std::exception& e) {
        std::cerr<<"REJECT "<<e.what()<<"\n";return 1;
    }
}
