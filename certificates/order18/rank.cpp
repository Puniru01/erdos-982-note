// Order 18. Generate the ordered formula or check one LRAT refutation.
// See ../REPRODUCE.md for the seven cases. No SAT search is performed.
// c++ -std=c++17 -O3 rank.cpp -o rank
// ./rank 18 --gap=882 --opts=h4 --T=3 --cnf
// ./rank 18 --gap=666 --opts=h4s --T=3 --lrat=666.lrat
#include <algorithm>
#include <array>
#include <set>
#include <fstream>
#include <limits>
#include <cstdint>
#include <iostream>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Clause = std::vector<int>;      // A signed nonzero integer denotes a literal.
using Formula = std::vector<Clause>;
void require(bool ok, const char* msg) { if (!ok) throw std::runtime_error(msg); }

struct Encoding {
    int n, k, variables = 0;
    Formula clauses;
    std::vector<std::vector<std::vector<int>>> ranks, less, obtuse;
    std::vector<std::vector<int>> cut;
    int resolution;
    std::vector<std::vector<std::vector<int>>> angle_start;
    std::string options;
    // obt[b,u,v] may certify an angle at least pi/2; a cut in the ordered
    // rays must lie strictly between its endpoints. The optional cycle
    // constraints prohibit a weak cycle of chord lengths with a strict step.
    int obt(int b,int u,int v)const {return obtuse[b][std::min(u,v)][std::max(u,v)];}
    bool option(char c)const {return options.find(c)!=std::string::npos;}
    void cycle(const std::vector<int>& q) {
        int m=int(q.size());Clause down,up;
        for (int j=0;j<m;++j) {
            int b=q[j],p=q[(j+m-1)%m],s=q[(j+1)%m];
            up.push_back(less[b][p][s]);down.push_back(less[b][s][p]);
        }
        for (int j=0;j<m;++j) {
            Clause c=up;c.push_back(-down[j]);clauses.push_back(c);
            c=down;c.push_back(-up[j]);clauses.push_back(c);
        }
    }

    Encoding(int size, int levels, const std::vector<int>& gaps,const std::string& opts="",int angular=0)
        : n(size), k(levels), ranks(n, std::vector<std::vector<int>>(n, std::vector<int>(k+1))),
          less(n, std::vector<std::vector<int>>(n, std::vector<int>(n))),
          obtuse(n, std::vector<std::vector<int>>(n, std::vector<int>(n))),cut(n,std::vector<int>(n)),resolution(angular),
          angle_start(n,std::vector<std::vector<int>>(n,std::vector<int>(n))),options(opts) {
        for (int i=0;i<n;++i) for (int j=0;j<n;++j) if (i!=j)
            for (int h=2;h<=k;++h) ranks[i][j][h]=++variables;
        for (int i=0;i<n;++i) for (int j=0;j<n;++j) if (i!=j)
            for (int l=0;l<n;++l) if (l!=j && l!=i) less[i][j][l]=++variables;
        if (option('h')) {
            for (int b=0;b<n;++b) for (int t=1;t<n;++t) cut[b][t]=++variables;
            for (int b=0;b<n;++b) {
                for (int t=2;t<n;++t) clauses.push_back({-cut[b][t],cut[b][t-1]});
                for (int r=1;r<n;++r) for (int t=r+1;t<n;++t) {
                    int u=(b+r)%n,v=(b+t)%n;
                    int z=(obtuse[b][std::min(u,v)][std::max(u,v)]=++variables);
                    clauses.push_back({-z,cut[b][r]});clauses.push_back({-z,-cut[b][t]});
                    clauses.push_back({-z,less[u][b][v]});clauses.push_back({-z,less[v][b][u]});
                }
            }
        }
        for (int i=0;i<n;++i) for (int j=0;j<n;++j) if (i!=j) {
            for (int h=2;h<k;++h) clauses.push_back({-ranks[i][j][h+1],ranks[i][j][h]});
            for (int l=0;l<n;++l) if (l!=i && l!=j) {
                int t=less[i][j][l];                  // rank_i(j) < rank_i(l)
                for (int h=1;h<=k;++h) {
                    Clause c={-t};
                    if (h>1) c.push_back(-ranks[i][j][h]);
                    if (h<k) c.push_back(ranks[i][l][h+1]);
                    clauses.push_back(c);
                }
                for (int h=2;h<=k;++h)
                    clauses.push_back({t,-ranks[i][l][h],ranks[i][j][h]});
            }
        }
        for (int i=0;i<n;++i) for (int j=i+1;j<n;++j)
            for (int h=j+1;h<n;++h) for (int l=h+1;l<n;++l) {
                int q[]={i,j,h,l,i,j,h};
                // Three distinct undirected four-cycles on these vertices.
                if (option('4')) {cycle({i,j,h,l});cycle({i,j,l,h});cycle({i,h,j,l});}
                for (int s=0;s<4;++s) {
                    int a=q[s],b=q[s+1],c=q[s+2],d=q[s+3];
                    clauses.push_back({less[c][b][a],less[d][a][b]});
                    if (option('h'))
                        clauses.push_back({less[a][b][c],less[a][d][c],obt(c,b,d)});
                }
            }
        for (int i=0;i<n;++i) for (int j=0;j<n;++j) if (j!=i)
            for (int l=0;l<n;++l) if (l!=i && l!=j) {
                // ij < il <= jl, or ij <= il < jl, implies ij < jl.
                clauses.push_back({-less[i][j][l],less[l][j][i],less[j][i][l]});
                clauses.push_back({less[i][l][j],-less[l][i][j],less[j][i][l]});
            }
        int a=0;
        for (int gap:gaps) {
            for (int i=a;i<=a+gap;++i) for (int j=i+1;j<=a+gap;++j)
                for (int l=j+1;l<=a+gap;++l) {
                    clauses.push_back({less[i%n][j%n][l%n]});
                    clauses.push_back({less[l%n][j%n][i%n]});
                    if (option('h')) clauses.push_back({obt(j%n,i%n,l%n)});
                }
            a+=gap;
        }
        if(resolution) mesh(gaps);
    }

    using Corner = std::array<int,3>; // vertex, first endpoint, second endpoint
    static constexpr int always = 1000000000;
    int angle(Corner p,int h,bool strict) const {
        if (h<=0) return always;
        if (h>=resolution) return -always;
        int u=std::min(p[1],p[2]),v=std::max(p[1],p[2]);
        return angle_start[p[0]][u][v]+2*(h-1)+int(strict);
    }
    void add_angle_clause(Clause c) {
        if (std::find(c.begin(),c.end(),always)!=c.end()) return;
        c.erase(std::remove(c.begin(),c.end(),-always),c.end());
        clauses.push_back(std::move(c));
    }
    // If complement=true, D=pi-A-B in a triangle. Otherwise D=A+B in
    // an ordered fan. Strictness of a sum follows from either strict summand.
    void angle_sum(Corner a,Corner b,Corner d,bool complement) {
        for(int u=0;u<=resolution;++u) for(int v=0;v+u<=resolution;++v) {
            int h=u+v;
            for(int mode=0;mode<3;++mode) {
                bool sa=mode==1,sb=mode==2,strict=sa||sb;
                int lower=complement?-angle(d,resolution-h,!strict):angle(d,h,strict);
                int upper=complement?angle(d,resolution-h,strict):-angle(d,h,!strict);
                add_angle_clause({-angle(a,u,sa),-angle(b,v,sb),lower});
                add_angle_clause({angle(a,u,!sa),angle(b,v,!sb),upper});
            }
        }
    }
    void mesh(const std::vector<int>& gaps) {
        require(resolution>=2 && resolution<=32,"Invalid angular resolution");
        require(gaps.size()==3,"An angle mesh requires all three contacts");
        for (int i=0;i<n;++i) for (int j=0;j<n;++j) if(i!=j)
            for (int l=j+1;l<n;++l) if(i!=l) {
                angle_start[i][j][l]=variables+1;variables+=2*(resolution-1);
            }
        for(int a=0;a<n;++a) for(int b=a+1;b<n;++b) for(int c=b+1;c<n;++c) {
            int seq[]={a,b,c,a,b};
            for(int idx=0;idx<3;++idx) {
                int i=seq[idx],j=seq[idx+1],l=seq[idx+2];
                Corner x={i,j,l},y={j,l,i},z={l,i,j};
                for(int h=1;h<resolution;++h) {
                    add_angle_clause({-angle(x,h,true),angle(x,h,false)});
                    add_angle_clause({-angle(x,h+1,false),angle(x,h,true)});
                    // ij >= il implies angle(z) >= angle(y), and likewise
                    // after reversing. Strict side order transfers strictness.
                    for(bool strict:{false,true}) {
                        add_angle_clause({less[i][j][l],-angle(y,h,strict),angle(z,h,strict)});
                        add_angle_clause({less[i][l][j],-angle(z,h,strict),angle(y,h,strict)});
                    }
                    add_angle_clause({-less[i][j][l],-angle(z,h,false),angle(y,h,true)});
                    add_angle_clause({-less[i][l][j],-angle(y,h,false),angle(z,h,true)});
                }
                angle_sum(x,y,z,true);
            }
        }
        for(int a=0;a<n;++a) for(int b=a+1;b<n;++b)
            for(int c=b+1;c<n;++c) for(int d=c+1;d<n;++d) {
                int seq[]={a,b,c,d,a,b,c};
                for(int s=0;s<4;++s) {
                    int i=seq[s],j=seq[s+1],k0=seq[s+2],l=seq[s+3];
                    angle_sum({i,j,k0},{i,k0,l},{i,j,l},false);
                    if(resolution%2==0)
                        add_angle_clause({less[i][j][k0],less[i][l][k0],angle({k0,j,l},resolution/2,true)});
                }
            }
        std::array<int,3> contacts={0,gaps[0],gaps[0]+gaps[1]};
        // The dihedral relabelings of three equal cap gaps permute the three
        // contact sides arbitrarily, including when some lengths coincide.
        if(option('s')) {
            require(gaps[0]==gaps[1] && gaps[1]==gaps[2],"s requires equal gaps");
            int a=contacts[0],b=contacts[1],c=contacts[2];
            add_angle_clause({-less[b][a][c]});add_angle_clause({-less[c][b][a]});
        }
        for(int s=0;s<3;++s) {
            int a=contacts[s],b=contacts[(s+1)%3],other=contacts[(s+2)%3],g=gaps[s];
            Corner support={other,a,b};
            if(resolution%2==0) add_angle_clause({-angle(support,resolution/2,false)});
            for(int i=a;i<=a+g;++i) for(int j=i+1;j<=a+g;++j)
                for(int l=j+1;l<=a+g;++l) for(int h=1;h<resolution;++h) {
                    Corner middle={j%n,i%n,l%n};
                    add_angle_clause({angle(support,h,true),angle(middle,resolution-h,false)});
                    add_angle_clause({angle(support,h,false),angle(middle,resolution-h,true)});
                }
            for(int w=0;w<n;++w) {
                if((w-a+n)%n<=g || std::find(contacts.begin(),contacts.end(),w)!=contacts.end()) continue;
                for(int h=1;h<resolution;++h) for(bool strict:{false,true})
                    add_angle_clause({-angle(support,h,strict),angle({w,a,b},h,strict)});
            }
        }
        std::set<Clause> seen;Formula unique;
        for(Clause& c:clauses) {
            std::sort(c.begin(),c.end());
            if(seen.insert(c).second) unique.push_back(std::move(c));
        }
        clauses=std::move(unique);
    }

    bool check_regular() const {
        std::vector<bool> truth(variables+1);
        auto rank=[&](int a,int b){int d=std::abs(a-b);return std::min(d,n-d);};
        for (int i=0;i<n;++i) for (int j=0;j<n;++j) if (i!=j) {
            if (rank(i,j)>k) return false;
            for (int h=2;h<=k;++h) truth[ranks[i][j][h]]=(rank(i,j)>=h);
            for (int l=0;l<n;++l) if (l!=i && l!=j)
                truth[less[i][j][l]]=(rank(i,j)<rank(i,l));
        }
        if (option('h')) for(int b=0;b<n;++b) {
            for (int t=1;t<n;++t) truth[cut[b][t]]=t<=n/2;
            for (int r=1;r<n;++r) for (int t=r+1;t<n;++t)
                truth[obt(b,(b+r)%n,(b+t)%n)]=2*(t-r)>=n;
        }
        if(resolution) for (int i=0;i<n;++i) for (int j=0;j<n;++j) if(i!=j)
            for (int l=j+1;l<n;++l) if(i!=l)
                for(int h=1;h<resolution;++h) for(bool strict:{false,true}) {
                    int r=std::abs((j-i+n)%n-(l-i+n)%n);
                    int margin=resolution*r-n*h;
                    truth[angle({i,j,l},h,strict)]=(strict?margin>0:margin>=0);
                }
        for (auto& c:clauses) {
            bool ok=false;
            for (int x:c) ok|=(truth[std::abs(x)]==(x>0));
            if (!ok) return false;
        }
        return true;
    }
};

// Read CaDiCaL's binary LRAT form: 'a', clause id, literal list, hint list;
// 'd', deletion list. Integers use the DRAT unsigned variable-length coding,
// with low bit the sign. Positive hints specify unit propagation in order.
class LratInput {
    std::ifstream in;
public:
    explicit LratInput(const std::string& path):in(path,std::ios::binary) {
        require(bool(in),"Cannot read LRAT proof");
    }
    int tag() {return in.get();}
    bool finished() {
        return in.peek()==std::char_traits<char>::eof() && in.eof() && !in.bad();
    }
    int number() {
        uint64_t v=0;
        for (int shift=0;shift<35;shift+=7) {
            int x=in.get();require(x>=0,"Truncated LRAT integer");
            v|=uint64_t(x&127)<<shift;
            if (!(x&128)) {
                require((v>>1)<=uint64_t(std::numeric_limits<int>::max()),"LRAT integer too large");
                require(v!=1,"Invalid signed zero");
                int r=int(v>>1);return v&1?-r:r;
            }
        }
        throw std::runtime_error("LRAT integer overflow");
    }
};
size_t lrat_replay(int nvars,const Formula& original,const std::string& path) {
    LratInput in(path);Formula database(1);
    // The native streaming API can derive units before every input clause has
    // been submitted. Gaps in the proof numbering are original clauses, in
    // the original order. Standalone DIMACS traces are also accepted.
    size_t next_original=0;
    auto fill=[&](size_t size) {
        while (database.size()<size) {
            require(next_original<original.size(),"Unidentified input clause");
            database.push_back(original[next_original++]);
        }
    };
    std::vector<int> value(nvars+1);std::vector<int> touched;
    size_t additions=0;
    auto set=[&](int lit) {
        int v=std::abs(lit),sign=(lit>0?1:-1);
        require(v>0 && v<=nvars,"Fresh or invalid variable");
        if (value[v]) return value[v]==sign;
        value[v]=sign;touched.push_back(v);return true;
    };
    while (true) {
        int op=in.tag();
        if (op=='d') {
            for (int id;(id=in.number())!=0;) {
                require(id>0,"Invalid deletion"); fill(size_t(id)+1);
                Clause().swap(database[id]);
            }
            continue;
        }
        require(op=='a',"Missing LRAT contradiction or invalid record");
        int id=in.number();require(id>0 && size_t(id)>=database.size(),"Repeated LRAT identifier");fill(size_t(id));
        Clause c;bool conflict=false;
        for (int lit;(lit=in.number())!=0;) {c.push_back(lit);if (!set(-lit)) conflict=true;}
        for (int h;(h=in.number())!=0;) {
            require(h>0 && size_t(h)<database.size() && !database[h].empty(),
                    "Non-RUP hint or unavailable clause");
            if (conflict) continue;
            int unit=0;
            for (int lit:database[h]) {
                int x=value[std::abs(lit)]*(lit>0?1:-1);
                require(x<=0,"Satisfied clause used as LRAT unit");
                if (!x) {require(!unit,"LRAT hint has two free literals");unit=lit;}
            }
            if (!unit) conflict=true;
            else require(set(unit),"Inconsistent LRAT assignment");
        }
        require(conflict,"LRAT line did not imply its clause");
        ++additions;
        if (c.empty()) {
            require(in.finished(),"Unexpected data after LRAT contradiction");
            return additions;
        }
        database.resize(id+1);database[id]=std::move(c);
        for (int v:touched) value[v]=0;
        touched.clear();
    }
}


int main(int argc, char** argv) try {
    require(argc==6 && std::string(argv[1])=="18" && std::string(argv[4])=="--T=3",
            "Expected 18 --gap=ABC --opts=h4[s] --T=3 --cnf|--lrat=FILE");
    std::string gap=argv[2], options=argv[3], mode=argv[5];
    require(gap.size()==9 && gap.substr(0,6)=="--gap=","Expected --gap=ABC");
    const int a=gap[6]-'0', b=gap[7]-'0', c=gap[8]-'0';
    require(8>=a && a>=b && b>=c && c>0 && a+b+c==18,"Invalid support gaps");
    const std::string flags=(a==c?"h4s":"h4");
    require(options=="--opts="+flags,"Incorrect options for support gaps");
    require(mode=="--cnf" || (mode.rfind("--lrat=",0)==0 && mode.size()>7),
            "Expected --cnf or --lrat=FILE");
    std::vector<int> caps={a,b,c};
    {
        Encoding control(18,9,caps,flags,3);
        require(control.check_regular(),"Failed regular polygon positive control");
    }
    Encoding enc(18,8,caps,flags,3);
    if (mode=="--cnf") {
        std::cout<<"p cnf "<<enc.variables<<" "<<enc.clauses.size()<<"\n";
        for (const auto& cl:enc.clauses) {
            for (int lit:cl) std::cout<<lit<<" ";
            std::cout<<"0\n";
        }
        return std::cout?0:2;
    }
    const size_t total=lrat_replay(enc.variables,enc.clauses,mode.substr(7));
    std::cout<<"18 ("<<a<<","<<b<<","<<c<<") "<<enc.clauses.size()
             <<" clauses, "<<total<<" LRAT clauses verified; UNSAT."<<std::endl;
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 2;
}
