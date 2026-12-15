// Independent RUP checker. No solver code. No LRAT hints, RAT steps, or extensions.
// Input CNF on stdin. Uncompressed binary proof specified on the command line.
#include "trace_input.hpp"
#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>
using namespace std;
static void require(bool t,const char*why){if(!t)throw runtime_error(why);}
class Input {
    TraceInput f;
public:
    explicit Input(const char*name):f(TraceInput(name,"rb")){require(f.is_open(),"proof unavailable");}
    int get(){int c=f.get();require(c>=0,"premature end of proof");return c;}
    int number(){
        uint64_t u=0;
        for(int i=0;i<35;i+=7){
            int a=get();u|=uint64_t(a&127)<<i;
            if(a<128){
                require((u>>1)<=INT_MAX&&u!=1,"invalid integer");
                int v=int(u>>1);return (u&1)?-v:v;
            }
        }
        throw runtime_error("varint overflow");
    }
    void finish(){require(f.get()<0&&f.eof(),"trailing proof data");require(f.close_ok(),"read failed");}
};
class RUP {
    vector<vector<int>> db,watch;
    vector<int8_t> val;
    vector<int> trail;
    size_t done=0;
    bool contradiction=false;
    int index(int x)const{return 2*abs(x)+(x<0);}
    int value(int x)const{return x<0?-val[-x]:val[x];}
    bool setlit(int x){
        int t=value(x);
        if(t)return t>0;
        val[abs(x)]=(x>0)?1:-1;trail.push_back(x);return true;
    }
    bool propagate(){
        while(done<trail.size()){
            int f=-trail[done++];
            auto &list=watch[index(f)];
            for(size_t j=0;j<list.size();){
                int id=list[j];auto &a=db[id];
                if(a.empty()){list[j]=list.back();list.pop_back();continue;}
                require(a.size()>=2,"bad watch size");
                if(a[0]==f)swap(a[0],a[1]);
                require(a[1]==f,"corrupt watch");
                if(value(a[0])>0){++j;continue;}
                size_t i=2;
                while(i<a.size()&&value(a[i])<0)++i;
                if(i<a.size()){
                    swap(a[1],a[i]);
                    require(a[1]!=f,"duplicate literal");
                    watch[index(a[1])].push_back(id);
                    list[j]=list.back();list.pop_back();
                }else{
                    if(!setlit(a[0]))return false;
                    ++j;
                }
            }
        }
        return true;
    }
public:
    explicit RUP(int n):watch(2*n+2),val(n+1){}
    bool proved()const{return contradiction;}
    void add(vector<int> c,bool derived){
        // Before any simplification, check the full new clause against earlier ones.
        if(derived&&!contradiction){
            const size_t base=trail.size();require(done==base,"root not closed");
            bool conflict=false;
            for(int x:c)if(!setlit(-x)){conflict=true;break;}
            if(!conflict)conflict=!propagate();
            require(conflict,"derived clause failed RUP");
            while(trail.size()>base){val[abs(trail.back())]=0;trail.pop_back();}
            done=base;
        }
        const int id=(int)db.size();db.emplace_back();
        if(contradiction)return;
        // Root assignments persist. Remove duplicates and root-falsified literals.
        sort(c.begin(),c.end(),[](int x,int y){
            if(abs(x)!=abs(y))return abs(x)<abs(y);
            return x<y;
        });
        auto &a=db.back();
        for(int x:c){
            if(value(x)>0){a.clear();return;}
            if(value(x)<0)continue;
            if(!a.empty()&&x==-a.back()){a.clear();return;}
            if(a.empty()||x!=a.back())a.push_back(x);
        }
        if(a.empty()){contradiction=true;return;}
        if(a.size()==1){
            require(setlit(a[0]),"bad root assignment");
            if(!propagate())contradiction=true;
            a.clear();
        }else{
            watch[index(a[0])].push_back(id);watch[index(a[1])].push_back(id);
        }
    }
    void remove(int id){require(id>=0&&size_t(id)<db.size(),"bad removal");vector<int>().swap(db[id]);}
};
int main(int argc,char**argv){
    try{
        require(argc==2,"usage: check proof.brup < input.cnf");Input proof(argv[1]);
        int n=0,m=0;
        require(scanf("p cnf %d %d",&n,&m)==2&&n>0&&n<10000000&&m>0&&m<500000000,"bad CNF");
        require(proof.get()=='i',"missing axiom list");
        int next=proof.number(),base=0;
        RUP r(n);
        for(int i=1;i<=m;i++){
            vector<int> c;
            for(;;){
                int x;require(scanf("%d",&x)==1&&x>=-n&&x<=n,"bad input clause");
                if(!x)break;
                if(i==next)c.push_back(x);
            }
            if(i==next){
                r.add(std::move(c),false);base++;
                next=proof.number();require(!next||next>i,"unsorted axioms");
            }
        }
        require(!next&&base>0,"axiom out of range");
        char extra;require(scanf(" %c",&extra)==EOF,"trailing CNF data");
        int steps=0,removed=0;
        while(true){
            int tag=proof.get();
            if(tag=='d'){
                for(int j;(j=proof.number())!=0;){
                    require(j>0&&j<=steps,"absent learned clause");
                    r.remove(base+j-1);++removed;
                }
                continue;
            }
            require(tag=='a',"unexpected proof tag");
            vector<int> c;
            for(int x;(x=proof.number())!=0;){require(x>=-n&&x<=n,"fresh variable");c.push_back(x);}
            bool empty=c.empty();
            require(steps<500000000,"proof too large");
            r.add(std::move(c),true);++steps;
            if(empty)break;
        }
        require(r.proved(),"empty clause not proved");proof.finish();
        printf("VERIFIED vars=%d clauses=%d selected=%d RUP=%d deletions=%d\n",n,m,base,steps,removed);
    }catch(const exception&ex){fprintf(stderr,"check: %s\n",ex.what());return 2;}
}
