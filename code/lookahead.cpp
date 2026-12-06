// Recurrence for a three-level query window, with an optional fourth level
// opened at one leaf. The integral check rounds every cost upward.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using I = std::int64_t;
using Wide = __int128_t;
using Triple = std::array<int,3>;
constexpr int fresh=2, first_zero=3, first_one=4, undecided_bit=5;
struct Move { int cost_type, depth, num, den, low, high; };
struct State {
    Triple children{};
    int marks=0, leaves=0, num=0, den=1;
    std::vector<Move> moves;
};
struct Level {
    std::vector<State> states;
    std::unordered_map<std::uint64_t,int> ids;
};
class Window {
    std::array<Level,4> levels;
    std::vector<int> types, type_id, targets, order;
    int cap, full;
    bool retain_mark, clustered;
    static std::uint64_t key(Triple a) {
        return (std::uint64_t(a[0])<<42) | (std::uint64_t(a[1])<<21) | a[2];
    }
    static int collapsed(Triple a) {
        if (std::count(a.begin(),a.end(),0)>=2) return 0;
        if (std::count(a.begin(),a.end(),1)>=2) return 1;
        return -1;
    }
    int gate(int h, Triple a) const {
        int k=collapsed(a);
        if (k>=0) return k;
        std::sort(a.begin(),a.end());
        auto const &ids=levels[h].ids;
        auto it=ids.find(key(a));
        return it==ids.end() ? -1 : it->second;
    }
    void build_states() {
        levels[0].states.resize(6);
        for (int i=0;i<6;++i) {
            auto &s=levels[0].states[i];
            s.leaves=std::array<int,6>{0,0,3,2,2,1}[i];
            s.marks=(i>fresh);
            s.num=std::array<int,6>{0,1,1,1,3,1}[i];
            s.den=std::array<int,6>{1,1,2,4,4,2}[i];
        }
        for (int h=1;h<=3;++h) {
            auto &l=levels[h];
            auto const &child=levels[h-1].states;
            l.states.resize(2);
            l.states[1].num=1;
            int n=child.size();
            for (int i=0;i<n;++i) for (int j=i;j<n;++j) {
                if (child[i].marks+child[j].marks>cap) continue;
                if (clustered && h>1 && child[i].marks && child[j].marks) continue;
                for (int k=j;k<n;++k) {
                    Triple a{i,j,k};
                    State s;
                    if (collapsed(a)>=0) continue;
                    s.marks=child[i].marks+child[j].marks+child[k].marks;
                    if (s.marks>cap) continue;
                    if (clustered && h>1 && child[k].marks && (child[i].marks || child[j].marks)) continue;
                    s.children=a;
                    s.leaves=child[i].leaves+child[j].leaves+child[k].leaves;
                    if (h<3) {
                        auto x=child[i], y=child[j], z=child[k];
                        s.den=x.den*y.den*z.den;
                        s.num=x.num*y.num*z.den+x.num*y.den*z.num+x.den*y.num*z.num-2*x.num*y.num*z.num;
                        int g=std::gcd(s.num,s.den);
                        s.num/=g; s.den/=g;
                    }
                    l.ids[key(a)]=l.states.size();
                    l.states.push_back(std::move(s));
                }
            }
        }
    }
    // Expand free leaves to restore the common depth of a stored cost type.
    int embed(int h, int id, int goal) const {
        if (id<2) return id;
        if (h==goal) return levels[h].states[id].marks && !retain_mark ? -1 : id;
        if (h==0) {
            Triple a{fresh,fresh,fresh};
            if (id==first_zero || id==undecided_bit) a[0]=0;
            if (id==first_one || id==undecided_bit) a[1]=1;
            return embed(1,gate(1,a),goal);
        }
        Triple a=levels[h].states[id].children;
        for (auto &c:a) c=embed(h-1,c,goal-1);
        return gate(goal,a);
    }
    void build_moves() {
        for (int id=0;id<int(levels[2].states.size());++id) {
            if (retain_mark || !levels[2].states[id].marks) types.push_back(id);
        }
        type_id.assign(levels[2].states.size(),-1);
        for (int i=0;i<int(types.size());++i) {
            type_id[types[i]]=i;
            targets.push_back(embed(2,types[i],3));
        }
        full=type_id[embed(0,fresh,2)];
        for (int h=0;h<=3;++h) {
            auto &l=levels[h];
            for (int id=2;id<int(l.states.size());++id) {
                auto &s=l.states[id];
                if (h<3) {
                    int t=embed(h,id,2);
                    if (t>=0) s.moves.push_back({type_id[t],3-h,s.num,s.den,0,1});
                }
                if (h==0) {
                    if (cap && id==fresh) s.moves.push_back({full,4,1,2,first_zero,first_one});
                    if (id==first_zero) s.moves.push_back({full,4,1,2,0,undecided_bit});
                    if (id==first_one) s.moves.push_back({full,4,1,2,undecided_bit,1});
                    if (id==undecided_bit) s.moves.push_back({full,4,1,2,0,1});
                    continue;
                }
                for (int j=0;j<3;++j) {
                    auto a=s.children;
                    if (j && a[j]==a[j-1]) continue;
                    for (auto m:levels[h-1].states[a[j]].moves) {
                        auto lo=a, hi=a;
                        lo[j]=m.low; hi[j]=m.high;
                        m.low=gate(h,lo); m.high=gate(h,hi);
                        if (m.low>=0 && m.high>=0) s.moves.push_back(m);
                    }
                }
            }
        }
        order.resize(levels[3].states.size());
        std::iota(order.begin(),order.end(),0);
        auto &r=levels[3].states;
        std::sort(order.begin(),order.end(),[&](int a,int b){return r[a].leaves<r[b].leaves;});
        for (int id:order) for (auto m:r[id].moves) {
            if (r[m.low].leaves>=r[id].leaves || r[m.high].leaves>=r[id].leaves)
                throw std::runtime_error("nondecreasing transition");
        }
    }
public:
    Window(int marks,bool retain,bool cluster):cap(marks),retain_mark(retain),clustered(cluster) {build_states(); build_moves();}
    std::vector<I> step(const std::vector<I>& weights,I num,I den) const {
        std::vector<std::array<I,5>> costs(weights.size());
        for (int i=0;i<int(weights.size());++i) {
            Wide n=weights[i], d=1;
            for (int j=1;j<=4;++j) {
                n*=den; d*=num;
                costs[i][j]=I((n+d-1)/d);
            }
        }
        auto &r=levels[3].states;
        std::vector<I> values(r.size());
        for (int id:order) if (id>=2) {
            I best=I{1}<<60;
            for (auto m:r[id].moves) {
                I future=((m.den-m.num)*values[m.low]+m.num*values[m.high]+m.den-1)/m.den;
                best=std::min(best,costs[m.cost_type][m.depth]+future);
            }
            values[id]=best;
        }
        std::vector<I> result;
        for (auto id:targets) result.push_back(values[id]);
        return result;
    }
    int full_id() const { return full; }
    int count() const { return types.size(); }
    int count_large() const { return levels[3].states.size(); }
};
int main(int argc,char** argv) {
    if (argc!=7 && argc!=8) {
        std::cerr<<"usage: lookahead max_marks rho_num rho_den iterations input_weights_or_dash output_weights_or_dash [retain|cluster]\n";
        return 1;
    }
    int marks=std::stoi(argv[1]),iters=std::stoi(argv[4]);
    I num=std::stoll(argv[2]),den=std::stoll(argv[3]);
    bool cluster=argc==8 && std::string(argv[7])=="cluster";
    bool retain=cluster || (argc==8 && std::string(argv[7])=="retain");
    if (marks<0 || marks>(cluster?3:1) || num<=den || den<1 || num>1000000 || iters<0)
        throw std::runtime_error("unsupported arguments");
    if (argc==8 && !retain) throw std::runtime_error("unknown cost type option");
    Window window(marks,retain,cluster);
    std::ifstream input(argv[5]);
    std::vector<I> w;
    I x;
    while (input>>x) w.push_back(x);
    if (std::string(argv[5])=="-") {
        w.assign(window.count(),1000000000000LL);
        w[0]=w[1]=0;
    }
    if (int(w.size())!=window.count() || w[0] || w[1]) throw std::runtime_error("invalid weights");
    for (int i=2;i<int(w.size());++i) if (w[i]<=0 || w[i]>2000000000000LL)
        throw std::runtime_error("invalid weight");
    for (int i=0;i<iters;++i) {
        auto v=window.step(w,num,den);
        I norm=v[window.full_id()];
        for (int j=0;j<int(w.size());++j) w[j]=I(Wide(v[j])*1000000000000LL/norm);
    }
    auto after=window.step(w,num,den);
    I slack=I{1}<<60;
    for (int i=2;i<int(w.size());++i) slack=std::min(slack,w[i]-after[i]);
    std::cout<<"cost types "<<w.size()<<", decision states "<<window.count_large()<<", rho "<<num<<'/'<<den
             <<", minimum slack "<<slack<<", full weight "<<w[window.full_id()]<<'\n';
    if (slack<0) return 2;
    if (std::string(argv[6])!="-") {
        std::ofstream out(argv[6]);
        if (!out) throw std::runtime_error("could not write certificate");
        for (I val:w) out<<val<<'\n';
    }
}
