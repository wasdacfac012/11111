#ifndef ASTRA_INCREMENTAL_ASSIGNMENT_HPP
#define ASTRA_INCREMENTAL_ASSIGNMENT_HPP
// Exact conditional maximum-weight assignment. C++17, self-contained.
// Matrices are immutable after a state attaches to them. Derive child states
// by copying Assignment (shared weight table), then force() on a parent Tree.
#include <algorithm>
#include <cstdint>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <vector>
namespace astra_inc {
using I64 = long long;
using Wide = __int128_t;
inline constexpr I64 INF = 1LL << 60;
inline constexpr I64 FORBIDDEN = -INF;
inline constexpr I64 MAX_WEIGHT = 40000000000000LL;
inline constexpr I64 POT_LIMIT = INF / 8;
struct Matrix {
    int n;
    std::vector<I64> w;
    mutable std::vector<I64> wt;
    static std::size_t checked_size(int n) {
        if(n<0 || n>1000)throw std::invalid_argument("assignment dimension");
        return std::size_t(n)*n;
    }
    explicit Matrix(int n_) : n(n_), w(checked_size(n_), FORBIDDEN) {}
    I64& operator()(int i,int j) { return w[std::size_t(i)*n+j]; }
    I64 operator()(int i,int j) const { return w[std::size_t(i)*n+j]; }
    void prepare() const {
        if(!wt.empty() || n==0) return;
        for(I64 x:w)
            if(x!=FORBIDDEN && (x < -MAX_WEIGHT || x > MAX_WEIGHT))
                throw std::overflow_error("assignment weight range");
        wt.resize(w.size());
        for(int i=0;i<n;i++) for(int j=0;j<n;j++)
            wt[std::size_t(j)*n+i]=(*this)(i,j);
    }
};
struct Tree {
    // Reverse: root = fixed row, parent[x] is next vertex towards root.
    // Forward: root = owner[fixed column], parent[x] is previous vertex.
    bool backward = false;
    int root = -1;
    int fixed = -1;
    int remaining = -1;
    std::vector<I64> d;
    std::vector<int> parent;
};
struct Assignment {
    std::shared_ptr<const Matrix> matrix;
    I64 score = 0;
    // u and v are MAXIMIZATION dual variables: u[i]+v[j] >= weight(i,j).
    // Deleted rows/columns retain their identity, with mate/owner = -1.
    std::vector<int> mate, owner, rows, cols;
    std::vector<I64> u, v;
    // Optional exact row for the current routing endpoint; root table remains
    // immutable. One row only, normally consumed by the next force().
    int overlay_row=-1;
    std::vector<I64> overlay;
    I64 weight(int i,int j) const {
        return i==overlay_row?overlay[j]:(*matrix)(i,j);
    }
    int size() const { return int(rows.size()); }
    int dimension() const { return matrix ? matrix->n : 0; }

    bool init(std::shared_ptr<const Matrix> a, const std::vector<int>& m,
              const std::vector<I64>& pu, const std::vector<I64>& pv) {
        const int n = a->n;
        if(int(m.size())!=n || int(pu.size())<n || int(pv.size())<n) return false;
        const bool same = &m==&mate || &pu==&u || &pv==&v;
        if(same) {
            auto copy_m=m; auto copy_u=pu, copy_v=pv;
            return init(std::move(a),copy_m,copy_u,copy_v);
        }
        matrix=std::move(a);overlay_row=-1;overlay.clear();
        matrix->prepare();
        mate=m;u.assign(pu.begin(),pu.begin()+n);v.assign(pv.begin(),pv.begin()+n);
        owner.assign(n,-1);
        rows.resize(n);cols.resize(n);
        std::iota(rows.begin(),rows.end(),0);std::iota(cols.begin(),cols.end(),0);
        score=0;
        for(int i:rows) {
            int j=mate[i];
            if(j<0 || j>=n || owner[j]>=0 || weight(i,j)==FORBIDDEN) return false;
            owner[j]=i;
            score+=weight(i,j);
        }
        return valid();
    }
    bool solve(std::shared_ptr<const Matrix> a) {
        matrix=std::move(a);overlay_row=-1;overlay.clear();matrix->prepare();
        const int n=dimension();
        rows.resize(n);cols.resize(n);
        std::iota(rows.begin(),rows.end(),0);std::iota(cols.begin(),cols.end(),0);
        return solve_remaining();
    }
    // Re-Hungarian existing submatrix. Also useful for independent checks.
    bool solve_remaining() {
        const int n=dimension(),m=size();
        mate.assign(n,-1);owner.assign(n,-1);u.assign(n,0);v.assign(n,0);score=0;
        // Conventional MIN Hungarian on -w, 1-based local vertices.
        std::vector<I64> pu(m+1,0),pv(m+1,0),d(m+1);
        std::vector<int> p(m+1,0),way(m+1,0);
        std::vector<unsigned char> seen(m+1);
        for(int k=1;k<=m;k++) {
            p[0]=k;
            std::fill(d.begin(),d.end(),INF);
            std::fill(seen.begin(),seen.end(),0);
            int j0=0;
            do {
                seen[j0]=1;
                int i0=p[j0],j1=-1;
                I64 delta=INF;
                int gi=rows[i0-1];
                const auto* wp=gi==overlay_row?overlay.data():
                    matrix->w.data()+std::size_t(gi)*n;
                for(int j=1;j<=m;j++) if(!seen[j]) {
                    I64 w=wp[cols[j-1]];
                    if(w!=FORBIDDEN) {
                        I64 cur=-w-pu[i0]-pv[j];
                        if(cur<d[j]) d[j]=cur,way[j]=j0;
                    }
                    if(d[j]<delta) delta=d[j],j1=j;
                }
                if(j1<0) return false;
                for(int j=0;j<=m;j++)
                    if(seen[j]) {pu[p[j]]+=delta;pv[j]-=delta;}
                    else if(d[j]!=INF) d[j]-=delta;
                j0=j1;
            } while(p[j0]!=0);
            do {int j1=way[j0];p[j0]=p[j1];j0=j1;} while(j0!=0);
        }
        for(int j=1;j<=m;j++) {
            int y=cols[j-1],x=rows[p[j]-1];
            mate[x]=y;owner[y]=x;score+=weight(x,y);
            v[y]=-pv[j];
        }
        for(int i=1;i<=m;i++)u[rows[i-1]]=-pu[i];
        return valid();
    }
    bool valid() const {
        const int n=dimension();
        if(!matrix || rows.size()!=cols.size() || int(mate.size())!=n ||
           int(owner.size())!=n || int(u.size())!=n || int(v.size())!=n) return false;
        I64 val=0;
        std::vector<unsigned char> seen(n,0),seenc(n,0);
        for(int j:cols) {
            if(j<0||j>=n||seenc[j]++||v[j]<-POT_LIMIT||v[j]>POT_LIMIT) return false;
        }
        for(int i:rows) {
            if(i<0||i>=n||seen[i]++||u[i]<-POT_LIMIT||u[i]>POT_LIMIT) return false;
            int j=mate[i];
            if(j<0||j>=n||!seenc[j]||owner[j]!=i||weight(i,j)==FORBIDDEN ||
               u[i]+v[j]!=weight(i,j)) return false;
            val+=weight(i,j);
        }
        for(int j:cols) if(owner[j]<0||owner[j]>=n||!seen[owner[j]])return false;
        for(int i:rows) for(int j:cols) {
            const auto w=weight(i,j);
            if(w!=FORBIDDEN && u[i]+v[j]<w)return false;
        }
        return val==score;
    }
    // Canonical dual without changing the current matching. Add a virtual
    // source with zero-cost arcs to every row in the ORIGINAL row graph
    // c(x,y)=w(y,M(y))-w(x,M(y)). Its shortest distances are between
    // -2(m-1)*MAX_WEIGHT and 0. The current feasible dual reweights c into
    // nonnegative reduced costs, so one dense Dijkstra obtains those
    // distances in O(m^2+n), without any re-Hungarian fallback.
    void normalize_dual() {
        if(rows.empty()) return;
        const int n=dimension();
        I64 U=u[rows.front()];
        for(int x:rows)U=std::max(U,u[x]);
        std::vector<I64> d(n,INF);
        std::vector<int> open=rows;
        for(int x:open)d[x]=U-u[x];
        while(!open.empty()) {
            int best=-1;I64 bestd=INF;
            for(int k=0;k<int(open.size());k++)if(d[open[k]]<bestd){
                bestd=d[open[k]];best=k;
            }
            if(best<0)throw std::overflow_error("normalization distance range");
            int i=open[best];open[best]=open.back();open.pop_back();
            const I64* w=i==overlay_row?overlay.data():
                matrix->w.data()+std::size_t(i)*n;
            const I64 bias=bestd+u[i];
            for(int x:open) {
                int j=mate[x];
                if(w[j]==FORBIDDEN)continue;
                I64 z=bias+v[j]-w[j];
                if(z<d[x])d[x]=z;
            }
        }
        for(int i:rows){
            I64 z=d[i]-U+u[i];
            u[i]=z;v[mate[i]]=weight(i,mate[i])-z;
        }
        if(!valid())throw std::logic_error("assignment normalization invalid");
    }
    Tree reverse(int a) const { return shortest(a,true); }
    Tree forward(int b) const {
        if(b<0||b>=dimension()||owner[b]<0) throw std::invalid_argument("inactive fixed column");
        Tree t=shortest(owner[b],false);t.fixed=b;return t;
    }
    Tree shortest(int root,bool backward) const {
        const int n=dimension();
        if(root<0||root>=n||mate[root]<0)throw std::invalid_argument("inactive root row");
        Tree t;
        t.backward=backward;t.root=root;t.fixed=root;t.remaining=size();
        t.d.assign(n,INF);t.parent.assign(n,-1);t.d[root]=0;
        // Row graph is induced by the current matching. Dense shortest path
        // costs O(m^2+n), row and column scans skip all inactive vertices.
        std::vector<int> open=rows;
        while(!open.empty()) {
            int best=-1;I64 d=INF;
            for(int k=0;k<int(open.size());k++) {
                I64 z=t.d[open[k]];
                if(z<d){d=z;best=k;}
            }
            if(best<0)break;
            int i=open[best];open[best]=open.back();open.pop_back();
            if(backward) {
                int j=mate[i];
                const I64* w=matrix->wt.data()+std::size_t(j)*n;
                I64 bias=d+v[j];
                if(overlay_row<0) {
                    for(int x:open) if(w[x]!=FORBIDDEN) {
                        I64 z=bias+u[x]-w[x];
                        if(z<t.d[x])t.d[x]=z,t.parent[x]=i;
                    }
                } else {
                    for(int x:open) {
                        I64 wx=x==overlay_row?overlay[j]:w[x];
                        if(wx==FORBIDDEN)continue;
                        I64 z=bias+u[x]-wx;
                        if(z<t.d[x])t.d[x]=z,t.parent[x]=i;
                    }
                }
            } else {
                const I64* w=i==overlay_row?overlay.data():
                    matrix->w.data()+std::size_t(i)*n;
                I64 bias=d+u[i];
                for(int x:open) {
                    int j=mate[x];
                    if(w[j]==FORBIDDEN)continue;
                    I64 z=bias+v[j]-w[j];
                    if(z<t.d[x])t.d[x]=z,t.parent[x]=i;
                }
            }
        }
        return t;
    }
    I64 penalty(int a,int b,const Tree& t) const {
        const int n=dimension();
        if(a<0||a>=n||b<0||b>=n||mate[a]<0||owner[b]<0)return INF;
        if(t.remaining!=size()||(t.backward?t.fixed!=a:t.fixed!=b))
            throw std::invalid_argument("wrong conditional tree");
        I64 w=weight(a,b);
        if(w==FORBIDDEN)return INF;
        I64 d=t.d[t.backward?owner[b]:a];
        if(d==INF)return INF;
        return u[a]+v[b]-w+d;
    }
    // Exactly reoptimize one active row, allowing both decreases and increases
    // including changes to/from FORBIDDEN, in O(m^2+n). Root table untouched.
    // On a false return the old state is unchanged. If conditioning a second
    // different row concurrently is needed, use a separate weight matrix.
    // An old reverse(a) tree may be supplied (outgoing row a edges cannot
    // affect distances *to* a; only the chosen matching defines the graph).
    bool condition_row(int a,const std::vector<I64>& nw,const Tree& t) {
        const int n=dimension(),m=size();
        if(a<0||a>=n||mate[a]<0||int(nw.size())!=n||!t.backward||
           t.fixed!=a||t.remaining!=m||(overlay_row>=0&&overlay_row!=a))
            throw std::invalid_argument("bad conditional row");
        int b=-1;
        I64 best=FORBIDDEN;
        for(int j:cols){
            I64 w=nw[j],d=t.d[owner[j]];
            if(w==FORBIDDEN)continue;
            if(w < -MAX_WEIGHT || w > MAX_WEIGHT)
                throw std::overflow_error("conditional row range");
            if(d==INF)continue;
            I64 s=w-v[j]-d;
            if(s>best)best=s,b=j;
        }
        if(b<0)return false;
        const I64 expected=score+best-u[a];
        int h=owner[b];
        std::vector<int> path;
        for(int x=h;;x=t.parent[x]){
            if(x<0||x>=n||int(path.size())>=m)
                throw std::logic_error("bad reoptimization path");
            path.push_back(x);if(x==a)break;
        }
        // Use a clipped reverse-distance dual shift. K is large enough not
        // only to tighten the path but also to satisfy every changed edge
        // of row a, including ones with unreachable old owner.
        I64 K=t.d[h];
        for(int j:cols)if(nw[j]!=FORBIDDEN)
            K=std::max(K,nw[j]-v[j]-best);
        bool excessive=false;
        for(int x:rows){
            I64 p=std::min(t.d[x],K);
            int j=mate[x];u[x]-=p;v[j]+=p;
            excessive|=u[x]<-POT_LIMIT||u[x]>POT_LIMIT||v[j]<-POT_LIMIT||v[j]>POT_LIMIT;
        }
        for(int k=0;k+1<int(path.size());k++){
            int x=path[k],j=mate[path[k+1]];
            mate[x]=j;owner[j]=x;
        }
        mate[a]=b;owner[b]=a;u[a]=best;
        excessive|=u[a]<-POT_LIMIT||u[a]>POT_LIMIT;
        score=expected;
        overlay_row=a;overlay=nw;
        if(excessive){
            normalize_dual();
        }
        return true;
    }
    bool condition_row(int a,const std::vector<I64>& nw) {
        auto t=reverse(a);return condition_row(a,nw,t);
    }
    // Returns false ONLY when the requested edge has no perfect completion
    // (or is inactive). A Tree must correspond to the current parent state;
    // it can be applied to an unchanged copy.
    bool force(int a,int b,const Tree& t) {
        I64 loss=penalty(a,b,t);
        if(loss>=INF) return false;
        int h=owner[b],n=dimension(),m=size();
        I64 L=t.d[t.backward?h:a];
        const I64 expected=score-loss-weight(a,b);
        // Build the path h -> ... -> a in the OLD row graph.
        std::vector<int> path;
        if(t.backward) {
            for(int x=h;;x=t.parent[x]){
                if(x<0||x>=n||int(path.size())>=m)throw std::logic_error("bad reverse path");
                path.push_back(x);if(x==a)break;
            }
        } else {
            for(int x=a;;x=t.parent[x]){
                if(x<0||x>=n||int(path.size())>=m)throw std::logic_error("bad forward path");
                path.push_back(x);if(x==h)break;
            }
            std::reverse(path.begin(),path.end());
        }
        // p_x = -min(d(x,a),L) in reverse tree; +min(d(h,x),L)
        // in forward tree. In either case p_y-p_x <= r(x,M(y)).
        bool excessive=false;
        for(int x:rows) {
            I64 p=std::min(t.d[x],L);
            if(t.backward)p=-p;
            int j=mate[x];
            u[x]+=p;v[j]-=p;
            excessive|=(u[x]<-POT_LIMIT||u[x]>POT_LIMIT||v[j]<-POT_LIMIT||v[j]>POT_LIMIT);
        }
        // Shift the old columns towards the start of the path; then delete
        // row a and column b. The chosen edge's positive reduced cost vanishes
        // from the residual dual, while every surviving matched edge is tight.
        for(int k=0;k+1<int(path.size());k++) {
            int x=path[k],j=mate[path[k+1]];
            mate[x]=j;owner[j]=x;
        }
        mate[a]=-1;owner[b]=-1;
        rows.erase(std::find(rows.begin(),rows.end(),a));
        if(a==overlay_row){overlay_row=-1;overlay.clear();}
        cols.erase(std::find(cols.begin(),cols.end(),b));
        score=expected;
        if(excessive) {
            normalize_dual();
        }
        return true;
    }
};
} // namespace astra_inc
#endif
