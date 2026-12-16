#include <bits/stdc++.h>
using namespace std;
#pragma GCC optimize("O3")
namespace routing {
using I64 = long long;
using Seq = vector<int>;
using Clock = chrono::steady_clock;
constexpr int Max = 501;
constexpr I64 INF = (1LL << 61);
constexpr double rho = 2e-6;
const auto start = Clock::now();
double limit = 4.30;
double sec() {
    return chrono::duration<double>(Clock::now() - start).count();
}
uint64_t state = 20261208;
unsigned rng() {
    state ^= state >> 12;
    state ^= state << 25;
    state ^= state >> 27;
    return (state * 2685821657736338717ULL) >> 32;
}
int rnd(int count) {
    return (uint64_t(rng()) * count) >> 32;
}
double roll() {
    return (rng() + 0.5) / 4294967296.;
}
struct Reader {
    char buffer[65536];
    size_t offset = 0, size = 0;
    int next() {
        if (offset == size) {
            size = fread(buffer, 1, sizeof buffer, stdin);
            offset = 0;
            if (!size) return -1;
        }
        return buffer[offset++];
    }
    I64 number(bool fixed = false) {
        int c = next();
        while (c >= 0 && c <= ' ')
            c = next();
        I64 value = 0;
        while (c >= '0' && c <= '9') {
            value = 10 * value + c - '0';
            c = next();
        }
        if (!fixed) return value;
        value *= 1000;
        if (c == '.') {
            int place = 100;
            for (c = next(); c >= '0' && c <= '9'; c = next(), place /= 10)
                value += place * (c - '0');
        }
        return value;
    }
} input;
struct Link {
    int gain = 0, risk = 0;
    Link operator+(Link b) const { return {gain + b.gain, risk + b.risk}; }
    Link operator-(Link b) const { return {gain - b.gain, risk - b.risk}; }
};
struct Load {
    I64 tok = 0, fee = 0;
    Load operator+(Load b) const { return {tok + b.tok, fee + b.fee}; }
    Load operator-(Load b) const { return {tok - b.tok, fee - b.fee}; }
};
I64 flip(Load a, Load b) {
    return b.tok * a.fee - a.tok * b.fee;
}
int n, Q, Lo[Max], Hi[Max];
I64 capB, fixedBill;
double invB;
Load job[Max];
Link arc[Max][Max];
int packed[Max][Max];
Seq pre[Max], post[Max], topo;
bitset<Max> preds[Max], succs[Max];
bool freeRun = true, flat = true;
struct Sol {
    I64 bill = INF;
    Link arcs;
    double util() const {
        return log(max(1e-100, double(Q + arcs.gain))) - bill * invB - arcs.risk * rho;
    }
    bool beats(const Sol &other) const {
        if (bill == INF) return false;
        if (bill > capB || other.bill > capB) return bill < other.bill;
        return util() > other.util() + 1e-13;
    }
};
Sol bestSol, cheap;
Seq ans, backup;
bool readProblem() {
    n = input.number();
    if (n < 1 || n >= Max) return false;
    I64 initial = input.number();
    capB = input.number();
    invB = 1. / capB;
    for (int i = 0; i < n; ++i) {
        Q += input.number(true);
        job[i] = {input.number(), input.number()};
        fixedBill += initial * job[i].fee + input.number() * job[i].tok;
        if (flip(job[i], job[0])) flat = false;
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            arc[i][j].gain = input.number(true);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            auto &e = arc[i][j];
            e.risk = input.number(true);
            packed[i][j] = (e.gain << 13) + e.risk;
        }
    int m = input.number();
    freeRun = (m == 0);
    while (m--) {
        int u = input.number() - 1, v = input.number() - 1;
        post[u].push_back(v);
        pre[v].push_back(u);
    }
    vector<int> remainingParents(n);
    for (int u = 0; u < n; ++u) {
        Lo[u] = input.number() - 1;
        Hi[u] = input.number() - 1;
        freeRun &= Lo[u] == 0 && Hi[u] == n - 1;
        remainingParents[u] = pre[u].size();
        if (!remainingParents[u]) topo.push_back(u);
    }
    for (int i = 0; i < n; ++i) {
        if (i >= int(topo.size())) return false;
        int u = topo[i];
        Lo[u] = max(Lo[u], int(preds[u].count()));
        for (int v : post[u]) {
            preds[v] |= preds[u];
            preds[v].set(u);
            Lo[v] = max(Lo[v], Lo[u] + 1);
            if (!--remainingParents[v]) topo.push_back(v);
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        int v = topo[i];
        Hi[v] = min(Hi[v], n - 1 - int(succs[v].count()));
        for (int u : pre[v]) {
            succs[u] |= succs[v];
            succs[u].set(v);
            Hi[u] = min(Hi[u], Hi[v] - 1);
        }
        if (Hi[v] < Lo[v]) return false;
    }
    return true;
}
Sol eval(const Seq &path) {
    if (int(path.size()) != n) return {};
    Sol value{fixedBill, {}};
    I64 context = 0;
    bitset<Max> seen;
    int last = n;
    for (int k = 0; k < n; ++k) {
        int u = path[k];
        if (u < 0 || u >= n || seen[u] || Lo[u] > k || Hi[u] < k) return {};
        for (int v : pre[u])
            if (!seen[v]) return {};
        seen.set(u);
        value.bill += context * job[u].fee;
        context += job[u].tok;
        value.arcs = value.arcs + arc[last][u];
        last = u;
    }
    return value;
}
void keep(const Seq &path) {
    Sol v = eval(path);
    if (v.bill < cheap.bill) {
        cheap = v;
        backup = path;
    }
    if (v.beats(bestSol)) {
        bestSol = v;
        ans = path;
    }
}
bool smallProblem() {
    if (n > 20) return false;
    const int all = (1 << n) - 1;
    vector<int> prerequisiteMask(n), allowed(n), amount(all + 1);
    vector<I64> tail(all + 1, INF);
    for (int u = 0; u < n; ++u) {
        for (int v : pre[u])
            prerequisiteMask[u] |= 1 << v;
        for (int i = Lo[u]; i <= Hi[u]; ++i)
            allowed[i] |= 1 << u;
    }
    for (int mask = 1; mask <= all; ++mask)
        amount[mask] = amount[mask & (mask - 1)] + job[__builtin_ctz(mask)].tok;
    tail[all] = 0;
    for (int mask = all - 1; mask >= 0; --mask) {
        for (int s = allowed[__builtin_popcount(mask)] & ~mask; s; s &= s - 1) {
            int u = __builtin_ctz(s);
            if (!(prerequisiteMask[u] & ~mask))
                tail[mask] = min(tail[mask], tail[mask | (1 << u)] + amount[mask] * job[u].fee);
        }
    }
    Seq order;
    int mask = 0;
    for (int k = 0; k < n; ++k) {
        for (int s = allowed[k] & ~mask; s; s &= s - 1) {
            int u = __builtin_ctz(s), next = mask | (1 << u);
            if (!(prerequisiteMask[u] & ~mask) &&
                tail[mask] == tail[next] + amount[mask] * job[u].fee) {
                order.push_back(u);
                mask = next;
                break;
            }
        }
    }
    keep(order);
    if (n > 11) return false;
    order.clear();
    bool done = true;
    int calls = 0;
    auto dfs = [&](auto &&visit, int used, Sol cur, int prev) -> void {
        if ((++calls & 4095) == 0 && sec() > limit * .55) done = false;
        if (!done) return;
        if (used == all) {
            if (cur.beats(bestSol)) keep(order);
            return;
        }
        for (int s = allowed[order.size()] & ~used; s; s &= s - 1) {
            int u = __builtin_ctz(s), next = used | (1 << u);
            I64 bill = cur.bill + amount[used] * job[u].fee;
            if (prerequisiteMask[u] & ~used || bill + tail[next] > capB) continue;
            order.push_back(u);
            visit(visit, next, {bill, cur.arcs + arc[prev][u]}, u);
            order.pop_back();
            if (!done) break;
        }
    };
    dfs(dfs, 0, {fixedBill, {}}, n);
    return done;
}
Seq schedule(const Seq &hint, bool backwards, double focus) {
    vector<int> due(n), rel(n), slack(n), remainingParents(n), rank(n);
    for (int k = 0; k < n; ++k) {
        int u = hint[k];
        rank[u] = backwards ? n - 1 - k : k;
        rel[u] = backwards ? n - 1 - Hi[u] : Lo[u];
        due[u] = backwards ? n - 1 - Lo[u] : Hi[u];
        ++slack[due[u]];
        remainingParents[u] = (backwards ? post[u] : pre[u]).size();
    }
    for (int i = 0, total = 0; i < n; ++i) {
        total += slack[i];
        slack[i] = i + 1 - total;
    }
    Seq result;
    int last = n;
    double gainScale = max(1., Q + 80000. * (n - 1));
    for (int i = 0; i < n; ++i) {
        int bound = i;
        while (bound < n && slack[bound] > 0)
            ++bound;
        int pick = -1;
        double best = -1e100;
        for (int u = 0; u < n; ++u) {
            if (remainingParents[u] || rel[u] > i || due[u] > bound) continue;
            Link edge = backwards ? arc[u][last] : arc[last][u];
            double bid = -double(rank[u]) / n;
            if (focus > 0)
                bid += focus * (n * (edge.gain / gainScale - rho * edge.risk) + .04 * roll());
            if (bid > best) {
                best = bid;
                pick = u;
            }
        }
        if (pick < 0) return {};
        remainingParents[pick] = -1;
        for (int v : (backwards ? pre[pick] : post[pick]))
            --remainingParents[v];
        for (int j = i + 1; j < due[pick]; ++j)
            --slack[j];
        result.push_back(pick);
        last = pick;
    }
    if (backwards) reverse(result.begin(), result.end());
    return result;
}
Seq cover(bool backwards = false) {
    Seq parent(n, -1), visitedAt(n, -1);
    auto augment = [&](auto &&self, int u, int stamp) -> bool {
        for (int v : (backwards ? pre[u] : post[u]))
            if (visitedAt[v] != stamp) {
                visitedAt[v] = stamp;
                if (parent[v] < 0 || self(self, parent[v], stamp)) {
                    parent[v] = u;
                    return true;
                }
            }
        return false;
    };
    for (int u : topo)
        augment(augment, u, u);
    return parent;
}
Seq contract(Seq parent, bool backwards, bool &unique) {
    vector<Load> size(job, job + n);
    vector<Seq> blocks(n);
    for (int i = 0; i < n; ++i)
        blocks[i] = {i};
    Seq route;
    unique = true;
    for (int left = n; left; --left) {
        int u = -1;
        bool tie = false;
        for (int v = 0; v < n; ++v)
            if (!blocks[v].empty()) {
                I64 diff = u < 0 ? 0 : flip(size[u], size[v]);
                if (u < 0 || (backwards ? diff > 0 : diff < 0)) {
                    u = v;
                    tie = false;
                } else if (!diff)
                    tie = true;
            }
        if (tie) unique = false;
        auto &dest = parent[u] < 0 ? route : blocks[parent[u]];
        dest.insert(dest.end(), blocks[u].begin(), blocks[u].end());
        blocks[u].clear();
        if (parent[u] >= 0) size[parent[u]] = size[parent[u]] + size[u];
        for (int &p : parent)
            if (p == u) p = parent[u];
    }
    if (backwards) reverse(route.begin(), route.end());
    return route;
}
void interleave(const Seq &a, const Seq &b, double deadline, int rounds) {
    if (a.empty() || b.empty() || sec() >= deadline) return;
    const Seq *line[2] = {&a, &b};
    int side[Max], where[Max], requiredOtherPrefix[Max] = {};
    int count[2] = {int(a.size()), int(b.size())};
    I64 tok[2][Max] = {};
    for (int s = 0; s < 2; ++s)
        for (int j = 0; j < count[s]; ++j) {
            int u = (*line[s])[j];
            side[u] = s;
            where[u] = j;
            tok[s][j + 1] = tok[s][j] + job[u].tok;
        }
    for (int u = 0; u < n; ++u)
        for (int p : pre[u]) {
            if (side[u] != side[p])
                requiredOtherPrefix[u] = max(requiredOtherPrefix[u], where[p] + 1);
            else if (where[p] >= where[u])
                return;
        }
    const int stride = count[1] + 1, total = (count[0] + 1) * stride;
    struct Step {
        I64 extra;
        int u, to;
    };
    struct Cell {
        I64 low = INF;
        Step move[2];
        int transitionCount = 0;
    };
    vector<Cell> grid(total);
    grid.back().low = 0;
    for (int i = count[0]; i >= 0; --i) {
        for (int j = count[1]; j >= 0; --j) {
            const int pos = i + j, at = i * stride + j;
            auto &state = grid[at];
            for (int s = 0; s < 2; ++s) {
                int index = s ? j : i;
                if (index == count[s]) continue;
                int u = (*line[s])[index], to = at + (s ? 1 : stride);
                if (pos < Lo[u] || pos > Hi[u] || requiredOtherPrefix[u] > pos - index ||
                    grid[to].low == INF)
                    continue;
                I64 cost = job[u].fee * (tok[0][i] + tok[1][j]) + grid[to].low;
                state.low = min(state.low, cost);
                state.move[state.transitionCount++] = {cost, u, to};
            }
            for (int k = 0; k < state.transitionCount; ++k)
                state.move[k].extra -= state.low;
        }
    }
    if (grid[0].low == INF) return;
    I64 allowance = capB - fixedBill - grid[0].low;
    Seq path;
    for (int at = 0; at != total - 1;) {
        const auto &cell = grid[at];
        const Step &move = cell.move[cell.move[0].extra != 0];
        path.push_back(move.u);
        at = move.to;
    }
    keep(path);
    if (allowance < 0) return;
    vector<array<double, 2>> value(total);
    double weight = 1, low = 1, high = 0;
    for (int it = 0; it < rounds && sec() < deadline; ++it) {
        double gainScale = max(1, Q + bestSol.arcs.gain);
        auto edge = [&](int u, int v) { return arc[u][v].gain / gainScale - arc[u][v].risk * rho; };
        for (int at = total - 2; at >= 0; --at) {
            const auto &cell = grid[at];
            for (int k = 0; k < cell.transitionCount; ++k) {
                const Step &x = cell.move[k];
                const auto &child = grid[x.to];
                double future = child.transitionCount ? -1e100 : 0.;
                for (int h = 0; h < child.transitionCount; ++h)
                    future = max(future, edge(x.u, child.move[h].u) + value[x.to][h]);
                value[at][k] = future - weight * x.extra * invB;
            }
        }
        int last = n;
        I64 budgetLeft = allowance;
        path.clear();
        bool constrained = false;
        for (int at = 0; at != total - 1;) {
            auto &cell = grid[at];
            int k = 0;
            if (cell.transitionCount == 2) {
                k = value[at][1] + edge(last, cell.move[1].u) >
                    value[at][0] + edge(last, cell.move[0].u);
                if (cell.move[k].extra > budgetLeft) {
                    constrained = true;
                    k ^= 1;
                }
            }
            auto x = cell.move[k];
            budgetLeft -= x.extra;
            last = x.u;
            path.push_back(last);
            at = x.to;
        }
        keep(path);
        if (constrained)
            low = weight;
        else if (weight > 1)
            high = weight;
        else if (Q + bestSol.arcs.gain == gainScale)
            break;
        else
            continue;
        weight = high ? sqrt(low * high) : low * 6;
        if (high && high < 1.00001 * low) break;
    }
}
bool weave(Seq roots, const Seq &next) {
    int a[3][Max], l[3] = {}, id[Max], at[Max], need[Max][3] = {};
    I64 sum[3][Max] = {};
    for (int j = 0; j < 3; j++) {
        a[j][0] = n;
        for (int u = roots[j]; u >= 0; u = next[u]) {
            int h = ++l[j];
            a[j][h] = u;
            id[u] = j;
            at[u] = h;
            sum[j][h] = sum[j][h - 1] + job[u].tok;
        }
    }
    for (int u = 0; u < n; u++)
        for (int v : pre[u])
            need[u][id[v]] = max(need[u][id[v]], at[v]);
    int s[] = {1, l[0] + 1, (l[0] + 1) * (l[1] + 1)}, N = s[2] * (l[2] + 1), M = 2 * s[2];
    vector<array<unsigned char, 3>> from(N);
    vector<array<double, 3>> dp(M);
    double gainScale = max(1, Q + 70000 * (n - 1)), fee = 1;
    for (int pass = 0; pass < 9 && sec() < limit * .55; pass++) {
        int x[3];
        for (int z = 1; z < N; z++) {
            if (!(z & 32767) && sec() > limit * .65) return false;
            x[0] = z % s[1];
            x[1] = z / s[1] % (l[1] + 1);
            x[2] = z / s[2];
            int k = x[0] + x[1] + x[2] - 1;
            I64 t = sum[0][x[0]] + sum[1][x[1]] + sum[2][x[2]];
            for (int i = 0; i < 3; i++) {
                double &best = dp[z % M][i];
                best = -1e90;
                int u = a[i][x[i]];
                if (u == n || k < Lo[u] || k > Hi[u]) continue;
                if (need[u][0] > x[0] || need[u][1] > x[1] || need[u][2] > x[2]) continue;
                auto &p = dp[(z - s[i]) % M];
                for (int j = 0; j < 3; j++) {
                    Link e = arc[a[j][x[j] - (i == j)]][u];
                    double d = (!k ? 0 : p[j]) + e.gain / gainScale - e.risk * rho;
                    if (d > best) {
                        best = d;
                        from[z][i] = j;
                    }
                }
                best -= (t - job[u].tok) * job[u].fee * invB * fee;
            }
        }
        auto &v = dp[(N - 1) % M];
        int i = max_element(v.begin(), v.end()) - v.begin();
        if (v[i] < -1e80) return false;
        Seq q(n);
        for (int z = N - 1, k = n; z;) {
            q[--k] = a[i][x[i]--];
            int j = from[z][i];
            z -= s[i];
            i = j;
        }
        Sol r = eval(q);
        keep(q);
        if (r.bill > capB) {
            fee *= 10;
            continue;
        }
        if (fee > 1) return false;
        if (gainScale == Q + r.arcs.gain) return true;
        gainScale = max(1, Q + r.arcs.gain);
    }
    return false;
}
double prices[2][Max], rate = 1;
bool pr;
template <class F> void auctions(F c, double chance, int rounds, double last) {
    double rows[2][Max] = {};
    for (int h = 0; h < rounds && sec() < last; h++) {
        int a = h & 1;
        for (int i = 0; i < n; i++) {
            double best[10] = {};
            for (int j = 0; j < n; j++)
                if (i != j) {
                    double q = (a ? c(j, i) : c(i, j)) - rows[1 - a][j];
                    if (q <= best[9]) continue;
                    int k = 9;
                    while (k && q > best[k - 1])
                        best[k] = best[k - 1], k--;
                    best[k] = q;
                }
            double v = best[9];
            for (int k = 8; k >= 0; k--)
                v += (best[k] - v) * chance;
            rows[a][i] += (v - rows[a][i]) * .76;
        }
    }
    memcpy(prices, rows, sizeof rows);
}
void braid(Seq roots, const Seq &next, int width, double fee, double endAt, bool rev,
           double chainBias) {
    int m = roots.size();
    if (m < 2 || m > 96 || sec() >= endAt) return;
    int nx[Max], id[Max], due[Max], releaseTime[Max], remain[Max] = {};
    Seq line[96];
    Load suf[Max];
    for (int i = 0; i < m; i++) {
        auto &l = line[i];
        for (int u = roots[i]; u >= 0; u = next[u])
            l.push_back(u);
        if (rev) reverse(l.begin(), l.end());
        int last = n;
        for (int j = int(l.size()) - 1; j >= 0; --j) {
            int u = l[j];
            nx[u] = last;
            id[u] = i;
            due[u] = rev ? n - 1 - Lo[u] : Hi[u];
            releaseTime[u] = rev ? n - 1 - Hi[u] : Lo[u];
            Load a = job[u];
            if (rev) swap(a.fee, a.tok);
            suf[u] = suf[last] + a;
            remain[u] = remain[last] + 1;
            last = u;
        }
    }
    static I64 D[Max][Max], extra[Max][Max];
    static double link[Max][Max];
    double gainScale = max(1, Q + max(bestSol.arcs.gain, 60000 * (n - 1)));
    I64 base = fixedBill;
    for (int i = 0; i < m; i++)
        for (int u : line[i]) {
            base += (suf[u].tok - suf[nx[u]].tok) * suf[nx[u]].fee;
        }
    for (int i = 0; i < m; i++)
        for (int j = 0; j < i; j++) {
            for (int a = int(line[i].size()) - 1; a >= 0; a--)
                for (int b = int(line[j].size()) - 1; b >= 0; b--) {
                    int u = line[i][a], v = line[j][b];
                    auto first = [&](int x, int y) {
                        if ((rev ? succs[x] : preds[x])[y] || releaseTime[x] >= due[y]) return INF;
                        return D[nx[x]][y] + (suf[x].tok - suf[nx[x]].tok) * suf[y].fee;
                    };
                    I64 x = first(u, v), y = first(v, u), z = min(x, y);
                    D[u][v] = D[v][u] = z;
                    extra[u][v] = x - z;
                    extra[v][u] = y - z;
                }
            base += D[line[i][0]][line[j][0]];
        }
    for (int u = 0; u <= n; u++)
        for (int v = 0; v <= n; v++) {
            Link e = rev ? arc[v][u] : arc[u][v];
            link[u][v] = e.gain / gainScale - e.risk * rho;
        }
    if (m >= 5 && m <= 25) {
        auctions(
            [&](int i, int j) {
                return (rev ? preds[j][i] : preds[i][j]) || releaseTime[i] + 1 > due[j] ||
                               releaseTime[j] > due[i] + 1
                           ? 0.
                           : link[i][j];
            },
            .175, 6, endAt);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                link[i][j] -= .46 * (prices[0][i] + prices[1][j]);
    }
    static double A[Max][Max], Z[Max][Max], P[Max][Max];
    bool efit = m >= 5 && m <= 25;
    if (efit) {
        double T = rev ? .031 : .023;
        auto sum = [&](double x, double y) {
            double g = abs(x - y) / T;
            return max(x, y) + (g > 20 ? 0 : T * log1p(exp(-g)));
        };
        auto tax = [&](int x, int y) { return extra[x][y] * invB * n * fee; };
        auto chance = [&](int p, int q) {
            if ((rev ? succs[p] : preds[p])[q] || releaseTime[p] + 1 > due[q] ||
                releaseTime[q] > due[p] + 1)
                return -1e7;
            double c = tax(p, q) + tax(q, nx[p]);
            return n * link[p][q] - c - (rev ? .12 : .13) - .11 * min(c, .25);
        };
        for (int i = 0; i < m; i++)
            for (int j = 0; j < i; j++)
                for (int a = int(line[i].size()) - 1; a >= 0; a--)
                    for (int b = int(line[j].size()) - 1; b >= 0; b--) {
                        int u = line[i][a], v = line[j][b], x = nx[u], y = nx[v];
                        double b1 = tax(u, v), b2 = tax(v, u);
                        double f = sum(A[x][v] - b1, A[u][y] - b2);
                        double g = sum(sum(Z[x][v] - b1, Z[u][y] - b2),
                                       Z[x][y] + sum(chance(u, v), chance(v, u)));
                        A[u][v] = A[v][u] = f;
                        Z[u][v] = Z[v][u] = g;
                        P[u][v] = .46 * (g - f - Z[x][v] + A[x][v]) / n;
                        P[v][u] = .46 * (g - f - Z[u][y] + A[u][y]) / n;
                    }
    }
    struct End {
        double val;
        int prev, last;
        I64 cost;
    };
    const End nil{-1e90, -1, n, 0};
    struct State {
        unsigned short head[96];
        uint64_t key;
        End top, alt;
    };
    struct Item {
        uint64_t key;
        End top, alt;
        int src, i;
        double merit;
    };
    struct Record {
        int prev, u;
    };
    vector<Record> hist;
    hist.reserve(2 * width * n);
    State first{};
    first.alt = nil;
    first.top = {0, -1, n, base};
    for (int i = 0; i < m; i++)
        first.head[i] = line[i][0];
    vector<State> layer(1, first), fresh;
    int size = 1;
    while (size < 2 * m * width)
        size *= 2;
    struct Slot {
        uint64_t key;
        int stamp, index;
    };
    vector<Slot> slots(size, {0, -1, 0});
    vector<Item> buf;
    buf.reserve(m * width);
    uint64_t hashval[Max], seed = 67438199;
    for (int i = 0; i < n; i++) {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        hashval[i] = seed;
    }
    double unit = fee * invB;
    double bias[Max];
    for (int u = 0; u < n; u++)
        bias[u] = log(remain[u]) * chainBias / n;
    for (int k = 0; k < n; k++) {
        if (sec() > endAt) return;
        buf.clear();
        for (int s = 0; s < int(layer.size()); s++) {
            const auto &p = layer[s];
            auto a = p.head;
            int force = -1;
            for (int i = 0; i < m; i++)
                if (a[i] != n && due[a[i]] <= k) {
                    if (force != -1 || due[a[i]] < k) {
                        force = -2;
                        break;
                    }
                    force = i;
                }
            if (force == -2) continue;
            for (int i = force < 0 ? 0 : force; i < (force < 0 ? m : force + 1); i++) {
                int u = a[i];
                if (u == n || releaseTime[u] > k) continue;
                bool ok = true;
                for (int v : (rev ? post[u] : pre[u]))
                    if (remain[a[id[v]]] >= remain[v]) {
                        ok = false;
                        break;
                    }
                if (!ok) continue;
                I64 c = 0;
                double hold = 0;
                for (int j = 0; j < m; j++) {
                    int v = a[j];
                    c += extra[u][v];
                    if (efit) hold += P[u][v];
                }
                double x = p.top.cost + c <= capB ? p.top.val + link[p.top.last][u] : -1e90;
                double y = p.alt.cost + c <= capB ? p.alt.val + link[p.alt.last][u] : -1e90;
                if (max(x, y) < -1e80) continue;
                const auto &q = x >= y ? p.top : p.alt;
                End e{max(x, y) - c * unit + bias[u] - hold, q.prev, u, q.cost + c};
                uint64_t key = p.key ^ hashval[u];
                int h = key & (size - 1);
                while (slots[h].stamp == k && slots[h].key != key)
                    h = (h + 1) & (size - 1);
                if (slots[h].stamp != k) {
                    slots[h] = {key, k, int(buf.size())};
                    buf.push_back({key, e, nil, s, i, e.val});
                } else {
                    auto &b = buf[slots[h].index];
                    if (e.val > b.top.val) {
                        b.alt = b.top;
                        b.top = e;
                        b.merit = e.val;
                    } else if (e.val > b.alt.val)
                        b.alt = e;
                }
            }
        }
        if (buf.empty()) return;
        if (int(buf.size()) > width) {
            nth_element(buf.begin(), buf.begin() + width, buf.end(),
                        [](auto &a, auto &b) { return a.merit > b.merit; });
            buf.resize(width);
        }
        fresh.resize(buf.size());
        for (int j = 0; j < int(buf.size()); j++) {
            auto &b = buf[j];
            auto &t = fresh[j];
            t = layer[b.src];
            t.key = b.key;
            t.head[b.i] = nx[t.head[b.i]];
            t.top = b.top;
            t.alt = b.alt;
            for (auto e : {&t.top, &t.alt})
                if (e->val > -1e80) {
                    hist.push_back({e->prev, e->last});
                    e->prev = hist.size() - 1;
                }
        }
        layer.swap(fresh);
    }
    for (auto e : {layer[0].top, layer[0].alt})
        if (e.val > -1e80) {
            Seq path;
            for (int k = e.prev; k >= 0; k = hist[k].prev)
                path.push_back(hist[k].u);
            if (!rev) reverse(path.begin(), path.end());
            keep(path);
        }
}
bool initialize() {
    Seq seedOrder = topo;
    stable_sort(seedOrder.begin(), seedOrder.end(), [](int x, int y) { return Hi[x] < Hi[y]; });
    keep(schedule(seedOrder, false, 0));
    keep(topo);
    if (n == 1 || equal(Lo, Lo + n, Hi)) return bestSol.bill <= capB;
    if (smallProblem()) return true;
    Seq parent = cover();
    Seq next(n, -1), roots;
    for (int u = 0; u < n; ++u) {
        if (parent[u] < 0)
            roots.push_back(u);
        else
            next[parent[u]] = u;
    }
    if (roots.size() == 1) return bestSol.bill <= capB;
    if (roots.size() == 3 && weave(roots, next)) return true;
    int span = 0;
    for (int u = 0; u < n; u++)
        span += Hi[u] - Lo[u];
    if (roots.size() >= 4 && int(roots.size()) <= min(96, max(24, n / 6)) && span > 60 * n) {
        int m = roots.size();
        int width = min({9000, 41000 / m, 975000 / (m * m)});
        for (int z = 0; z < 3 && sec() < 1.6; z++) {
            braid(roots, next, z ? width : width / 3, z == 2 ? 1.1 : 1., 2.35, z == 1,
                  z == 1   ? .15
                  : z == 2 ? .09
                           : .045);
        }
    }
    if (roots.size() == 2) {
        Seq line[2];
        for (int s = 0; s < 2; ++s)
            for (int u = roots[s]; u >= 0; u = next[u])
                line[s].push_back(u);
        interleave(line[0], line[1], min(limit * .65, sec() + .25), 22);
    }
    if (flat) return false;
    Seq rank(n);
    for (int k = 0; k < n; ++k)
        rank[topo[k]] = k;
    for (int mode = 0; mode < 14 && sec() < limit * .25; ++mode) {
        bool back = mode % 2;
        Seq forest(n, -1);
        if (mode == 0)
            forest = parent;
        else if (mode == 1)
            forest = cover(true);
        else
            for (int u = 0; u < n; ++u) {
                const auto &options = back ? post[u] : pre[u];
                for (int p : options) {
                    int &old = forest[u];
                    if (old < 0 || (back ? rank[p] < rank[old] : rank[p] > rank[old])) old = p;
                }
            }
        bool unique = false;
        Seq path = contract(forest, back, unique);
        for (int i = 0; i < n; ++i)
            rank[path[i]] = i;
        Sol v = eval(path);
        keep(path);
        if (v.bill == capB && unique) return true;
        if (v.bill > capB) {
            keep(schedule(path, back, 0));
            keep(schedule(path, !back, 0));
        }
        if (bestSol.bill <= capB && mode >= 2) break;
    }
    stable_sort(seedOrder.begin(), seedOrder.end(),
                [](int x, int y) { return flip(job[x], job[y]) > 0; });
    keep(schedule(seedOrder, false, 0));
    keep(schedule(seedOrder, true, 0));
    return false;
}
bool doneDP = false;
Seq matching(double gainScale, double fee, double noise, double endAt,
             const vector<Seq> &pieces = {}) {
    const bool reduced = !pieces.empty();
    int m = reduced ? int(pieces.size()) : n + 1;
    auto expand = [&](const Seq &next) {
        Seq path;
        path.reserve(n);
        for (int u = next[m - 1]; u != m - 1; u = next[u]) {
            if (!reduced)
                path.push_back(u);
            else
                path.insert(path.end(), pieces[u].begin(), pieces[u].end());
        }
        return path;
    };
    vector<double> costs(m * m);
    auto cost = [&](int u, int v) -> double & { return costs[u * m + v]; };
    for (int u = 0; u < m; ++u)
        for (int v = 0; v < m; ++v) {
            if (u == v) {
                cost(u, v) = 1e10;
                continue;
            }
            if (reduced) {
                Link e = arc[pieces[u].back()][pieces[v].front()];
                cost(u, v) = rho * e.risk - e.gain / gainScale;
                continue;
            }
            double w = rho * arc[u][v].risk - arc[u][v].gain / gainScale;
            if (u < n && v < n) {
                if (preds[u][v] || Lo[u] + 1 > Hi[v] || Hi[u] + 1 < Lo[v]) w += 5.;
                w += fee * max(0LL, -flip(job[u], job[v])) * invB;
            }
            cost(u, v) = w + noise * roll() / n;
        }
    vector<int> owner(m, -1), next(m, -1), prev(m);
    vector<double> potential(m), distance(m);
    vector<char> done(m);
    vector<char> locked(m), forbidden(m * m);
    auto augment = [&](int startRow, double cutoff = 1e70) -> bool {
        fill(distance.begin(), distance.end(), 1e80);
        fill(done.begin(), done.end(), 0);
        int u = startRow, target = -1;
        double length = 0;
        while (u != -1) {
            double base = u == startRow ? 0 : length - cost(u, next[u]) + potential[next[u]];
            int v = -1;
            for (int j = 0; j < m; ++j)
                if (!done[j] && !locked[j]) {
                    double d = base + cost(u, j) - potential[j];
                    if (!forbidden[u * m + j] && d < distance[j]) {
                        distance[j] = d;
                        prev[j] = u;
                    }
                    if (v < 0 || distance[j] < distance[v] ||
                        (distance[j] == distance[v] && owner[j] < 0))
                        v = j;
                }
            if (v < 0 || distance[v] > 1e60 || distance[v] > cutoff + 1e-12) return false;
            length = distance[v];
            done[v] = 1;
            target = v;
            u = owner[v];
        }
        for (int j = 0; j < m; ++j)
            if (done[j]) potential[j] += distance[j] - length;
        while (target >= 0) {
            u = prev[target];
            owner[target] = u;
            swap(next[u], target);
        }
        return true;
    };
    for (int row = 0; row < m; ++row) {
        if ((row & 15) == 0 && sec() >= endAt) return {};
        if (!augment(row)) return {};
    }
    if (flat && fee == 0 && noise == 0 && gainScale == Q + bestSol.arcs.gain) {
        double internal = 0;
        if (reduced)
            for (auto &path : pieces)
                for (int i = 1; i < int(path.size()); ++i) {
                    Link e = arc[path[i - 1]][path[i]];
                    internal += rho * e.risk - e.gain / gainScale;
                }
        int explored = 0;
        bool complete = true;
        double leafBound = -1e100;
        auto solve = [&](auto &&dfs, int depth) -> void {
            if (sec() >= endAt || depth > 40 || ++explored > 40000) {
                complete = false;
                return;
            }
            double sum = internal;
            for (int i = 0; i < m; ++i)
                sum += cost(i, next[i]);
            double upper = log(gainScale) - 1. + Q / gainScale - sum - cheap.bill * invB;
            if (upper <= bestSol.util() + 1e-12) return;
            vector<int> cycle;
            bitset<Max> seen;
            for (int i = 0; i < m; ++i)
                if (!seen[i]) {
                    int size = 0;
                    vector<int> change;
                    for (int u = i; !seen[u]; u = next[u]) {
                        seen.set(u);
                        ++size;
                        if (!locked[next[u]]) change.push_back(u);
                    }
                    if (size == m) {
                        leafBound = max(leafBound, upper);
                        keep(expand(next));
                        return;
                    }
                    if (change.empty()) return;
                    if (cycle.empty() || change.size() < cycle.size()) cycle = move(change);
                }
            auto oldNext = next, oldOwner = owner;
            auto oldPotential = potential;
            int fixed = 0;
            for (int u : cycle) {
                if (sec() >= endAt || explored > 40000) {
                    complete = false;
                    break;
                }
                int v = next[u];
                next[u] = owner[v] = -1;
                forbidden[u * m + v] = 1;
                double cutoff = cost(u, v) - potential[v] + upper - bestSol.util();
                if (augment(u, cutoff)) dfs(dfs, depth + 1);
                forbidden[u * m + v] = 0;
                next = oldNext;
                owner = oldOwner;
                potential = oldPotential;
                locked[v] = 1;
                ++fixed;
            }
            for (int k = 0; k < fixed; ++k)
                locked[next[cycle[k]]] = 0;
        };
        solve(solve, 0);
        if (complete && !reduced && leafBound <= bestSol.util() + 1e-11) doneDP = true;
    }
    struct Join {
        double loss;
        int a, b, c, d;
        bool operator<(const Join &x) const { return loss > x.loss; }
    };
    vector<int> label(m, -1);
    int components = 0;
    for (int i = 0; i < m; ++i)
        if (label[i] < 0) {
            for (int j = i; label[j] < 0; j = next[j])
                label[j] = components;
            ++components;
        }
    priority_queue<Join> heap;
    auto offer = [&](int u, int v) {
        if (label[u] == label[v]) return;
        int x = next[u], y = next[v];
        heap.push({cost(u, y) + cost(v, x) - cost(u, x) - cost(v, y), u, v, x, y});
    };
    if (components > 1)
        for (int u = 0; u < m; ++u)
            for (int v = 0; v < u; ++v)
                offer(u, v);
    while (components > 1) {
        if (sec() >= endAt || heap.empty()) return {};
        auto [loss, u, v, x, y] = heap.top();
        heap.pop();
        if (label[u] == label[v] || next[u] != x || next[v] != y) continue;
        int old = label[v];
        for (int &id : label)
            if (id == old) id = label[u];
        swap(next[u], next[v]);
        --components;
        for (int i = 0; i < m; ++i) {
            offer(u, i);
            offer(v, i);
        }
    }
    return expand(next);
}
void repairFragments(double endAt) {
    if (n < 12) return;
    vector<double> rank(n);
    Seq cuts(n - 1);
    iota(cuts.begin(), cuts.end(), 1);
    for (int iter = 0; sec() < endAt; ++iter) {
        double gainScale = max(1, Q + bestSol.arcs.gain);
        int size = min(n - 1, 25 + rnd(min(n, 120)));
        int center = rnd(n), pivot = ans[center];
        auto edge = [&](int u, int v) {
            return n * (arc[u][v].gain / gainScale - rho * arc[u][v].risk);
        };
        for (int i = 1; i < n; ++i) {
            int u = ans[i - 1], v = ans[i];
            double z = roll();
            switch (iter % 4) {
            case 0:
                z += 3. * edge(u, v);
                break;
            case 1:
                z -= 2. * max({edge(u, pivot), edge(pivot, u), edge(v, pivot), edge(pivot, v)});
                break;
            case 2:
                z += edge(u, v) + (abs(i - center) <= size / 3 ? -.85 : 0.);
                break;
            default:
                break;
            }
            rank[i] = z;
        }
        if (size < n - 1)
            nth_element(cuts.begin(), cuts.begin() + size, cuts.end(),
                        [&](int a, int b) { return rank[a] < rank[b]; });
        bitset<Max> split;
        for (int i = 0; i < size; ++i)
            split.set(cuts[i]);
        vector<Seq> piece(1);
        for (int i = 0; i < n; ++i) {
            if (split[i]) piece.emplace_back();
            piece.back().push_back(ans[i]);
        }
        piece.push_back({n});
        keep(matching(gainScale, 0., 0., min(endAt, sec() + .014), piece));
    }
}
struct Node {
    I64 tok, suffix;
    int begin, end;
};
struct Edge {
    int u, to;
    I64 extra;
    double value;
};
double marginal = 1;
double upperLog = numeric_limits<double>::infinity();
bool settled() {
    return bestSol.bill <= capB && upperLog <= bestSol.util() + 1e-11;
}
void solveNetwork(vector<Node> &net, vector<Edge> &arcs, double endAt, bool revTime = false,
                  bool full = false) {
    auto submit = [&](const Seq &order, I64 = INF) {
        if (revTime)
            keep(Seq(order.rbegin(), order.rend()));
        else
            keep(order);
    };
    int end = net.size() - 1;
    net[end].suffix = 0;
    for (int i = end - 1; i >= 0; --i) {
        Node &node = net[i];
        int keep = node.begin;
        for (int j = node.begin; j < node.end; ++j) {
            Edge x = arcs[j];
            if (net[x.to].suffix == INF) continue;
            x.extra += net[x.to].suffix;
            node.suffix = min(node.suffix, x.extra);
            arcs[keep++] = x;
        }
        node.end = keep;
        for (int j = node.begin; j < node.end; ++j)
            arcs[j].extra -= node.suffix;
    }
    if (net[0].suffix >= INF) return;
    const I64 cap = capB - fixedBill - net[0].suffix;
    Seq path;
    path.reserve(n);
    for (int i = 0; i != end;) {
        int e = net[i].begin;
        while (arcs[e].extra)
            ++e;
        path.push_back(arcs[e].u);
        i = arcs[e].to;
    }
    submit(path, capB - cap);
    if (cap < 0) return;
    vector<I64> spent(net.size(), INF);
    spent[0] = 0;
    int used = 0;
    for (int i = 0; i < end; ++i) {
        auto &node = net[i];
        int begin = node.begin;
        node.begin = used;
        if (spent[i] <= cap)
            for (int j = begin; j < node.end; ++j) {
                Edge x = arcs[j];
                I64 cost = spent[i] + x.extra;
                if (cost > cap) continue;
                spent[x.to] = min(spent[x.to], cost);
                arcs[used++] = x;
            }
        node.end = used;
    }
    arcs.resize(used);
    double lambda = marginal, lo = 1, hi = 0;
    double lowGain = 0, highGain = 0;
    I64 lowCost = -1, highCost = -1;
    double gainScale = max(1, Q + bestSol.arcs.gain);
    auto reward = [&](int u, int v) {
        if (revTime) swap(u, v);
        return arc[u][v].gain / gainScale - rho * arc[u][v].risk;
    };
    double lambdaUsed = 1;
    for (int pass = 0; pass < 17 && sec() < endAt; ++pass) {
        for (int i = end - 1; i >= 0; --i) {
            if ((i & 4095) == 0 && sec() >= endAt) return;
            const auto &node = net[i];
            for (int j = node.begin; j < node.end; ++j) {
                Edge &x = arcs[j];
                const auto &dest = net[x.to];
                double best = x.to == end ? 0. : -1e80;
                for (int p = dest.begin; p < dest.end; ++p)
                    best = max(best, arcs[p].value + reward(x.u, arcs[p].u));
                x.value = best - lambda * invB * x.extra;
            }
        }
        lambdaUsed = lambda;
        int prevJob = n;
        I64 demand = 0;
        double gain = 0;
        for (int i = 0; i != end;) {
            const Node &node = net[i];
            int choice = node.begin;
            double best = -1e80;
            for (int p = node.begin; p < node.end; ++p) {
                double d = arcs[p].value + reward(prevJob, arcs[p].u);
                if (d > best) {
                    best = d;
                    choice = p;
                }
            }
            const auto &x = arcs[choice];
            demand += x.extra;
            gain += reward(prevJob, x.u);
            prevJob = x.u;
            i = x.to;
        }
        I64 left = cap;
        path.clear();
        int last = n;
        for (int i = 0; i != end;) {
            const Node &node = net[i];
            int choice = -1;
            double best = -1e80;
            for (int p = node.begin; p < node.end; ++p) {
                double d = arcs[p].value + reward(last, arcs[p].u);
                if (d > best && arcs[p].extra <= left) {
                    best = d;
                    choice = p;
                }
            }
            auto &x = arcs[choice];
            path.push_back(x.u);
            left -= x.extra;
            last = x.u;
            i = x.to;
        }
        submit(path, capB - left);
        if (full) {
            double bound = log(gainScale) - 1. + Q / gainScale + gain +
                           invB * (double(cap) - capB - lambda * demand + (lambda - 1) * cap);
            upperLog = min(upperLog, bound);
            if (settled()) return;
            if (demand <= cap && (lambda == 1 || demand == cap) &&
                gainScale != max(1, Q + bestSol.arcs.gain) && pass < 4) {
                gainScale = max(1, Q + bestSol.arcs.gain);
                lambda = lo = 1;
                hi = 0;
                lowCost = highCost = -1;
                continue;
            }
        }
        if (demand > cap) {
            lo = lambda;
            lowGain = gain;
            lowCost = demand;
        } else {
            hi = lambda;
            highGain = gain;
            highCost = demand;
            if (lambda == 1 || demand == cap) break;
        }
        if (!hi)
            lambda = lo * 8;
        else if (lowCost < 0)
            lambda = max(1., hi / 4);
        else {
            lambda = (lowGain - highGain) * capB / (lowCost - highCost);
            if (hi <= lo * 1.000001 || lambda <= lo * (1. + 1e-9) || lambda >= hi * (1. - 1e-9))
                break;
        }
    }
    lambda = marginal = lambdaUsed;
    if (lambda <= 1 || sec() >= endAt || cap == 0 || gainScale <= 1) return;
    const double offset = log(gainScale) - 1. + Q / gainScale - (capB - cap) * invB;
    double target = bestSol.util() - offset;
    struct Label {
        double reward;
        I64 money;
        int next;
    };
    vector<int> first(arcs.size(), -1);
    vector<Label> labels;
    labels.reserve(65536);
    path.clear();
    int calls = 0;
    bool stop = false;
    auto explore = [&](auto &&go, int node, int prev, I64 cash, double score) -> void {
        if ((++calls & 2047) == 0 && (sec() >= endAt || calls >= 350000)) {
            stop = true;
            return;
        }
        if (node == end) {
            if (score > target + 1e-12) {
                submit(path);
                target = bestSol.util() - offset;
            }
            return;
        }
        pair<double, int> choices[64];
        int count = 0;
        for (int p = net[node].begin; p < net[node].end; ++p) {
            const Edge &x = arcs[p];
            if (x.extra > cash) continue;
            double value = reward(prev, x.u) + x.value;
            if (score + value + (lambda - 1) * cash * invB <= target + 1e-12) continue;
            if (count == 64) break;
            int j = count++;
            while (j && choices[j - 1].first < value) {
                choices[j] = choices[j - 1];
                --j;
            }
            choices[j] = {value, p};
        }
        for (int k = 0; k < count && !stop; ++k) {
            int p = choices[k].second;
            const Edge &x = arcs[p];
            I64 rest = cash - x.extra;
            double updated = score + reward(prev, x.u) - x.extra * invB;
            bool dominated = false;
            int *link = &first[p], seen = 0;
            while (*link >= 0 && seen++ < 32) {
                Label &z = labels[*link];
                if (z.money >= rest && z.reward >= updated) {
                    dominated = true;
                    break;
                }
                if (z.money <= rest && z.reward <= updated)
                    *link = z.next;
                else
                    link = &z.next;
            }
            if (dominated) continue;
            labels.push_back({updated, rest, first[p]});
            first[p] = int(labels.size()) - 1;
            path.push_back(x.u);
            go(go, x.to, x.u, rest, updated);
            path.pop_back();
        }
    };
    explore(explore, 0, n, cap, 0.);
}
void exactLayers(double endAt) {
    using Set = bitset<Max>;
    if (freeRun && n > 16) return;
    int peak = 0;
    for (int k = 0; k < n; ++k) {
        int width = 0;
        for (int u = 0; u < n; ++u)
            width += Lo[u] <= k && Hi[u] >= k;
        peak = max(peak, width);
    }
    if (peak > 32 && n > 20) {
        Seq parent = cover();
        if (count(parent.begin(), parent.end(), -1) > 4) return;
    }

    // 单价累加至多 500 万，长度累加至多 2500 万。相乘前用 Load 转为 64 位。
    struct Prefix {
        Set used;
        uint64_t key;
    };
    uint64_t hashes[Max];
    uint64_t seed = 913187;
    for (int u = 0; u < n; ++u) {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        hashes[u] = seed;
    }
    vector<Prefix> layer(1), fresh;
    vector<Node> net(1, {0, INF, 0, 0});
    vector<Edge> arcs;
    vector<int> table(65536, -1), stamp(65536, -1);
    int base = 0;
    for (int k = 0; k < n; ++k) {
        Seq deadlineOrder;
        int due = 0;
        for (int u = 0; u < n; ++u)
            if (Lo[u] <= k && Hi[u] >= k) {
                deadlineOrder.push_back(u);
                if (Hi[u] == k) ++due;
            }
        sort(deadlineOrder.begin(), deadlineOrder.end(), [](int a, int b) { return Hi[a] < Hi[b]; });
        fresh.clear();
        int startNext = net.size();
        for (const auto &p : layer) {
            if ((base & 255) == 0 && (sec() > endAt || arcs.size() > 680000 || net.size() > 240000))
                return;
            net[base].begin = int(arcs.size());
            int forced = -1;
            for (int j = 0; j < due; ++j)
                if (!p.used[deadlineOrder[j]]) {
                    if (forced >= 0) {
                        forced = -2;
                        break;
                    }
                    forced = deadlineOrder[j];
                }
            int branches = 0;
            if (forced != -2)
                for (int u : deadlineOrder) {
                    if (forced >= 0 && Hi[u] > k) break;
                    if (p.used[u] || (preds[u] & ~p.used).any()) continue;
                    if (++branches > 30) return;
                    Set add = p.used;
                    add.set(u);
                    uint64_t key = p.key ^ hashes[u];
                    int h = key & 65535;
                    while (stamp[h] == k && fresh[table[h]].used != add)
                        h = (h + 1) & 65535;
                    if (stamp[h] != k) {
                        if (fresh.size() >= 25000) return;
                        stamp[h] = k;
                        table[h] = int(fresh.size());
                        fresh.push_back({add, key});
                        net.push_back({net[base].tok + job[u].tok, INF, 0, 0});
                    }
                    arcs.push_back({u, startNext + table[h], net[base].tok * job[u].fee, 0});
                }
            net[base].end = int(arcs.size());
            ++base;
        }
        if (fresh.empty()) return;
        layer.swap(fresh);
    }
    if (sec() < endAt && layer.size() == 1) solveNetwork(net, arcs, endAt, false, true);
}
struct Move {
    int start, leftEnd, rightStart, end;
};
struct Tour {
    Seq seq;
    short pos[Max]{};
    struct Prefix {
        int tok, fee;
        Load operator-(Prefix b) const { return {tok - b.tok, fee - b.fee}; }
    } pref[Max]{};
    Tour() = default;
    Sol value;
    double budgetPenalty = 0;
    I64 cap;
    explicit Tour(Seq order) : seq(move(order)), value(eval(seq)), cap(capB) { rebuild(0, n); }
    void rebuild(int l, int r) {
        for (int k = l; k < r; ++k) {
            int u = seq[k];
            pos[u] = k;
            pref[k + 1] = {pref[k].tok + int(job[u].tok), pref[k].fee + int(job[u].fee)};
        }
    }
    int at(int i) const { return i >= 0 && i < n ? seq[i] : n; }

    // 相邻两块交换时，只需从较短一侧枚举跨界依赖，两段的时间窗仍全部检查。
    bool legal(Move m) const {
        if (freeRun) return true;
        auto [a, b, c, d] = m;
        if (b == c) {
            if (b - a <= d - b) {
                for (int i = a; i < b; i++) {
                    int u = seq[i];
                    if (i + d - b > Hi[u]) return false;
                    for (int v : post[u])
                        if (unsigned(pos[v] - b) < unsigned(d - b)) return false;
                }
                for (int i = b; i < d; i++)
                    if (i - b + a < Lo[seq[i]]) return false;
            } else {
                for (int i = b; i < d; i++) {
                    int u = seq[i];
                    if (i - b + a < Lo[u]) return false;
                    for (int v : pre[u])
                        if (unsigned(pos[v] - a) < unsigned(b - a)) return false;
                }
                for (int i = a; i < b; i++)
                    if (i + d - b > Hi[seq[i]]) return false;
            }
            return true;
        }
        for (int i = a; i < b; ++i) {
            int u = seq[i];
            if (i + d - b > Hi[u]) return false;
            for (int v : post[u])
                if (pos[v] >= b && pos[v] < d) return false;
        }
        for (int i = c; i < d; ++i) {
            int u = seq[i];
            if (i - (c - a) < Lo[u]) return false;
            for (int v : pre[u])
                if (pos[v] >= b && pos[v] < c) return false;
        }
        int shift = (d - c) - (b - a);
        if (shift > 0) {
            for (int k = b; k < c; ++k)
                if (k + shift > Hi[seq[k]]) return false;
        } else if (shift < 0) {
            for (int k = b; k < c; ++k)
                if (k + shift < Lo[seq[k]]) return false;
        }
        return true;
    }
    double test(Move m, double threshold, Sol &trial, bool knownLegal = false, double draw = 0,
                double temperature = 0) const {
        auto [a, b, c, d] = m;
        if (a < 0 || d > n || a >= b || b > c || c >= d) return threshold;
        if (!freeRun && (a + d - b > Hi[seq[a]] || a < Lo[seq[c]])) return threshold;
        I64 delta = 0;
        if (!flat) {
            delta = flip(pref[b] - pref[a], pref[d] - pref[b]);
            if (b != c) delta += flip(pref[c] - pref[b], pref[d] - pref[c]);
        }
        I64 bill = value.bill + delta;
        if (bill > cap) return threshold;
        int head = at(a - 1), tail = at(d), x = seq[a], y = seq[b - 1], u = seq[c], v = seq[d - 1];

        // 收益左移 13 位，最多四条边的风险差在 [-4000, 4000] 内。先加上偏移量再解码。
        I64 z = I64(packed[head][u]) + packed[y][tail] - packed[head][x] - packed[v][tail];
        if (b == c)
            z += packed[v][x] - packed[y][u];
        else {
            int f = seq[b], l = seq[c - 1];
            z += I64(packed[v][f]) + packed[l][x] - packed[y][f] - packed[l][u];
        }
        Link diff{int((z + 4096) >> 13), int((z + 4096) & 8191) - 4096};
        double charge = delta * invB + rho * diff.risk;
        if (bill > capB || value.bill > capB)
            charge += budgetPenalty * invB * (max(0LL, bill - capB) - max(0LL, value.bill - capB));
        if (draw) threshold = temperature * log(draw);
        int base = Q + value.arcs.gain;
        double gainChange = 0;
        if (diff.gain) {
            if (base > 0 && base + diff.gain > 0) {
                double r = double(diff.gain) / base;
                if (r - charge <= threshold) return draw ? -1e50 : threshold;
                gainChange = log1p(r);
            } else
                gainChange = diff.gain > 0 ? 250. : -250.;
        }
        double deltaScore = gainChange - charge;
        if (deltaScore <= threshold || (!knownLegal && !legal(m))) return draw ? -1e50 : threshold;
        trial = {bill, value.arcs + diff};
        return deltaScore;
    }

    // 从父路径直接复制各段到新位置，前后缀总量不变，只重算被覆盖的区间。
    void inherit(const Tour &src, Move m, Sol trial) {
        auto [a, b, c, d] = m;
        seq.resize(n);
        const int *y = src.seq.data();
        int *x = seq.data();
        memcpy(x, y, a * sizeof(*x));
        memcpy(x + a, y + c, (d - c) * sizeof(*x));
        if (c > b) memcpy(x + a + d - c, y + b, (c - b) * sizeof(*x));
        memcpy(x + a + d - b, y + a, (b - a) * sizeof(*x));
        memcpy(x + d, y + d, (n - d) * sizeof(*x));
        memcpy(pos, src.pos, n * sizeof(*pos));
        memcpy(pref, src.pref, (a + 1) * sizeof(*pref));
        memcpy(pref + d + 1, src.pref + d + 1, (n - d) * sizeof(*pref));
        rebuild(a, d);
        value = trial;
        cap = src.cap;
        budgetPenalty = src.budgetPenalty;
        if (value.beats(bestSol) || value.bill < cheap.bill) keep(seq);
    }
    void apply(Move m, Sol trial) {
        auto [a, b, c, d] = m;
        auto begin = seq.begin();
        if (b == c) {
            int tmp[Max], *x = seq.data() + a;
            int l = b - a, h = d - b;
            if (l <= h) {
                memcpy(tmp, x, l * sizeof(int));
                memmove(x, x + l, h * sizeof(int));
                memcpy(x + h, tmp, l * sizeof(int));
            } else {
                memcpy(tmp, x + l, h * sizeof(int));
                memmove(x + h, x, l * sizeof(int));
                memcpy(x, tmp, h * sizeof(int));
            }
        } else if (b - a == d - c)
            swap_ranges(begin + a, begin + b, begin + c);
        else {
            rotate(begin + a, begin + c, begin + d);
            rotate(begin + a + (d - c), begin + b + (d - c), begin + d);
        }
        rebuild(a, d);
        value = trial;
        if (value.beats(bestSol) || value.bill < cheap.bill) keep(seq);
    }
    void descent(double endAt, int sweeps) {
        cap = max(capB, value.bill);
        budgetPenalty = value.bill > capB ? 1e9 : 0;
        Seq anchors(n);
        iota(anchors.begin(), anchors.end(), 0);
        const int lengths[] = {1, 2, 3, 1, 4, 6, 8, 2};
        for (int pass = 0; pass < sweeps && sec() < endAt; ++pass) {
            int len = lengths[pass % 8];
            for (int k = n - 1; k > 0; --k)
                swap(anchors[k], anchors[rnd(k + 1)]);
            for (int i : anchors) {
                int end = i + len;
                if (end > n) continue;
                if ((i & 15) == 0 && sec() >= endAt) return;
                double threshold = 1e-13;
                Sol trial;
                Move best{};
                auto consider = [&](Move m) {
                    Sol updated;
                    double d = test(m, threshold, updated);
                    if (d > threshold) {
                        threshold = d;
                        best = m;
                        trial = updated;
                    }
                };
                int lo = Lo[seq[i]], hi = Hi[seq[end - 1]] - len + 1;
                for (int j = i - 1; j >= lo; --j) {
                    if (Hi[seq[j]] < j + len) break;
                    consider({j, i, i, end});
                }
                for (int j = i + 1; j <= hi; ++j) {
                    if (Lo[seq[j + len - 1]] > j - 1) break;
                    consider({i, end, end, j + len});
                }
                if (len <= 3) {
                    for (int j = end + 1; j <= hi; ++j)
                        if (Lo[seq[j]] <= i) consider({i, end, j, j + len});
                }
                if (best.end) {
                    apply(best, trial);
                    cap = max(capB, value.bill);
                }
            }
        }
    }
};
vector<int> outE[Max], inE[Max];
void rankEdges() {
    int span = 0;
    for (int i = 0; i < n; i++)
        span += Hi[i] - Lo[i];
    pr = span >= 70 * n && n > 50 && sec() < 1.14;
    if (pr && !flat && capB >= cheap.bill && capB - cheap.bill <= capB / 82)
        rate = clamp(.047 * capB / (capB - cheap.bill + .001 * capB), 1., 32.);
    double gainScale = max(1., Q + 88000. * (n - 1));
    if (bestSol.bill <= capB) gainScale = max(gainScale * .8, double(Q + bestSol.arcs.gain));
    Seq s = topo;
    sort(s.begin(), s.end(), [](int i, int j) { return flip(job[i], job[j]) > 0; });
    int loc[Max];
    Load cum[Max];
    for (int i = 0; i < n; i++) {
        loc[s[i]] = i;
        cum[i + 1] = cum[i] + job[s[i]];
    }
    static float rankCost[Max][Max];
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double z = rho * arc[i][j].risk - arc[i][j].gain / gainScale;
            if (!flat) {
                Load p = job[i] + job[j];
                int a = min(loc[i], loc[j]), b = max(loc[i], loc[j]);
                int l = a + 1, h = b;
                while (l < h) {
                    int k = (l + h) / 2;
                    if (flip(job[s[k]], p) > 0)
                        l = k + 1;
                    else
                        h = k;
                }
                I64 d = flip(job[s[a]], cum[l] - cum[a + 1]) + flip(cum[b] - cum[l], job[s[b]]);
                if (loc[i] > loc[j]) d += flip(job[j], job[i]);
                z += d * invB * .95 * rate;
            }
            rankCost[i][j] = z;
        }
    if (pr) {
        auctions(
            [&](int i, int j) {
                return preds[i][j] || Hi[i] + 1 < Lo[j] || Lo[i] + 1 > Hi[j] ||
                               (succs[i] & preds[j]).any()
                           ? 0.
                           : -double(rankCost[i][j]);
            },
            flat ? .34 : .64, 15, sec() + .062);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                rankCost[i][j] += .82 * (prices[0][i] + prices[1][j]);
    }
    for (int u = 0; u < n; ++u)
        for (bool backward : {false, true}) {
            vector<pair<double, int>> ranks;
            for (int v = 0; v < n; ++v)
                if (u != v) {
                    int i = backward ? v : u, j = backward ? u : v;
                    if (preds[i][j] || Hi[i] + 1 < Lo[j] || Lo[i] + 1 > Hi[j] ||
                        (succs[i] & preds[j]).any())
                        continue;
                    ranks.emplace_back(rankCost[i][j], v);
                }
            int count = min(18, int(ranks.size()));
            partial_sort(ranks.begin(), ranks.begin() + count, ranks.end());
            auto &list = backward ? inE[u] : outE[u];
            list.clear();
            for (int k = 0; k < count; k++)
                list.push_back(ranks[k].second);
        }
}
Move propose(const Tour &path) {
    int i = rnd(n), j = 0;
    unsigned kind = rnd(16);
    if (kind < 8) {
        int u = path.seq[i];
        bool rev = kind & 1;
        const auto &wanted = rev ? inE[u] : outE[u];
        if (wanted.empty()) return {};
        int rank = min(rnd(wanted.size()), rnd(wanted.size()));
        j = path.pos[wanted[rank]];
        if (rev) swap(i, j);
        if (j == i + 1) return {};
        int len = 1;
        if (kind >= 2) len += rnd(kind >= 6 ? min(33, n) : 7);
        if (rnd(2)) {
            if (j > i) return {i + 1, j, j, min(n, j + len)};
            return {j, min(i, j + len), min(i, j + len), i + 1};
        }
        if (j > i) return {max(0, i + 1 - len), i + 1, i + 1, j};
        int split = max(j + 1, i + 1 - len);
        return {j, split, split, i + 1};
    }
    if (kind >= 13)
        j = rnd(n);
    else {
        int radius = min(n, kind < 11 ? 13 : 49);
        j = i + rnd(2 * radius + 1) - radius;
        if (j < 0 || j >= n) return {};
    }
    if (i == j) return {};
    if (i > j) swap(i, j);
    int span = j + 1 - i;
    if (kind == 8 || kind == 11 || kind == 13) return {i, i + 1, j, j + 1};
    if (kind == 9 || kind == 12 || kind == 14) {
        int left = 1 + rnd(min(span / 2, 8));
        int right = rnd(2) ? left : 1 + rnd(min(span - left, 8));
        return {i, i + left, j + 1 - right, j + 1};
    }
    int len = 1 + rnd(min(span - 1, 12));
    int k = rnd(2) ? i + len : j + 1 - len;
    return {i, k, k, j + 1};
}
void heatMove(Tour &r, double temp) {
    int i = rnd(n);
    int len = 1;
    if (rnd(3)) len += rnd(min(n - i, rnd(3) ? 4 : 14));
    int e = i + len;
    const Seq &seq = r.seq;
    int lo = 0, hi = n - len;
    for (int j = i; j < e; ++j) {
        int u = seq[j];
        lo = max(lo, Lo[u] - (j - i));
        hi = min(hi, Hi[u] - (j - i));
        for (int p : pre[u])
            if (r.pos[p] < i) lo = max(lo, r.pos[p] + 1);
        for (int s : post[u])
            if (r.pos[s] >= e) hi = min(hi, r.pos[s] - len);
    }
    if (lo == i && hi == i) return;
    const int x = seq[i], y = seq[e - 1];
    const double slope = 1. / max(1, Q + r.value.arcs.gain);
    auto edge = [&](int a, int b) {
        int e = packed[a][b];
        return (e >> 13) * slope - (e & 8191) * rho;
    };
    auto insert = [&](int a, int b) { return edge(a, x) + edge(y, b) - edge(a, b); };
    Load load = r.pref[e] - r.pref[i];
    double scores[Max];
    I64 spare = r.cap - r.value.bill;
    scores[i] = insert(r.at(i - 1), r.at(e));
    double best = scores[i];
    for (int j = i - 1; j >= lo; --j) {
        int u = seq[j];
        if (Hi[u] < j + len) {
            lo = j + 1;
            break;
        }
        I64 cost = flip(r.pref[i] - r.pref[j], load);
        scores[j] = cost <= spare ? insert(r.at(j - 1), u) - cost * invB : -1e80;
        best = max(best, scores[j]);
    }
    for (int j = i + 1; j <= hi; ++j) {
        int u = seq[j + len - 1];
        if (Lo[u] > j - 1) {
            hi = j - 1;
            break;
        }
        I64 cost = flip(load, r.pref[j + len] - r.pref[e]);
        scores[j] = cost <= spare ? insert(u, r.at(j + len)) - cost * invB : -1e80;
        best = max(best, scores[j]);
    }
    if (lo == hi) return;
    double sum = 0;
    for (int j = lo; j <= hi; ++j) {
        if (scores[j] + 9 * temp > best) sum += exp((scores[j] - best) / temp);
        scores[j] = sum;
    }
    int j = lower_bound(scores + lo, scores + hi + 1, roll() * sum) - scores;
    if (j == i || j > hi) return;
    Move m = j < i ? Move{j, i, i, e} : Move{i, e, e, j + len};
    Sol trial;
    if (r.test(m, -1e50, trial, true) > -1e50) r.apply(m, trial);
}
void combine(Seq a, Seq b, bool backwards, double endAt) {
    if (a == b || sec() >= endAt) return;
    if (backwards) {
        reverse(a.begin(), a.end());
        reverse(b.begin(), b.end());
    }
    int ia[Max], ib[Max];
    for (int i = 0; i < n; ++i) {
        ia[a[i]] = i;
        ib[b[i]] = i;
    }
    struct Pair {
        int x, y;
    };
    vector<Pair> layer(1, {0, 0}), next;
    vector<Node> net;
    vector<Edge> arcs;
    net.reserve(12 * n);
    arcs.reserve(20 * n);
    net.push_back({0, INF, 0, 0});
    int index[Max] = {}, at = 0;
    for (int k = 0; k < n; ++k) {
        if ((k & 15) == 0 && sec() >= endAt) return;
        int offset = net.size();
        next.clear();
        for (auto entry : layer) {
            int x = entry.x, y = entry.y;
            net[at].begin = int(arcs.size());
            auto extend = [&](int u) {
                int pos = backwards ? n - 1 - k : k;
                if (pos < Lo[u] || pos > Hi[u]) return;
                int i = x, j = y;
                while (i < n && (a[i] == u || ib[a[i]] < y))
                    ++i;
                while (j < n && (b[j] == u || ia[b[j]] < x))
                    ++j;
                Load step = job[u];
                if (backwards) swap(step.tok, step.fee);
                if (index[i] < offset) {
                    index[i] = int(net.size());
                    net.push_back({net[at].tok + step.tok, INF, 0, 0});
                    next.push_back({i, j});
                }
                arcs.push_back({u, index[i], net[at].tok * step.fee, 0});
            };
            extend(a[x]);
            if (a[x] != b[y]) extend(b[y]);
            net[at++].end = int(arcs.size());
        }
        if (next.empty()) return;
        layer.swap(next);
    }
    solveNetwork(net, arcs, endAt, backwards);
}
void bridge(Tour &r, double temp) {
    int k = rnd(n), u = r.seq[k];
    bool backwards = rnd(2);
    const auto &adj = backwards ? inE[u] : outE[u];
    if (adj.empty()) return;
    int v = adj[min(rnd(adj.size()), rnd(adj.size()))], j = r.pos[v];
    if (backwards) swap(k, j);
    if (j == k + 1) return;
    Move best{};
    Sol pick;
    double limit = temp * log(roll());
    auto offer = [&](Move m) {
        Sol val;
        double d = r.test(m, limit, val);
        if (d > limit) {
            limit = d;
            best = m;
            pick = val;
        }
    };
    if (k < j) {
        int i = k + 1;
        int maxLeft = min(j - i, Hi[r.seq[i]] - i);
        if (Lo[r.seq[j]] <= i && maxLeft >= 1) {
            int a = min(8, j - i), b = min({8, n - j, maxLeft});
            for (int s = 1; s <= b; ++s) {
                if (Lo[r.seq[j + s - 1]] > i + s - 1) break;
                for (int t = 1; t <= a; ++t) {
                    if (j + s - t > Hi[r.seq[i]]) continue;
                    offer({i, i + t, j, j + s});
                }
            }
        }
        for (int h = 1; h <= min(11, i); ++h)
            offer({i - h, i, i, j});
    } else {
        for (int h = 1; h <= min(14, (k - j + 2) / 2); ++h) {
            offer({j, j + h, j + h, k + 1});
            if (k + 1 - j != 2 * h) offer({j, k + 1 - h, k + 1 - h, k + 1});
        }
    }
    if (best.end) r.apply(best, pick);
}
void anneal(Tour &route, double endAt, int phase) {
    double begin = sec();
    if (endAt <= begin) return;
    bool tight = !flat && cheap.bill >= capB - capB / 200;
    double heat = (phase % 3 == 0 ? .15 : phase % 3 == 1 ? .075 : .24) / n;
    if (flat && freeRun) heat *= .48;
    if (!flat && freeRun && !phase) heat = .094 / n;
    if (!tight && !flat && phase) heat = (phase % 3 == 1 ? .054 : phase % 3 == 2 ? .082 : .117) / n;
    double nextJoin = .15;
    Seq checkpoint = route.seq;
    route.cap = tight && phase % 3 != 0 ? capB + capB / 500 : capB;
    for (;;) {
        double t = (sec() - begin) / (endAt - begin);
        if (t >= 1.) break;
        double temp = heat * exp((tight || flat ? -4.35 : phase ? -1.55 : -2.15) * t);
        if (t > nextJoin && !freeRun && !tight) {
            Seq bestSol = ans;
            combine(bestSol, route.seq, phase & 1, min(endAt, sec() + .006));
            combine(checkpoint, route.seq, !(phase & 1), min(endAt, sec() + .006));
            checkpoint = route.seq;
            nextJoin += .16;
        }
        route.budgetPenalty = 5 + 200 * t * t * t;
        if (t > .83 && route.value.bill > capB) route = Tour(ans);
        if (t > .83) route.cap = capB;
        if (!tight && !flat) {
            for (int k = 0; k < 100; ++k)
                bridge(route, temp * .87);
            int moves = freeRun ? 10 : 52;
            for (int k = 0; k < moves; ++k)
                heatMove(route, temp * .92);
        }
        for (int step = 0, total = tight || flat ? 1024 : 448; step < total; ++step) {
            Move move = propose(route);
            if (!move.end) continue;
            Sol trial;
            if (route.test(move, -1e50, trial, false, roll(), temp) > -1e50) route.apply(move, trial);
        }
    }
}
Seq frontier(Seq ref, int radius, int width, bool revTime, double fee, double bias, double endAt,
             bool optimize = false) {
    using Bits = uint64_t;
    if (sec() >= endAt || int(ref.size()) != n) return {};
    if (revTime) reverse(ref.begin(), ref.end());
    int loc[Max], rel[Max], due[Max];
    for (int i = 0; i < n; ++i) {
        int u = ref[i];
        loc[u] = i;
        rel[u] = max(i - radius, revTime ? n - 1 - Hi[u] : Lo[u]);
        due[u] = min(i + radius, revTime ? n - 1 - Lo[u] : Hi[u]);
    }
    double gainScale = max(1, Q + bestSol.arcs.gain);
    auto worth = [&](int u, int v) {
        const Link &e = revTime ? arc[v][u] : arc[u][v];
        return n * (e.gain / gainScale - rho * e.risk);
    };
    double row[Max] = {}, col[Max] = {};
    for (int step = 0; step < 4 && bias > 0; ++step) {
        for (int a = 0; a <= n; ++a) {
            double first = -1e10, second = -1e10;
            int left = a == n ? 0 : max(0, loc[a] - 2 * radius - 1);
            int right = a == n ? n : min(n, loc[a] + 2 * radius + 2);
            for (int j = left; j <= right; ++j) {
                int b = j == right ? n : ref[j];
                if (a == b) continue;
                int u = (step & 1) ? b : a, v = (step & 1) ? a : b;
                if (u == n) {
                    if (rel[v]) continue;
                } else if (v == n) {
                    if (due[u] < n - 1) continue;
                } else if (rel[u] + 1 > due[v] || due[u] + 1 < rel[v] ||
                           (revTime ? preds[v][u] : preds[u][v]))
                    continue;
                double z = worth(u, v) - ((step & 1) ? row[u] : col[v]);
                if (z > first) {
                    second = first;
                    first = z;
                } else if (z > second)
                    second = z;
            }
            if (first > -1e9)
                (step & 1 ? col[a] : row[a]) = second < -1e9 ? first : (first + second) * .5;
        }
    }
    vector<double> reduced((n + 1) * (n + 1));
    for (int u = 0; u <= n; ++u)
        for (int v = 0; v <= n; ++v)
            reduced[u * (n + 1) + v] = worth(u, v) - bias * (row[u] + col[v]);
    struct Trace {
        int u, prior;
    };
    struct End {
        double score;
        int u, prior;
    };
    struct Group {
        Bits mask;
        End best, other;
    };
    vector<Trace> history;
    history.reserve(2 * width * n);
    vector<Group> currentLayer, next;
    const End empty{-1e80, n, -1};
    currentLayer.push_back({(Bits(1) << radius) - 1, {0, n, -1}, empty});
    int size = 1;
    while (size < width * (4 * radius + 8))
        size *= 2;
    vector<int> slot(size, -1), stamp(size, -1);
    vector<Bits> keys(size);
    next.reserve(width * (radius + 2));
    vector<Node> net;
    vector<Edge> arcs;
    struct Proposal {
        int from, u, child;
    };
    vector<Proposal> list;
    vector<int> selected;
    int baseLayer = 0;
    if (optimize) {
        net.reserve(n * width + 1);
        net.push_back({0, INF, 0, 0});
        arcs.reserve(min(650000, n * width * 4));
        list.reserve(width * (radius + 2));
        selected.resize(width * (radius + 2) + 1);
    }
    const double unit = (revTime ? -1. : 1.) * n * fee * invB;
    for (int k = 0; k < n; ++k) {
        if ((k & 3) == 0 && sec() >= endAt) return {};
        int left = k - radius, right = min(n - 1, k + radius);
        Bits need[64] = {}, deadline[64] = {}, released = 0;
        Bits full = (Bits(1) << (right - left + 1)) - 1;
        for (int j = max(left, 0); j <= right; ++j) {
            int u = ref[j], p = j - left;
            if (rel[u] <= k) released |= Bits(1) << p;
            deadline[max(0, due[u] - k)] |= Bits(1) << p;
            for (int a : (revTime ? post[u] : pre[u]))
                if (loc[a] >= left) need[p] |= Bits(1) << (loc[a] - left);
        }
        int dueAt[64], events = 0;
        for (int d = 0; d < radius; d++) {
            if (deadline[d]) dueAt[events++] = d;
            if (d) deadline[d] |= deadline[d - 1];
        }
        next.clear();
        list.clear();
        for (const Group &g : currentLayer) {
            Bits remaining = full & ~g.mask;
            Bits allowed = remaining & released;
            if (!(g.mask & 1)) allowed &= 1;
            for (int ev = 0; ev < events && allowed; ++ev) {
                int d = dueAt[ev];
                Bits pending = remaining & deadline[d];
                if (__builtin_popcountll(pending) >= d + 1) {
                    allowed &= pending;
                    break;
                }
            }
            if (!allowed) continue;
            const double *a = &reduced[g.best.u * (n + 1)];
            const double *b = &reduced[g.other.u * (n + 1)];
            Load crossed;
            while (allowed) {
                int p = __builtin_ctzll(remaining);
                int u = ref[left + p];
                Bits bit = Bits(1) << p;
                remaining ^= bit;
                if (allowed & bit) {
                    allowed ^= bit;
                    if (!(need[p] & ~g.mask)) {
                        double s = g.best.score + a[u], t = g.other.score + b[u];
                        double value = max(s, t) - unit * flip(crossed, job[u]);
                        if (k == n - 1) value += reduced[u * (n + 1) + n];
                        End end{value, u, s >= t ? g.best.prior : g.other.prior};
                        Bits child = (g.mask | bit) >> 1;
                        int h = int((child * 11995408973635179863ULL) >> (64 - __builtin_ctz(size)));
                        while (stamp[h] == k && keys[h] != child)
                            h = (h + 1) & (size - 1);
                        if (stamp[h] != k) {
                            stamp[h] = k;
                            keys[h] = child;
                            slot[h] = int(next.size());
                            next.push_back({child, end, empty});
                        } else {
                            auto &e = next[slot[h]];
                            if (end.score > e.best.score) {
                                e.other = e.best;
                                e.best = end;
                            } else if (end.score > e.other.score)
                                e.other = end;
                        }
                        if (optimize)
                            list.push_back({baseLayer + int(&g - currentLayer.data()), u, slot[h]});
                    }
                }
                crossed = crossed + job[u];
            }
        }
        if (next.empty()) return {};
        int generated = next.size();
        if (int(next.size()) > width) {
            nth_element(next.begin(), next.begin() + width, next.end(),
                        [](const Group &a, const Group &b) { return a.best.score > b.best.score; });
            if (optimize) {
                Bits reference = (Bits(1) << radius) - 1;
                int hash = int((reference * 11995408973635179863ULL) >> (64 - __builtin_ctz(size)));
                while (stamp[hash] == k && keys[hash] != reference)
                    hash = (hash + 1) & (size - 1);
                if (stamp[hash] == k)
                    for (int i = width; i < int(next.size()); ++i)
                        if (next[i].mask == reference) {
                            swap(next[i], next[width - 1]);
                            break;
                        }
            }
            next.resize(width);
        }
        if (optimize) {
            int offset = net.size();
            net.resize(offset + next.size(), {0, INF, 0, 0});
            fill_n(selected.begin(), generated, -1);
            for (int i = 0; i < int(next.size()); ++i) {
                Bits key = next[i].mask;
                int h = int((key * 11995408973635179863ULL) >> (64 - __builtin_ctz(size)));
                while (stamp[h] == k && keys[h] != key)
                    h = (h + 1) & (size - 1);
                if (stamp[h] != k) return {};
                selected[slot[h]] = offset + i;
            }
            int it = 0;
            for (int j = baseLayer; j < offset; ++j) {
                Node &node = net[j];
                node.begin = arcs.size();
                for (; it < int(list.size()) && list[it].from == j; ++it) {
                    const auto &x = list[it];
                    int to = selected[x.child];
                    if (to < 0) continue;
                    int u = x.u;
                    Load step = job[u];
                    if (revTime) swap(step.tok, step.fee);
                    net[to].tok = node.tok + step.tok;
                    arcs.push_back({u, to, node.tok * step.fee, 0});
                }
                node.end = arcs.size();
            }
            baseLayer = offset;
            if (arcs.size() > 850000) return {};
        }
        for (auto &g : next) {
            auto save = [&](End &e) {
                history.push_back({e.u, e.prior});
                e.prior = int(history.size()) - 1;
            };
            save(g.best);
            if (g.other.score > -1e75) save(g.other);
        }
        currentLayer.swap(next);
    }
    Seq path;
    for (int i = currentLayer[0].best.prior; i >= 0; i = history[i].prior)
        path.push_back(history[i].u);
    if (!revTime) reverse(path.begin(), path.end());
    keep(path);
    if (optimize && sec() < endAt) solveNetwork(net, arcs, endAt, revTime);
    return path;
}
void bandSearch(Seq base, int w, double endAt) {
    if (sec() >= endAt || base.empty()) return;
    vector<Node> net;
    vector<Edge> arcs;
    net.reserve(65536);
    arcs.reserve(230000);
    net.push_back({0, INF, 0, 0});
    vector<int> masks(1, (1 << w) - 1), next;
    vector<int> lookup(1 << (2 * w), -1);
    int where[Max], prerequisiteMask[Max];
    for (int k = 0; k < n; ++k)
        where[base[k]] = k;
    int startLayer = 0;
    for (int k = 0; k < n; ++k) {
        if ((k & 7) == 0 && sec() >= endAt) return;
        int left = k - w, right = min(k + w, n - 1);
        for (int j = max(0, left); j <= right; ++j) {
            int u = base[j];
            int mask = 0;
            for (int p : pre[u])
                if (where[p] >= left) mask |= 1 << (where[p] - left);
            prerequisiteMask[j - left] = mask;
        }
        int nextLayer = net.size();
        next.clear();
        unsigned allowed = 0;
        for (int i = max(0, left); i <= right; ++i) {
            int u = base[i];
            if (Lo[u] <= k && k <= Hi[u]) allowed |= 1u << (i - left);
        }
        for (int mask : masks) {
            int id = startLayer++;
            net[id].begin = arcs.size();
            I64 tok = net[id].tok;
            unsigned options = (mask & 1) ? allowed & ~mask : allowed & 1;
            for (; options; options &= options - 1) {
                int j = __builtin_ctz(options);
                if (prerequisiteMask[j] & ~mask) continue;
                int u = base[left + j], child = (mask | (1 << j)) >> 1;
                if (w > 5 && __builtin_popcount(unsigned(child) >> w) > (w == 7 ? 2 : 1)) continue;
                if (lookup[child] < nextLayer) {
                    lookup[child] = net.size();
                    net.push_back({tok + job[u].tok, INF, 0, 0});
                    next.push_back(child);
                }
                arcs.push_back({u, lookup[child], tok * job[u].fee, 0});
            }
            net[id].end = arcs.size();
        }
        masks.swap(next);
        if (arcs.size() > 800000 || masks.empty()) return;
    }
    solveNetwork(net, arcs, endAt);
}
void remix(const Seq &path, double endAt, int rounds) {
    Seq line[2];
    int run = 1 + rnd(6), side = 0;
    for (int u : path) {
        if (!rnd(run)) side ^= 1;
        line[side].push_back(u);
    }
    interleave(line[0], line[1], endAt, rounds);
}
void rescue(double endAt) {
    for (int k = 0; k < 90 && sec() < endAt && bestSol.bill > capB; ++k) {
        bool back = k % 2, unique;
        auto &net = back ? pre : post;
        for (int u : topo) {
            auto &arcs = net[u];
            for (int i = int(arcs.size()) - 1; i > 0; --i)
                swap(arcs[i], arcs[rnd(i + 1)]);
        }
        Seq path = contract(cover(back), back, unique);
        keep(path);
        if (bestSol.bill > capB) keep(schedule(path, back, 0));
    }
    for (int it = 0; bestSol.bill > capB && sec() < endAt; ++it) {
        if (!backup.empty()) {
            Tour work(backup);
            work.descent(min(endAt, sec() + .08), 12);
            if (bestSol.bill > capB) bandSearch(backup, 4, endAt);
            if (bestSol.bill > capB && sec() < endAt)
                frontier(backup, 14 + it % 3 * 5, 160, it % 2, 1e11, 0., min(endAt, sec() + .25),
                         true);
            if (bestSol.bill <= capB) return;
            for (int t = 0; t < 4 && sec() < endAt; ++t)
                remix(backup, endAt, 0);
        }
        if (bestSol.bill <= capB) return;
        Seq parent(n, -1);
        bool back = it % 2, unique;
        for (int u : topo) {
            auto &options = back ? post[u] : pre[u];
            if (!options.empty()) parent[u] = options[rnd(options.size())];
        }
        Seq path = contract(parent, back, unique);
        keep(path);
        for (int dir = 0; dir < 2; ++dir) {
            Seq trial = schedule(path, dir, 0);
            keep(trial);
            if (bestSol.bill <= capB) return;
            if (!trial.empty() && sec() < endAt) {
                Tour repair(trial);
                repair.descent(min(endAt, sec() + .04), 8);
            }
        }
    }
}
Seq bundles(const Seq &reference, double jitter, bool inverse) {
    struct Block {
        Seq path;
        int rel, due;
        double center;
        bitset<Max> in, prev, next;
    };
    vector<Block> blocks(n);
    int owner[Max], location[Max];
    for (int k = 0; k < n; ++k) {
        int u = reference[k];
        owner[u] = u;
        location[u] = k;
        auto &b = blocks[u];
        b.path = {u};
        b.rel = Lo[u];
        b.due = Hi[u];
        b.prev = preds[u];
        b.next = succs[u];
        b.in.set(u);
        b.center = k;
    }
    auto profit = [&](int u, int v) {
        return n * (arc[u][v].gain / max(1., Q + 88000. * (n - 1)) - arc[u][v].risk * rho);
    };
    vector<tuple<double, int, int>> bids;
    for (int u = 0; u < n; ++u) {
        const auto &out = outE[u];
        for (int v : out) {
            const auto &in = inE[v];
            if (in.empty()) continue;
            double score = profit(u, v);
            double row = out[0] == v && out.size() > 1 ? profit(u, out[1]) : profit(u, out[0]);
            double col = in[0] == u && in.size() > 1 ? profit(in[1], v) : profit(in[0], v);
            double diff = score - .5 * (row + col);
            double weight = diff + .27 * score + jitter * (roll() - .5);
            weight -= .12 * abs(location[u] - location[v]) / n;
            if (weight > .034) bids.emplace_back(-weight, u, v);
        }
    }
    sort(bids.begin(), bids.end());
    for (auto [bid, u, v] : bids) {
        int a = owner[u], b = owner[v];
        if (a == b) continue;
        auto &x = blocks[a];
        auto &y = blocks[b];
        int len = x.path.size(), sz = len + y.path.size();
        if (sz > 30 || x.path.back() != u || y.path.front() != v || (x.prev & y.in).any()) continue;
        auto all = x.in | y.in;
        auto pre = (x.prev | y.prev) & ~all;
        auto post = (x.next | y.next) & ~all;
        if ((pre & post).any()) continue;
        int lo = max({x.rel, y.rel - len, int(pre.count())});
        int hi = min({x.due, y.due - len, n - sz - int(post.count())});
        if (lo > hi) continue;
        for (int z : y.path)
            owner[z] = a;
        x.path.insert(x.path.end(), y.path.begin(), y.path.end());
        x.rel = lo;
        x.due = hi;
        x.in = all;
        x.prev = pre;
        x.next = post;
        x.center += y.center;
        y.path.clear();
    }
    vector<pair<double, int>> sorted;
    for (int a = 0; a < n; ++a) {
        auto &b = blocks[a];
        if (b.path.empty()) continue;
        double k = b.center / b.path.size();
        double place = .75 * k + .25 * (b.rel + b.due + b.path.size() - 1) * .5;
        sorted.emplace_back(place, a);
    }
    sort(sorted.begin(), sorted.end());
    Seq hint;
    for (auto [t, a] : sorted) {
        auto &path = blocks[a].path;
        hint.insert(hint.end(), path.begin(), path.end());
    }
    return schedule(hint, inverse, 0);
}
void chase(double stop, double heat) {
    if (n < 6 || sec() >= stop) return;
    double begin = sec();
    int tries = 0;

    // 在同一条边上保存用于筛选的权重、访问轮次和断边损失。最终解仍用原始数据评分。
    struct Weight {
        float c;
        int mark;
        double gap;
    };
    static Weight info[Max][Max];
    static int stamp = 0;
    double denom = 1. / max(1, Q + bestSol.arcs.gain);
    double out[Max] = {}, in[Max] = {};
    auto w = [&](int u, int v) {
        Link z = arc[u][v];
        return z.gain * denom - z.risk * rho;
    };
    for (int i = 0; i < n; i++) {
        if (!outE[i].empty()) out[i] = w(i, outE[i][0]);
        if (!inE[i].empty()) in[i] = w(inE[i][0], i);
    }
    if (pr)
        for (int i = 0; i < n; i++) {
            out[i] = .095 * out[i] + 1.81 * prices[0][i];
            in[i] = .095 * in[i] + 1.81 * prices[1][i];
        }
    auto loss = [&](int u, int v) { return info[u][v].gap; };
    int span = 0;
    for (int i = 0; i < n; i++)
        span += Hi[i] - Lo[i];
    bool narrow = span < n * 100;
    int ready = 0;
    for (int i = 0; i < n; i++)
        ready += pre[i].empty();
    bool runway = !flat && !freeRun && ready * 7 >= n;
    double noiseScale = heat / n;
    int seen[Max] = {}, turn = 0;
    Seq rootOrder = ans;
    double prev = bestSol.util();
    for (int i = 0; i <= n; i++)
        for (int j = 0; j <= n; j++) {
            double t = w(i, j);
            info[i][j] = {float(t), 0, i == n || j == n ? 0. : .5 * (out[i] + in[j]) - t};
        }
    static float edgeTax[Max][Max];
    vector<pair<int, int>> touched;
    auto total = [&](const Seq &a) {
        double p = 0;
        for (int j = 1; j < n; j++)
            p += edgeTax[a[j - 1]][a[j]];
        return p;
    };
    auto reset = [&]() {
        for (auto [u, v] : touched) {
            edgeTax[u][v] = 0;
            info[u][v].c = w(u, v);
        }
        touched.clear();
    };
    auto bump = [&](int k) {
        int u = rootOrder[k - 1], v = rootOrder[k];
        if (!edgeTax[u][v]) touched.push_back({u, v});
        edgeTax[u][v] += .064 / n;
        info[u][v].c = w(u, v) - edgeTax[u][v];
    };
    double drift = .029 / n, wgt[4] = {1, 1, 1, 1};
    int stale = 0, amount = 6;
    Tour root(ans), r;
    double paid = 0;
    while (sec() < stop) {
        double rent = 0;
        if (rate > 1) {
            prev = root.value.util() - paid;
            rent = (rate - 1) * invB * clamp(6.2 * (stop - sec()) / (stop - begin) - .54, 0., 1.);
        }
        double paidNow = paid, nextPaid = 0;
        Seq branch;
        double local = -1e90;
        double bestScore = bestSol.util();
        ++tries;
        ++stamp;
        int op = 0;
        double ticket = roll() * accumulate(wgt, wgt + 4, 0.);
        while (op < 3 && (ticket -= wgt[op]) > 0)
            op++;
        int depth = 4 + rnd(amount);
        double credit = tries % 5 == 0 ? .25 : tries % 5 == 1 ? .76 : .56;
        double floorGap = (tries % 3 == 0 ? .28 : .43) / n;
        bool close = rnd(2);
        double temperature =
            noiseScale * (.3 + roll()) * (1.25 - .82 * (sec() - begin) / (stop - begin));
        bool focus = tries % 6 == 0;
        int cut = rnd(n + 1);
        if (op == 0 && cut) {
            auto &list = outE[root.at(cut - 1)];
            if (!list.empty()) cut = root.pos[list[rnd(min(7, int(list.size())))]];
        }
        if (op == 3) {
            int l = min(n - 1, depth);
            cut = rnd(n + 1 - l);
            if (rnd(2)) cut += l;
        }
        for (int z = op == 1 ? 2 + rnd(14) : 0; z > 0; --z) {
            int k = 1 + rnd(n - 1);
            if (loss(root.at(k - 1), root.at(k)) > loss(root.at(cut - 1), root.at(cut))) cut = k;
        }

        bool beam = rate > 1 || ((runway || !narrow) && rnd(8));
        if (beam) {
            struct Item {
                Tour r;
                int pending;
                double edgePenalty;
            };
            struct Pick {
                Move m;
                Sol v;
                int next, who, u, vv;
                double score, tax;
            };

            // 两层交替使用。搜索宽度由 4 + rnd(4) 决定，最多 7 个状态。
            static Item pool[2][7];
            Item *layer = pool[0], *queue = pool[1];
            int active = 1;
            layer[0].pending = cut;
            layer[0].edgePenalty = paid;
            double keepOpen = .81 + .14 * roll();
            int breadth = 4 + rnd(4);

            for (int z = 0; z < min(depth, 17) && sec() < stop; z++) {
                Pick top[10];
                int num = 0;
                double threshold = prev - .24 / n;
                double champion = bestSol.util();
                for (int j = 0; j < active; j++) {
                    auto &node = layer[j];
                    auto &p = z ? node.r : root;
                    int k = node.pending;
                    info[p.at(k - 1)][p.at(k)].mark = stamp;
                    double base = p.value.util() - node.edgePenalty;
                    auto enumerate = [&](auto item) {
                        constexpr int mode = decltype(item)::value;
                        auto award = [&](int a, int b, int d, int u, int v, I64 delta, double val) {
                            if (val + .3 * temperature <= threshold) return;
                            val += .3 * temperature * roll();
                            if (val <= threshold) return;
                            int pos = num;
                            for (int r = 0; r < num; r++)
                                if (top[r].u == u && top[r].vv == v) {
                                    pos = r;
                                    break;
                                }
                            if (pos < num && val <= top[pos].score) return;
                            int l = p.at(a - 1), x = p.seq[a], m = p.seq[b - 1], y = p.seq[b],
                                h = p.seq[d - 1], t = p.at(d);
                            Move mv{a, b, b, d};
                            Sol tsol;
                            if (mode != 1 && !p.legal(mv)) return;
                            tsol = {p.value.bill + delta, p.value.arcs + arc[l][y] + arc[m][t] +
                                                              arc[h][x] - arc[l][x] - arc[m][y] -
                                                              arc[h][t]};
                            if (tsol.util() > champion + 1e-13) val = 1e10;
                            double pen = node.edgePenalty + edgeTax[l][y] + edgeTax[m][t] +
                                         edgeTax[h][x] - edgeTax[l][x] - edgeTax[m][y] -
                                         edgeTax[h][t];
                            if (pos == num) num = min(num + 1, breadth);
                            while (pos && top[pos - 1].score < val) {
                                top[pos] = top[pos - 1];
                                pos--;
                            }
                            top[pos] = {mv,  tsol, k == a ? d : k == d ? a : a + d - b, j, u, v,
                                        val, pen};
                            if (num == breadth) threshold = top[num - 1].score;
                        };
                        auto push = [&](int a, int b, int d) __attribute__((always_inline)) {
                            if (a < 0 || d > n || a >= b || b >= d) return;
                            if constexpr (mode != 1)
                                if (a + d - b > Hi[p.seq[a]] || Lo[p.seq[b]] > a) return;
                            int l = p.at(a - 1), x = p.seq[a], m = p.seq[b - 1], y = p.seq[b],
                                h = p.seq[d - 1], t = p.at(d);
                            int u = k == a ? m : k == d ? l : h, v = k == a ? t : k == d ? y : x;
                            if (info[u][v].mark == stamp) return;
                            I64 delta =
                                mode == 0 ? 0 : flip(p.pref[b] - p.pref[a], p.pref[d] - p.pref[b]);
                            if (mode && p.value.bill + delta > capB) return;
                            double q = base + info[l][y].c + info[m][t].c + info[h][x].c -
                                       info[l][x].c - info[m][y].c - info[h][t].c - delta * invB;
                            double val = q + keepOpen * loss(u, v) -
                                         rent * (p.value.bill + delta - root.value.bill);
                            award(a, b, d, u, v, delta, val);
                        };
                        if constexpr (mode < 2) {
                            int a[50], b[50], A = 0, B = 0;
                            bitset<Max> F, G;
                            F.set(k);
                            G.set(k);
                            auto add = [&](int i, bool left) {
                                if (i < 0 || i > n) return;
                                if (left && !F[i]) a[A++] = i, F.set(i);
                                if (!left && !G[i]) b[B++] = i, G.set(i);
                            };
                            int h = z ? 4 : 7;
                            for (int s = -h; s <= h; s++)
                                add(k + s, true), add(k + s, false);
                            int l = A, r = B;
                            if (k)
                                for (int v : outE[p.seq[k - 1]]) {
                                    add(p.pos[v], true);
                                    if (A - l >= (z ? 10 : 15)) break;
                                }
                            if (k < n)
                                for (int v : inE[p.seq[k]]) {
                                    add(1 + p.pos[v], false);
                                    if (B - r >= (z ? 10 : 15)) break;
                                }

                            // 每侧切口只读取一次端点、旧边、与固定切口连接的新边和相对前缀。
                            struct Side {
                                int i, l, r;
                                float old, fresh;
                                Load off;
                            };
                            int last = p.at(k - 1), head = p.at(k);
                            float old = info[last][head].c;
                            auto load = [&](int i, bool left) {
                                int l = p.at(i - 1), r = p.at(i);
                                return Side{i,
                                            l,
                                            r,
                                            info[l][r].c,
                                            left ? info[last][r].c : info[l][head].c,
                                            p.pref[i] - p.pref[k]};
                            };

                            // 三种切口顺序分别保留原始浮点运算顺序，以便对照回放。
                            auto testPair = [&](const Side &L,
                                                const Side &R) __attribute__((always_inline)) {
                                int i = L.i, jj = R.i;
                                int a, b, d;
                                if (k < i && i < jj)
                                    a = k, b = i, d = jj;
                                else if (i < jj && jj < k)
                                    a = i, b = jj, d = k;
                                else if (jj < k && k < i)
                                    a = jj, b = k, d = i;
                                else
                                    return;
                                if constexpr (mode == 0)
                                    if (a + d - b > Hi[p.seq[a]] || Lo[p.seq[b]] > a) return;
                                auto &e = info[L.l][R.r];
                                if (e.mark == stamp) return;
                                I64 delta = 0;
                                if constexpr (mode == 1) {
                                    delta = flip(L.off, R.off);
                                    if (p.value.bill + delta > capB) return;
                                }
                                double q;
                                if (a == k)
                                    q = base + L.fresh + e.c + R.fresh - old - L.old - R.old;
                                else if (d == k)
                                    q = base + e.c + R.fresh + L.fresh - L.old - R.old - old;
                                else
                                    q = base + R.fresh + L.fresh + e.c - R.old - old - L.old;
                                q -= delta * invB;
                                double val = q + keepOpen * e.gap -
                                             rent * (p.value.bill + delta - root.value.bill);
                                if (val + .3 * temperature > threshold)
                                    award(a, b, d, L.l, R.r, delta, val);
                            };
                            Side left[50], right[50];
                            for (int y = 0; y < B; y++)
                                right[y] = load(b[y], false);
                            for (int x = 0; x < A; x++) {
                                left[x] = load(a[x], true);
                                for (int y = 0; y < B; y++)
                                    testPair(left[x], right[y]);
                            }
                            for (int x = l; x < A; x++)
                                for (int t = 1; t <= h + 1; t++) {
                                    int v = a[x] + t;
                                    if (v <= n && !G[v]) testPair(left[x], load(v, false));
                                }
                            for (int y = r; y < B; y++)
                                for (int t = 1; t <= h + 1; t++) {
                                    int u = b[y] - t;
                                    if (u >= 0 && !F[u]) testPair(load(u, true), right[y]);
                                }
                        } else {
                            int L = z ? 7 : 10;
                            if (k) {
                                int cnt = runway ? (z ? 6 : 10) : (z ? 10 : 14);
                                for (int u : outE[p.seq[k - 1]]) {
                                    int i = p.pos[u];
                                    if (i > k)
                                        for (int w = 1; w <= L; w++) {
                                            push(k, i, i + w);
                                            if (w < 4) push(k - w, k, i);
                                        }
                                    if (!--cnt) break;
                                }
                            }
                            if (k < n) {
                                int cnt = runway ? (z ? 6 : 10) : (z ? 10 : 14);
                                for (int u : inE[p.seq[k]]) {
                                    int i = p.pos[u] + 1;
                                    if (i < k)
                                        for (int w = 1; w <= L; w++) {
                                            push(i - w, i, k);
                                            if (w < 4) push(i, k, k + w);
                                        }
                                    if (!--cnt) break;
                                }
                            }
                            int r = runway ? (z ? 6 : 12) : (z ? 13 : 23);
                            for (int i = 1; i <= r; i++)
                                for (int w = 1; w <= 3; w++) {
                                    push(k, k + i, k + i + w);
                                    push(k - i - w, k - i, k);
                                    if (w <= 2) push(k - i, k, k + w);
                                }
                        }
                    };
                    // Enumerate the second pair by the net shift of the middle section.
                    // For the two boundary blocks, compile legal lengths into masks first.
                    if (runway && tries % 9) {
                        int reach = z ? (z < 3 ? 5 : 4) : 8;
                        auto emit = [&](int a, int b, int c, int d) {
                            int l = p.at(a - 1), x = p.seq[a], m = p.seq[b - 1], f = p.seq[b],
                                w = p.seq[c - 1], y = p.seq[c], r = p.seq[d - 1], t = p.at(d);
                            int sh = (d - c) - (b - a);
                            if (sh < 0 && (Lo[f] > b + sh || Lo[w] > c - 1 + sh)) return;
                            if (sh > 0 && (Hi[f] < b + sh || Hi[w] < c - 1 + sh)) return;
                            I64 delta = flip(p.pref[b] - p.pref[a], p.pref[d] - p.pref[b]) +
                                        flip(p.pref[c] - p.pref[b], p.pref[d] - p.pref[c]);
                            if (p.value.bill + delta > capB) return;
                            double val = base + info[l][y].c + info[w][x].c + info[m][t].c +
                                         info[r][f].c - info[l][x].c - info[m][f].c - info[w][y].c -
                                         info[r][t].c - delta * invB -
                                         rent * (p.value.bill + delta - root.value.bill);
                            int next = a, u = l, v = y;
                            double g = loss(l, y);
                            auto update = [&](int i, int j, int index) {
                                double h = loss(i, j);
                                if (h > g) u = i, v = j, next = index, g = h;
                            };
                            update(w, x, c + sh);
                            update(m, t, d);
                            update(r, f, b + sh);
                            val += keepOpen * g;
                            if (val + temperature * .27 <= threshold || info[u][v].mark == stamp)
                                return;
                            val += temperature * .27 * roll();
                            if (val <= threshold) return;
                            int pos = num;
                            for (int q = 0; q < num; q++)
                                if (top[q].u == u && top[q].vv == v) {
                                    pos = q;
                                    break;
                                }
                            if (pos < num && top[pos].score >= val) return;
                            Move mv{a, b, c, d};
                            if (sh > 0) {
                                for (int i = b; i < c; i++)
                                    if (i + sh > Hi[p.seq[i]]) return;
                            } else if (sh < 0) {
                                for (int i = b; i < c; i++)
                                    if (i + sh < Lo[p.seq[i]]) return;
                            }
                            Sol exact{p.value.bill + delta, p.value.arcs + arc[l][y] + arc[w][x] +
                                                                arc[m][t] + arc[r][f] - arc[l][x] -
                                                                arc[m][f] - arc[w][y] - arc[r][t]};
                            if (exact.util() > champion + 1e-13) val = 1e10;
                            double tax = node.edgePenalty + edgeTax[l][y] + edgeTax[w][x] +
                                         edgeTax[m][t] + edgeTax[r][f] - edgeTax[l][x] -
                                         edgeTax[m][f] - edgeTax[w][y] - edgeTax[r][t];
                            if (pos == num) num = min(num + 1, breadth);
                            while (pos && top[pos - 1].score < val) {
                                top[pos] = top[pos - 1];
                                pos--;
                            }
                            top[pos] = {mv, exact, next, j, u, v, val, tax};
                            if (num == breadth) threshold = top[num - 1].score;
                        };
                        bitset<Max> seen;
                        auto extend = [&](int x, int y, bool reverse) {
                            // Use reversed coordinates to handle holes at the far end of a block.
                            if (reverse) {
                                int tmp = x;
                                x = n - y;
                                y = n - tmp;
                            }
                            int D = y - x, maxR = min(reach, n - y), maxL = min(reach, D - 1);
                            if (!maxR || !maxL) return;
                            auto at = [&](int i) { return p.seq[reverse ? n - 1 - i : i]; };
                            auto index = [&](int u) { return reverse ? n - 1 - p.pos[u] : p.pos[u]; };
                            auto late = [&](int u) { return reverse ? n - 1 - Lo[u] : Hi[u]; };
                            auto early = [&](int u) { return reverse ? n - 1 - Hi[u] : Lo[u]; };
                            if (early(at(y)) > x || late(at(x)) < y + 1 - maxL) return;
                            int count = 0;
                            for (int t = y; t < y + maxR; t++) {
                                int u = at(t);
                                if (early(u) > t - D) break;
                                bool good = true;
                                for (int v : reverse ? post[u] : pre[u])
                                    if (unsigned(index(v) - x) < unsigned(D)) {
                                        good = false;
                                        break;
                                    }
                                if (!good) break;
                                count++;
                            }
                            if (!count) return;
                            int must = x, slack = n;
                            for (int len = 1; len <= maxL; len++) {
                                int u = at(x + len - 1);
                                slack = min(slack, late(u) - (x + len - 1));
                                for (int v : reverse ? pre[u] : post[u])
                                    if (index(v) < y) must = max(must, index(v) + 1);
                                if (must > x + len) continue;
                                int longest = min(count, len + slack - D);
                                if (longest < 1) continue;
                                unsigned bits = (1u << longest) - 1;
                                if (z) bits &= 1u | (7u << max(0, len - 2));
                                while (bits) {
                                    int r = 1 + countr_zero(bits);
                                    bits &= bits - 1;
                                    if (reverse)
                                        emit(n - y - r, n - y, n - x - len, n - x);
                                    else
                                        emit(x, x + len, y, y + r);
                                }
                            }
                        };
                        auto pick = [&](int i) {
                            if (abs(i - k) < 2 || seen[i]) return;
                            seen[i] = true;
                            int x = min(i, k), y = max(i, k);
                            extend(x, y, false);
                            extend(x, y, true);
                        };
                        if (k) {
                            int m = z ? 7 : 14;
                            for (int v : outE[p.seq[k - 1]]) {
                                pick(p.pos[v]);
                                if (!--m) break;
                            }
                        }
                        if (k < n) {
                            int m = z ? 7 : 14;
                            for (int v : inE[p.seq[k]]) {
                                pick(1 + p.pos[v]);
                                if (!--m) break;
                            }
                        }
                        for (int t = 2; t <= (z ? 3 : 7); t++) {
                            if (k >= t) pick(k - t);
                            if (k + t <= n) pick(k + t);
                        }
                    }

                    if (flat)
                        enumerate(integral_constant<int, 0>{});
                    else if (freeRun)
                        enumerate(integral_constant<int, 1>{});
                    else
                        enumerate(integral_constant<int, 2>{});
                }
                if (!num) break;
                active = num;
                for (int j = 0; j < num; j++) {
                    auto &p = top[j];
                    auto &item = queue[j];
                    item.pending = p.next;
                    item.edgePenalty = p.tax;
                    auto &row = item.r;
                    row.inherit(z ? layer[p.who].r : root, p.m, p.v);
                    double score = p.v.util() - p.tax - rent * (p.v.bill - root.value.bill);
                    if (score > max(local, prev - .16 / n)) {
                        local = score;
                        branch = row.seq;
                        nextPaid = p.tax;
                    }
                }
                if (bestSol.util() > bestScore + 1e-12) break;
                swap(layer, queue);
            }
        } else {
            r = root;
            r.cap = capB + capB / 800;
            r.budgetPenalty = 3;
            for (int t = 0; t < depth && sec() < stop; t++) {
                Move best{};
                Sol trial;
                double high = -1e9, cutoff = -(t ? .62 : .48) / n;
                int next = -1;
                double prior = -1e9, other = -1e9, third = -1e9;
                Sol ins;
                int send = 0;
                Move chosen{};
                double bias = .019 / n;
                auto offer = [&](Move m) {
                    auto [a, b, c, d] = m;
                    int l = r.at(a - 1), x = r.at(a), y = r.at(b - 1), u = r.at(c), z = r.at(d - 1),
                        q = r.at(d);
                    if (info[l][u].mark == stamp || info[y][q].mark == stamp) return;
                    double diff = info[l][u].c + info[y][q].c - info[l][x].c - info[z][q].c;
                    if (b == c)
                        diff += info[z][x].c - info[y][u].c;
                    else
                        diff += info[z][r.seq[b]].c + info[r.seq[c - 1]][x].c - info[y][r.seq[b]].c -
                                info[r.seq[c - 1]][u].c;
                    Load X = r.pref[b] - r.pref[a], Y = r.pref[c] - r.pref[b],
                         Z = r.pref[d] - r.pref[c];
                    I64 dc = flip(X, Y + Z) + flip(Y, Z);
                    I64 bill = r.value.bill + dc;
                    if (bill > r.cap) return;
                    double gain =
                        diff -
                        invB * (dc + 3 * (max(0LL, bill - capB) - max(0LL, r.value.bill - capB)));
                    if (gain <= cutoff) return;
                    double weak = -1e8;
                    int carry = -1;
                    auto check = [&](int i, int j, int k) {
                        double val = loss(i, j);
                        if (val > weak) {
                            weak = val;
                            carry = k;
                        }
                    };
                    check(l, u, a);
                    check(y, q, d);
                    if (b == c) {
                        if (info[z][x].mark == stamp) return;
                        check(z, x, a + d - c);
                    } else {
                        if (info[z][r.seq[b]].mark == stamp || info[r.seq[c - 1]][x].mark == stamp)
                            return;
                        check(z, r.seq[b], a + d - c);
                        check(r.seq[c - 1], x, a + d - b);
                    }
                    double trialMerit = gain + min(floorGap, weak) * credit + temperature * roll();
                    Sol v;
                    if (trialMerit + bias < high || trialMerit <= third ||
                        r.test(m, -1e50, v) <= -1e50)
                        return;
                    if (trialMerit > prior) {
                        third = other;
                        other = prior;
                        prior = trialMerit;
                        chosen = m;
                        ins = v;
                        send = carry;
                    } else if (trialMerit > other) {
                        third = other;
                        other = trialMerit;
                    } else
                        third = trialMerit;
                };
                const int H = close ? 2 : rnd(3) ? 4 : 9;
                auto scan = [&](int i) {
                    if (i == cut || seen[i] == turn) return;
                    seen[i] = turn;
                    prior = other = third = -1e9;
                    int a = min(cut, i), b = max(cut, i);
                    const int head = r.at(a - 1), tail = r.at(b);
                    int x = r.seq[a], y = r.seq[b - 1];
                    if (b < n && a >= Lo[tail]) {
                        int hi = min({n - b, H, Hi[x] - a});
                        for (int k = 1; k <= hi; k++) {
                            if (Lo[r.seq[b + k - 1]] > a + k - 1) break;
                            offer({a, b, b, b + k});
                        }
                    }
                    if (a && b - 1 <= Hi[head]) {
                        int hi = min({a, H, a - Lo[x]});
                        for (int k = 1; k <= hi; k++) {
                            if (Hi[r.seq[a - k]] < b - k) break;
                            offer({a - k, a, a, b});
                        }
                    }
                    if (b - a > 1) {
                        int hi = min(b - a - 1, H);
                        for (int k = 1; k <= hi; k++) {
                            if (b - k > Hi[x] || Lo[r.seq[a + k]] > a) continue;
                            offer({a, a + k, a + k, b});
                        }
                        hi = min(hi, b - a - 1 - hi);
                        for (int k = 1; k <= hi; k++) {
                            if (a + k - 1 < Lo[y] || Hi[r.seq[b - k - 1]] < b - 1) continue;
                            offer({a, b - k, b - k, b});
                        }
                    }
                    if (b < n && Lo[tail] <= a && Hi[x] >= b) {
                        offer({a, a + 1, b, b + 1});
                        if (b - a > 2 && b + 1 < n) {
                            offer({a, a + 2, b, b + 2});
                            if (!close) {
                                offer({a, a + 1, b, b + 2});
                                offer({a, a + 2, b, b + 1});
                            }
                            if (focus && b + 3 <= n && b - a > 3) {
                                for (int i = 3; i <= min(5, n - b); i++) {
                                    offer({a, a + 1, b, b + i});
                                    offer({a, a + 2, b, b + i});
                                    if (b - a > i) {
                                        offer({a, a + i, b, b + 1});
                                        offer({a, a + i, b, b + i});
                                    }
                                }
                            }
                        }
                    }
                    if (prior > -1e8) {
                        double merit =
                            prior + min(bias, .23 * (prior - other + (close ? 0 : prior - third)));
                        if (merit > high) {
                            high = merit;
                            best = chosen;
                            trial = ins;
                            next = send;
                            cutoff = max(cutoff, high - bias - floorGap * credit - temperature);
                        }
                    }
                };
                ++turn;
                int rad = narrow ? 17 : close ? 7 : rnd(4) ? 21 : 65;
                for (int i = max(0, cut - rad); i <= min(n, cut + rad); i++)
                    scan(i);
                if (cut) {
                    int cnt = close ? 9 : 23;
                    for (int v : outE[r.seq[cut - 1]]) {
                        scan(r.pos[v]);
                        if (!--cnt) break;
                    }
                }
                if (cut < n) {
                    int cnt = close ? 9 : 23;
                    for (int v : inE[r.seq[cut]]) {
                        scan(r.pos[v] + 1);
                        if (!--cnt) break;
                    }
                }
                if (!best.end) break;
                for (int k : {best.start, best.leftEnd, best.rightStart, best.end})
                    info[r.at(k - 1)][r.at(k)].mark = stamp;
                auto [a, b, c, d] = best;
                auto chargeAtCut = [&](int k) { return edgeTax[r.at(k - 1)][r.at(k)]; };
                paidNow -=
                    chargeAtCut(a) + chargeAtCut(b) + chargeAtCut(d) + (b == c ? 0 : chargeAtCut(c));
                r.apply(best, trial);
                paidNow += chargeAtCut(a) + chargeAtCut(a + d - c) + chargeAtCut(d) +
                           (b == c ? 0 : chargeAtCut(a + d - b));
                if (bestSol.util() > bestScore + 1e-12) {
                    break;
                }
                if (t >= 1 && r.value.bill <= capB && r.value.util() - paidNow > local &&
                    r.value.util() - paidNow > prev - .175 / n) {
                    local = r.value.util() - paidNow;
                    nextPaid = paidNow;
                    branch = r.seq;
                }
                if (r.value.util() < bestScore - 1. / n) break;
                cut = next;
            }
        }
        if (!freeRun && tries % 87 == 0) combine(ans, beam ? root.seq : r.seq, rnd(2), stop);
        bool win = bestSol.util() > bestScore + 1e-12;
        if (win) {
            stale = 0;
            amount = max(6, amount - 2);
        } else if (++stale % 84 == 0)
            amount = min(19, amount + 3);
        wgt[op] = .98 * wgt[op] + .02 * (win ? 12 : local > prev ? 2 : .28);
        if (win || stale >= 340) {
            if (stale >= 340 || touched.size() > 30) reset();
            stale = 0;
            rootOrder = ans;
            root = Tour(ans);
            paid = total(ans);
            prev = bestSol.util() - paid;
        } else if (local + nextPaid > bestScore - .86 / n && local > prev + drift * log(roll())) {
            rootOrder = move(branch);
            prev = local;
            paid = nextPaid;
            root = Tour(rootOrder);
        }
        if (stale && stale % 21 == 0) {
            for (int z = 0; z < 1 + amount / 7; z++) {
                int k = 1;
                double best = -1e9;
                for (int x = 0; x < 25; x++) {
                    int j = 1 + rnd(n - 1), u = rootOrder[j - 1], v = rootOrder[j];
                    double s = (.04 / n + loss(u, v)) / (1 + 30 * n * edgeTax[u][v]);
                    if (s > best) {
                        best = s;
                        k = j;
                    }
                }
                bump(k);
            }
            paid = total(rootOrder);
            prev = root.value.util() - paid;
        }
    }
    reset();
}
void displace(double endAt) {
    if (n < 5) return;
    int tick = 0, used[Max] = {}, d = 5;
    while (sec() < endAt) {
        Tour r(ans);
        ++tick;
        r.cap = capB + capB / 1200;
        r.budgetPenalty = 4;
        int u = r.seq[rnd(n)];
        double best = -1e30;
        for (int t = 0; t < 8; t++) {
            int i = rnd(n - 1);
            auto e = arc[r.seq[i]][r.seq[i + 1]];
            double v = e.risk * rho - e.gain * (1. / max(1, Q + bestSol.arcs.gain));
            if (v > best) best = v, u = r.seq[i + rnd(2)];
        }
        double startScore = bestSol.util();
        for (int z = 0; z < d && sec() < endAt; z++) {
            int i = r.pos[u], take = -1;
            used[u] = tick;
            Move m{};
            Sol s;
            double high = -(z ? .37 : .48) / n, h = .025 / n;
            for (int j = Lo[u]; j <= Hi[u]; j++) {
                if (j == i || used[r.seq[j]] == tick) continue;
                Move q = i < j ? Move{i, i + 1, i + 1, j + 1} : Move{j, i, i, i + 1};
                Sol v;
                double y = r.test(q, high - h, v);
                if (y <= high - h) continue;
                y += roll() * h;
                if (y > high) high = y, m = q, s = v, take = r.seq[j];
            }
            if (take < 0) break;
            r.apply(m, s);
            u = take;
            if (bestSol.util() > startScore + 1e-12) break;
        }
        if (bestSol.util() > startScore + 1e-12)
            d = 5;
        else if (tick % 27 == 0)
            d = min(20, d + 2);
    }
}

// 寻找初始解，再按约束类型分配搜索时间。主函数会把剩余时间交给 chase。
void search() {
    if (initialize()) {
        doneDP = true;
        return;
    }
    const double hard = limit - .015;
    double endTime = min(hard, max(sec() + .75, limit * .35));
    if (!freeRun) exactLayers(min(hard * .2, sec() + .11));
    if (settled()) return;
    int range = 0;
    for (int u = 0; u < n; u++)
        range += Hi[u] - Lo[u];
    if (range <= n * 75 && !freeRun) endTime = hard - .02;
    if (range >= n * 95 && (freeRun || flat)) endTime = min(endTime, sec() + .61);
    if (bestSol.bill > capB) rescue(hard);
    if (bestSol.bill > capB || sec() >= endTime) return;
    rankEdges();
    if (freeRun) {
        keep(matching(max(1., Q + 91000. * (n - 1)), 0., 0., endTime * .28));
        if (flat) {
            for (int t = 0; t < 3 && !doneDP && sec() < endTime * .30; ++t) {
                int denom = max(1, Q + bestSol.arcs.gain);
                keep(matching(denom, 0., 0., min(endTime * .30, sec() + .29)));
                if (Q + bestSol.arcs.gain == denom) break;
            }
        }
    }
    if (doneDP) return;
    Tour greedy(ans);
    greedy.descent(min(endTime, sec() + .14), 16);
    if (flat && freeRun) repairFragments(min(endTime, sec() + .65));
    int span = 0;
    for (int u = 0; u < n; ++u)
        span += Hi[u] - Lo[u];
    bool local = !freeRun && span < 75 * n;
    Seq otherParent = backup;
    if (!freeRun && cheap.bill < capB - capB / 200) {
        for (int step = 0; step < 4 && sec() < endTime * .13; ++step) {
            Seq path = bundles(step < 2 ? backup : ans, .02 + step * .019, step % 2);
            if (eval(path).bill > capB) continue;
            Tour seed(path);
            keep(path);
            seed.descent(min(endTime, sec() + .023), 5);
            combine(ans, seed.seq, step % 2, min(endTime, sec() + .012));
        }
    }
    double recent = bestSol.util();
    int stale = 0;
    for (int phase = 0; sec() < endTime; ++phase) {
        if (bestSol.util() > recent + 1e-8) {
            recent = bestSol.util();
            stale = 0;
        } else
            ++stale;
        if (stale >= 5 && sec() > .94 && (n <= 68 || span <= 9 * n)) break;
        bool tight = !flat && cheap.bill >= capB - capB / 200;
        if (local && !tight && sec() < endTime) {
            int w = phase % 3 == 0 ? 15 : phase % 3 == 1 ? 10 : 22;
            int breadth = min(phase % 3 == 0 ? 620 : 470, 148000 / n);
            Seq seed = frontier(ans, w, breadth, phase % 2, phase % 3 == 1 ? .72 : 1.,
                                phase % 3 == 1 ? .2 : .78, min(endTime, sec() + .50), true);
            if (eval(seed).bill <= capB) {
                Tour tune(seed);
                tune.descent(min(endTime, sec() + .03), 5);
            }
        }
        if (!freeRun && sec() < endTime) {
            int w = tight ? 5 : (phase % 3 == 0 ? 4 : phase % 3 == 1 ? 7 : 9);
            bandSearch(ans, w, min(endTime, sec() + (tight ? .25 : .12)));
        }
        if (tight && !freeRun && sec() < endTime) {
            int radius = phase % 3 == 0 ? 14 : phase % 3 == 1 ? 21 : 10;
            int width = min(520, 106000 / n);
            frontier(phase % 3 == 0 ? backup : ans, radius, width, phase % 2,
                     max(1., marginal * (phase % 2 ? .90 : 1.04)), phase % 3 == 0 ? .0 : .35,
                     min(endTime, sec() + .49), true);
        }
        if (phase && !freeRun) {
            double endAt = min(endTime, sec() + .035);
            for (int k = 0; k < 3 && sec() < endAt; ++k)
                remix(ans, endAt, tight ? 10 : 2);
        }
        if (flat && freeRun && phase) repairFragments(min(endTime, sec() + .15));
        Seq old = ans;
        Seq path = ans;
        if (phase % 4 == 2 && (tight || freeRun || phase > 4)) {
            Seq other = (!tight && !freeRun) ? bundles(backup, .1, rnd(2))
                                             : schedule(backup, rnd(2), .6 + roll() * 2.);
            Sol v = eval(other);
            if (v.bill <= capB) {
                keep(other);
                path = move(other);
            } else if (tight)
                path = backup;
        }
        if (phase && freeRun && phase % 3 == 1) {
            Seq other = matching(max(1, Q + bestSol.arcs.gain), flat ? 0. : 5., .02 * roll(),
                                 min(endTime, sec() + .12));
            if (eval(other).bill <= capB) {
                keep(other);
                path = move(other);
            }
        }
        Tour work(move(path));
        double slice = clamp(.05 + n * .0018, .15, 1.0);
        if (!flat && !tight) slice *= .62;
        if (tight) slice *= .83;
        if (tight && !freeRun) slice *= .45;
        if (local && !tight) slice *= .68;
        double reserve = freeRun ? 0. : .10;
        anneal(work, min(endTime - reserve, sec() + slice), phase);
        if (!freeRun && sec() < endTime) {
            double endAt = min(endTime, sec() + .050);
            combine(ans, work.seq, phase & 1, endAt);
            combine(ans, otherParent, !(phase & 1), endAt);
            combine(ans, old, phase & 1, endAt);
            otherParent = work.seq;
        }
        if (sec() >= endTime - reserve - .001 && reserve > 0) {
            bandSearch(ans, 4, endTime);
            break;
        }
        Tour polish(ans);
        polish.descent(min(endTime, sec() + .06), 8);
    }
}
} // namespace routing
int main() {
    using namespace routing;
    if (!readProblem()) return 0;
    search();
    if (!doneDP && !settled() && bestSol.bill <= capB) {
        double e = limit - .016;
        chase(e - .35, .089);
        displace(e);
    }
    if (ans.empty()) ans = topo;
    for (int i = 0; i < n; i++)
        printf("%d%c", ans[i] + 1, i + 1 == n ? '\n' : ' ');
}
