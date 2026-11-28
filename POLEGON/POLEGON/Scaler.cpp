//
//  Scaler.cpp
//  arg_branch_length
//
//  Created by Yun Deng on 10/31/23.
//  Modified by Wonseop Lim on 08/15/26.
//

#include "Scaler.hpp"
#include <queue>
#include <tuple>
#include <cmath>

Scaler::Scaler() {}

void Scaler::compute_deltas(DAG &dag) {
    int n = (int)dag.nodes.size();
    node_deltas.assign(n, 0.0);
    for (int j = 0; j < n; j++) {
        double d = 0;
        for (int k = dag.child_start[j]; k < dag.child_start[j+1]; k++)
            d -= dag.child_span[k];
        for (int k = dag.parent_start[j]; k < dag.parent_start[j+1]; k++)
            d += dag.parent_span[k];
        node_deltas[j] = d;
    }
}

void Scaler::compute_accumulated_arg_length(const vector<double> &times) {
    int n = (int)node_deltas.size();
    sorted_order.resize(n);
    for (int i = 0; i < n; i++) sorted_order[i] = i;
    sort(sorted_order.begin(), sorted_order.end(), [&times](int a, int b) {
        return times[a] != times[b] ? times[a] < times[b] : a < b;
    });
    rates.resize(n);
    accumulated_arg_length.assign(n, 0.0);
    double r = 0;
    for (int i = 0; i < n; i++) {
        r += node_deltas[sorted_order[i]];
        rates[i] = r;
    }
    for (int i = 1; i < n; i++)
        accumulated_arg_length[i] = accumulated_arg_length[i-1]
            + rates[i-1]*(times[sorted_order[i]] - times[sorted_order[i-1]]);
}

void Scaler::compute_old_grid(const vector<double> &times) {
    int m = (int)sorted_order.size();
    old_grid.assign(num_bins + 1, 0.0);
    for (int b = 1; b <= num_bins; b++) {
        double partial_arg_length = accumulated_arg_length.back()*b/num_bins;
        auto it = upper_bound(accumulated_arg_length.begin(),
                              accumulated_arg_length.end(), partial_arg_length);
        int i = min(m - 1, (int)distance(accumulated_arg_length.begin(), it));
        double residue = max(0.0, accumulated_arg_length[i] - partial_arg_length);
        old_grid[b] = times[sorted_order[i]] - residue/rates[i-1];
    }
    old_grid[num_bins] = nextafter(times[sorted_order[m-1]], (double)INT_MAX);
    for (int b = 1; b <= num_bins; b++)
        old_grid[b] = max(old_grid[b], nextafter(old_grid[b-1], (double)INT_MAX));
    observed_arg_length.assign(num_bins, 0.0);
    expected_arg_length.assign(num_bins, accumulated_arg_length.back()/num_bins);
}

void Scaler::map_mutations(DAG &dag, const vector<double> &times) {
    const vector<double> &og = old_grid;
    vector<double> slope(num_bins + 1, 0.0);
    for (Branch *b : dag.branches) {
        double lb = times[b->lower_node->index];
        double ub = times[b->upper_node->index];
        double w = b->mutation_count;
        double l = ub - lb;
        int x = (int)(upper_bound(og.begin(), og.end(), lb) - og.begin()) - 1;
        int y = (int)(upper_bound(og.begin(), og.end(), ub) - og.begin()) - 1;
        x = min(max(x, 0), num_bins - 1);
        y = min(max(y, 0), num_bins - 1);
        if (x == y) {
            observed_arg_length[x] += w;
            continue;
        }
        double p = w/l;
        observed_arg_length[x] += p*(og[x+1] - lb);
        observed_arg_length[y] += p*(ub - og[y]);
        slope[x+1] += p;
        slope[y] -= p;
    }
    double r = 0;
    for (int k = 0; k < num_bins; k++) {
        r += slope[k];
        observed_arg_length[k] += r*(og[k+1] - og[k]);
    }
}

void Scaler::compute_new_grid(double theta) {
    scaling_factors.assign(num_bins, 1.0);
    new_grid.assign(num_bins + 1, 0.0);
    for (int k = 0; k < num_bins; k++) {
        scaling_factors[k] = observed_arg_length[k]/(theta*expected_arg_length[k]);
        new_grid[k+1] = new_grid[k] + (old_grid[k+1] - old_grid[k])*scaling_factors[k];
    }
}

void Scaler::rescale(DAG &dag, vector<double> &times, double theta) {
    compute_accumulated_arg_length(times);
    compute_old_grid(times);
    map_mutations(dag, times);
    compute_new_grid(theta);
    apply_scaling_factors(dag, times);
}

void Scaler::apply_scaling_factors(DAG &dag, vector<double> &times) const {
    int n = (int)dag.nodes.size();
    const vector<double> &og = old_grid;
    for (int i = 0; i < n; i++) {
        if (dag.nodes[i]->is_sample) continue;
        if (dag.parent_start[i] == dag.parent_start[i+1] && dag.child_start[i] == dag.child_start[i+1]) continue;
        int k = (int)(upper_bound(og.begin(), og.end(), times[i]) - og.begin()) - 1;
        k = min(max(k, 0), num_bins - 1);
        times[i] = new_grid[k] + scaling_factors[k]*(times[i] - og[k]);
    }
    lift(dag, times);
}

void Scaler::lift(DAG &dag, vector<double> &times) const {
    for (int i : dag.internal_by_time) {
        double lb = dag.lower_bound(i, times);
        if (times[i] <= lb) times[i] = lb + 1e-6;
    }
}

namespace {

struct Path {
    vector<double> curve;
    vector<pair<int, int>> merges;
};

double loglik(const vector<double> &o, const vector<double> &e, double theta) {
    double s = 0;
    for (size_t b = 0; b < o.size(); b++)
        if (o[b] > 0) s += o[b]*log(o[b]/(theta*e[b]));
    return s;
}

double factor(double o, double e, double theta, double fk, double beta) {
    return (o + beta*fk)/(theta*e + beta);
}

Path merge_path(const vector<double> &O, const vector<double> &E, int G, int B, double theta,
                const vector<double> *Ote, const vector<double> *Ete, double scale, const vector<double> *fk,
                double beta) {
    vector<vector<double>> so(G, vector<double>(B)), se(G, vector<double>(B)), st, ste;
    for (int g = 0; g < G; g++)
        for (int b = 0; b < B; b++) {
            so[g][b] = O[g*B + b];
            se[g][b] = E[g*B + b];
        }
    if (Ote) {
        st.assign(G, vector<double>(B));
        ste.assign(G, vector<double>(B));
        for (int g = 0; g < G; g++)
            for (int b = 0; b < B; b++) {
                st[g][b] = (*Ote)[g*B + b];
                ste[g][b] = (*Ete)[g*B + b];
            }
    }
    vector<double> lam(G);
    for (int g = 0; g < G; g++) lam[g] = loglik(so[g], se[g], theta);
    vector<int> nxt(G), prv(G), ver(G, 0);
    vector<char> alive(G, 1);
    for (int g = 0; g < G; g++) {
        nxt[g] = g + 1 < G ? g + 1 : -1;
        prv[g] = g - 1;
    }
    auto cost = [&](int i) {
        int j = nxt[i];
        vector<double> o(B), e(B);
        for (int b = 0; b < B; b++) {
            o[b] = so[i][b] + so[j][b];
            e[b] = se[i][b] + se[j][b];
        }
        return lam[i] + lam[j] - loglik(o, e, theta);
    };
    auto test_ll = [&](int i) {
        double s = 0;
        for (int b = 0; b < B; b++) {
            double f = factor(so[i][b], se[i][b], theta, (*fk)[b], beta);
            if (st[i][b] > 0) s += st[i][b]*log(f > 0 ? f : 1);
            s -= scale*theta*ste[i][b]*f;
        }
        return s;
    };
    typedef tuple<double, int, int> Entry;
    priority_queue<Entry, vector<Entry>, greater<Entry>> heap;
    for (int i = 0; i + 1 < G; i++) heap.push(Entry(cost(i), i, 0));
    Path path;
    vector<double> tl;
    double total = 0;
    if (Ote) {
        tl.resize(G);
        for (int g = 0; g < G; g++) {
            tl[g] = test_ll(g);
            total += tl[g];
        }
        path.curve.assign(G + 1, 0);
        path.curve[G] = total;
    }
    int m = G;
    while (m > 1) {
        Entry top = heap.top();
        heap.pop();
        int i = get<1>(top);
        if (!alive[i] || get<2>(top) != ver[i] || nxt[i] == -1) continue;
        int j = nxt[i];
        for (int b = 0; b < B; b++) {
            so[i][b] = so[i][b] + so[j][b];
            se[i][b] = se[i][b] + se[j][b];
        }
        lam[i] = loglik(so[i], se[i], theta);
        alive[j] = 0;
        nxt[i] = nxt[j];
        if (nxt[j] != -1) prv[nxt[j]] = i;
        path.merges.push_back({i, j});
        m--;
        if (Ote) {
            for (int b = 0; b < B; b++) {
                st[i][b] = st[i][b] + st[j][b];
                ste[i][b] = ste[i][b] + ste[j][b];
            }
            double fresh = test_ll(i);
            total += fresh - tl[i] - tl[j];
            tl[i] = fresh;
            path.curve[m] = total;
        }
        ver[i]++;
        if (nxt[i] != -1) heap.push(Entry(cost(i), i, ver[i]));
        int p = prv[i];
        if (p != -1) {
            ver[p]++;
            heap.push(Entry(cost(p), p, ver[p]));
        }
    }
    return path;
}

vector<pair<int, int>> partition(const vector<pair<int, int>> &merges, int G, int d) {
    vector<int> end(G);
    vector<char> alive(G, 1);
    for (int g = 0; g < G; g++) end[g] = g + 1;
    for (int k = 0; k < G - d; k++) {
        end[merges[k].first] = end[merges[k].second];
        alive[merges[k].second] = 0;
    }
    vector<pair<int, int>> regions;
    for (int g = 0; g < G; g++)
        if (alive[g]) regions.push_back({g, end[g]});
    return regions;
}

int fold_of(std::mt19937_64 &r, int folds) {
    return (int)((double)(r() >> 11)*0x1.0p-53*folds);
}

// edge-fold path for CV; rejected for now

// int fold_of(unsigned long long key, int folds) {
//     key += 0x9e3779b97f4a7c15ULL;
//     key = (key ^ (key >> 30))*0xbf58476d1ce4e5b9ULL;
//     key = (key ^ (key >> 27))*0x94d049bb133111ebULL;
//     key ^= key >> 31;
//     return (int)((double)(key >> 11)*0x1.0p-53*folds);
// }

}

void Scaler::load_fixed_regions(const DAG &dag, string blocks_file) {
    ifstream fin(blocks_file);
    double left, right;
    while (fin >> left >> right)
        fixed_regions.push_back({(int)llround(left/dag.window), min(dag.num_windows, (int)llround(right/dag.window))});
}

void Scaler::map_cells(const DAG &dag, const vector<double> &times, const vector<double> &w, bool rate,
                       vector<double> &out, const vector<int> *fold) const {
    int B = num_bins, G = dag.num_windows * (fold ? folds : 1);
    const vector<double> &og = old_grid;
    out.assign((size_t)G*B, 0.0);
    vector<double> slope((size_t)G*(B + 1), 0.0);
    vector<int> cover((size_t)G*(B + 1), 0);
    for (size_t i = 0; i < dag.piece_lower.size(); i++) {
        double wi = w[i];
        if (wi == 0) continue;
        double lb = times[dag.piece_lower[i]], ub = times[dag.piece_upper[i]];
        int x = (int)(upper_bound(og.begin(), og.end(), lb) - og.begin()) - 1;
        int y = (int)(upper_bound(og.begin(), og.end(), ub) - og.begin()) - 1;
        x = min(max(x, 0), B - 1);
        y = min(max(y, 0), B - 1);
        size_t g = dag.piece_window[i] + (fold ? (size_t)(*fold)[i]*dag.num_windows : 0);
        double total = rate ? wi*(ub - lb) : wi;
        double p = rate ? wi : wi/(ub - lb);
        if (x == y) {
            out[g*B + x] += total;
            continue;
        }
        out[g*B + x] += p*(og[x+1] - lb);
        out[g*B + y] += p*(ub - og[y]);
        slope[g*(B + 1) + x + 1] += p;
        slope[g*(B + 1) + y] -= p;
        cover[g*(B + 1) + x + 1]++;
        cover[g*(B + 1) + y]--;
    }
    for (size_t g = 0; g < (size_t)G; g++) {
        double r = 0;
        int c = 0;
        for (int b = 0; b < B; b++) {
            r += slope[g*(B + 1) + b];
            c += cover[g*(B + 1) + b];
            if (c > 0) out[g*B + b] += r*(og[b+1] - og[b]);
        }
    }
}

vector<pair<int, int>> Scaler::choose_regions(const DAG &dag, const vector<double> &times, double theta,
                                              unsigned long long fold_seed) const {
    int B = num_bins, G = dag.num_windows;
    size_t P = dag.piece_lower.size(), C = (size_t)G*B;
    vector<double> O(C, 0), E(C, 0), total(G + 1, 0);
    // int n = (int)dag.nodes.size();
    // if (none_of(dag.piece_mut.begin(), dag.piece_mut.end(), [](int x) { return x > 0; })) {
    //     vector<int> fold(P);
    //     for (size_t i = 0; i < P; i++)
    //         fold[i] = fold_of(fold_seed ^ ((unsigned long long)dag.piece_lower[i]*n + dag.piece_upper[i]), folds);
    //     vector<double> Of, Ef;
    //     map_cells(dag, times, dag.piece_count, false, Of, &fold);
    //     map_cells(dag, times, dag.piece_exposure, true, Ef, &fold);
    //     for (int f = 0; f < folds; f++) {
    //         vector<double> Ote(Of.begin() + f*C, Of.begin() + (f + 1)*C), Ete(Ef.begin() + f*C, Ef.begin() + (f + 1)*C);
    //         vector<double> Otr(C, 0), Etr(C, 0), fk(B, 0), eb(B, 0);
    //         for (int h = 0; h < folds; h++) {
    //             if (h == f) continue;
    //             for (size_t c = 0; c < C; c++) {
    //                 Otr[c] += Of[h*C + c];
    //                 Etr[c] += Ef[h*C + c];
    //             }
    //         }
    //         for (size_t c = 0; c < C; c++) {
    //             O[c] += Ote[c];
    //             E[c] += Ete[c];
    //             fk[c % B] += Otr[c];
    //             eb[c % B] += Etr[c];
    //         }
    //         for (int b = 0; b < B; b++) fk[b] /= theta*eb[b];
    //         Path path = merge_path(Otr, Etr, G, B, theta, &Ote, &Ete, 1, &fk, beta);
    //         for (int d = 1; d <= G; d++) total[d] += path.curve[d];
    //     }
    // } else {
        map_cells(dag, times, dag.piece_exposure, true, E);
        vector<double> mutd(dag.piece_mut.begin(), dag.piece_mut.end());
        map_cells(dag, times, mutd, false, O);
        double rho = 1.0/folds;
        vector<double> Etr(C), Etr_b(B, 0);
        for (size_t c = 0; c < C; c++) Etr[c] = (1 - rho)*E[c];
        for (int g = 0; g < G; g++)
            for (int b = 0; b < B; b++) Etr_b[b] += Etr[(size_t)g*B + b];
        for (int f = 0; f < folds; f++) {
            vector<double> wf(P, 0), Of, Otr(C), fk(B, 0);
            std::mt19937_64 r(fold_seed);
            for (size_t i = 0; i < P; i++)
                for (int m = 0; m < dag.piece_mut[i]; m++)
                    if (fold_of(r, folds) == f) wf[i] += 1;
            map_cells(dag, times, wf, false, Of);
            for (size_t c = 0; c < C; c++) Otr[c] = O[c] - Of[c];
            for (int g = 0; g < G; g++)
                for (int b = 0; b < B; b++) fk[b] += Otr[(size_t)g*B + b];
            for (int b = 0; b < B; b++) fk[b] /= theta*Etr_b[b];
            Path path = merge_path(Otr, Etr, G, B, theta, &Of, &Etr, rho/(1 - rho), &fk, beta);
            for (int d = 1; d <= G; d++) total[d] += path.curve[d];
        }
    // }
    int best = G;
    for (int d = G - 1; d >= 1; d--)
        if (total[d] > total[best]) best = d;
    Path full = merge_path(O, E, G, B, theta, nullptr, nullptr, 1, nullptr, beta);
    return partition(full.merges, G, best);
}

void Scaler::apply_region_factors(DAG &dag, vector<double> &times, const vector<pair<int, int>> &regions,
                                  const vector<double> &O, const vector<double> &E, double theta) const {
    int B = num_bins, G = dag.num_windows, R = (int)regions.size(), n = (int)dag.nodes.size();
    const vector<double> &og = old_grid;
    vector<double> Ob(B, 0), Eb(B, 0), cb(B);
    for (int g = 0; g < G; g++)
        for (int b = 0; b < B; b++) {
            Ob[b] += O[(size_t)g*B + b];
            Eb[b] += E[(size_t)g*B + b];
        }
    for (int b = 0; b < B; b++) cb[b] = Ob[b]/(theta*Eb[b]);
    vector<int> reg_of(G);
    vector<double> f((size_t)R*B), Gr((size_t)R*(B + 1), 0);
    for (int r = 0; r < R; r++) {
        for (int g = regions[r].first; g < regions[r].second; g++) reg_of[g] = r;
        for (int b = 0; b < B; b++) {
            double o = 0, e = 0;
            for (int g = regions[r].first; g < regions[r].second; g++) {
                o += O[(size_t)g*B + b];
                e += E[(size_t)g*B + b];
            }
            f[(size_t)r*B + b] = factor(o, e, theta, cb[b], beta);
            Gr[(size_t)r*(B + 1) + b + 1] = Gr[(size_t)r*(B + 1) + b] + (og[b+1] - og[b])*f[(size_t)r*B + b];
        }
    }
    vector<double> fresh = times;
    for (int v = 0; v < n; v++) {
        if (dag.nodes[v]->is_sample) continue;
        if (dag.parent_start[v] == dag.parent_start[v+1] && dag.child_start[v] == dag.child_start[v+1]) continue;
        double t = times[v];
        int k = (int)(upper_bound(og.begin(), og.end(), t) - og.begin()) - 1;
        k = min(max(k, 0), B - 1);
        double fv = 0, gv = 0;
        for (int idx = dag.window_start[v]; idx < dag.window_start[v+1]; idx++) {
            int r = reg_of[dag.window_index[idx]];
            fv += dag.window_weight[idx]*f[(size_t)r*B + k];
            gv += dag.window_weight[idx]*Gr[(size_t)r*(B + 1) + k];
        }
        fresh[v] = gv + fv*(t - og[k]);
    }
    times = fresh;
    lift(dag, times);
}

void Scaler::rescale_regions(DAG &dag, vector<double> &times, double theta, int rounds, unsigned long long seed) {
    std::mt19937_64 rng(seed);
    vector<pair<int, int>> regions = fixed_regions;
    vector<double> O, E;
    for (int k = 0; k < rounds; k++) {
        compute_accumulated_arg_length(times);
        compute_old_grid(times);
        if (regions.empty()) regions = choose_regions(dag, times, theta, rng());
        map_cells(dag, times, dag.piece_count, false, O);
        map_cells(dag, times, dag.piece_exposure, true, E);
        apply_region_factors(dag, times, regions, O, E, theta);
    }
}
