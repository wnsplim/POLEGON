//
//  DAG.cpp
//  POLEGON
//
//  Created by Yun Deng on 10/31/23.
//  Updated by Wonseop Lim on 08/15/26.
//

#include <cassert>
#include <set>
#include <unordered_set>
#include <omp.h>
#include "DAG.hpp"

DAG::DAG(double n) {
    Ne = n;
}

void DAG::load_dag(const vector<double> &node_table, const vector<double> &branch_table,
                   const vector<double> &counts_table, Mutation_map *mm) {
    load_nodes(node_table);
    load_branches(branch_table, counts_table, mm);
}

void DAG::map_mutations(const vector<double> &mut_table) {
    for (size_t r = 0; r < mut_table.size(); r += 4) {
        double n1 = mut_table[r + 1], n2 = mut_table[r + 2];
        if (n2 >= 0) search_branch(nodes[(int) n1], nodes[(int) n2])->mutation_count += 1;
    }
}

void DAG::compute_mutation_rates(double theta) {
    for (Branch *b : branches) {
        b->mutation_rate = b->span*theta*Ne;
    }
}

void DAG::compute_non_root_lambda() {
    int n = (int)nodes.size();
    non_root_lambda.assign(n, 0.0);
    for (int i = 0; i < n; i++) {
        if (nodes[i]->is_sample or parent_start[i] == parent_start[i+1]) continue;
        double d = 0, s = 0;
        for (int k = child_start[i]; k < child_start[i+1]; k++) {
            d += child_data[k]->mutation_count;
            s += child_data[k]->mutation_rate;
        }
        for (int k = parent_start[i]; k < parent_start[i+1]; k++)
            s -= parent_data[k]->mutation_rate;
        non_root_lambda[i] = (d + 1)/s;
    }
}

void DAG::compute_root_lambda() {
    int n = (int)nodes.size();
    root_lambda.assign(n, 0.0);
    for (int i = 0; i < n; i++) {
        if (nodes[i]->is_sample or parent_start[i] != parent_start[i+1]) continue;
        double d = 0, s = 0;
        for (int k = child_start[i]; k < child_start[i+1]; k++) {
            d += child_data[k]->mutation_count;
            s += child_data[k]->mutation_rate;
        }
        root_lambda[i] = (d + 1)/s;
    }
}

void DAG::apply_tip_ages(const vector<double> &tip_ages, double gen_time) {
    vector<double> tip_ages_coal;
    double min_age = numeric_limits<double>::infinity();
    sample_output_ages.assign(nodes.size(), 0.0);
    size_t next = 0;
    for (int i = 0; i < (int)nodes.size(); i++) {
        if (nodes[i]->is_sample) {
            double age_years = tip_ages[next++];
            sample_output_ages[i] = age_years;
            double age_coal = age_years / (gen_time * Ne);
            tip_ages_coal.push_back(age_coal);
            min_age = min(min_age, age_coal);
        }
    }
    time_origin = min_age;
    for (int i = 0; i < (int)nodes.size(); i++) {
        nodes[i]->time -= min_age;
    }
    int s = 0;
    for (int i = 0; i < (int)nodes.size(); i++) {
        if (nodes[i]->is_sample) {
            nodes[i]->time = tip_ages_coal[s++] - min_age;
        }
    }
    compute_internal_by_time();
    for (int i : internal_by_time) {
        double lb = lower_bound(i);
        if (nodes[i]->time <= lb) {
            nodes[i]->time = lb + 1e-6;
        }
    }
}

void DAG::compute_internal_by_time() {
    internal_by_time.clear();
    for (int i = 0; i < (int)nodes.size(); i++)
        if (!nodes[i]->is_sample) internal_by_time.push_back(i);
    sort(internal_by_time.begin(), internal_by_time.end(),
         [this](int a, int b) { return nodes[a]->time < nodes[b]->time; });
}

// Chromatic decomposition (Matula & Beck 1983)
void DAG::compute_coloring() {
    int n = (int)nodes.size();
    perm_cache.erase(remove_if(perm_cache.begin(), perm_cache.end(), [this](int i) {
        return parent_start[i] == parent_start[i+1] && child_start[i] == child_start[i+1];
    }), perm_cache.end());

    vector<vector<int>> adj(n);
    for (int i : perm_cache) {
        for (int k = parent_start[i]; k < parent_start[i+1]; k++) {
            int j = parent_data[k]->upper_node->index;
            if (j < n && !nodes[j]->is_sample)
                adj[i].push_back(j);
        }
        for (int k = child_start[i]; k < child_start[i+1]; k++) {
            int j = child_data[k]->lower_node->index;
            if (!nodes[j]->is_sample)
                adj[i].push_back(j);
        }
        sort(adj[i].begin(), adj[i].end());
        adj[i].erase(unique(adj[i].begin(), adj[i].end()), adj[i].end());
    }

    vector<int> deg(n, 0);
    for (int i : perm_cache) deg[i] = (int)adj[i].size();

    vector<bool> removed(n, false);
    set<pair<int,int>> pq;
    for (int i : perm_cache) pq.insert({deg[i], i});

    vector<int> order;
    order.reserve(perm_cache.size());
    while (!pq.empty()) {
        int i = pq.begin()->second;
        pq.erase(pq.begin());
        removed[i] = true;
        order.push_back(i);
        for (int j : adj[i]) {
            if (!removed[j]) {
                pq.erase({deg[j], j});
                deg[j]--;
                pq.insert({deg[j], j});
            }
        }
    }
    reverse(order.begin(), order.end());

    vector<int> node_color(n, -1);
    for (int i : order) {
        unordered_set<int> forbidden;
        for (int j : adj[i])
            if (node_color[j] >= 0) forbidden.insert(node_color[j]);
        int color = 0;
        while (forbidden.count(color)) color++;
        node_color[i] = color;
    }

    int num_colors = 0;
    for (int i : perm_cache) num_colors = max(num_colors, node_color[i] + 1);
    color_classes.assign(num_colors, {});
    for (int i : perm_cache) color_classes[node_color[i]].push_back(i);

    cout << "Chromatic decomposition: " << num_colors << " color classes" << endl;
    for (int c = 0; c < num_colors; c++)
        cout << "  Class " << c + 1 << ": " << color_classes[c].size() << " nodes" << endl;

    int pe = parent_start.back();
    parent_mut_count.resize(pe);
    parent_mut_rate.resize(pe);
    for (int i = 0; i < n; i++) {
        for (int k = parent_start[i]; k < parent_start[i+1]; k++) {
            parent_mut_count[k] = parent_data[k]->mutation_count;
            parent_mut_rate[k]  = parent_data[k]->mutation_rate;
        }
    }
    int ce = child_start.back();
    child_mut_count.resize(ce);
    child_mut_rate.resize(ce);
    for (int i = 0; i < n; i++) {
        for (int k = child_start[i]; k < child_start[i+1]; k++) {
            child_mut_count[k] = child_data[k]->mutation_count;
            child_mut_rate[k]  = child_data[k]->mutation_rate;
        }
    }
}

void DAG::no_prior_MCMC() {
    #pragma omp parallel num_threads(num_cores)
    {
        for (const auto& class_nodes : color_classes) {
            int n = (int)class_nodes.size();
            int n_chunks = min(num_streams, n);
            #pragma omp for schedule(dynamic,1)
            for (int s = 0; s < n_chunks; s++) {
                bind_random_stream(s);
                int lo = (int)((long)n*s/n_chunks);
                int hi = (int)((long)n*(s + 1)/n_chunks);
                for (int k = lo; k < hi; k++) {
                    no_prior_propose(class_nodes[k]);
                }
            }
        }
    }
}

double DAG::output_time(int i, double converted) const {
    if (sample_output_ages.empty()) return converted;
    return nodes[i]->is_sample ? sample_output_ages[i] : converted;
}


double DAG::lower_bound(int i) {
    double lb = 0;
    if (!child_lower_idx.empty()) {
        for (int k = child_start[i]; k < child_start[i+1]; k++)
            lb = max(nodes[child_lower_idx[k]]->time, lb);
    } else {
        for (int k = child_start[i]; k < child_start[i+1]; k++)
            lb = max(child_data[k]->lower_node->time, lb);
    }
    return lb;
}

double DAG::lower_bound(int i, const vector<double>& times) const {
    double lb = 0;
    for (int k = child_start[i]; k < child_start[i+1]; k++)
        lb = max(times[child_lower_idx[k]], lb);
    return lb;
}

double DAG::upper_bound(int i) {
    if (parent_start[i] == parent_start[i+1]) return INT_MAX;
    double ub = INT_MAX;
    if (!parent_upper_idx.empty()) {
        for (int k = parent_start[i]; k < parent_start[i+1]; k++)
            ub = min(nodes[parent_upper_idx[k]]->time, ub);
    } else {
        for (int k = parent_start[i]; k < parent_start[i+1]; k++)
            ub = min(parent_data[k]->upper_node->time, ub);
    }
    return ub;
}

// Poisson log-likelihood contribution of node i
double DAG::log_acceptance_weight(int i, double t) {
    double w = 0;
    double length = 0, count = 0, rate = 0;
    for (int k = parent_start[i]; k < parent_start[i+1]; k++) {
        Branch *b = parent_data[k];
        length = b->upper_node->time - t;
        count = b->mutation_count;
        rate = length*b->mutation_rate;
        if (rate > 0) {
            w += count*log(rate);
            w -= rate;
        } else {
            w = 0;
        }
    }
    for (int k = child_start[i]; k < child_start[i+1]; k++) {
        Branch *b = child_data[k];
        length = t - b->lower_node->time;
        count = b->mutation_count;
        rate = length*b->mutation_rate;
        if (rate > 0) {
            w += count*log(rate);
            w -= rate;
        } else {
            w = 0;
        }
    }
    return w;
}

double DAG::fast_acceptance_ratio(int i, double t0, double t1) {
    double w0 = 0, w1 = 0;
    for (int k = parent_start[i]; k < parent_start[i+1]; k++) {
        double upper_t  = nodes[parent_upper_idx[k]]->time;
        double count    = parent_mut_count[k];
        double mut_rate = parent_mut_rate[k];
        double rate_0   = (upper_t - t0) * mut_rate;
        double rate_1   = (upper_t - t1) * mut_rate;
        if (count > 0) { w0 += count*log(rate_0); w1 += count*log(rate_1); }
        w0 -= rate_0;
        w1 -= rate_1;
    }
    for (int k = child_start[i]; k < child_start[i+1]; k++) {
        double lower_t  = nodes[child_lower_idx[k]]->time;
        double count    = child_mut_count[k];
        double mut_rate = child_mut_rate[k];
        double rate_0   = (t0 - lower_t) * mut_rate;
        double rate_1   = (t1 - lower_t) * mut_rate;
        if (count > 0) { w0 += count*log(rate_0); w1 += count*log(rate_1); }
        w0 -= rate_0;
        w1 -= rate_1;
    }
    return exp(w1 - w0);
}

double DAG::acceptance_ratio(int i, double t) {
    double t0 = nodes[i]->time;
    double w0 = log_acceptance_weight(i, t0);
    double w1 = log_acceptance_weight(i, t);
    double q = exp(w1 - w0);
    return q;
}

// For root nodes multiply by exp((t - t0)/root_lambda) (Hastings correction)
double DAG::no_prior_acceptance_ratio(int i, double t, double lb, double ub) {
    double t0 = nodes[i]->time;
    double q = fast_acceptance_ratio(i, t0, t);
    if (ub == INT_MAX) {
        q *= exp((t - t0)/root_lambda[i]);
    } else {
        q *= exp((t - t0)/non_root_lambda[i]);
    }
    return q;
}

void DAG::propose(int i, Distribution *d) {
    double lb = lower_bound(i);
    double ub = upper_bound(i);
    double t = d->propose(lb, ub);
    double ar = acceptance_ratio(i, t);
    double q = uniform_random();
    if (q < ar) {
        nodes[i]->time = t;
        updates += 1;
        cout << "Number of updates: " << updates << endl;
    }
}

void DAG::no_prior_propose(int i) {
    double lb = lower_bound(i);
    double ub = upper_bound(i);
    double t0 = nodes[i]->time;
    double t = 0;
    if (ub != INT_MAX) {
        t = random_non_root_time(i, t0, lb, ub);
    } else {
        t = random_root_time(i, lb);
    }
    double ar = no_prior_acceptance_ratio(i, t, lb, ub);
    double q = uniform_random();
    if (q < ar) {
        nodes[i]->time = t;
    }
}

int DAG::random_index() {
    int index = 0;
    while (nodes[index]->is_sample) {
        index = floor(nodes.size()*uniform_random());
    }
    return index;
}

void DAG::load_nodes(const vector<double> &node_table) {
    int count = 0;
    for (size_t r = 0; r < node_table.size(); r += 2) {
        Node *n = new Node(node_table[r]/Ne, count);
        if (node_table[r + 1] > 0.5) {
            n->is_sample = true;
            num_leaf_nodes += 1;
        }
        nodes.push_back(n);
        n->index = count;
        count += 1;
    }
    scaling_factors.resize(nodes.size());
    int n_internal = (int)nodes.size() - num_leaf_nodes;
    perm_cache.resize(n_internal);
    for (int i = 0; i < n_internal; i++) {
        perm_cache[i] = (int)nodes.size() - 1 - i;
    }
}

void DAG::load_branches(const vector<double> &branch_table, const vector<double> &counts_table, Mutation_map *mm) {
    bool with_counts = !counts_table.empty();
    Node *un;
    Node *ln;
    Branch *b;
    map<pair<Node *, Node *>, double> branch_span = {};
    map<pair<Node *, Node *>, double> branch_count = {};
    map<pair<Node *, Node *>, double> branch_rates = {};
    for (size_t r = 0; r < branch_table.size()/4; r++) {
        double x = branch_table[4*r], y = branch_table[4*r + 1], p = branch_table[4*r + 2], c = branch_table[4*r + 3];
        double a = with_counts ? counts_table[2*r + 1] : y - x;
        double k = with_counts ? counts_table[2*r] : 0;
        if (p < 0) {
            un = root;
        } else {
            un = nodes[int(p)];
        }
        ln = nodes[int(c)];
        branch_span[{ln, un}] += a;
        branch_count[{ln, un}] += k;
        if (mm) {
            double m = mm->mutation_rate(x, y)*Ne;
            if (with_counts) m *= a/(y - x);
            branch_rates[{ln, un}] += m;
        }
    }
    for (auto &x : branch_span) {
        if (x.first.second != root) {
            b = new Branch(x.first.first, x.first.second);
            b->span = x.second;
            b->mutation_count = branch_count[x.first];
            if (mm) b->mutation_rate = branch_rates[x.first];
            branches.push_back(b);
        }
    }
    sort(branches.begin(), branches.end(), compare_branch());
    int n = (int)nodes.size();
    parent_start.assign(n + 1, 0);
    child_start.assign(n + 1, 0);
    for (Branch *b : branches) {
        if (b->upper_node != root) {
            parent_start[b->lower_node->index + 1]++;
            child_start[b->upper_node->index + 1]++;
        }
    }
    for (int i = 1; i <= n; i++) {
        parent_start[i] += parent_start[i-1];
        child_start[i] += child_start[i-1];
    }
    parent_data.resize(parent_start.back());
    child_data.resize(child_start.back());
    vector<int> ppos = parent_start, cpos = child_start;
    for (Branch *b : branches) {
        if (b->upper_node != root) {
            parent_data[ppos[b->lower_node->index]++] = b;
            child_data[cpos[b->upper_node->index]++] = b;
        }
    }
    int pe = parent_start.back();
    parent_upper_idx.resize(pe);
    parent_span.resize(pe);
    for (int i = 0; i < n; i++) {
        for (int k = parent_start[i]; k < parent_start[i+1]; k++) {
            parent_upper_idx[k] = parent_data[k]->upper_node->index;
            parent_span[k]      = parent_data[k]->span;
        }
    }
    int ce = child_start.back();
    child_lower_idx.resize(ce);
    child_span.resize(ce);
    for (int i = 0; i < n; i++) {
        for (int k = child_start[i]; k < child_start[i+1]; k++) {
            child_lower_idx[k] = child_data[k]->lower_node->index;
            child_span[k]      = child_data[k]->span;
        }
    }
}

Branch *DAG::search_branch(Node *n1, Node *n2) {
    int l = 0;
    int u = (int) branches.size() - 1;
    while (l <= u) {
        int m = l + (u - l) / 2;
        Branch *b = branches[m];
        if (b->lower_node == n1 && b->upper_node == n2) {
            return b;
        }
        if (b->upper_node->index < n2->index ||
            (b->upper_node->index == n2->index && b->lower_node->index < n1->index)) {
            l = m + 1;
        } else {
            u = m - 1;
        }
    }
    return nullptr;
}

// Draws Exp(1/non_root_lambda) above lb, truncated at ub
double DAG::random_non_root_time(int i, double t0, double lb, double ub) {
    double lam = non_root_lambda[i];
    if (isinf(lam)) return lb + (ub - lb)*uniform_random();
    return lb - lam*log1p(uniform_random()*expm1(-(ub - lb)/lam));
}

// Draws Exp(1/root_lambda) above lb
double DAG::random_root_time(int i, double lb) {
    return lb - root_lambda[i]*log1p(-uniform_random());
}

double DAG::median(std::vector<double>& vec) {
    int size = (int) vec.size();
    vector<double> temp(vec);
    nth_element(temp.begin(), temp.begin() + size/2, temp.end());
    return temp[size/2];
}

void DAG::load_windows(const vector<double> &branch_table, const vector<double> &counts_table,
                       const vector<double> &mut_table, Mutation_map *mm) {
    int n = (int)nodes.size();
    bool with_counts = !counts_table.empty();
    struct Row { double x, y; int p, c; double k, a; };
    vector<Row> rows;
    double L = 0;
    for (size_t r = 0; r < branch_table.size()/4; r++) {
        double x = branch_table[4*r], y = branch_table[4*r + 1], p = branch_table[4*r + 2], c = branch_table[4*r + 3];
        if (p < 0) continue;
        rows.push_back({x, y, (int)p, (int)c, with_counts ? counts_table[2*r] : 0, with_counts ? counts_table[2*r + 1] : y - x});
        L = max(L, y);
    }
    if (window_edges.empty()) {
        for (int g = 0; g <= (int)ceil(L/window); g++) window_edges.push_back(g*window);
        if (merge_short_last && window_edges.size() > 2 && L - window_edges[window_edges.size() - 2] < 0.3*window)
            window_edges.erase(window_edges.end() - 2);
    } else {
        while (window_edges.size() > 2 && window_edges[window_edges.size() - 2] >= L) window_edges.pop_back();
    }
    num_windows = (int)window_edges.size() - 1;
    auto window_of = [&](double x) {
        return (int)(std::upper_bound(window_edges.begin(), window_edges.end(), x) - window_edges.begin()) - 1;
    };
    double mean = mm ? mm->mean_rate() : 1;
    unordered_map<long long, int> index;
    for (const Row &r : rows) {
        int lo = window_of(r.x);
        int hi = (int)(std::lower_bound(window_edges.begin(), window_edges.end(), r.y) - window_edges.begin()) - 1;
        for (int g = lo; g <= hi; g++) {
            double a0 = max(r.x, window_edges[g]), b0 = min(r.y, window_edges[g + 1]);
            if (b0 <= a0) continue;
            double share = (b0 - a0)/(r.y - r.x);
            double expo = with_counts ? r.a*share : b0 - a0;
            if (mm) expo = (with_counts ? r.a/(r.y - r.x) : 1.0)*mm->mutation_rate(a0, b0)/mean;
            long long key = ((long long)r.c*n + r.p)*num_windows + g;
            auto it = index.find(key);
            int i;
            if (it == index.end()) {
                i = (int)piece_lower.size();
                index[key] = i;
                piece_lower.push_back(r.c);
                piece_upper.push_back(r.p);
                piece_window.push_back(g);
                piece_exposure.push_back(0);
                piece_span.push_back(0);
                piece_count.push_back(0);
                piece_mut.push_back(0);
            } else {
                i = it->second;
            }
            piece_exposure[i] += expo;
            piece_span[i] += b0 - a0;
            if (with_counts) piece_count[i] += r.k*share;
        }
    }
    for (size_t r = 0; r < mut_table.size(); r += 4) {
        double pos = mut_table[r], n1 = mut_table[r + 1], n2 = mut_table[r + 2];
        if (n2 < 0) continue;
        long long key = ((long long)n1*n + (long long)n2)*num_windows + window_of(pos);
        auto it = index.find(key);
        if (it == index.end()) continue;
        piece_mut[it->second]++;
        if (!with_counts) piece_count[it->second] += 1;
    }
    vector<vector<pair<int, double>>> weights(n);
    for (size_t i = 0; i < piece_lower.size(); i++) weights[piece_upper[i]].push_back({piece_window[i], piece_span[i]});
    window_start.assign(n + 1, 0);
    for (int v = 0; v < n; v++) {
        auto &wv = weights[v];
        sort(wv.begin(), wv.end());
        vector<pair<int, double>> merged;
        double total = 0;
        for (auto &e : wv) {
            if (!merged.empty() && merged.back().first == e.first) merged.back().second += e.second;
            else merged.push_back(e);
            total += e.second;
        }
        for (auto &e : merged) {
            window_index.push_back(e.first);
            window_weight.push_back(e.second/total);
        }
        window_start[v + 1] = (int)window_index.size();
    }
    cout << "Windows: " << num_windows << ", " << piece_lower.size() << " edge-window pieces" << endl;
}
