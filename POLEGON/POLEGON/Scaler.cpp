//
//  Scaler.cpp
//  arg_branch_length
//
//  Created by Yun Deng on 10/31/23.
//  Modified by Wonseop Lim on 08/15/26.
//

#include "Scaler.hpp"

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

// Partitions the time axis into num_bins equal-ARG-length windows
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
    for (int i : dag.internal_by_time) {
        double lb = dag.lower_bound(i, times);
        if (times[i] <= lb) times[i] = lb + 1e-6;
    }
}
