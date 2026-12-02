//
//  main.cpp
//  POLEGON
//
//  Created by Yun Deng on 12/13/23.
//  Modified by Wonseop Lim on 08/15/26.
//

#include <iostream>
#include <charconv>
#include <cstdio>
#include <cstdint>
#include <omp.h>
#include "DAG.hpp"
#include "Distribution.hpp"
#include "Scaler.hpp"
#include "Mutation_map.hpp"
#include "random_utils.hpp"

static void append_double(string &out, double v, char separator) {
    char buf[64];
    auto r = std::to_chars(buf, buf + sizeof buf, v, std::chars_format::general,
                           std::numeric_limits<double>::max_digits10);
    out.append(buf, r.ptr - buf);
    out.push_back(separator);
}

static void append_row(string &out, const vector<double> &times, const DAG &dag, double Ne, double g) {
    for (int j = 0; j < (int)times.size(); j++)
        append_double(out, dag.output_time(j, (times[j] + dag.time_origin) * Ne * g), ' ');
    out.push_back('\n');
}

static void write_samples(const string &file_name, const vector<vector<double>> &samples, const DAG &dag,
                          double Ne, double g) {
    ofstream file(file_name);
    vector<string> rows(dag.num_cores);
    for (size_t first = 0; first < samples.size(); first += rows.size()) {
        int count = (int)min(rows.size(), samples.size() - first);
        #pragma omp parallel for schedule(dynamic,1) num_threads(count)
        for (int s = 0; s < count; s++) {
            rows[s].clear();
            append_row(rows[s], samples[first + s], dag, Ne, g);
        }
        for (int s = 0; s < count; s++)
            file.write(rows[s].data(), rows[s].size());
    }
}

static void write_mean(int fd, const vector<double> &sums, int count, const DAG &dag) {
    vector<double> mean(sums.size());
    for (size_t j = 0; j < sums.size(); j++)
        mean[j] = dag.output_time((int)j, sums[j] / count);
    FILE *f = fdopen(fd, "wb");
    fwrite(mean.data(), sizeof(double), mean.size(), f);
    fclose(f);
}

int main(int argc, const char * argv[]) {
    double m = -1;
    double g = -1;
    int num_samples = -1;
    int burn_in = -1;
    int spacing = -1;
    int scaling_rep = 5;
    int scaling_bin = 100;
    int num_cores = 1;
    string output_prefix = "";
    int seed = 42;
    double Ne = 0;
    string map_file = "";
    int mean_fd = -1;
    bool blocks_auto = false;
    string blocks_file = "";
    double blocks_length = 0;
    int folds = 5;
    double window = 1e5;

    for (int i = 1; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "-m") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -m flag cannot be empty. " << endl; exit(1);
            }
            try { m = stod(argv[++i]); }
            catch (const invalid_argument&) {
                cerr << "Error: -m flag expects a number. " << endl; exit(1);
            }
        }
        else if (arg == "-m_map") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -m_map flag cannot be empty. " << endl; exit(1);
            }
            map_file = argv[++i];
        }
        else if (arg == "-Ne") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -Ne flag cannot be empty. " << endl; exit(1);
            }
            try { Ne = stod(argv[++i]); }
            catch (const invalid_argument&) {
                cerr << "Error: -Ne flag expects a number. " << endl; exit(1);
            }
        }
        else if (arg == "-burn_in") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -burn_in flag cannot be empty. " << endl; exit(1);
            }
            try { burn_in = stoi(argv[++i]); }
            catch (const invalid_argument&) {
                cerr << "Error: -burn_in flag expects a number. " << endl; exit(1);
            }
        }
        else if (arg == "-n_samples") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -n_samples flag cannot be empty. " << endl; exit(1);
            }
            try { num_samples = stoi(argv[++i]); }
            catch (const invalid_argument&) {
                cerr << "Error: -n_samples flag expects a number. " << endl; exit(1);
            }
        }
        else if (arg == "-scaling_rep") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -scaling_rep flag cannot be empty. " << endl; exit(1);
            }
            try { scaling_rep = stoi(argv[++i]); }
            catch (const invalid_argument&) {
                cerr << "Error: -scaling_rep flag expects a number. " << endl; exit(1);
            }
        }
        else if (arg == "-scaling_bin") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -scaling_bin flag cannot be empty. " << endl; exit(1);
            }
            try { scaling_bin = stoi(argv[++i]); }
            catch (const invalid_argument&) {
                cerr << "Error: -scaling_bin flag expects a number. " << endl; exit(1);
            }
        }
        else if (arg == "-output") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -output flag cannot be empty. " << endl; exit(1);
            }
            output_prefix = argv[++i];
        }
        else if (arg == "-thin") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -thinning flag cannot be empty. " << endl; exit(1);
            }
            try { spacing = stoi(argv[++i]); }
            catch (const invalid_argument&) {
                cerr << "Error: -thinning flag expects a number. " << endl; exit(1);
            }
        }
        else if (arg == "-seed") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -seed flag cannot be empty. " << endl; exit(1);
            }
            try { seed = stoi(argv[++i]); }
            catch (const invalid_argument&) {
                cerr << "Error: -seed flag expects a number. " << endl; exit(1);
            }
        }
        else if (arg == "-mean_fd") {
            mean_fd = stoi(argv[++i]);
        }
        else if (arg == "-blocks_auto") {
            blocks_auto = true;
        }
        else if (arg == "-blocks_file") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -blocks_file flag cannot be empty. " << endl; exit(1);
            }
            blocks_file = argv[++i];
        }
        else if (arg == "-blocks_length") {
            blocks_length = stod(argv[++i]);
        }
        else if (arg == "-folds") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -folds flag cannot be empty. " << endl; exit(1);
            }
            try { folds = stoi(argv[++i]); }
            catch (const invalid_argument&) {
                cerr << "Error: -folds flag expects a number. " << endl; exit(1);
            }
            if (folds < 2) {
                cerr << "Error: -folds must be at least 2. " << endl; exit(1);
            }
        }
        else if (arg == "-window") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -window flag cannot be empty. " << endl; exit(1);
            }
            try { window = stod(argv[++i]); }
            catch (const invalid_argument&) {
                cerr << "Error: -window flag expects a number. " << endl; exit(1);
            }
        }
        else if (arg == "-g") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -g flag cannot be empty. " << endl; exit(1);
            }
            try { g = stod(argv[++i]); }
            catch (const invalid_argument&) {
                cerr << "Error: -g flag expects a number. " << endl; exit(1);
            }
        }
        else if (arg == "-cores") {
            if (i + 1 >= argc || argv[i+1][0] == '-') {
                cerr << "Error: -cores flag cannot be empty." << endl; exit(1);
            }
            try { num_cores = stoi(argv[++i]); }
            catch (const invalid_argument&) {
                cerr << "Error: -cores flag expects a number." << endl; exit(1);
            }
        }
        else {
            cerr << "Error: Unknown flag. " << arg << endl; exit(1);
        }
    }

    if (g != -1 && g <= 0) {
        cerr << "Error: -g must be positive." << endl;
        exit(1);
    }
    if (g == -1) g = 1;

    int64_t sizes[5];
    cin.read(reinterpret_cast<char *>(sizes), sizeof sizes);
    vector<vector<double>> tables(5);
    for (int k = 0; k < 5; k++) {
        tables[k].resize(sizes[k]);
        cin.read(reinterpret_cast<char *>(tables[k].data()), sizes[k]*sizeof(double));
    }
    const vector<double> &node_table = tables[0], &branch_table = tables[1], &counts_table = tables[2],
                         &mut_table = tables[3], &tip_ages = tables[4];

    DAG dag = DAG(Ne);
    dag.num_cores = num_cores;
    Mutation_map mm = Mutation_map();

    if (map_file.empty()) {
        dag.load_dag(node_table, branch_table, counts_table, nullptr);
        dag.compute_mutation_rates(m);
    } else {
        mm.load_map(map_file);
        dag.load_dag(node_table, branch_table, counts_table, &mm);
        m = mm.mean_rate(); // Use the genome-wide mean rate for Scaler calibration
    }

    if (!tip_ages.empty()) {
        dag.apply_tip_ages(tip_ages, g);
    }

    if (counts_table.empty()) dag.map_mutations(mut_table);

    dag.compute_root_lambda();
    dag.compute_non_root_lambda();
    dag.compute_internal_by_time();
    dag.compute_coloring();
    init_random_streams(seed, dag.num_streams);

    cout << "Burn-in Phase..." << endl;
    for (int i = 0; i < burn_in; i++) {
        dag.no_prior_MCMC();
    }
    cout << "Done" << endl;

    int n_nodes = (int)dag.nodes.size();
    int total_mcmc_iters = num_samples * spacing;
    Scaler base_scaler;
    base_scaler.num_bins = scaling_bin;
    base_scaler.compute_deltas(dag);
    bool regions = blocks_auto || !blocks_file.empty() || blocks_length > 0;
    if (regions) {
        base_scaler.folds = folds;
        dag.window = blocks_length > 0 ? blocks_length : window;
        dag.merge_short_last = blocks_length > 0;
        if (!blocks_file.empty()) {
            ifstream fin(blocks_file);
            double left, right = 0;
            while (fin >> left >> right) dag.window_edges.push_back(left);
            dag.window_edges.push_back(right);
        }
        dag.load_windows(branch_table, counts_table, mut_table, map_file.empty() ? nullptr : &mm);
        if (!blocks_auto)
            for (int w = 0; w < dag.num_windows; w++) base_scaler.fixed_regions.push_back({w, w + 1});
    }

    vector<vector<double>> all_raw(num_samples, vector<double>(n_nodes));
    for (int i = 0; i < num_samples; i++) {
        for (int j = 0; j < spacing; j++)
            dag.no_prior_MCMC();
        int done = (i + 1) * spacing;
        if (done % 100 == 0 || i + 1 == num_samples)
            cout << "MCMC Iterations: " << done << "/" << total_mcmc_iters << endl;
        for (int j = 0; j < n_nodes; j++)
            all_raw[i][j] = dag.nodes[j]->time;
    }

    int done_count = 0;
    #pragma omp parallel for schedule(dynamic,1) num_threads(dag.num_cores)
    for (int s = 0; s < num_samples; s++) {
        Scaler scaler = base_scaler;
        if (regions) {
            scaler.rescale_regions(dag, all_raw[s], Ne * m, scaling_rep, (unsigned long long)seed*1000003ULL + s + 1);
        } else {
            for (int k = 0; k < scaling_rep; k++)
                scaler.rescale(dag, all_raw[s], Ne * m);
        }
        int cnt;
        #pragma omp atomic capture
        cnt = ++done_count;
        if (cnt % 10 == 0 || cnt == num_samples) {
            #pragma omp critical
            cout << "ARG Rescaling: " << cnt << "/" << num_samples << endl;
        }
    }

    write_samples(output_prefix + "_node_samples.txt", all_raw, dag, Ne, g);
    vector<double> sums(n_nodes, 0.0);
    #pragma omp parallel for num_threads(dag.num_cores)
    for (int j = 0; j < n_nodes; j++)
        for (int i = 0; i < num_samples; i++)
            sums[j] += dag.output_time(j, (all_raw[i][j] + dag.time_origin) * Ne * g);
    write_mean(mean_fd, sums, num_samples, dag);
    return 0;
}
