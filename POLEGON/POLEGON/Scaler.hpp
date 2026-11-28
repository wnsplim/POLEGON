//
//  Scaler.hpp
//  POLEGON
//
//  Created by Yun Deng on 10/31/23.
//  Modified by Wonseop Lim on 08/15/26.
//

#ifndef Scaler_hpp
#define Scaler_hpp

#include <stdio.h>
#include <random>
#include "DAG.hpp"

class Scaler {

public:

    int num_bins = 100;

    vector<double> node_deltas = {};
    vector<int> sorted_order = {};
    vector<double> rates = {};
    vector<double> accumulated_arg_length = {};
    vector<double> old_grid = {};
    vector<double> new_grid = {};
    vector<double> expected_arg_length = {};
    vector<double> observed_arg_length = {};
    vector<double> scaling_factors = {};

    int folds = 5;
    double beta = 1;
    vector<pair<int, int>> fixed_regions = {};

    Scaler();

    void compute_deltas(DAG &dag);
    void compute_accumulated_arg_length(const vector<double> &times);
    void compute_old_grid(const vector<double> &times);
    void compute_new_grid(double theta);
    void map_mutations(DAG &dag, const vector<double> &times);
    void apply_scaling_factors(DAG &dag, vector<double> &times) const;
    void rescale(DAG &dag, vector<double> &times, double theta);

    void lift(DAG &dag, vector<double> &times) const;
    void load_fixed_regions(const DAG &dag, string blocks_file);
    void map_cells(const DAG &dag, const vector<double> &times, const vector<double> &w, bool rate,
                   vector<double> &out, const vector<int> *fold = nullptr) const;
    vector<pair<int, int>> choose_regions(const DAG &dag, const vector<double> &times, double theta,
                                          unsigned long long fold_seed) const;
    void apply_region_factors(DAG &dag, vector<double> &times, const vector<pair<int, int>> &regions,
                              const vector<double> &O, const vector<double> &E, double theta) const;
    void rescale_regions(DAG &dag, vector<double> &times, double theta, int rounds, unsigned long long seed);

};

#endif /* Scaler_hpp */
