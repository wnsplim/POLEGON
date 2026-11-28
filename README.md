![Logo](POLEGON.png)
# POLEGON
POLEGON stands for **P**rior-**O**blivious **L**ength **E**stimation in **G**enealogies with **O**riented **N**etwork. POLEGON works with inferred Ancestral Recombination Graph (ARG) to re-calibrate the branch length, **without the usage of any prior**. The inferred ARGs should be in tskit format, with mutations mapped to branches. It is also important that the genealogies in the ARG should be **linked**, in that the adjacent trees should differ relatively small. After the branch length has been inferred, downstream analyses like inference of population size history can be subsequently done using the calibrated branch length.

The details of the algorithms can be found at: https://doi.org/10.1073/pnas.2504461122, which is also the citation source.

# Input and output
POLEGON accepts `.trees` files in the tskit tree sequence format, which must contain mutations. If the edges carry the metadata `expected_mutations` and `informed_bases`, as written by SINGER's `convert_to_tskit.py`, POLEGON uses these counts in place of the recorded mutations. The `informed_bases` metadata from SINGER accounts for the absence of mutation information due to missing data in the input sequences. When this metadata is available, POLEGON removes local trees whose root has no informed bases on any of its child edges, as retaining such trees would lead to an improper posterior under the uniform prior. This results in empty genomic intervals in the output tree sequence. By default, POLEGON writes all posterior samples to `<output>_node_samples.txt` and the posterior mean tree sequence to `<output>.trees`.

# Basic usage
Fixated on the topology, POLEGON can generate you the posterior samples of the ARG and the posterior average of them.

The basic commands is:

```
polegon_master -m mutation_rate -input input.trees -output output_prefix -n_samples N -thin K -scaling_rep L
```

The following details to these arguments can be displayed if you simply type `polegon_master`

|flag|required?|details|
|-------------------|-----|---|
|**-input**|required|input tree sequence file. (e.g. `path/to/input.trees`)|
|**-output**|required|output file prefix.|
|**-m**|conditionally required|per base pair per generation mutation rate.|
|**-m_map**|conditionally required|mutation rate map for the region.|
|**-g**|conditionally required|generation time in years. Required when `-tip_ages` is provided.|
|**-blocks**|optional|regions of the genome that are rescaled on their own. `auto` chooses them by cross-validation. See [Spatial blocks](#spatial-blocks) for `off`, a block length and a block file. Default: auto|
|**-folds**|optional|number of folds of the cross-validation for `-blocks auto`. Default: 5|
|**-burn_in**|optional|the number of MCMC burn-in iterations discarded. Default: 2500|
|**-n_samples**|optional|the number of posterior ARG samples. Default: 1000|
|**-thin**|optional|the number of thinning iterations in MCMC. Default: 10|
|**-scaling_rep**|optional|the number of ARG rescaling steps after MCMC. Default: 5|
|**-scaling_bin**|optional|the number of time bins used for ARG rescaling. Default: 100|
|**-tip_ages**|conditionally required|file of sample ages, in either of two auto-detected formats: one column (one age per diploid sample, in VCF sample order) or two columns (`name  calendar_age_BP`, where `name` is a diploid sample name). Required for heterochronous (ancient DNA) data. Tip ages supplied via this flag are prioritized, even when the input ARG already contains tip age information.|
|**-seed**|optional|random seed for the MCMC. Default: 42|
|**-cores**|optional|number of CPU cores for parallel chromatic Gibbs MCMC. Default: 1|
|**-no_mean**|optional|skip computing the posterior mean node ages.|
|**-memory_safe**|optional|flush unrescaled samples to disk during MCMC and rescale in batches of `-cores` samples at a time. Uses O(cores × nodes) peak memory instead of the default O(samples × nodes).|

If you want to use a mutation map, rather than a constant mutation rate along the genome, the mutation map file should be formatted as follows:

```
0 100000 1.2e-8
100000 200000 2e-8
200000 300000 1e-8
```

this means that the mutation rate between 0–100 kb is 1.2×10⁻⁸, and between 100–200 kb is 2×10⁻⁸. Each row specifies a genomic interval [start, end) and its per-bp per-generation mutation rate. The intervals must cover the full sequence without gaps, and the last end coordinate must be greater than or equal to the sequence length in the tree sequence file.

# Spatial blocks
Rescaling fits one time transformation to the whole input. When the recombination rate varies along the genome, the regions may need different transformations. By default, POLEGON finds these regions from the data:

```
polegon_master -m mutation_rate -input input.trees -output output_prefix -blocks auto -folds 5
```

POLEGON cuts the genome into windows of 100 kb and merges adjacent windows into regions. It chooses the number of regions by cross-validation: the mutations are split at random into `-folds` parts. Each region then gets its own rescaling.

With `-blocks off`, POLEGON rescales the whole input using the shared rescaling factor. With a block length or a block file, POLEGON dates and rescales each block of the genome on its own. Give the block length in Mb:

```
polegon_master -m mutation_rate -input input.trees -output output_prefix -blocks 1
```

Or give your own blocks in a file:

```
polegon_master -m mutation_rate -input input.trees -output output_prefix -blocks blocks.txt
```

Each line of the block file is one block: its left and its right position in bp. As in a mutation map file, the blocks must cover the whole sequence without gaps or overlaps, from 0 to at least the sequence length of the input. For example, for a 30 Mb sequence with a recombination map that changes at 5 Mb and at 12 Mb:

```
0 5000000
5000000 12000000
12000000 30000000
```

# Heterochronous samples (ancient DNA)
For data sets containing samples from different time points (e.g., ancient DNA), provide the sampling ages and generation time:

```
polegon_master -m mutation_rate -input input.trees -output output_prefix -tip_ages ages.txt -g 29
```

The tip ages file can be given in two formats, with the column count detected automatically. Ages are in calendar years before present, one per diploid sample (the age is applied to both of the sample's haplotypes).

With **two columns** (`name  calendar_age_BP`), each age is matched by `name` to a labeled diploid sample (e.g. `tsk_0`); this requires the tree sequence to carry sample labels. Example:

```
tsk_0    0
tsk_1    3500
tsk_2    8000
```

With **one column**, give ages positionally in VCF sample order, one row per diploid sample. Use this when the tree sequence has no sample labels, such as raw SINGER output where the haplotypes are enumerated `0…n-1`. The same three diploid samples:

```
0
3500
8000
```

You can skip supplying the tip ages file if the input ARG tips already have the correct ages assigned.

# Suggestions from the developers
- By default, all MCMC samples are held in memory before rescaling: O(samples × nodes). Use `-memory_safe` flag to flush samples to disk and rescale in batches of `-cores`, reducing peak memory to O(cores × nodes) at the cost of slower runtime.
