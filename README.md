# dapc-analysis-code
Scripts used for data analysis in Population Structure Determines Sampling Requirements for Accurate Discriminant Analysis of Principal Components: No Universal Threshold
Casey J. Riess, Rhiannon M. Peery, Catherine Cullingham, Frank Hailer, Joshua M Miller*

Included scripts:
1. individual-loci-sampling: samples specified number of individuals from input simulation files. Samples without replacement, and pulls an equal amount from all sub-populations. Also converts popcluster .dat to .raw formatted for genlight making w/ adegenet
2. dapc-accuracy-stats: MAF filtering, DAPC, DAPC accuracy based off metrics defined in paper. 
3. mem-prediction: Runs mixed effect models through Mixed effects models, and generates prediction values from results for plotting
   
Dat files from popcluster are run in the following order: 
[Popcluster_output.dat] -> individual-loci-sampling.py -> [sampled_pop.raw] -> dapc-accuracy-stats.R -> [simuation_accuracy_info.csv] -> mem-prediction.R -> results
