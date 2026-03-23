function [latex_eigenparameters, eigenvalues] = Plots_allOutputs_reproducibility(args, prior_sample, sample1, sample2)

% Plot marginals for any samples
Plots_ParameterDistributions_reproducibility(prior_sample, sample1, sample2,args,args.param_names,args.max_per_figure);

% Plot sensitive parameter combinations
[latex_eigenparameters, eigenvalues] = Plots_Eigenparameters_reproducibility(sample1, sample2, prior_sample, args.param_names);

% Plot timeseries predictions
Plots_TimeseriesPredictions_reproducibility(sample1, sample2, args.species_list, args.skip_parameters, args.initial_abundances,args.text_not_label, args.period, prior_sample)

%Plot equilibrium abundances
Plots_EquilibriumAbundances_reproducibility(sample1, sample2, args.species_list, args.skip_parameters, prior_sample)

end