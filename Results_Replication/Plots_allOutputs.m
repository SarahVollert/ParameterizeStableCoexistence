function Plots_allOutputs(args, prior_sample, standardEEM_sample, SMCEEM_sample)

%Plot network
Plots_NetworkDiagram(args.A_sign,args.species_list)

% Plot marginals for any samples
Plots_ParameterDistributions(prior_sample, standardEEM_sample, SMCEEM_sample,args,args.param_names,args.max_per_figure);

% Plot sensitive parameter combinations
Plots_Eigenparameters(standardEEM_sample, SMCEEM_sample, prior_sample);

%Plot timeseries predictions
Plots_TimeseriesPredictions(standardEEM_sample, SMCEEM_sample, args.species_list, args.skip_parameters, args.initial_abundances,args.text_not_label, args.period,prior_sample)

%Plot equilibrium abundances
Plots_EquilibriumAbundances(standardEEM_sample, SMCEEM_sample, args.species_list, args.skip_parameters, prior_sample)

end