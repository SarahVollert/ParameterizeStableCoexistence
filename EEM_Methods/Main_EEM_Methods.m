function Main_EEM_Methods
% This code can be used to run standard-EEM or SMC-EEM methods on any 
% ecosystem. See 'Unlocking ensemble ecosystem modelling for large and 
% complex networks' by Vollert, Drovandi & Adams for more information on 
% these methods. 

% If you instead wish to reproduce the results found in the manuscript, see
% the folder 'Results Replication'.

%% DO YOU WANT TO RUN THE SMC SAMPLER
%True = SMC sampler --> Recommended for acceptance probabilities <0.01
%False = Rejection sampler
Option_SMC = true;

%% Specify ecosystem information
excel_file_name = 'interactions_SemiaridAustralia.xlsx';
args.upper_growth_rate = 3;                                                 % maximum value of r for each species
args.lower_growth_rate = 0;                                                 % minimum value of r for each species
args.upper_interaction_strength = 1;                                        % maximum absolute value of alpha for each interaction

%% Specify search information
args.n_particles = 10000;                                                    % the number of particles in the sample
prior_funcs = define_prior_uniform;                                         % defines the prior distribution as uniform

%% Run search

% Set up for parallel computing
args.n_cpus = 4;                                                                 % the number of cpus for parallel processes
% par_pool = parpool(args.n_cpus);

%extract information for this ecosystem
args = prepare_args_for_sampling(args, excel_file_name);

if Option_SMC == true
    % run SMC-EEM sampler
    fprintf('---------------------------------------------------\n')
    fprintf('Begin SMC-EEM search method\n')
    [EEM_sample, prior_sample] = SMCEEM_method(args,prior_funcs);
else
    % run standard-EEM sampler
    fprintf('---------------------------------------------------\n')
    fprintf('Begin standard-EEM search method\n')
    [EEM_sample,args.acceptance_rate] = StandardEEM_method(args, prior_funcs);
end


%% Plot outputs

% Specifications for plots
[~,args.species_list] = xlsread(excel_file_name,'A:A');                     % define the names of the species for plotting
args.param_names = define_parameter_names(args.skip_parameters,args.species_list); % define parameter names for parameter plots
args.max_per_figure = size(EEM_sample,2);                                   % the maximum number of parameters to include in a single plot
args.initial_abundances = rand(args.n_species,1)*10;                        % the initial abundances for timeseries plotting
args.text_not_label = false;                                                % if true, add text to figure, if false species indicated by label 
args.end_time = 0.5;                                                        % the period for timeseries plotting

%Plot
Plots_NetworkDiagram(args.A_sign,args.species_list)
Plots_ParameterDistributions(prior_sample, EEM_sample, args)
Plots_TimeseriesPredictions(EEM_sample, args)
Plots_EquilibriumAbundances(EEM_sample, args)
[eigenparameters, eigenvalues] = Plots_Eigenparameters(EEM_sample, args);

%% Test sample reproducibility
parameter_sample1 = EEM_sample;
if Option_SMC == true
    % run SMC-EEM sampler
    fprintf('---------------------------------------------------\n')
    fprintf('Begin SMC-ABC search method\n')
    [parameter_sample2, ~] = SMCEEM_method(args,prior_funcs);
else
    % run standard-EEM sampler
    fprintf('---------------------------------------------------\n')
    fprintf('Begin standard search method\n')
    [parameter_sample2,~] = StandardEEM_method(args, prior_funcs);
end

% Plot sensitive parameter combinations
Plots_compareSamples(parameter_sample1, parameter_sample2, prior_sample)

% If the blue and black curves look similar then this is a good indication
% that the samples are large enough, if not try increasing n_particles. 

end