function Main_ResultsReplication
% This code replicates the results shown in 'Unlocking ensemble ecosystem
% modelling for large and complex networks' by Vollert, Drovandi & Adams.

% If you instead wish to use and generate results for the standard-EEM or
% SMC-EEM methods, please use the folder 'EEM Methods'.

%% Simulation study: computation time & simulation numbers
% This section reproduces the results comparing computatation times and
% simulation numbers of both SMC-EEM and standard-EEM for simulated
% ecosystems. 

% ----------------------------------------------------------
% Do you want to load results used in the manuscript?
load_simulation_study_results = true;
% ----------------------------------------------------------

if load_simulation_study_results == false

    % Specify simulation conditions
    args.n_systems = 10000;                                                 % the number of ecosystems to simulate for each size
    args.max_time = 10^5; %(secs)                                           % stop parameterisation if the process exceeds the max time
    args.n_particles = 1000;                                                % the number of particles in the sample
    prior_funcs = define_prior_uniform;                                     % defines the prior distribution as uniform

    % Specify ecosystem conditions
    args.connectance = 0.5;                                                 % the probability of a simulated interaction between species
    n_species = linspace(3,15,13);                                          % the number of species in a simulated ecosystem
    args.upper_growth_rate = 5;                                             % maximum value of r for each species
    args.upper_interaction_strength = 1;                                    % maximum absolute value of alpha for each interaction

    % Set up for parallel computing
    args.n_cpus = 4;                                                       % the number of cpus for parallel processes
    parpool(args.n_cpus);

    % Run the simulation study for many ecosystems
    saved.n_species = []; saved.SMCEEM_time = []; saved.SMCEEM_simulations=[];saved.standardEEM_time=[]; saved.standardEEM_simulations=[];
    for i=1:length(n_species)
        new_saved = Measure_simulation_times(args,n_species(i),prior_funcs);
        saved.n_species = [saved.n_species new_saved.n_species];
        saved.SMCEEM_time = [saved.SMCEEM_time new_saved.SMCEEM_time];
        saved.SMCEEM_simulations = [saved.SMCEEM_simulations new_saved.SMCEEM_simulations];
        saved.standardEEM_time = [saved.standardEEM_time new_saved.standardEEM_time];
        saved.standardEEM_simulations = [saved.standardEEM_simulations new_saved.standardEEM_simulations];
    end
    fprintf('Finished simulating ecosysems!\n')
else %load the relevant results
%     load('Simulation_study_results_connectance25.mat','saved');
    load('Simulation_study_results_connectance50.mat','saved');
%     load('Simulation_study_results_connectance75.mat','saved');
%     load('Simulation_study_results.mat','saved');
    args.max_time = 10^5;
    args.n_particles = 1000;
end

% Plotting relevant results
Plots_compareComputationTimes(saved, args.max_time,args.n_particles);

%% Simulation study: outputs
% This section reproduces the results comparing the outputs of SMC-EEM and
% standard-EEM for a simulated ecosystem example. 

% Specify simulation conditions
args.n_particles = 1000;                                                    % the number of particles in the sample
prior_funcs = define_prior_uniform;                                         % defines the prior distribution as uniform
args.max_time = inf; %(secs)                                                % stop parameterisation if the process exceeds the max time

% Specify simulated ecosystem
excel_file_name = 'interactions_SimulatedExample.xlsx';
args.upper_growth_rate = 5;                                                 % maximum value of r for each species
args.upper_interaction_strength = 1;                                        % maximum absolute value of alpha for each interaction

%Extract information from excel
[args.A_sign,~,~] = xlsread(excel_file_name);                               % interaction signs matrix, A_sign
[args.n_species,~] = size(args.A_sign);                                     % number of species in ecosystem network
[args.skip_parameters, ~] = get_nonzero_parameters(args.A_sign);            % the parmaeters that are zero as defined by A_sign

% Set up for parallel computing
args.n_cpus = 4;                                                            % the number of cpus for parallel processes
parpool(args.n_cpus);

%run the searches
[standardEEM_sample, SMCEEM_sample, prior_sample, args, SMCEEM_time, ...
    SMCEEM_simulations,standardEEM_time, standardEEM_simulations] = ...
    Generate_samples(args,prior_funcs);
fprintf('SMC-EEM required     %f secs, and %d simulations.\n',SMCEEM_time,SMCEEM_simulations);
fprintf('Standard-EEM required %f secs, and %d simulations.\n',standardEEM_time,standardEEM_simulations);

% Specifications for plots
[~,args.species_list] = xlsread(excel_file_name,'A:A');                     % define the names of the species for plotting
args.param_names = define_parameter_names(args.skip_parameters,args.species_list); % define parameter names for parameter plots
args.max_per_figure = size(standardEEM_sample,2);                           % the maximum number of parameters to include in a single plot
args.initial_abundances = rand(args.n_species,1)*50;                        % the initial abundances for timeseries plotting
args.text_not_label = true;                                                 % if true, add text to figure, if false species indicated by label
args.period = 2;                                                            % the period for timeseries plotting

%Plot
Plots_allOutputs(args, prior_sample, standardEEM_sample, SMCEEM_sample)

%% Case study 1: Semiarid Australia network 
% This section reproduces the results comparing the outputs of SMC-EEM and
% standard-EEM for a the semiarid Australia case study. For this case study, 
% both standard-EEM and SMC-EEM have comparable comptuation times. 

% Specify simulation conditions
args.n_particles = 10000;                                                   % the number of particles in the sample
prior_funcs = define_prior_uniform;                                         % defines the prior distribution as uniform
args.max_time = inf; %(secs)                                               % stop parameterisation if the process exceeds the max time

% Specify simulated ecosystem
excel_file_name = 'interactions_SemiaridAustralia.xlsx';
args.upper_growth_rate = 5;                                                 % maximum value of r for each species
args.upper_interaction_strength = 1;                                        % maximum absolute value of alpha for each interaction

%Extract information from excel
[args.A_sign,~,~] = xlsread(excel_file_name);                               % interaction signs matrix, A_sign
[args.n_species,~] = size(args.A_sign);                                     % number of species in ecosystem network
[args.skip_parameters, ~] = get_nonzero_parameters(args.A_sign);            % the parmaeters that are zero as defined by A_sign

% Set up for parallel computing
args.n_cpus = 4;                                                            % the number of cpus for parallel processes
parpool(args.n_cpus);

%run the searches
[standardEEM_sample, SMCEEM_sample, prior_sample, args, SMCEEM_time, ...
    SMCEEM_simulations,standardEEM_time, standardEEM_simulations] = ...
    Generate_samples(args,prior_funcs);
fprintf('SMC-EEM required     %f secs, and %d simulations.\n',SMCEEM_time,SMCEEM_simulations);
fprintf('Standard-EEM required %f secs, and %d simulations.\n',standardEEM_time,standardEEM_simulations);

% Specifications for plots
[~,args.species_list] = xlsread(excel_file_name,'A:A');                     % define the names of the species for plotting
args.param_names = define_parameter_names(args.skip_parameters,args.species_list); % define parameter names for parameter plots
args.max_per_figure = size(standardEEM_sample,2);                           % the maximum number of parameters to include in a single plot
args.initial_abundances = rand(args.n_species,1)*200;                       % the initial abundances for timeseries plotting
args.text_not_label = false;                                                % if true, add text to figure, if false species indicated by label
args.period = 2;                                                          % the period for timeseries plotting

%Plot
Plots_allOutputs(args, prior_sample, standardEEM_sample, SMCEEM_sample)

%% Case study 2: Phillip Island network
% This section reproduces the results comparing the outputs of SMC-EEM and
% standard-EEM for a the Phillip Island case study. For this case study
% SMC-EEM performs much faster than standard-EEM. 

% ----------------------------------------------------------
% Load the results used in the manuscript
load('Results_PhillipIsland.mat');
% These results can be replicated using the processes in case
% study 1, however, this is a computationally intense exercise. 
% ----------------------------------------------------------

% Specifications for plots
[~,args.species_list] = xlsread(excel_file_name,'A:A');                     % define the names of the species for plotting
args.param_names = define_parameter_names(args.skip_parameters,args.species_list); % define parameter names for parameter plots
args.max_per_figure = size(standardEEM_sample,2);                           % the maximum number of parameters to include in a single plot
args.initial_abundances = rand(args.n_species,1)*10;                        % the initial abundances for timeseries plotting
args.text_not_label = false;                                                % if true, add text to figure, if false species indicated by label
args.period = 0.5;                                                            % the period for timeseries plotting

%Plot
Plots_allOutputs(args, prior_sample, standardEEM_sample, SMCEEM_sample)


%% Case study 3: Great Barrier Reef network
% This section reproduces the results comparing the outputs of independent
% SMC-EEM samples for the Great Barrier Reef case study. For this case
% study, it is impactical to consider the standard-EEM method, so only the
% SMC-EEM method is used. 

% ----------------------------------------------------------
% Load the results used in the manuscript
load('Results_GreatBarrierReef.mat')
% These results can be replicated using the processes in case
% study 1, however, this is a computationally intense exercise. 
% ----------------------------------------------------------

% Specifications for plots
[~,args.species_list] = xlsread(excel_file_name,'A:A');                     % define the names of the species for plotting
args.param_names = define_parameter_names(args.skip_parameters,args.species_list); % define parameter names for parameter plots
args.max_per_figure = 118;                                                  % the maximum number of parameters to include in a single plot
args.initial_abundances = rand(args.n_species,1)*10;                        % the initial abundances for timeseries plotting
args.text_not_label = false;                                                % if true, add text to figure, if false species indicated by label
args.period = 5;                                                            % the period for timeseries plotting

%Plot
[latex_eigenparameters, eigenvalues] = Plots_allOutputs_reproducibility(args, prior_sample, SMCEEM_sample1, SMCEEM_sample2);

end