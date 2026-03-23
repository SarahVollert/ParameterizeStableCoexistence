function saved = Measure_simulation_times(args,n_species,prior_funcs)
% This function calulates the computation time and number of simulations 
% required to parameterise an ensemble of ecosystem models using 
% standard-EEM and SMC-EEM. 

% The function takes the following variables as inputs:
    % n_particles - the number of models in the ensemble
    % n_species - the number of species in the simulated network
    % n_systems - the number of ecosystems of size n_species to simulate and test
    % prior_funcs - the functions required to define the prior distribution for parameters, including:
        % sampler, a function to sample from the prior distribution
        % trans_f, a function to transform the prior distribution to a space easier to sample
        % trans_finv, the inverse function of trans_f
        % pdf, the probability distribution function in transformed space
    % connectance - the probability of an interaction existing in a simulated network
    % max_time - the max time allowed to generate an ensemble for a single network
    % n_cpus - the number of cores to use for parallel computing
    % upper_growth_rate - the upper bound uniform priors for r parameters
    % upper_interaction_strength - the upper bound uniform priors for alpha parameters



% for each system to be simulated
for sys=1:args.n_systems
fprintf('**********************************\n')
fprintf('Starting system number %d for %d species\n',sys, n_species)
fprintf('**********************************\n')

%% Set up for simulated ecosystem structure
%generate a random ecosystem structure
[A_sign] = generate_ecosystem_structure(n_species,args.connectance);

%identify which parameters are skipped, and the non-zero interaction values
[skip_parameters, interaction_terms_nonzero] = get_nonzero_parameters(A_sign);
args.skip_parameters = skip_parameters;

% save info to pass
args.n_species = n_species;
args.num_params = n_species+n_species^2 - sum(skip_parameters);       %number of parameters

% define interaction bounds based on interaction signs
lower_interaction_bound = interaction_terms_nonzero;
upper_interaction_bound = interaction_terms_nonzero;
for i=1:length(interaction_terms_nonzero)
    if interaction_terms_nonzero(i) == 1
        lower_interaction_bound(i)=0;
    elseif interaction_terms_nonzero(i) == -1
        upper_interaction_bound(i)=0;
    end
end

%prior bounds
args.lower = [zeros(1,n_species) ...
                    lower_interaction_bound*args.upper_interaction_strength];%lower lim
args.upper = [ones(1,n_species)*args.upper_growth_rate ...
                    upper_interaction_bound*args.upper_interaction_strength];    %upper lim


%% SMC-EEM method  
fprintf('---------------------------------------------------\n')
fprintf('Begin SMC-EEM method\n')
[SMCEEM_time, SMCEEM_simulations, ~, ~] = SMCEEM_method(args,prior_funcs);

%% Standard-EEM method
fprintf('---------------------------------------------------\n')
fprintf('Begin standard-EEM method\n')
[standardEEM_time, standardEEM_simulations, ~] = StandardEEM_method...
    (args, prior_funcs);

%% Save info
% saving the relevant info together. 
saved.n_species(sys) = n_species;
saved.SMCEEM_time(sys) = SMCEEM_time;
saved.SMCEEM_simulations(sys) = SMCEEM_simulations;
saved.standardEEM_time(sys) = standardEEM_time;
saved.standardEEM_simulations(sys) = standardEEM_simulations;

end
%end the loop for different ecosystems

                                   
