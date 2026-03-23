function [standardEEM_sample, SMCEEM_sample, prior_sample, args, SMCEEM_time, ...
    SMCEEM_simulations,standardEEM_time, standardEEM_simulations] = Generate_samples(args,prior_funcs)
% This function generates samples using SMC-EEM and standard-EEM for the
% specified ecosystem structure. 

%% Set up for ecosystem structure

%identify which parameters are skipped, and the non-zero interaction values
[skip_parameters, interaction_terms_nonzero] = get_nonzero_parameters(args.A_sign);
args.skip_parameters = skip_parameters;

%interaction bounds - based on interaction signs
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
args.lower = [zeros(1,args.n_species) ...
    lower_interaction_bound*args.upper_interaction_strength];    %lower lim
args.upper = [ones(1,args.n_species)*args.upper_growth_rate ...
    upper_interaction_bound*args.upper_interaction_strength];    %upper lim

% save info to pass
args.num_params = args.n_species+args.n_species^2 - sum(skip_parameters);       %number of parameters

%% SMC-EEM search procedure 
fprintf('---------------------------------------------------\n')
fprintf('Begin SMC-ABC search method\n')
[SMCEEM_time, SMCEEM_simulations, SMCEEM_sample, prior_sample] = SMCEEM_method(args,prior_funcs);

%% Standard EEM search procedure
fprintf('---------------------------------------------------\n')
fprintf('Begin standard search method\n')
[standardEEM_time, standardEEM_simulations, standardEEM_sample] = StandardEEM_method...
    (args, prior_funcs);


end
