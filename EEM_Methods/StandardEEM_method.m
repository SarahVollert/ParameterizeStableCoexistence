function [sample,acceptance_rate] = StandardEEM_method(args, prior_funcs)
%This function generates an EEM sample using the standard-EEM method. 
% Parameters: 
%   prior_funcs- data structure for the prior distribution of the parameters. 
%               Requires the following fields. 
%               sampler    - a sampling function that generates random vectors from
%                            the joint prior distribution;
% 
%  args       - data structure for arguments
%               skip_parameters - an array defining which parameters in the
%                                 interaction matrix are zero 
%               n_species       - the number of species in the system
%               num_params      - the number of parameters in the system
%               n_particles     - number of particles for SMC sampler.      
%               n_cpus          - the number of parallel sessions.
% 
% Returns:
%    sample            - the parameter values for the EEM


%set up
sample = zeros(args.n_particles, args.num_params);
particle_simulations = zeros(args.n_particles, 1);                               %track the number of simulations per acceptance


parfor i=1:args.n_particles %for each particle, search until one is ok

    while sum(sample(i,:)==0)
        %generate parameter values from prior distribution
        parameters = prior_funcs.sampler(args);

        %simulate
        discrepancy = simulate_and_calc_discrepancy(parameters,args);

        %accept/reject
        if discrepancy == 0 %feasible and stable
            sample(i,:) = parameters;
        end

        %count simulations for this particle
        particle_simulations(i) = particle_simulations(i)+1;

    end

end

%calculate the number of simulations
total_simulations = sum(particle_simulations);

%calculate acceptance rate
acceptance_rate = args.n_particles/total_simulations;
fprintf('Sample generated! Estimated acceptance rate is %f \n',acceptance_rate)

end