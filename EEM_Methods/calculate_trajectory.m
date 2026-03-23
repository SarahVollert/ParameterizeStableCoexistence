function abundances = calculate_trajectory(parameters, initial_abundances, period, skip_parameters, times)
%This function returns the abundances for each of the species in the
%system defined by parameters and skip_parameters. The initial populations
%are specified by initial_abundances and the time period specified by
%priod, times is a vector of the times simulated. 

% Extract information
n_species = length(initial_abundances);
r = parameters(1:n_species)'; %growth rates

%rearrange A matrix
A_nonzero_values = parameters(n_species+1:end);
A_values = zeros(n_species^2,1);
counter = 0;
for i=1:length(skip_parameters)
    if skip_parameters(i) ==0 %if parameter is not skipped
        counter = counter+1;
        A_values(i) = A_nonzero_values(counter);
    end
end
A = reshape(A_values,[n_species,n_species]);

%produce timeseries estimates
solution = ode45(@(t,n) lotkaVolterra(t,n,A,r),period,initial_abundances);

% ensure that abundances  match across trajectories using deval
if solution.x(end)<period(end) %if the run doesn't finish
    abundances = -ones(n_species,length(times))*1000; %make abundances rediculous
else
    abundances = deval(solution,times); %returns a matrix of [species x times]
end

end