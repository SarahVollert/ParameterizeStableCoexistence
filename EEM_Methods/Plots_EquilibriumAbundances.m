function Plots_EquilibriumAbundances(EEM_sample, args)
% This script plots the distribution of equilibrium abundances for both the
% standard-EEM and SMC-EEM samples. 

%% INITIALISE

% Set up
n_species = sqrt(length(args.skip_parameters));
n_particles = size(EEM_sample,1);
equilibria = zeros(n_particles,n_species);


%% FIND EQUILIBRIA
for part = 1:n_particles

    parameters = EEM_sample(part,:);
    % Growth rate parameters are the first n_species parameters
    r = parameters(1:n_species)';
    % Reconstruct interaction matrix
    A_nonzero_values = parameters(n_species+1:end);
    A_values = zeros(n_species^2,1);
    counter = 0;
    for i=1:length(args.skip_parameters)
        if args.skip_parameters(i) ==0 %if parameter is not skipped
            counter = counter+1;
            A_values(i) = A_nonzero_values(counter);
        end
    end
    A = reshape(A_values,[n_species,n_species]);
    %find equilibria
    equilibria(part,:) = transpose(A\(-r));

end

%% PLOT EQUILIBRIUM ABUNDANCES 

%figure layout settings
n_columns = 2*floor(sqrt(n_species)/2)+1; %make an odd number, roughly square
n_rows = ceil(n_species/n_columns);

%set up new figure
figure;
tiles = tiledlayout(n_rows,n_columns);
tiles.Padding = 'tight';

%for each species
for i=1:n_species
    nexttile; hold on;

    %axis labels
    xlabel(args.species_list(i),'Interpreter','latex')
    set(gca,'ytick',[])


    % data limit (to stop ksdensity messing up at extremes)
    x_max = ceil(quantile(equilibria(:,i),0.025)/100)*100; %95% credible, rounded up to the nearest 100 for max of standard and SMC
    x_min = -x_max/10;
    xlim([x_min x_max])

    %only consider data within the limits
    equilibria_lim = equilibria(and(equilibria(:,i)>=x_min,equilibria(:,i)<=x_max),i);

    %kernal density estimation
    [EEMPlot_f, EEMPlot_x] = ksdensity(equilibria_lim,'BoundaryCorrection','reflection','Support',[0 inf]);

    %plot distribution
    plot(EEMPlot_x,EEMPlot_f,'Color','k','LineWidth',1)    %plot standard-EEM results
    
end

%y axis label
ylabel(tiles,'Density (Arbitrary Units)','Interpreter','latex','FontSize',12)
xlabel(tiles,'Equilibrium abundances','Interpreter','latex','FontSize',12)



end
