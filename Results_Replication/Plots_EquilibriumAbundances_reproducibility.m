function Plots_EquilibriumAbundances_reproducibility(sample1, sample2, species_list, skip_parameters, prior_sample)
% This script plots the distribution of equilibrium abundances for both the
% standard-EEM and SMC-EEM samples. 

%% INITIALISE

% Set up
n_species = sqrt(length(skip_parameters));
n_particles = size(sample1,1);
equilibria_sample1 = zeros(n_particles,n_species);
equilibria_sample2 = zeros(n_particles,n_species);
equilibria_prior = zeros(n_particles,n_species);


%% FIND EQUILIBRIA
for part = 1:n_particles
    %SAMPLE 1 PARTICLE
    parameters = sample1(part,:);
    % Growth rate parameters are the first n_species parameters
    r = parameters(1:n_species)';
    % Reconstruct interaction matrix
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
    %find equilibria
    equilibria_sample1(part,:) = transpose(A\(-r));


    %SAMPLE 2 PARTICLE
    parameters = sample2(part,:);
    % Growth rate parameters are the first n_species parameters
    r = parameters(1:n_species)';
    % Reconstruct interaction matrix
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
    %find equilibria
    equilibria_sample2(part,:) = transpose(A\(-r));

    %PRIOR PARTICLE
    parameters = prior_sample(part,:);
    % Growth rate parameters are the first n_species parameters
    r = parameters(1:n_species)';
    % Reconstruct interaction matrix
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
    %find equilibria
    equilibria_prior(part,:) = transpose(A\(-r));

end

%% PLOT EQUILIBRIUM ABUNDANCES (POSTERIOR SCALE - ZOOMED IN)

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
    xlabel(species_list(i),'Interpreter','latex')
    set(gca,'ytick',[])

    % data limit (to stop ksdensity messing up with the extremes)
    x_max = max(ceil(quantile(equilibria_sample2(:,i),0.975)/100)*100,ceil(quantile(equilibria_sample1(:,i),0.025)/100)*100); %95% credible, rounded up to the nearest 100 for max of standard and SMC
    x_min = -x_max/10;
    xlim([x_min x_max])

    %only consider data within the limits
    equilibria_sample1_lim = equilibria_sample1(and(equilibria_sample1(:,i)>=x_min,equilibria_sample1(:,i)<=x_max),i);
    equilibria_sample2_lim = equilibria_sample2(and(equilibria_sample2(:,i)>=x_min,equilibria_sample2(:,i)<=x_max),i);

    %kernal density estimation
    [priorPlot_f,priorPlot_x] = ksdensity(equilibria_prior(:,i));
    [sample1Plot_f, sample1EEMPlot_x] = ksdensity(equilibria_sample1_lim,'BoundaryCorrection','reflection','Support',[0 inf]);
    [sample2Plot_f, sample2Plot_x] = ksdensity(equilibria_sample2_lim,'BoundaryCorrection','reflection','Support',[0 inf]);

    %plot distributions
     area(priorPlot_x,priorPlot_f,'FaceColor',[0.8 0.8 0.8],'EdgeColor',[0.8 0.8 0.8]);     %plot the prior distribution in grey
    plot(sample1EEMPlot_x,sample1Plot_f,'Color','k','LineWidth',1)    %plot standard-EEM results
    plot(sample2Plot_x,sample2Plot_f,'Color','b','LineWidth',1,'LineStyle',':')    %plot the SMCEEM sample distribution

    %add legend
    if i==ceil(n_columns/2)
        legend('Prior sample','Standard-EEM ensemble','SMC-EEM ensemble','Location','northoutside','Interpreter','latex','FontSize',11,'Orientation','horizontal');
    end
    
end

%y axis label
ylabel(tiles,'Density (Arbitrary Units)','Interpreter','latex','FontSize',12)
xlabel(tiles,'Equilibrium abundances','Interpreter','latex','FontSize',12)




end
