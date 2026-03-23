function Plots_compareComputationTimes(saved, max_time, n_particles)
% This function produces Figures 2 & 3 of the manuscript comparing
% comparison times between SMC-EEM and standard-EEM. Figure 2 looks at how 
% computation times change with ecosystem size. Figure 3 looks at
% computation times as a function of acceptance rate, estimated using the
% standard-EEM results. Additionally, this function reproduces Figure S2,
% comparing simulation numbers across ecosystem size. 

%% Define styles
Lightest_Blue   = [0.6353    0.8118    0.9961]; %Blue for SMC-EEM method
Blue            = [0.0039    0.3961    0.9882];
Lightest_Red    = [1.0000    0.8196    0.8745]; %Red for standard-EEM method
Red             = [0.8980         0         0];

%fontsize
FS = 14;

%% Plot specifications
CI_size = 0.85; %credible interval size

%% Extract information
species_simulated = unique(saved.n_species); % ecosystem sizes tested

%% Comparing computation times to system size (Figure 2)

%prepare figure
figure(2); clf;
xlabel('Number of species','interpreter','latex','FontSize',FS)
ylabel('Computation time (sec, log scale)','interpreter','latex','FontSize',FS)
hold on; set(gca, 'YScale', 'log');

% calculate median and credible intervals
median_standardEEM_species = zeros(size(species_simulated));
median_SMCEEM_species = zeros(size(species_simulated));
UCI_standardEEM_species = zeros(size(species_simulated));
LCI_standardEEM_species = zeros(size(species_simulated));
UCI_SMCEEM_species = zeros(size(species_simulated));
LCI_SMCEEM_species = zeros(size(species_simulated));

%for each ecosystem size
for i = 1:length(species_simulated)
    
    %standard-EEM
    median_standardEEM_species(i) = median(saved.standardEEM_time(saved.n_species==species_simulated(i)));
    UCI_standardEEM_species(i) = quantile(saved.standardEEM_time(saved.n_species==species_simulated(i)),1-(1-CI_size)/2);
    LCI_standardEEM_species(i) = quantile(saved.standardEEM_time(saved.n_species==species_simulated(i)),(1-CI_size)/2);

    %SMC-EEM
    median_SMCEEM_species(i) = median(saved.SMCEEM_time(saved.n_species==species_simulated(i)));
    UCI_SMCEEM_species(i) = quantile(saved.SMCEEM_time(saved.n_species==species_simulated(i)),1-(1-CI_size)/2);
    LCI_SMCEEM_species(i) = quantile(saved.SMCEEM_time(saved.n_species==species_simulated(i)),(1-CI_size)/2);
end

% plot standard-EEM
jbfill(species_simulated,UCI_standardEEM_species,LCI_standardEEM_species,Lightest_Red,Lightest_Red,1,0.5);
CIs_standardEEM = errorbar(species_simulated,median_standardEEM_species,median_standardEEM_species-LCI_standardEEM_species,UCI_standardEEM_species-median_standardEEM_species,'-o','MarkerSize',4,'MarkerFaceColor',Red,'color',Red,'LineWidth',0.8);
plot(species_simulated,CIs_standardEEM);

% plot SMC-EEM
jbfill(species_simulated,UCI_SMCEEM_species,LCI_SMCEEM_species,Lightest_Blue,Lightest_Blue,1,0.5);
CIs_SMCEEM = errorbar(species_simulated,median_SMCEEM_species,median_SMCEEM_species-LCI_SMCEEM_species,UCI_SMCEEM_species-median_SMCEEM_species,'-o','MarkerSize',4,'MarkerFaceColor',Blue,'color',Blue,'LineWidth',0.8);
plot(species_simulated,CIs_SMCEEM);

%legend
legend([CIs_standardEEM CIs_SMCEEM],{'Standard-EEM method','SMC-EEM method'},'Location','southeast','interpreter','latex','FontSize',FS-2)

%axes
ylim([0.01 max_time/10])
xlim([species_simulated(1)-0.5 species_simulated(end)+0.5])
xticks(species_simulated)

%% Comparing simulation numbers to acceptance rate (Figure S2)

%set up figure
figure(102); clf;
xlabel('Number of species','interpreter','latex','FontSize',FS)
ylabel('Number of simulations (log scale)','interpreter','latex','FontSize',FS)
hold on; set(gca, 'YScale', 'log');

%get central tendancies
median_standardEEM_species = zeros(size(species_simulated));
median_SMCEEM_species = zeros(size(species_simulated));
UCI_standardEEM_species = zeros(size(species_simulated));
LCI_standardEEM_species = zeros(size(species_simulated));
UCI_SMCEEM_species = zeros(size(species_simulated));
LCI_SMCEEM_species = zeros(size(species_simulated));

%for each ecosystem size
for i = 1:length(species_simulated)
    
    %standard-EEM
    median_standardEEM_species(i) = median(saved.standardEEM_simulations(saved.n_species==species_simulated(i)));
    UCI_standardEEM_species(i) = quantile(saved.standardEEM_simulations(saved.n_species==species_simulated(i)),1-(1-CI_size)/2);
    LCI_standardEEM_species(i) = quantile(saved.standardEEM_simulations(saved.n_species==species_simulated(i)),(1-CI_size)/2);

    %SMC-EEM
    median_SMCEEM_species(i) = median(saved.SMCEEM_simulations(saved.n_species==species_simulated(i)));
    UCI_SMCEEM_species(i) = quantile(saved.SMCEEM_simulations(saved.n_species==species_simulated(i)),1-(1-CI_size)/2);
    LCI_SMCEEM_species(i) = quantile(saved.SMCEEM_simulations(saved.n_species==species_simulated(i)),(1-CI_size)/2);
end

%Plot results
%standard-EEM
jbfill(species_simulated,UCI_standardEEM_species,LCI_standardEEM_species,Lightest_Red,Lightest_Red,1,0.5);
CIs_standardEEM = errorbar(species_simulated,median_standardEEM_species,median_standardEEM_species-LCI_standardEEM_species,UCI_standardEEM_species-median_standardEEM_species,'-o','MarkerSize',3,'MarkerFaceColor',Red,'color',Red,'LineWidth',0.5);
plot(species_simulated,CIs_standardEEM);

%SMC-EEM
jbfill(species_simulated,UCI_SMCEEM_species,LCI_SMCEEM_species,Lightest_Blue,Lightest_Blue,1,0.5);
CIs_SMCEEM = errorbar(species_simulated,median_SMCEEM_species,median_SMCEEM_species-LCI_SMCEEM_species,UCI_SMCEEM_species-median_SMCEEM_species,'-o','MarkerSize',3,'MarkerFaceColor',Blue,'color',Blue,'LineWidth',0.5);
plot(species_simulated,CIs_SMCEEM);

%legend
legend([CIs_standardEEM CIs_SMCEEM],{'Standard-EEM method','SMC-EEM method'},'Location','best','interpreter','latex','FontSize',FS)

%axes
ylim([10^3 10^8])
xlim([species_simulated(1)-0.5 species_simulated(end)+0.5])
xticks(species_simulated)

%% Comparing computation times to acceptance rate (Figure 3)

%calculate the acceptance rate
acceptance_rate = n_particles./saved.standardEEM_simulations;

%sort by standard-EEM computation time
[saved.standardEEM_time, order] = sort(saved.standardEEM_time);
acceptance_rate = acceptance_rate(order);
saved.SMCEEM_time = saved.SMCEEM_time(order);

%remove those which exceeded the max time
saved.standardEEM_time = saved.standardEEM_time(1:sum(saved.standardEEM_time<max_time));
acceptance_rate = acceptance_rate(1:sum(saved.standardEEM_time<max_time));
saved.SMCEEM_time = saved.SMCEEM_time(1:sum(saved.standardEEM_time<max_time));

% create bins and plot approximately
n_bins = 26;
bins = logspace(0,-6,n_bins); %this style was chosen for the results in the manuscript
bin_acceptance_rate = zeros(1,n_bins-1);
median_standardEEM = zeros(1,n_bins-1);
median_SMCEEM   = zeros(1,n_bins-1);
median_acceptance   = zeros(1,n_bins-1);
UCI_standardEEM    = zeros(1,n_bins-1);
LCI_standardEEM    = zeros(1,n_bins-1);
UCI_SMCEEM      = zeros(1,n_bins-1);
LCI_SMCEEM      = zeros(1,n_bins-1);
UCI_acceptance      = zeros(1,n_bins-1);
LCI_acceptance      = zeros(1,n_bins-1);

for i=1:n_bins-1 %for each bin
    %get bin datapoints
    bin_data_standardEEM = [];
    bin_data_SMCEEM = [];
    bin_data_acceptance = [];
    for j=1:length(acceptance_rate) %for each system
        if acceptance_rate(j) <= bins(i) && acceptance_rate(j) > bins(i+1)  %if the acceptance rates are within bins
            bin_data_acceptance = [bin_data_acceptance; acceptance_rate(j)];
            bin_data_standardEEM = [bin_data_standardEEM; saved.standardEEM_time(j)];
            bin_data_SMCEEM   = [bin_data_SMCEEM  ; saved.SMCEEM_time(j)  ];
        end
    end
    %bin acceptance rate
    bin_acceptance_rate(i) = (bins(i)+bins(i+1))/2;

    %find central tendancies
    median_acceptance(i) = median(bin_data_acceptance);
    median_standardEEM(i) = median(bin_data_standardEEM);
    median_SMCEEM(i)   = median(bin_data_SMCEEM);
    UCI_standardEEM(i) = quantile(bin_data_standardEEM,1-(1-CI_size)/2);
    LCI_standardEEM(i) = quantile(bin_data_standardEEM,(1-CI_size)/2);
    UCI_SMCEEM(i) = quantile(bin_data_SMCEEM,1-(1-CI_size)/2);
    LCI_SMCEEM(i) = quantile(bin_data_SMCEEM,(1-CI_size)/2);
    UCI_acceptance(i) = quantile(bin_data_acceptance,1-(1-CI_size)/2);
    LCI_acceptance(i) = quantile(bin_data_acceptance,(1-CI_size)/2);
end

% prepare figure
figure(3); clf;
xlabel('Acceptance rate (log scale)','interpreter','latex','fontSize',FS); 
set(gca, 'XScale', 'log'); set(gca, 'XDir','reverse');
ylabel('Computation time (sec, log scale)','interpreter','latex','fontSize',FS);
set(gca, 'YScale', 'log');
hold on;

%plot standard-EEM
jbfill(bin_acceptance_rate,UCI_standardEEM,LCI_standardEEM,Lightest_Red,Lightest_Red,1,0.5);
CIs_standardEEM = errorbar(squeeze(bin_acceptance_rate),median_standardEEM,median_standardEEM-LCI_standardEEM,UCI_standardEEM-median_standardEEM,'-o','MarkerSize',3,'MarkerFaceColor',Red,'color',Red,'LineWidth',0.5);
plot(squeeze(bin_acceptance_rate),CIs_standardEEM); 

%plot SMC-EEM
jbfill(squeeze(bin_acceptance_rate),UCI_SMCEEM,LCI_SMCEEM,Lightest_Blue,Lightest_Blue,1,0.5);
CIs_SMCEEM = errorbar(squeeze(bin_acceptance_rate),median_SMCEEM,median_SMCEEM-LCI_SMCEEM,UCI_SMCEEM-median_SMCEEM,'-o','MarkerSize',3,'MarkerFaceColor',Blue,'color',Blue,'LineWidth',0.5);
plot(squeeze(bin_acceptance_rate),CIs_SMCEEM);

%legend
legend([CIs_standardEEM CIs_SMCEEM],{'Standard-EEM method','SMC-EEM method'},'Location','southeast','interpreter','latex','FontSize',FS)

%axes
ylim([min([saved.standardEEM_time,saved.SMCEEM_time]) max_time/10])
xlim([0 1])

%% Figure S1 Computation time for various connectances

%prepare figure
figure(101); clf;

%set up tiles
tiles = tiledlayout(1,3);
tiles.TileSpacing = "tight";
tiles.Padding = "tight";

%titles
xlabel(tiles,'Number of species','interpreter','latex','FontSize',FS)
ylabel(tiles,'Computation time (sec, log scale)','interpreter','latex','FontSize',FS)

%connectance information
file_names = ['Simulation_study_results_connectance25.mat'; 'Simulation_study_results_connectance50.mat'; 'Simulation_study_results_connectance75.mat'];
titles = ['$c = 0.25$'; '$c = 0.50$'; '$c = 0.75$'];

for c=1:3
    nexttile
    hold on; set(gca, 'YScale', 'log');

    %load info for connectance c
    load(file_names(c,:),'saved')
    
    % calculate median and credible intervals
    median_standardEEM_species = zeros(size(species_simulated));
    median_SMCEEM_species = zeros(size(species_simulated));
    UCI_standardEEM_species = zeros(size(species_simulated));
    LCI_standardEEM_species = zeros(size(species_simulated));
    UCI_SMCEEM_species = zeros(size(species_simulated));
    LCI_SMCEEM_species = zeros(size(species_simulated));

    %for each ecosystem size
    for i = 1:length(species_simulated)

        %standard-EEM
        median_standardEEM_species(i) = median(saved.standardEEM_time(saved.n_species==species_simulated(i)));
        UCI_standardEEM_species(i) = quantile(saved.standardEEM_time(saved.n_species==species_simulated(i)),1-(1-CI_size)/2);
        LCI_standardEEM_species(i) = quantile(saved.standardEEM_time(saved.n_species==species_simulated(i)),(1-CI_size)/2);

        %SMC-EEM
        median_SMCEEM_species(i) = median(saved.SMCEEM_time(saved.n_species==species_simulated(i)));
        UCI_SMCEEM_species(i) = quantile(saved.SMCEEM_time(saved.n_species==species_simulated(i)),1-(1-CI_size)/2);
        LCI_SMCEEM_species(i) = quantile(saved.SMCEEM_time(saved.n_species==species_simulated(i)),(1-CI_size)/2);
    end

    % plot standard-EEM
    jbfill(species_simulated,UCI_standardEEM_species,LCI_standardEEM_species,Lightest_Red,Lightest_Red,1,0.5);
    CIs_standardEEM = errorbar(species_simulated,median_standardEEM_species,median_standardEEM_species-LCI_standardEEM_species,UCI_standardEEM_species-median_standardEEM_species,'-o','MarkerSize',4,'MarkerFaceColor',Red,'color',Red,'LineWidth',0.8);
    plot(species_simulated,CIs_standardEEM);

    % plot SMC-EEM
    jbfill(species_simulated,UCI_SMCEEM_species,LCI_SMCEEM_species,Lightest_Blue,Lightest_Blue,1,0.5);
    CIs_SMCEEM = errorbar(species_simulated,median_SMCEEM_species,median_SMCEEM_species-LCI_SMCEEM_species,UCI_SMCEEM_species-median_SMCEEM_species,'-o','MarkerSize',4,'MarkerFaceColor',Blue,'color',Blue,'LineWidth',0.8);
    plot(species_simulated,CIs_SMCEEM);

    %legend
    if c==2
        legend([CIs_standardEEM CIs_SMCEEM],{'Standard-EEM method','SMC-EEM method'},'Location','northoutside','interpreter','latex','FontSize',FS-2)
    end

    %axes
    ylim([0.01 max_time/10])
    xlim([species_simulated(1)-0.5 species_simulated(end)+0.5])
    xticks(linspace(3,15,5))
    title(titles(c,:),interpreter="latex")
    
end



end
