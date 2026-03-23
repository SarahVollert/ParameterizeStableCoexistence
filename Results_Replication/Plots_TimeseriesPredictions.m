function Plots_TimeseriesPredictions(standardEEM_sample, SMCEEM_sample, species_list, skip_parameters, initial_abundances,TextNotLabel, end_time, prior_sample)
% This function plots the timeseries predictions for lotka-volterra models
% specified by standardEEM_sample and SMCEEM_sample. 

%set intervals
int1 =0.95;

% Colour definitions.
Lightest_Blue   = [0.6353    0.8118    0.9961];
Lighter_Blue    = [0.4157    0.4745    0.9686];
Blue            = [0.0039    0.3961    0.9882];
Lightest_Red    = [1.0000    0.8196    0.8745];
Lighter_Red     = [1.0000    0.5059    0.7529];
Red             = [0.8980         0         0];
Lightest_Grey   = [0.9       0.9       0.9];


%extract information
n_species = sqrt(length(skip_parameters));
n_particles = size(standardEEM_sample,1);

%initialise
period = [0,end_time];
n_intervals = 100;
times = linspace(0,end_time,n_intervals);
standardEEM_abundances = zeros(n_species,n_intervals,n_particles);
SMCEEM_abundances = zeros(n_species,n_intervals,n_particles);
prior_abundances = zeros(n_species,n_intervals,n_particles);
warning('off','all');

%calculate trajectories
for particle = 1:n_particles
    %get solutions for standard-EEM particles
    standardEEM_abundances(:,:,particle) = calculate_trajectory(standardEEM_sample(particle,:), initial_abundances, period, skip_parameters, times);
    
    %get solutions for SMC-EEM particles
    SMCEEM_abundances(:,:,particle) = calculate_trajectory(SMCEEM_sample(particle,:), initial_abundances, period, skip_parameters, times);    

    %get solutions for prior particles
    prior_abundances(:,:,particle) = calculate_trajectory(prior_sample(particle,:), initial_abundances, period, skip_parameters, times);  

end

%remove trajectories that couldn't be simulated
standardEEM_abundances = standardEEM_abundances(:,:,standardEEM_abundances(1,1,:)~=-1000);
SMCEEM_abundances = SMCEEM_abundances(:,:,SMCEEM_abundances(1,1,:)~=-1000);
prior_abundances = prior_abundances(:,:,prior_abundances(1,1,:)~=-1000);


%find the median and credible intervals
%standard
median_standardEEM_abundance = quantile(standardEEM_abundances,0.5,3);
CI1upper_standardEEM_abundance = quantile(standardEEM_abundances,(1-int1)/2+int1,3);
CI1lower_standardEEM_abundance = quantile(standardEEM_abundances,(1-int1)/2,3);
%SMCABC
median_SMCEEM_abundance = quantile(SMCEEM_abundances,0.5,3);
CI1upper_SMCEEM_abundance = quantile(SMCEEM_abundances,(1-int1)/2+int1,3);
CI1lower_SMCEEM_abundance = quantile(SMCEEM_abundances,(1-int1)/2,3);
%prior
median_prior_abundance = quantile(prior_abundances,0.5,3);
CI1upper_prior_abundance = quantile(prior_abundances,(1-int1)/2+int1,3);
CI1lower_prior_abundance = quantile(prior_abundances,(1-int1)/2,3);

%Figure
figure;
tiles = tiledlayout(ceil(n_species/3),3,"Padding","tight", "TileSpacing","compact");
xlabel(tiles,'Time (years)','interpreter','latex')
ylabel(tiles,'Biomass/area (arbitrary units)','interpreter','latex')

%for each species
for i=1:n_species
    nexttile; hold on;

    %plot prior predictions
    jbfill(squeeze(times),squeeze(CI1upper_prior_abundance(i,:)),squeeze(CI1lower_prior_abundance(i,:)),Lightest_Grey,Lightest_Grey,1,0.5);
    plot(squeeze(times), squeeze(median_prior_abundance(i,:)),'color','k','LineStyle','-','LineWidth',1.3)
    plot(squeeze(times), squeeze(CI1upper_prior_abundance(i,:)),'color','k','LineStyle',':','LineWidth',0.5)
    plot(squeeze(times), squeeze(CI1lower_prior_abundance(i,:)),'color','k','LineStyle',':','LineWidth',0.5)

    %plot standard-EEM results
    jbfill(squeeze(times),squeeze(CI1upper_standardEEM_abundance(i,:)),squeeze(CI1lower_standardEEM_abundance(i,:)),Lightest_Red,Lightest_Red,1,0.2);
    plot(squeeze(times), squeeze(median_standardEEM_abundance(i,:)),'color',Red,'LineStyle','-','LineWidth',1.3)
    plot(squeeze(times), squeeze(CI1upper_standardEEM_abundance(i,:)),'color',Red,'LineStyle',':','LineWidth',0.5)
    plot(squeeze(times), squeeze(CI1lower_standardEEM_abundance(i,:)),'color',Red,'LineStyle',':','LineWidth',0.5)
    
    %plot SMC-EEM results
    jbfill(squeeze(times),squeeze(CI1upper_SMCEEM_abundance(i,:)),squeeze(CI1lower_SMCEEM_abundance(i,:)),Lightest_Blue,Lightest_Blue,1,0.2);
    plot(squeeze(times), squeeze(median_SMCEEM_abundance(i,:)),'color',Blue,'LineStyle',':','LineWidth',1.3)
    plot(squeeze(times), squeeze(CI1upper_SMCEEM_abundance(i,:)),'color',Blue,'LineStyle',':','LineWidth',0.5)
    plot(squeeze(times), squeeze(CI1lower_SMCEEM_abundance(i,:)),'color',Blue,'LineStyle',':','LineWidth',0.5)

    %style
    xlim([0 end_time])
    ylim([0 1.1*max([max(CI1upper_SMCEEM_abundance(i,:)) max(CI1upper_standardEEM_abundance(i,:)) max(CI1upper_prior_abundance(i,:))])])
    
    %label
    if TextNotLabel == true
        text(0.02*end_time,max([max(CI1upper_SMCEEM_abundance(i,:)) max(CI1upper_standardEEM_abundance(i,:)) max(CI1upper_prior_abundance(i,:))]),"Species "+species_list(i,:),'interpreter','latex')
    else
        xlabel(species_list(i,:),'interpreter','latex')
    end

    %legend
%     int1_text = "("+num2str(int1*100)+"% credible interval)";
%     if i==2
%         legend('Sample generated using standard-EEM method '+int1_text,...
%             'Sample generated using standard-EEM method (median)',...
%             'Sample generated using SMC-EEM method '+int1_text,...
%             'Sample generated using SMC-EEM method (median)',...
%             'location', 'northoutside')
%     end
end


end


