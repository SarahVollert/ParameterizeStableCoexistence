function Plots_TimeseriesPredictions_reproducibility(sample1, sample2, species_list, skip_parameters, initial_abundances,TextNotLabel, end_time, prior_sample)
% This function plots the timeseries predictions for lotka-volterra models
% specified by sample1 and sample2. 

%set intervals
int1 =0.95;

% Colour definitions.
Light_Blue       = [0.4980    0.7647    0.9412];
Dark_Blue        = [0.0118    0.3451    0.5686];
Lightest_Grey    = [0.8       0.8       0.8];


%extract information
n_species = sqrt(length(skip_parameters));
n_particles = size(sample1,1);

%initialise
period = [0,end_time];
n_intervals = 100;
times = linspace(0,end_time,n_intervals);
sample1_abundances = zeros(n_species,n_intervals,n_particles);
sample2_abundances = zeros(n_species,n_intervals,n_particles);
prior_abundances = zeros(n_species,n_intervals,n_particles);
warning('off','all');

%calculate trajectories
for particle = 1:n_particles
    %get solutions for sample 1 particles
    sample1_abundances(:,:,particle) = calculate_trajectory(sample1(particle,:), initial_abundances, period, skip_parameters, times);
    
    %get solutions for sample 2 particles
    sample2_abundances(:,:,particle) = calculate_trajectory(sample2(particle,:), initial_abundances, period, skip_parameters, times);   

    %get solutions for prior particles
    prior_abundances(:,:,particle) = calculate_trajectory(prior_sample(particle,:), initial_abundances, period, skip_parameters, times); 

end

%remove trajectories that couldn't be simulated
sample1_abundances = sample1_abundances(:,:,sample1_abundances(1,1,:)~=-1000);
sample2_abundances = sample2_abundances(:,:,sample2_abundances(1,1,:)~=-1000);
prior_abundances = prior_abundances(:,:,prior_abundances(1,1,:)~=-1000);


%find the median and credible intervals
%sample 1
median_sample1_abundance = quantile(sample1_abundances,0.5,3);
CI1upper_sample1_abundance = quantile(sample1_abundances,(1-int1)/2+int1,3);
CI1lower_sample1_abundance = quantile(sample1_abundances,(1-int1)/2,3);
% sample 2
median_sample2_abundance = quantile(sample2_abundances,0.5,3);
CI1upper_sample2_abundance = quantile(sample2_abundances,(1-int1)/2+int1,3);
CI1lower_sample2_abundance = quantile(sample2_abundances,(1-int1)/2,3);
%prior
median_prior_abundance = quantile(prior_abundances,0.5,3);
CI1upper_prior_abundance = quantile(prior_abundances,(1-int1)/2+int1,3);
CI1lower_prior_abundance = quantile(prior_abundances,(1-int1)/2,3);

%Figure
figure;
tiles = tiledlayout(ceil(n_species/4),4);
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

    %plot sample1 predictions
    jbfill(squeeze(times),squeeze(CI1upper_sample1_abundance(i,:)),squeeze(CI1lower_sample1_abundance(i,:)),Dark_Blue,Dark_Blue,1,0.1);
    plot(squeeze(times), squeeze(median_sample1_abundance(i,:)),'color',Dark_Blue,'LineStyle','-','LineWidth',1.3)
    plot(squeeze(times), squeeze(CI1upper_sample1_abundance(i,:)),'color',Dark_Blue,'LineStyle',':','LineWidth',0.5)
    plot(squeeze(times), squeeze(CI1lower_sample1_abundance(i,:)),'color',Dark_Blue,'LineStyle',':','LineWidth',0.5)

    %plot sample2 predictions
    jbfill(squeeze(times),squeeze(CI1upper_sample2_abundance(i,:)),squeeze(CI1lower_sample2_abundance(i,:)),Light_Blue,Light_Blue,1,0.1);
    plot(squeeze(times), squeeze(median_sample2_abundance(i,:)),'color',Light_Blue,'LineStyle',':','LineWidth',1.3)
    plot(squeeze(times), squeeze(CI1upper_sample2_abundance(i,:)),'color',Light_Blue,'LineStyle','-','LineWidth',0.5)
    plot(squeeze(times), squeeze(CI1lower_sample2_abundance(i,:)),'color',Light_Blue,'LineStyle','-','LineWidth',0.5)

    %style
    xlim([0 end_time])
    ylim([0 1.1*max([max(CI1upper_sample2_abundance(i,:)) max(CI1upper_sample1_abundance(i,:)) max(CI1upper_prior_abundance(i,:))])])
    
    %label
    if TextNotLabel == true
        text(0.02*end_time,max(max(CI1upper_sample2_abundance(i,:)),max(CI1upper_sample1_abundance(i,:))),"Species "+species_list(i),'interpreter','latex')
    else
        xlabel(species_list(i),'interpreter','latex')
    end

    %legend
%     int1_text = "("+num2str(int1*100)+"% credible interval)";
%     if i==2
%         legend('SMC-EEM sample 1 '+int1_text,...
%             'SMC-EEM sample 1 (median)',...
%             'SMC-EEM sample 2 '+int1_text,...
%             'SMC-EEM sample 2 (median)',...
%             'location', 'northoutside')
%     end
end


end


