function Plots_TimeseriesPredictions(EEM_sample, args)
% This function plots the timeseries predictions for lotka-volterra models
% specified by EEM_sample. 

%set intervals
int1 =0.95;

% Colour definitions.
Lightest_Grey   = [0.6    0.6    0.6];
Grey            = [0.2    0.2    0.2];

%extract information
n_species = sqrt(length(args.skip_parameters));
n_particles = size(EEM_sample,1);

%initialise
period = [0,args.end_time];
n_intervals = 100;
times = linspace(0,args.end_time,n_intervals);
abundances = zeros(n_species,n_intervals,n_particles);
warning('off','all');

%calculate trajectories
for particle = 1:n_particles
    %get solutions EEM particles
    abundances(:,:,particle) = calculate_trajectory(EEM_sample(particle,:), args.initial_abundances, period, args.skip_parameters, times);
end

%remove trajectories that couldn't be simulated
abundances = abundances(:,:,abundances(1,1,:)~=-1000);

%find the median and credible intervals
median_EEM_abundance = quantile(abundances,0.5,3);
CI1upper_EEM_abundance = quantile(abundances,(1-int1)/2+int1,3);
CI1lower_EEM_abundance = quantile(abundances,(1-int1)/2,3);

%Figure
figure;
tiles = tiledlayout(ceil(n_species/3),3);
xlabel(tiles,'Time (years)','interpreter','latex')
ylabel(tiles,'Biomass/area (arbitrary units)','interpreter','latex')

%for each species
for i=1:n_species
    nexttile; hold on;

    %plot EEM results
    jbfill(squeeze(times),squeeze(CI1upper_EEM_abundance(i,:)),squeeze(CI1lower_EEM_abundance(i,:)),Lightest_Grey,Lightest_Grey,1,0.2);
    plot(squeeze(times), squeeze(median_EEM_abundance(i,:)),'color',Grey,'LineStyle',':','LineWidth',1)

    %style
    xlim([0 args.end_time])
    ylim([0 1.1*max(CI1upper_EEM_abundance(i,:))])
    
    %label
    if args.text_not_label == true
        text(0.02*args.end_time,max(CI1upper_EEM_abundance(i,:)),"Species "+args.species_list(i),'interpreter','latex');
    else
        xlabel(args.species_list(i),'interpreter','latex')
    end

    %legend
    int1_text = num2str(int1*100)+"% credible interval abundances";
    if i==2
        legend(int1_text,'Median abundances',...
            'location', 'northoutside')
    end
end


end


