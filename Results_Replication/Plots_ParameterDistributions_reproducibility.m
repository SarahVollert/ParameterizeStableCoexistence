function Plots_ParameterDistributions_reproducibility(prior_sample, sample1, sample2, args,param_names,max_per_figure)
% This script plots the estimated marginal posterior densities for two
% SMC-EEM samples. 

%figure layout settings
n_columns = 11; %make an odd number, roughly square
n_rows = ceil(max_per_figure/n_columns);
[~, n_params] = size(sample1);

%for each parameter
for i=1:n_params

    %Do we need a new figure?
    if(mod(i,max_per_figure)==1)
        %set up new figure
        figure;
        tiles = tiledlayout(n_rows,n_columns);
        tiles.Padding = 'tight';
    end
    
    %begin plotting
    nexttile
    hold on
    %axis labels and limits
    xlabel(param_names(i),'Interpreter','latex','FontSize',12)
    set(gca,'ytick',[])
    xlim([args.lower(i) args.upper(i)]);
    xticks([args.lower(i) args.upper(i)]);
    
    %plot the prior distribution in grey
    [priorPlot_f,priorPlot_x] = ksdensity(prior_sample(:,i),'BoundaryCorrection','reflect','Support',[args.lower(i) args.upper(i)]);
    priorPlot_f(1) = priorPlot_f(2);priorPlot_f(end)=priorPlot_f(end-1);
    area(priorPlot_x,priorPlot_f,'FaceColor',[0.8 0.8 0.8],'EdgeColor',[0.8 0.8 0.8]);

    %plot the sample1 distribution
    [sample1Plot_f, sample1Plot_x] = ksdensity(sample1(:,i),'BoundaryCorrection','reflection','Support',[args.lower(i) args.upper(i)]);   
    sample1Plot_f(1) = sample1Plot_f(2);sample1Plot_f(end)=sample1Plot_f(end-1);
    plot(sample1Plot_x,sample1Plot_f,'Color','k','LineWidth',1)

    %plot the sample2 distribution
    [sample2Plot_f, sample2Plot_x] = ksdensity(sample2(:,i),'BoundaryCorrection','reflection','Support',[args.lower(i) args.upper(i)]);
    sample2Plot_f(1) = sample2Plot_f(2);sample2Plot_f(end)=sample2Plot_f(end-1);
    plot(sample2Plot_x,sample2Plot_f,'Color','b','LineWidth',1,'LineStyle',':')


    %add legend
    if i==ceil(n_columns/2)
        legend('Prior sample','SMC-EEM ensemble 1','SMC-EEM ensemble 2','Location','northoutside','Interpreter','latex','FontSize',11,'Orientation','horizontal');

    end
end

%y axis label
ylabel(tiles,'Density (Arbitrary Units)','Interpreter','latex','FontSize',12)
xlabel(tiles,'Parameters','Interpreter','latex','FontSize',12)

end