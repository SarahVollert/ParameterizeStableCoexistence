function Plots_ParameterDistributions(prior_sample, standardEEM_sample, SMCEEM_sample, args,param_names,max_per_figure)
% This script plots the estimated marginal posterior densities for both
% standard-EEM and SMC-EEM. 

%figure layout settings
n_columns = round(sqrt(max_per_figure)/2)*2+1; %make an odd number, roughly square
n_rows = ceil(max_per_figure/n_columns);
[~, n_params] = size(standardEEM_sample);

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

    %plot the standard sample distribution
    [standardEEMPlot_f, standardEEMPlot_x] = ksdensity(standardEEM_sample(:,i),'BoundaryCorrection','reflection','Support',[args.lower(i) args.upper(i)]);   
    standardEEMPlot_f(1) = standardEEMPlot_f(2);standardEEMPlot_f(end)=standardEEMPlot_f(end-1);
    plot(standardEEMPlot_x,standardEEMPlot_f,'Color','r','LineWidth',1)

    %plot the SMCEEM sample distribution
    [SMCEEMPlot_f, SMCEEMPlot_x] = ksdensity(SMCEEM_sample(:,i),'BoundaryCorrection','reflection','Support',[args.lower(i) args.upper(i)]);
    SMCEEMPlot_f(1) = SMCEEMPlot_f(2);SMCEEMPlot_f(end)=SMCEEMPlot_f(end-1);
    plot(SMCEEMPlot_x,SMCEEMPlot_f,'Color','b','LineWidth',1, 'LineStyle',':')


    %add legend
    if i==ceil(n_columns/2)
        legend('Prior sample','Standard-EEM ensemble','SMC-EEM ensemble','Location','northoutside','Interpreter','latex','FontSize',11,'Orientation','horizontal');
    end
end

%y axis label
ylabel(tiles,'Density (Arbitrary Units)','Interpreter','latex','FontSize',12)
xlabel(tiles,'Parameters','Interpreter','latex','FontSize',12)

end