function [latex_eigenparameters, normalised_eigenvalues] = Plots_Eigenparameters_reproducibility(sample1, sample2, prior_sample, param_names)
% This function plots the distributions of two samples with the  
% first 9 eigenparameters specified by sample1. 

%transform function
trans = @(x) log(abs(x));

%Find sensitivity matrix for standard sample
S = inv(cov(trans(sample1)));

%eigendecomposition
[eigenvectors,eigenvalues_matrix,~] = svd(S); 
eigenvalues = diag(eigenvalues_matrix);

%Sort by eigenvalues (largest to smallest)
[sorted_eigenvalues,index_eigenvalues] = sortrows(eigenvalues,'descend');
sorted_eigenvectors = eigenvectors(:,index_eigenvalues);                    %eigenvectors are columns 

%normalise eigenvalues by the leading eigenvalue (now each eigenvalue is
%between 0 and 1, where 1 indicates the highest relative influence of an 
%eigenparameter)
normalised_eigenvalues = sorted_eigenvalues/(max(eigenvalues));

%plot the eigenparameter comparison
figure;
eigenparameters_to_compare = min(9,size(sample1,2));
tl = tiledlayout(ceil(sqrt(eigenparameters_to_compare)),floor(sqrt(eigenparameters_to_compare)),...
    "Padding","tight"); %make square

%for each eigenparameter 
for eigenparam = 1:eigenparameters_to_compare
    nexttile
    hold on
    
    %transform to eigenparameter
    transformed_sample2 = sum(sorted_eigenvectors(:,eigenparam).*trans(sample2)')';
    transformed_sample1 = sum(sorted_eigenvectors(:,eigenparam).*trans(sample1)')';
    transformed_prior_samples = sum(sorted_eigenvectors(:,eigenparam).*trans(prior_sample)')';

    %plot densities
    % prior distribution
    [Prior, x_Prior] = ksdensity(transformed_prior_samples);
    area(x_Prior,Prior,'FaceColor',[0.8 0.8 0.8],'EdgeColor',[0.8 0.8 0.8]);
    
    % sample1 distribution
    [y_sample1, x_sample1] = ksdensity(transformed_sample1);
    plot(x_sample1,y_sample1,'Color','k','LineWidth',1)

    % sample2 distribution
    [y_sample2, x_sample2] = ksdensity(transformed_sample2);
    plot(x_sample2,y_sample2,':','Color','b','LineWidth',1)

    %labels
    xlabel_string = "$\hat{\theta}_{" + num2str(eigenparam)+"}$";
    xlabel(xlabel_string,Interpreter="latex",FontSize=12)
    ylabel(tl,'Arbitrary density',Interpreter="latex")
    xlabel(tl,'Eigenparameters',Interpreter="latex")

    %legend
    if eigenparam == ceil(floor(sqrt(eigenparameters_to_compare))/2)
        legend('Prior sample','SMC-EEM sample 1','SMC-EEM sample 2', ...
            'Location','northoutside','interpreter','latex','FontSize',11,'Orientation','horizontal')
    end

end

% Now, investigate important parameter combinations

%transform each eigenvector to be between -1 and 1 (now the contribution of
%each eigenvector value is a clear ratio of the parameters)
n_params = size(eigenvectors,1);
normalised_eigenvectors = zeros(n_params);
for i=1:n_params
    if (max(abs(sorted_eigenvectors(:,i))) == max(sorted_eigenvectors(:,i))) %if positive
        normalised_eigenvectors(:,i) = sorted_eigenvectors(:,i)/max(abs(sorted_eigenvectors(:,i)));
    else %negative leading value
        normalised_eigenvectors(:,i) = -sorted_eigenvectors(:,i)/max(abs(sorted_eigenvectors(:,i)));
    end
end

%transpose such that eigenparameters are the rows
eigenparameters = transpose(normalised_eigenvectors);

%plot the eigenparameter map
figure;
h = heatmap(abs(eigenparameters),'XLabel','Model parameter', 'YLabel','Eigenparameter');
hs = struct(h);
hs.XAxis.TickValues = [];
hs.YAxis.TickValues = [];


%display important parameter combinations
eigenparameters_display  = eigenparameters;

for j = 1:size(eigenparameters,1)
    statement = "";
    for i=1:size(eigenparameters,2)
        if abs(eigenparameters(j,i))<0.2
            eigenparameters_display(j,i) = 0;
        else
            eigenparameters_display(j,i) = round(eigenparameters_display(j,i),1);
            if statement == ""
                statement = param_names(i)+" $^{"+eigenparameters_display(j,i)+"}$ ";
            else
                statement = statement+"+"+param_names(i)+" $^{"+eigenparameters_display(j,i)+"}$ ";
            end
        end
    end
    latex_eigenparameters(j,1) = "$\hat{\theta}_{"+j+"} = $ "+statement+"\\";
end


end