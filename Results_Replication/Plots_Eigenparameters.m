function Plots_Eigenparameters(standardEEM_sample, SMCEEM_sample, prior_sample)
% This function plots the SMC-EEM and standard-EEM distributions of the 
% first 9 eigenparameters from standard-EEM. Additionally, it calculates 
% and plots the eigenvector values for analysing the important parameter
% combinations. 

%transform function
trans = @(x) log(abs(x));

%Find sensitivity matrix for standard sample
S = inv(cov(trans(standardEEM_sample)));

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
eigenparameters_to_compare = min(9,size(standardEEM_sample,2));
tl = tiledlayout(ceil(sqrt(eigenparameters_to_compare)),floor(sqrt(eigenparameters_to_compare)),...
    "Padding","tight"); %make square

%for each eigenparameter 
for eigenparam = 1:eigenparameters_to_compare
    nexttile
    hold on
    
    %transform to eigenparameter
    transformed_SMCEEM_samples = sum(sorted_eigenvectors(:,eigenparam).*trans(SMCEEM_sample)')';
    transformed_standardEEM_samples = sum(sorted_eigenvectors(:,eigenparam).*trans(standardEEM_sample)')';
    transformed_prior_samples = sum(sorted_eigenvectors(:,eigenparam).*trans(prior_sample)')';

    %plot densities
    %standard prior distribution
    [Prior, x_Prior] = ksdensity(transformed_prior_samples);
    area(x_Prior,Prior,'FaceColor',[0.8 0.8 0.8],'EdgeColor',[0.8 0.8 0.8]);
    
    %standard sample distribution
    [Standard, x_Standard] = ksdensity(transformed_standardEEM_samples);
    plot(x_Standard,Standard,'Color','r','LineWidth',1)

    %SMCABC sample distribution
    [SMCABC, x_SMCABC] = ksdensity(transformed_SMCEEM_samples);
    plot(x_SMCABC,SMCABC,':','Color','b','LineWidth',1)

    %labels
    xlabel_string = "$\hat{\theta}_{" + num2str(eigenparam)+"}$";
    xlabel(xlabel_string,Interpreter="latex",FontSize=12)
    ylabel(tl,'Arbitrary density',Interpreter="latex")
    xlabel(tl,'Eigenparameters',Interpreter="latex")

    %legend
    if eigenparam == ceil(floor(sqrt(eigenparameters_to_compare))/2)
        legend('Prior sample','Standard-EEM ensemble','SMC-EEM ensemble', ...
            'Location','northoutside','interpreter','latex','FontSize',11,'Orientation','horizontal')
    end

end



end