function Plots_compareSamples(sample1, sample2, prior_sample)
% This function compares the eigenparameters of two samples and a
% prior sample. For information on how to interpret this, see the
% manuscript. 

FontSize = 10;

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
figure
eigenparameters_to_compare = min([sum(normalised_eigenvalues>0.1),9]);
tl = tiledlayout(ceil(sqrt(eigenparameters_to_compare)),floor(sqrt(eigenparameters_to_compare)),...
    "Padding","tight");
for eigenparam = 1:eigenparameters_to_compare
    nexttile
    hold on
    
    %transform to eigenparameter
    transformed_sample2 = sum(sorted_eigenvectors(:,eigenparam).*trans(sample2)')';
    transformed_sample1 = sum(sorted_eigenvectors(:,eigenparam).*trans(sample1)')';
    transformed_prior_samples = sum(sorted_eigenvectors(:,eigenparam).*trans(prior_sample)')';

    %plot densities
    %standard prior distribution
    [Prior, x_Prior] = ksdensity(transformed_prior_samples);
    area(x_Prior,Prior,'FaceColor',[0.8 0.8 0.8],'EdgeColor',[0.8 0.8 0.8]);
    
    %sample 1
    [Sample1, x_Sample1] = ksdensity(transformed_sample1);
    plot(x_Sample1,Sample1,'Color','k','LineWidth',1)

    %sample 2
    [Sample2, x_Sample2] = ksdensity(transformed_sample2);
    plot(x_Sample2,Sample2,':','Color','b','LineWidth',1)

    %labels
    xlabel_string = "Eigenparameter ${" + num2str(eigenparam)+"}$";
    xlabel(xlabel_string,Interpreter="latex",FontSize=FontSize)
    ylabel(tl,'Arbitrary density',Interpreter="latex")

    %legend
    if eigenparam == ceil(floor(sqrt(eigenparameters_to_compare))/2)
        legend('Prior sample','Sample 1','Sample 2', ...
            'Location','northoutside','interpreter','latex','FontSize',FontSize)
    end


end

end