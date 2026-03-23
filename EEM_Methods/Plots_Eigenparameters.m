function [eigenparameters, normalised_eigenvalues] = Plots_Eigenparameters(sample, args)
% This function plots the distributions of two samples with the  
% first 9 eigenparameters specified by sample1. 

%transform function
trans = @(x) log(abs(x));

%Find sensitivity matrix for standard sample
S = inv(cov(trans(sample)));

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
                statement = args.param_names(i)+" $^{"+eigenparameters_display(j,i)+"}$ ";
            else
                statement = statement+"+"+args.param_names(i)+" $^{"+eigenparameters_display(j,i)+"}$ ";
            end
        end
    end
    latex_eigenparameters(j,1) = "$\hat{\theta}_{"+j+"} = $ "+statement+"\\";
end

disp('The important parameter combinations (in latex text) are:')
disp(latex_eigenparameters)

end