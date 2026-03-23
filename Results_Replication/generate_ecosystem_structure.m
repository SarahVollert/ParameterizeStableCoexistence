function [A_sign] = generate_ecosystem_structure(n_species, connectance)
% This function returns an interaction signs matrix, for an n_species
% ecosystem with probability of an interaction defined by connectance. 

%generate a random interaction structure
A_sign = zeros(n_species);
for i=1:n_species
    for j=1:n_species
        
        %specify diagonals as negative
        if i==j 
            A_sign(i,j) = -1;
        else 
            %off-diagonals are non-zero based on connectance probability
            if rand <= connectance
                % equal proabbility of a positive or negative interaction
                A_sign(i,j) = randsample([-1,1],1);
            end
        end
    end
end


end