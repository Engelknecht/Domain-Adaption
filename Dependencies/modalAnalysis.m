function [f0, Phi] = modalAnalysis (M,K, indices)
    % DOF8 outputs the mass, stiffness and damping matrix of an 8 mass
    % oscillator.
    %
    % INPUT:
    % - M (matrix of doubles)
    %   Mass matrix
    % - K (matrix of doubles)
    %   stiffness matrix
    %
    % OUPUT:
    % - f0 (vector of double)
    %   Eigenfrequencies
    % - Phi (matrix of double)
    %   Mass normalized eigenvectors
    %
    %
    % See also DOF3.
    if ~exist('indices')
        indices = [1:size(K,1)];
    end

    % extract eigenfrequencies
%     [eigenVectors,eigenValues] = eig(K,M);
    [eigenVectors,eigenValues] = eigs(K, M,6,'smallestabs');
    f0 = sqrt(diag(eigenValues)) / (2*pi);
    
    [f0, ind] = sort(f0);
    eigenVectors = eigenVectors(:, ind);

    % extract modal matrix
    for iVector = 1:size(eigenVectors, 2)
        % flip eigenvectors
        ev = eigenVectors(:,iVector);
        [~, maxIndex] = max(abs(ev ));
        ev = ev / eigenVectors(maxIndex,iVector);

        % normalize by mass
        Phi(:, iVector) = sqrt(1/(ev'*M*ev )) * ev;
    end

    %Reduce Mode Shape based on indices
    Phi = Phi(indices,:);
end


