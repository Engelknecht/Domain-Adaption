function K = cantileverBeamFEM(EIs, L)
    % cantileverBeamFEM outputs the stiffness matrix of a
    % cantilever beam based on its length and sectional bending stiffness.
    %
    % INPUT:
    % - EIs (vector of doubles)
    %   sectional stiffness per element
    % - L (double)
    %   total length of the beam
    %
    % OUPUT:
    % - K (matrix of doubles)
    %   stiffness matrix
    %
    % See also cantileverBeam.

    % calculate stiffness matrix based on element properties

    % get number and length of elements
    nEl = numel(EIs);
    lenEl = L/nEl;

    % calculate beam element stiffness
    Kel = (1/lenEl^3)*...                                                       
        [12 6*lenEl -12 6*lenEl;...                                           
        6*lenEl 4*lenEl^2 -6*lenEl 2*lenEl^2;...
        -12 -6*lenEl 12 -6*lenEl;...
        6*lenEl 2*lenEl^2 -6*lenEl 4*lenEl^2];

    % assemble global stiffness matrix
    K = zeros((nEl+1)*2);
    for iElem = 1:nEl
        K((iElem-1)*2+1:(iElem+1)*2,(iElem-1)*2+1:(iElem+1)*2) = ...
            K((iElem-1)*2+1:(iElem+1)*2,(iElem-1)*2+1:(iElem+1)*2) + Kel*EIs(iElem);        
    end

    % implement boundary conditions
    idxDiscard = [length(K)-1,length(K)];
    K(idxDiscard,:) = [];
    K(:,idxDiscard) = [];

end