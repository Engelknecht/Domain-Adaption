function M = cantileverBeamMass(rhoL, L)
    % cantileverBeamMass outputs the mass matrix of a
    % cantilever beam based on its length and specific mass.
    %
    % INPUT:
    % - iResolution (int)
    %   number of element
    % - rhoL (double)
    %   specific mass
    % - L (double)
    %   total length of the beam
    %
    % OUPUT:
    % - M (matrix of doubles)
    %   Mass matrix
    %
    % See also cantileverBeam.

    % calculate Mass matrix based on element properties

    % get number and length of elements
    nEl = numel(rhoL);
    lenEl = L/nEl;

    % calculate beam element Mass
    Mel = (lenEl/420)*...                                                       
        [156 22*lenEl 54 -13*lenEl;...                                           
        22*lenEl 4*lenEl^2 13*lenEl -3*lenEl^2;...
        54 13*lenEl 156 -22*lenEl;...
        -13*lenEl -3*lenEl^2 -22*lenEl 4*lenEl^2];

    % assemble global Mass matrix
    M = zeros((nEl+1)*2);
    for iElem = 1:nEl
        M((iElem-1)*2+1:(iElem+1)*2,(iElem-1)*2+1:(iElem+1)*2) = ...
            M((iElem-1)*2+1:(iElem+1)*2,(iElem-1)*2+1:(iElem+1)*2) + Mel*rhoL(iElem);        
    end

    % implement boundary conditions
    idxDiscard = [length(M)-1,length(M)];
    M(idxDiscard,:) = [];
    M(:,idxDiscard) = [];


end