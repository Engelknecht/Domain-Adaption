function aiAssignedModes=assignMAC(mfMAC, fMinMAC)%,InpaiDoubleMode,InpaiTripleMode)

    % all available from simulation
    aiAvailableModes = 1:size(mfMAC,2);
    aiAssignedModes = [];

    for iMeasMode = 1:size(mfMAC,1)
        [fMaxMAC, maxInd] = max(mfMAC(iMeasMode, aiAvailableModes));
        iAssignedMode = aiAvailableModes(maxInd);
        % remove from list
        if fMaxMAC > fMinMAC
            aiAssignedModes(iMeasMode) = iAssignedMode;
            aiAvailableModes(maxInd) = [];
        else
            aiAssignedModes(iMeasMode) = NaN;
        end
    end

%     %Check if some Are NaN so we can adapt the others
%     aiDoubleMode = []; 
%     aiTripleMode = []; 
%     if exist('InpaiDoubleMode')
%         aiDoubleMode = InpaiDoubleMode; 
%     end
%     if exist('InpaiTripleMode')
%         aiTripleMode = InpaiTripleMode;
%     end
%     
%     %First Check Double Modes 
%     for aiDouble = aiDoubleMode'
%         if any(isnan(aiAssignedModes(aiDouble)))
%             aiAssignedModes(aiDouble) = NaN; 
%         end
%     end
%     %Then Check Triple Modes 
%     for aiTriple = aiTripleMode'
%         if any(isnan(aiAssignedModes(aiTriple)))
%             aiAssignedModes(aiTriple) = NaN; 
%         end
%     end
    
end