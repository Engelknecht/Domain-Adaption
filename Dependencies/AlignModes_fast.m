function [aiSortAssignedModes, afRotatedAnalysis, afFlipedAnalysisEF] = AlignModes_fast(afReference, afAnalysis, afReferenceEF, afAnalysisEF, aiModeSingles, aiModePairs, nSensors, MACThreshold)
    % AlignModes: Accelerated alignment of modal vectors between reference and analysis

    % Reshape modes
    NumModesRef = length(afReference)/nSensors;
    NumModesAna = length(afAnalysis)/nSensors;
    aiRefSize = size(afReference);
    aiAnaSize = size(afAnalysis);
    afReference = reshape(afReference, nSensors, NumModesRef);
    afAnalysis = reshape(afAnalysis, nSensors, NumModesAna);

    % Normalize modes
    afReference = normaliseModesFast(afReference(:), nSensors);
    afAnalysis = normaliseModesFast(afAnalysis(:), nSensors);
    afReference = reshape(afReference, nSensors, NumModesRef);
    afAnalysis = reshape(afAnalysis, nSensors, NumModesAna);

    % MAC computation for single modes
    mfMAC = zeros(NumModesRef, NumModesAna);
    mfMAC(aiModeSingles, :) = mac(afReference(:, aiModeSingles), afAnalysis);

    % Compute S2MAC for double modes
    for i = 1:size(aiModePairs, 1)
        pair = aiModePairs(i, :);
        refModes = afReference(:, pair);

        for j = 1:NumModesAna
            anaMode = afAnalysis(:, j);
            s2macVal = S2MAC_fast(anaMode', refModes);
            mfMAC(pair, j) = s2macVal;
        end
    end

    % Assign modes based on MAC
    aiAssignedModes = assignMAC(mfMAC, MACThreshold);
    aiSortAssignedModes = aiAssignedModes;

    % Reorder if eigenfrequencies mismatch for paired modes
    for i = 1:size(aiModePairs, 1)
        pair = aiModePairs(i, :);
        if any(isnan(aiSortAssignedModes(pair)))
            continue;
        end

        if xor(afReferenceEF(pair(1)) < afReferenceEF(pair(2)), ...
                afAnalysisEF(aiSortAssignedModes(pair(1))) < afAnalysisEF(aiSortAssignedModes(pair(2))))
            aiSortAssignedModes(pair) = fliplr(aiSortAssignedModes(pair));
        end
    end

    % Rotate and normalize assigned modes
    afRotatedModesAna = zeros(nSensors, NumModesRef);
    afReferenceFull = zeros(nSensors, NumModesRef);

    validSingles = aiModeSingles(~isnan(aiSortAssignedModes(aiModeSingles)));
    for idx = validSingles(:)'
        target = aiSortAssignedModes(idx);
        afRotatedModesAna(:, idx) = afAnalysis(:, target);
        afReferenceFull(:, idx) = afReference(:, idx);
    end

    for i = 1:size(aiModePairs, 1)
        pair = aiModePairs(i, :);
        target = aiSortAssignedModes(pair);

        if any(isnan(target))
            continue;
        end

        anaSubspace = afAnalysis(:, target);

        for k = 1:2
            refMode = afReference(:, pair(k));
            alpha = angle_S2MAC(refMode, anaSubspace);
            afRotatedModesAna(:, pair(k)) = alpha(1)*anaSubspace(:,1) + alpha(2)*anaSubspace(:,2);
            afReferenceFull(:, pair(k)) = refMode;
        end
    end

    afRotatedModesAna = reshape(normaliseModesFast(afRotatedModesAna(:), nSensors, afReferenceFull(:)), 1,[]);
    afRotatedAnalysis = reshape(afRotatedModesAna, 1,[]);

    afFlipedAnalysisEF = NaN(size(aiSortAssignedModes));
    validIdx = ~isnan(aiSortAssignedModes);
    afFlipedAnalysisEF(validIdx) = afAnalysisEF(aiSortAssignedModes(validIdx));
end
