function plotCDF(cmOptimaMC,x_lb,x_ub,cLabels)

 % weighted monte carlo points for all three variables
    mfPosteriorPoints = [];
    mfPosteriorWeights = [];

    for iFront = 1:numel(cmOptimaMC)
        mfPosteriorPoints = [mfPosteriorPoints; cmOptimaMC{iFront}];
        mfPosteriorWeights = [mfPosteriorWeights; ones(size(cmOptimaMC{iFront})) / size(cmOptimaMC{iFront},1)];
    end
 
    %flimsily efficient modal parameters

    tiledlayout(size(mfPosteriorPoints,2),1);
    for iDV = 1:size(mfPosteriorPoints,2)
        nexttile
        [~, sortedIndices] = sort(mfPosteriorPoints(:, iDV));
        cdfProbability = cumsum(mfPosteriorWeights(sortedIndices, 1)) / length(cmOptimaMC);

        plot(mfPosteriorPoints(sortedIndices, iDV), cdfProbability)


        hold on
        if exist('x_lb')
            xlim([x_lb(iDV), x_ub(iDV)]);
        end
        if exist('cLabels')
            xlabel(cLabels{iDV});
        end
        ylim([0,1]);
        grid on;
    end




end