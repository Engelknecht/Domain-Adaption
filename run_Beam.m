% Live Updating Beam % 
addpath('Subclass/')
addpath(genpath('Dependencies/'))
addpath('../Data/')


% Set lower and upper bounds for problem
% mu, sigma, D

% mu = geometrische Postion
% sigma = Ausdehnung des Einflussgebietes
% D = Intensität des Einflusses 

x_lb = [7, 0]; %x_lb = 
x_ub = [121,  0.1]; %x_ub = 
cstrDVs = {'\mu', 'D'};


% Settings for optimization run
nEvals = 2000; %Anzahl an Model Evaluationen
nTrack = 50; %Anzahl an getrackten Samples
nMC = 200; %Anzahl an generierten Scenarien 

%% mode assignments
aiModeUsage = [2,3,4]; %
iResolution = 121; %
nSensor = 4; %
aiRead = (aiModeUsage-1) * nSensor + [1:nSensor]';
aiRead = aiRead(:);


warning off; 


%Load Data Sets 
load('IdentData_60s.mat');%load('IdentData_30s_v2.mat')

%quickly fix data (not elegant and not final) 
for iFreq = aiModeUsage
    aifind = find(isnan(mfFreqStds(:,iFreq)));
    mfFreqStds(aifind,iFreq) = mean(mfFreqStds(:,iFreq),'omitnan');
    if ~isempty(aifind)
        for iFind = aifind'
            aisuitable = find(~cellfun(@(x) any([any(isnan(x{iFreq}),'all'),isempty(x{iFreq})])  , cmfCov));
            [~,imin] = min(abs(aisuitable-iFind));
            cmfCov{iFind}{iFreq} = cmfCov{aisuitable(imin)}{iFreq};
        end
    end
end

if length(mfInfo)==23
    aiRefDataSet = [1,1,1,1,1,1,2,2,2,2,2,2,1,2,2,2,2,2,1,2,1,1,1];
else
    aiRefDataSet = [1,3,3,1,1,3,1,3,3,1,1,3,2,2,3,3,2,2,2,2,2,1,1,2,2,3,3,2,2,1,2,1,3,3,1,1,1];
end

nInterval = length(mfFreq)/length(aiRefDataSet);

%RepElem on Ref Data Set 
% aiRefDataSet = repelem(aiRefDataSet,nInterval);
% aiRefDataSet(aiRefDataSet==2) = aiRefDataSet(aiRefDataSet==2)+nInterval;
% aiRefDataSet(aiRefDataSet==1) = aiRefDataSet(aiRefDataSet==1);

%Delete all zero columns 
izero = find(any([mfFreq(:,aiModeUsage) ==0]'));
mfFreq(izero,:) = []; 
mfFreqStds(izero,:) = []; 
mfModes(izero,:) = [];
cmfCov(izero) = []; 
mfInfo(izero,:) = []; 
aiRefDataSet(izero) = []; 


for iData = 20 %:length(aiRefDataSet) % welcher Datenpunkt
    for iiRef = 1%:nInterval
        iRef = find(all([mfInfo==[0,0]]'));

        afFreqRef = mfFreq(iRef(aiRefDataSet(iData)-1+iiRef),aiModeUsage);
        afRefFreqStds = mfFreqStds(iRef(aiRefDataSet(iData)-1+iiRef),aiModeUsage);
        cRef = cmfCov{iRef(aiRefDataSet(iData)-1+iiRef)}(aiModeUsage);
        mfModeRef = mfModes(iRef(aiRefDataSet(iData)-1+iiRef),aiRead);

        %Analysis
        afFreqAna = mfFreq(iData,aiModeUsage);
        afAnaFreqStds = mfFreqStds(iData,aiModeUsage);
        cAna = cmfCov{iData}(aiModeUsage);
        mfModeAna = mfModes(iData,aiRead);

    
        %Create Scenarios
        [c_mc,cRefMC,cAnaMC] = GenerateMCSamples(nMC,nSensor,[1:length(aiModeUsage)],[],afFreqRef,afFreqAna,afRefFreqStds,afAnaFreqStds,mfModeRef(:),mfModeAna(:),cRef,cAna);
    
        if false
            plotScenarios(c_mc)
        end
    
        %% Test Setup 
        queueFreqs = parallel.pool.PollableDataQueue;
        queueModes = parallel.pool.PollableDataQueue;
        problem = MassChangesSO(queueFreqs,queueModes,aiModeUsage);
        
        %Define Deterministic Problem
        det_fun =@(x, index) problem.calculate(x,index);
        
        %Align 
        c_mc = AlignScenarios(c_mc,[],problem.ModesSimulated_0);
    
        %Define Probabilistic Problem
        prob_fun =@(det, mc)  problem.calcProb(det,mc);
        
        % Flimsily Robust Efficient
        [mSamples, cvDetValues, cmOptima] ...
            = MCPatternSearch(det_fun, prob_fun, nTrack, c_mc, x_lb, x_ub, nEvals,{'Resolution',[(x_ub(1)-x_lb(1)),2^16]});
        
        figure
        plotScatterStochastic(mSamples,cmOptima,x_lb,x_ub)

        figure
        plotCDF(cmOptima,x_lb,x_ub)

        disp(['Actual Damage Position at ',num2str(mfInfo(iData,1))])

    end
end




