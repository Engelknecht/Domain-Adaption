classdef MassChangesSO < handle
    % UPDATINGDRIVER is the base class for all model updating operations.
    % Supports parallel computing (NumWorkers > 1 in OptDriver)
    
    %% Properties of every model updating procedure which are set in problem class
    properties
        
        % Number of objectives & constraints
        nObj        = NaN;
        nIneqConstr = NaN;
        nEqConstr   = NaN;
        
        thetas = {};
        modes = {};
        xs = {};

        EAs
        rhoLs
        
        queueFreqs;
        queueModes;
        queueTheta;
        
        aiModeUsage
        iResolution;
        EFsSimulated_0;
        ModesSimulated_0;
    end
    
    methods(Access = public)
        
        function this = MassChangesSO(queueFreqs,queueModes,aiModeUsage)
            
            % Set number of objectives & constraints for particular problem
            this.nObj        = 1;
            this.nIneqConstr = 1;
            this.nEqConstr   = 0;
            
            % set beam resolution
            this.iResolution = 120;
            this.aiModeUsage = aiModeUsage;
                        
            this.queueFreqs = queueFreqs;
            this.queueModes = queueModes;

            load('LiveBeamData.mat')
            this.EAs = EAs;
            this.rhoLs = rhoLs;
            
            xopt = [7,0];
            this.calculate(xopt, 0);
            
            [data, ~] = poll(this.queueFreqs);
            this.EFsSimulated_0 = data((length(xopt)+1):end);
            
            [data, ~] = poll(this.queueModes);
            this.ModesSimulated_0 = data((length(xopt)+1):end);
        end
        
        function res = calculate(this, x, index)
            % UPDATE performs the model updating procedure
            %
            % INPUT:
            % - x (vector of n doubles)
            %   Design variables, where n is the number of design variables
            % - index (integer scalar)
            %   File ending for parallel computing
            %
            % OUTPUT:
            % - y (vector of m doubles)
            %   Objective function values of current design variables,
            %   where m is the number of objectives
            
            % Determine number of objectives & constraints 
            if isempty(x)
                if this.nIneqConstr == 0 && this.nEqConstr == 0
                    res = this.nObj;
                else
                    res = {this.nObj, this.nIneqConstr, this.nEqConstr};
                end
                return
            end
            
            res = {};
            
            afThickness = 0.003;
            afWidth = this.rhoLs./(7850*afThickness);
            afE = 2.05*10^11;%this.EAs./(afThickness*afWidth);
            afI = afWidth*afThickness^3/ 12;
            EIs = afE.*afI;
            afrhoL = this.rhoLs;
            
            % geometrical properties (m)
            beam_length = 1.20; % (m)
            afNodes = linspace(0,beam_length,121);
            nFixedNodes = 6;
            
            %Assemble Global Matrices
            [Kglobal,Mglobal] = this.AssembleMatrix(EIs,afrhoL);
            
            %Add Additions Mass
            mfMass = [73,5*10^(-3);95,5*10^(-3);117,5*10^(-3);120,5*10^(-3);22,20.6*10^(-3)];
            
            %Add additional point masses
            nDof = 2;
            for iMass = 1:length(mfMass)
                node = mfMass(iMass,1)-nFixedNodes;%First 7 are fixed
                mass = mfMass(iMass,2);
                
                % Determine the DOF indices for the translational degrees at the node
                dof_indices = (node-1) * nDof + (1:(nDof/2)); % Translational DOFs
                
                % Add the mass to the global mass matrix
                Mglobal(dof_indices, dof_indices) = Mglobal(dof_indices, dof_indices) + mass * eye((nDof/2));
            end
            
            %Add Mass based on x
            node = round(x(1))-nFixedNodes;
            mass = x(2);
            dof_indices = (node-1) * nDof + (1:(nDof/2)); % Translational DOFs
            Mglobal(dof_indices, dof_indices) = Mglobal(dof_indices, dof_indices) + mass * eye((nDof/2));

            % calculate model
            modeindices = [1:2:size(Mglobal,1)];
            [f0, Phi] = modalAnalysis (Mglobal,Kglobal,modeindices);
            
            %Read Data
            sensorIndices = [51,73,95,117]-nFixedNodes;
            freqIndices = this.aiModeUsage;
            nModes = numel(freqIndices);
            EFsSimulated = f0(freqIndices)';
            ModesSimulated = flip(Phi(sensorIndices, freqIndices));
            
            mfNormModes = normaliseModes(ModesSimulated);
            mfNormModes = mfNormModes(:)';
                                    
            send(this.queueFreqs, [x, EFsSimulated]);
            send(this.queueModes, [x, mfNormModes]);
            
            if(numel(this.EFsSimulated_0) == 0)
                return
            end
            
            % Calculate objective function value
            RelDeltaEFsSimulated = (EFsSimulated - this.EFsSimulated_0) ./ this.EFsSimulated_0;
            
            % Calculate objective function value
            RelDeltaModesSimulated = (mfNormModes - this.ModesSimulated_0);
            
            % Give back result cell array
            res = {{RelDeltaEFsSimulated, RelDeltaModesSimulated}, [], {EFsSimulated,mfNormModes}};
        end

        function y = calcProb(this,det,mc)

            mc = {(mc{1} - mc{2}) ./ mc{2}};

            y =  [sum((det{1}{1}-mc{1}).^2)];
%             %% Correct one
%             mc = {(mc{1} - mc{2}) ./ mc{2},...
%             mc{3} - mc{4}};
% 
%             y =  [sum((det{1}{1}-mc{1}).^2), sum((det{1}{2}-mc{2}).^2)];

        end
        
        %Assemble Stiffness and Mass Matrix 
        function [Kglobal,Mglobal] = AssembleMatrix(this,EIs,rhoL)
            %Function 
            % get number and length of elements
            L = 1.20; % (m)
            nEl = numel(EIs);
            lenEl = L/nEl;
        
            % calculate beam element stiffness
            Kel = (1/lenEl^3)*...                                                       
                [12 6*lenEl -12 6*lenEl;...                                           
                6*lenEl 4*lenEl^2 -6*lenEl 2*lenEl^2;...
                -12 -6*lenEl 12 -6*lenEl;...
                6*lenEl 2*lenEl^2 -6*lenEl 4*lenEl^2];
        
            % assemble global stiffness matrix
           Kglobal = zeros((nEl+1)*2);
            for iElem = 1:nEl
                Kglobal((iElem-1)*2+1:(iElem+1)*2,(iElem-1)*2+1:(iElem+1)*2) = ...
                    Kglobal((iElem-1)*2+1:(iElem+1)*2,(iElem-1)*2+1:(iElem+1)*2) + Kel*EIs(iElem);        
            end
        
            % implement boundary conditions
            idxDiscard = [1:6*2];
            Kglobal(idxDiscard,:) = [];
            Kglobal(:,idxDiscard) = [];
        
            % calculate beam element Mass
            Mel = (lenEl/420)*...                                                       
                [156 22*lenEl 54 -13*lenEl;...                                           
                22*lenEl 4*lenEl^2 13*lenEl -3*lenEl^2;...
                54 13*lenEl 156 -22*lenEl;...
                -13*lenEl -3*lenEl^2 -22*lenEl 4*lenEl^2];
        
            % assemble global Mass matrix
            Mglobal = zeros((nEl+1)*2);
            for iElem = 1:nEl
                Mglobal((iElem-1)*2+1:(iElem+1)*2,(iElem-1)*2+1:(iElem+1)*2) = ...
                    Mglobal((iElem-1)*2+1:(iElem+1)*2,(iElem-1)*2+1:(iElem+1)*2) + Mel*rhoL(iElem);        
            end
        
            % implement boundary conditions
            Mglobal(idxDiscard,:) = [];
            Mglobal(:,idxDiscard) = [];

        end
    end
end

