function [concentrationMatrix, excRxnNames, timeVec, biomassVec] = runDynamicFBA(model, substrateRxns, initConcentrations, initBiomass, timeStep, nSteps, plotRxns, exclUptakeRxns)
% runDynamicFBA  Perform dynamic FBA using the static optimisation approach.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% substrateRxns : cell
%     cell array with exchange reaction identifiers for substrates that are
%     initially in the media, whose concentration may change (for example
%     not h2o or co2).
% initConcentrations : double
%     initial concentrations of substrates (matching substrateRxns).
% initBiomass : double
%     initial biomass (must be non-zero).
% timeStep : double
%     time step size in hours. On the core model of E. coli, 2 % of the doubling
%     time gave an error below 1 % of the doubling time.
% nSteps : double
%     maximum number of time steps.
% plotRxns : cell
%     cell array with exchange reaction identifiers for substrates whose
%     concentration should be plotted.
% exclUptakeRxns : cell
%     cell array with exchange reaction identifiers for substrates whose
%     concentration does not change (for example co2, o2, h2o, h).
%
% Returns
% -------
% concentrationMatrix : double
%     matrix with extracellular metabolite concentrations.
% excRxnNames : cell
%     cell array with exchange reaction identifiers that match the
%     metabolites included in the concentrationMatrix.
% timeVec : double
%     vector of time points.
% biomassVec : double
%     vector with biomass concentrations.
%
% Examples
% --------
%     [concentrationMatrix, excRxnNames, timeVec, biomassVec] = ...
%         runDynamicFBA(model, substrateRxns, initConcentrations, ...
%         initBiomass, timeStep, nSteps, plotRxns, exclUptakeRxns);
%
% Notes
% -----
% If no initial concentration is given for a substrate that has an open
% uptake in the model (that is, model.lb < 0), the initial concentration is set
% to 1000. If the uptake bound calculated from the concentration exceeds
% the maximum uptake rate specified in the model for that nutrient, and the
% maximum uptake rate specified is > 0, the maximum uptake rate specified
% in the model is used as the uptake bound.
%
% Modified from COBRA Toolbox dynamicFBA.m.

% Find exchange rxns
excRxnNames = getExchangeRxns(model);
excRxnNames(ismember(excRxnNames,exclUptakeRxns))=[];
excInd = getIndexes(model,excRxnNames,'rxns');
% Figure out if substrate reactions are correct
missingInd = find(~ismember(substrateRxns,excRxnNames));
if (~isempty(missingInd))
    for i = 1:length(missingInd)
        fprintf('%s\n',substrateRxns{missingInd(i)});
    end
    error('Invalid substrate uptake reaction!');
end

% Initialize concentrations
[~, substrateMatchInd] = ismember(substrateRxns,excRxnNames);
concentrations = zeros(length(excRxnNames),1);
concentrations(substrateMatchInd) = initConcentrations;

% Deal with reactions for which there are no initial concentrations
originalBound = -model.lb(excInd);
noInitConcentration = (concentrations == 0 & originalBound > 0);
concentrations(noInitConcentration) = 1000;

biomass = initBiomass;

% Initialize bounds
uptakeBound =  concentrations/(biomass*timeStep);

% Make sure bounds are not higher than what are specified in the model
aboveOriginal = (uptakeBound > originalBound) & (originalBound > 0);
uptakeBound(aboveOriginal) = originalBound(aboveOriginal);
model.lb(excInd) = -uptakeBound;

concentrationMatrix = concentrations;
biomassVec = biomass;
timeVec(1) = 0;
[~,hsSol]=solveLP(model,1);
PB = progressReport(nSteps,'Running dynamic FBA analysis');
for stepNo = 1:nSteps
    % Run FBA
    [sol,hsSol] = solveLP(model,1,[],hsSol);
    mu = sol.f;
    if (sol.stat ~= 1 || mu == 0)
        fprintf('\nNo feasible solution - nutrients exhausted. Biomass:\t %f\n', biomass);
        break;
    end
    uptakeFlux = sol.x(excInd);

    % Update concentrations. The biomass grows exponentially from its value at
    % the start of the step, so its integral over the step is newBiomass/mu
    newBiomass = biomass*(exp(mu*timeStep)-1);
    concentrations = concentrations + uptakeFlux/mu*newBiomass;
    biomass = biomass+newBiomass;
    biomassVec(end+1) = biomass;
    concentrations(concentrations <= 0) = 0;
    concentrationMatrix(:,end+1) = concentrations;

    % Update bounds for uptake reactions
    uptakeBound =  concentrations/(biomass*timeStep);
    % This is to avoid any numerical issues
    uptakeBound(uptakeBound > 1000) = 1000;
    % Figure out if the computed bounds were above the original bounds
    aboveOriginal = (uptakeBound > originalBound) & (originalBound > 0);
    % Revert to original bounds if the rate was too high
    uptakeBound(aboveOriginal) = originalBound(aboveOriginal);
    uptakeBound(abs(uptakeBound) < 1e-9) = 0;

    model.lb(excInd) = -uptakeBound;
    timeVec(stepNo+1) = stepNo*timeStep;

    count(PB);
end

selNonZero = any(concentrationMatrix>0,2);
concentrationMatrix = concentrationMatrix(selNonZero,:);
excRxnNames = excRxnNames(selNonZero);
selPlot = ismember(excRxnNames,plotRxns);

% Plot concentrations as a function of time
clf
subplot(1,2,1);
plot(timeVec,biomassVec);
axis tight
title('Biomass');
xlabel('Time (h)');
ylabel('Concentration (g/L)');
if any(selPlot)
    subplot(1,2,2);
    plot(timeVec,concentrationMatrix(selPlot,:));
    axis tight
    title('Substrates and/or products');
    xlabel('Time (h)');
    ylabel('Concentration (mmol/L)');
    legend(strrep(excRxnNames(selPlot),'EX_',''));
end
end
