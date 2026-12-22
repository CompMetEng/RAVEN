function [parameters, fitnessScore, exitFlag, newModel]=fitParameters(model,xRxns,xValues,rxnsToFit,valuesToFit,parameterPositions,varargin)
% fitParameters  Fit stoichiometric parameters such as maintenance ATP to measured data.
%
% Searches for the parameter values that minimise the residual sum of squares
% between the fluxes the model predicts and the measured ones, using
% fminsearch (Nelder-Mead). Each candidate parameter set is written into the
% S matrix at the positions given by parameterPositions, and the model is
% solved once per data point with the xRxns bounds fixed to the values in
% xValues. The fitted parameters are returned as absolute values.
%
% The function derives a value from measurements. To apply a known
% growth-associated maintenance value to a biomass pseudoreaction, use setGAM.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% xRxns : cell
%     cell array with the IDs of the reactions that will be fixed for each
%     data point.
% xValues : double
%     matrix with the corresponding values for each xRxns (columns are
%     reactions).
% rxnsToFit : cell
%     cell array with the IDs of reactions that will be fitted to.
% valuesToFit : double
%     matrix with the corresponding values for each rxnsToFit (columns are
%     reactions). NaN is a value that is not measured and is left out.
% parameterPositions : struct
%     structure that determines where the parameters are in the
%     stoichiometric matrix, with fields:
%
%     - position : cell array of vectors where each element contains the
%       positions in the S-matrix for that parameter
%     - isNegative : cell array of vectors where the elements are true if
%       that position is set to the negative of the fitted value (to
%       distinguish production from consumption)
%
% Name-Value Arguments
% --------------------
% fitToRatio : logical
%     true to fit the ratio of simulated to measured values, false to fit
%     the absolute difference. The ratio limits the influence of large
%     fluxes on the residual sum of squares. A measured value of 0 has no
%     ratio and contributes its absolute difference (default true).
% initialGuess : double
%     initial guess of the parameters (default ones). An error is raised if
%     the model is infeasible with it. During the search, parameter values
%     for which the model is infeasible are rejected.
% plotFitting : logical
%     true to plot the measured values and the fitted fluxes against
%     xValues (default false).
%
% Returns
% -------
% parameters : double
%     fitted parameters (absolute values) in the same order as in
%     parameterPositions.
% fitnessScore : double
%     the corresponding residual sum of squares.
% exitFlag : double
%     exit status returned by fminsearch.
% newModel : struct
%     updated model structure with the fitted parameters. It is assigned
%     only when plotFitting is true.
%
% Examples
% --------
%     [parameters, fitnessScore, exitFlag, newModel]=fitParameters(model,...
%         xRxns,xValues,rxnsToFit,valuesToFit,parameterPositions,fitToRatio,...
%         initialGuess,plotFitting);

p=parseRAVENargs(varargin, {'fitToRatio',true; 'initialGuess',[]; 'plotFitting',false});
fitToRatio=p.fitToRatio;
initialGuess=p.initialGuess;
if isempty(initialGuess)
    initialGuess=ones(numel(parameterPositions.position),1);
end
plotFitting=p.plotFitting;

xRxns=convertCharArray(xRxns);
rxnsToFit=convertCharArray(rxnsToFit);

%Find the indexes of reactions that will be fitted
[I, rxnsToFitIndexes]=ismember(rxnsToFit,model.rxns);

if ~all(I)
    EM='Could not find all reactions in rxnsToFit';
    error('RAVEN:badInput', '%s', EM);
end

%Find the indexes of reactions that will be used for constraints.
[I, xRxnsIndexes]=ismember(xRxns,model.rxns);

if ~all(I)
    EM='Could not find all reactions in xRxns';
    error('RAVEN:badInput', '%s', EM);
end

if isinf(getRSS(initialGuess,model,xRxnsIndexes,xValues,rxnsToFitIndexes,valuesToFit,parameterPositions,fitToRatio))
    EM='The model is infeasible with the initial guess of the parameters. Give other values in initialGuess';
    error('RAVEN:badInput', '%s', EM);
end

[parameters, fitnessScore, exitFlag]=fminsearch(@(parameters) getRSS(parameters,model,xRxnsIndexes,xValues,rxnsToFitIndexes,valuesToFit,parameterPositions,fitToRatio),initialGuess);

parameters=abs(parameters);

if plotFitting==true
    %Set the resulting parameters
    [~, resultingFluxes, newModel]=getRSS(parameters,model,xRxnsIndexes,xValues,rxnsToFitIndexes,valuesToFit,parameterPositions,true);
    plot(xValues,valuesToFit,'o',xValues,resultingFluxes,'-*');
end
end

function [rss, resultingFluxes, newModel]=getRSS(parameters,model,xRxnsIndexes,xValues,rxnsToFitIndexes,valuesToFit,parameterPositions,fitToRatio)
parameters=abs(parameters);

%Set the parameters at the positions specified in parameterPositions
for i=1:numel(parameterPositions.position)
    %Set positive
    model.S(parameterPositions.position{i}(parameterPositions.isNegative{i}==false))=parameters(i);
    
    %Set negative
    model.S(parameterPositions.position{i}(parameterPositions.isNegative{i}==true))=parameters(i)*-1;
end

%Also return an updated model
newModel=model;

%Loop through each data point, set xRxns to xValues and calculate the sum
%of squares for the rxnsToFit
rss=0;
resultingFluxes=[];
for i=1:size(xValues,1)
    model.lb(xRxnsIndexes)=xValues(i,:);
    model.ub(xRxnsIndexes)=xValues(i,:);
    
    sol=solveLP(model);
    if isempty(sol.x)
        rss=Inf;
        return
    end
    
    %Calculate the rss
    measured=valuesToFit(i,:);
    rs=sol.x(rxnsToFitIndexes)'-measured;
    if fitToRatio
        rs(measured~=0)=rs(measured~=0)./measured(measured~=0);
    end
    rs(isnan(measured))=0;
    rss=rss+rs*rs';
    resultingFluxes=[resultingFluxes sol.x(rxnsToFitIndexes)];
end
end
