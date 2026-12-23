function [newConnected, cannotConnect, addedRxns, newModel, exitFlag]=fillGaps(model,models,varargin)
% fillGaps  Use template model(s) to fill gaps in a model.
%
% The model is merged with the reference model(s). If useModelConstraints
% is false, the reactions of the model that cannot carry flux in the model
% are tested for flux in the merged model. The non-reversible reactions that
% carry flux in the merged model are the newConnected reactions. The other
% reactions are returned as cannotConnect: the reactions that cannot carry
% flux in the merged model and the reversible reactions that can, which are
% left out of the MILP target set. A MILP then minimises the number of
% active reactions from the reference models that are required for flux in
% the reactions that can be connected (newConnected). This requires that
% the input model has exchange reactions for the nutrients that its
% metabolism needs. If useModelConstraints is true, the flux test and the
% split into newConnected and cannotConnect are not run, and the MILP
% includes as few reactions as possible from the reference models to
% satisfy the model constraints.
%
% A general gap-filling uses useModelConstraints=false. A targeted
% gap-filling sets constraints in the model structure and uses
% useModelConstraints=true. For example, a model with a biomass equation
% whose lower bound is set above 0 gets the smallest set of reactions from
% the reference models that allows it to produce biomass.
%
% Parameters
% ----------
% model : struct
%     a model structure that may contain gaps to be filled.
% models : cell or struct
%     a cell array of reference models or a model structure. Reactions
%     from these models are used to fill the gaps.
%
% Name-Value Arguments
% --------------------
% allowNetProduction : logical
%     true to allow net production of all metabolites. A reaction can be
%     unable to carry flux because one of the reactants is unavailable or
%     because one of the products cannot be further processed. If true,
%     only the first cause is considered. The returned model keeps the b
%     field of model (default false). Used by the 'reference' algorithm.
% useModelConstraints : logical
%     true to use the constraints specified in the model structure. If
%     false, reactions are included from the template model(s) so that as
%     many reactions as possible in model can carry flux (default false).
%     Used by the 'reference' algorithm.
% supressWarnings : logical
%     true to suppress the warning and the note about missing exchange
%     reactions (default false).
% rxnScores : double or cell
%     scores for each of the reactions in the reference model(s). If more
%     than one model is supplied, rxnScores is a cell array of vectors. The
%     solver maximises the sum of the scores of the included reactions.
%     Used by the 'reference' algorithm (default -1 for all reactions).
% params : struct
%     solver parameters passed to getMinNrFluxes (algorithm 'reference') or
%     to gapFillMILP (algorithm 'gapfillMILP') (default empty struct).
% algorithm : char
%     gap-filling algorithm to use (default 'reference'). The algorithms
%     other than 'reference' merge several reference models into one database
%     first; another value raises RAVEN:badInput:
%
%     - 'reference'   : MILP-based connectivity maximisation
%     - 'fastLP'      : L1-norm LP relaxation via FASTCORE (gapFillFastLP)
%     - 'gapfillMILP' : growth-floor MILP adding database reactions
%                       (gapFillMILP)
%     - 'topological' : BFS metabolite producibility pre-screening
%                       (gapFillTopological); no model modification. The
%                       reference models do not affect the outputs.
% epsilon : double
%     minimum flux threshold used by fastLP (default 1e-4).
% minGrowth : double
%     minimum growth rate for gapfillMILP (default [], which is 10% of the
%     maximum growth rate found by FBA on the merged model).
% verbose : logical
%     true to print progress messages for the algorithms other than
%     'reference' (default true).
%
% Returns
% -------
% newConnected : cell
%     cell array with the non-reversible reactions of model that cannot
%     carry flux in model but can in the merged model. Empty if
%     useModelConstraints is true or if the algorithm is not 'reference'.
% cannotConnect : cell
%     cell array with the other reactions of model that cannot carry flux
%     in model. For the algorithm 'fastLP' it holds the
%     reactions that remain blocked after merging (from gapFillFastLP), and
%     for 'topological' the ids of the metabolites that cannot be reached.
%     Empty if useModelConstraints is true or for 'gapfillMILP'.
% addedRxns : cell
%     cell array with the reactions added from "models".
% newModel : struct
%     the model with reactions added to fill gaps.
% exitFlag : double
%     exit status:
%
%     - 1 : optimal solution found
%     - -1 : no solution found, either because the problem is infeasible or
%       because the solver reached its time limit before finding one
%     - -2 : a solution was found but is not proven optimal, because the
%       solver stopped on its time limit
%
% Examples
% --------
%     [newConnected, cannotConnect, addedRxns, newModel, exitFlag]=...
%         fillGaps(model,models,allowNetProduction,useModelConstraints,...
%         supressWarnings,rxnScores,params);
%
% Notes
% -----
% The 'reference' and 'gapfillMILP' algorithms solve a MILP with the
% solver set by setRavenSolver. RAVEN's bundled GLPK solves it for small
% models. The RAVEN:glpkMILP warning issued with GLPK states that GLPK works
% for small problems and that Gurobi is much faster and more reliable for
% larger ones (setRavenSolver('gurobi')).
%
% See also
% --------
% ftINITFillGaps : the variant of fillGaps for ftINIT, used when the
%     reference model already contains the reactions of the model. No merge
%     per task is needed in that case.

%If the user only supplied a single template model
if ~iscell(models)
    models={models};
end

p=parseRAVENargs(varargin, {'allowNetProduction',false; ...
    'useModelConstraints',false; ...
    'supressWarnings',false; ...
    'rxnScores',[]; ...
    'params',[]; ...
    'algorithm','reference'; ...
    'epsilon',1e-4; ...
    'minGrowth',[]; ...
    'verbose',true});
allowNetProduction=p.allowNetProduction;
useModelConstraints=p.useModelConstraints;
supressWarnings=p.supressWarnings;
rxnScores=p.rxnScores;
params=p.params;

% ---- Dispatch to alternative gap-filling algorithms ----
models=models(:);
if isempty(models)
    error('RAVEN:badInput', 'fillGaps requires at least one reference model.');
end
algorithm=lower(char(p.algorithm));
if ismember(algorithm,{'fastlp','gapfillmilp'}) && numel(models)>1
    models={mergeModels(models,'metNames',true)};
end
switch algorithm
    case 'reference'
        %Continues below
    case 'fastlp'
        [addedRxns, newModel, cannotConnect] = gapFillFastLP(model, models{1}, ...
            'epsilon', p.epsilon, 'verbose', p.verbose);
        newConnected = {};
        exitFlag = 1;
        return;
    case 'gapfillmilp'
        [addedRxns, newModel, exitFlag] = gapFillMILP(model, models{1}, ...
            'minGrowth', p.minGrowth, 'verbose', p.verbose, 'params', params);
        newConnected = {};
        cannotConnect = {};
        return;
    case 'topological'
        result = gapFillTopological(model, models{1}, 'verbose', p.verbose);
        addedRxns    = {};
        newModel     = model;
        cannotConnect = result.blockedMets;
        newConnected = {};
        exitFlag = 1;
        return;
    otherwise
        error('RAVEN:badInput', 'Unknown algorithm "%s". Use "reference", "fastLP", "gapfillMILP" or "topological".', algorithm);
end

if isempty(rxnScores)
    rxnScores=cell(numel(models),1);
    for i=1:numel(models)
        rxnScores{i}=ones(numel(models{i}.rxns),1)*-1;
    end
end
if isempty(params)
    params=struct();
end

if ~iscell(rxnScores)
    rxnScores={rxnScores};
end

rxnScores=rxnScores(:);

%Check if the original model has an unconstrained field. If so, give a
%warning
if supressWarnings==false
    if isfield(model,'unconstrained')
        EM='This algorithm is meant to function on a model with exchange reactions for uptake and excretion of metabolites. The current model still has the "unconstrained" field';
        warning('RAVEN:warning', '%s', EM);
    else
        if isempty(getExchangeRxns(model,'both'))
            fprintf('NOTE: This algorithm is meant to function on a model with exchange reactions for uptake and excretion of metabolites. The current model does not seem to contain any such reactions.\n');
        end
    end
end

%Simplify the template models to remove constrained rxns. At the same time,
%check that the id of the template models is not the same as the model. That
%would cause an error further down
for i=1:numel(models)
    models{i}.rxnScores=rxnScores{i};
    models{i}=simplifyModel(models{i},false,false,true);
    if strcmpi(models{i}.id,model.id)
        EM='The reference model(s) cannot have the same id as the model';
        error('RAVEN:badInput', '%s', EM);
    end
end

%This is a rather ugly solution to the issue that it is a bit tricky to keep
%track of which scores belong to which reactions. This requires that
%removeReactions and mergeModels are modified to check for the new field.
origModel=model;
model.rxnScores=zeros(numel(model.rxns),1);

%First merge all models into one big one
allModels=mergeModels([{model};models],'metNames',true);

%Add that net production is ok
if allowNetProduction==true
    %A second column in model.b means that the b field is lower and upper
    %bound on the RHS.
    model.b=[model.b(:,1) inf(numel(model.mets),1)];
    allModels.b=[allModels.b(:,1) inf(numel(allModels.mets),1)];
end

if useModelConstraints==true
    newConnected={};
    cannotConnect={};
    
    %Check that the input model is not solveable without any input
    sol=solveLP(model);
    if ~isempty(sol.f)
        addedRxns={};
        newModel=origModel;
        exitFlag=1;
        return;
    end
    
    %Then check that the merged model is solveable
    sol=solveLP(allModels);
    if isempty(sol.f)
        EM='There are no reactions in the template model(s) that can make the model constraints satisfied';
        error('RAVEN:badInput', '%s', EM);
    end
    
    %Remove dead ends for speed reasons. This has to be done here and
    %duplicate below because there is otherwise a risk that a reaction
    %which is constrained to something relevant is removed
    allModels=simplifyModel(allModels,false,false,false,true,false,false,false,[],true);
    allModels.c(:)=0;
else
    %Remove dead ends for speed reasons
    allModels=simplifyModel(allModels,false,false,false,true,false,false,false,[],true);
    allModels.c(:)=0;
    
    %If model constraints should not be used, then determine which reactions
    %to force to have flux
    
    %Whether a reaction is connected does not depend on the size of the
    %bounds, for example of a growth medium. The bounds are widened up to 1000
    %for this question, so that a reaction with a small flux is not called
    %blocked. The added reactions get their own bounds back below
    givenBounds=[allModels.lb allModels.ub];
    allModels=widenBounds(allModels);
    wideModel=widenBounds(model);
    
    %Get the reactions that can carry flux in the original model
    originalFlux=haveFlux(wideModel,1);
    
    %For the ones that cannot carry flux, see if they can do so in the
    %merged model. Reactions from model keep their id unchanged in
    %allModels (mergeModels renames colliding ids in the other input
    %models, never in model itself), so intersecting with allModels.rxns
    %both identifies them and drops any that simplifyModel has since
    %removed as dead ends. The previous strcmp(allModels.rxnFrom,model.id)
    %failed whenever model already carried a rxnFrom field of its own, as
    %getModelFromHomology output does, tagging each reaction with its
    %template rather than model.id, so mergeModels leaves it untouched and
    %it never matches model.id here.
    toCheck=intersect(model.rxns(~originalFlux),allModels.rxns);
    
    %Get the ones that still cannot carry flux. Guard against an empty
    %toCheck, since haveFlux interprets an empty reaction list as "all
    %reactions" rather than "none"
    if isempty(toCheck)
        K=toCheck;
    else
        I=haveFlux(allModels,1,toCheck);
        %Get the reactions that cannot carry flux in the original model, but can
        %in the merged one
        K=toCheck(I);
    end
    
    %This is a temporary thing to only look at the non-reversible rxns.
    %This is because all reversible rxns can have a flux in the
    %irreversible model format that is used by getMinNrFluxes
    [~, I]=ismember(K,model.rxns);
    K(model.rev(I)~=0 | (model.lb(I)<0 & model.ub(I)>0))=[];
    
    %Constrain all reactions in the original model to have a flux, in the
    %direction that their bounds allow
    [~, I]=ismember(K,allModels.rxns);
    backward=allModels.lb(I)<0;
    allModels.lb(I(~backward))=0.1;
    allModels.ub(I(backward))=-0.1;
    
    newConnected=K;
    cannotConnect=setdiff(model.rxns(~originalFlux),newConnected);
end

%Then minimize for the number of fluxes used. The fixed rxns (model's own)
%do not need to participate; see the comment above on why this is
%identified by rxn ID rather than allModels.rxnFrom.
templateRxns=find(~ismember(allModels.rxns,model.rxns));
if isempty(templateRxns)
    %No template reaction can carry flux. getMinNrFluxes would read the empty
    %list as all reactions
    addedRxns={};
    newModel=origModel;
    if useModelConstraints==true
        exitFlag=-1;
    else
        exitFlag=1;
    end
    return;
end
[~, J, exitFlag]=getMinNrFluxes(allModels,templateRxns,params,allModels.rxnScores(templateRxns));

if useModelConstraints==false
    allModels.lb=givenBounds(:,1);
    allModels.ub=givenBounds(:,2);
end

%Remove everything except for the added ones
I=true(numel(allModels.rxns),1);
I(templateRxns(J))=false;
addedModel=removeReactions(allModels,I,true,true,true);

%The model as it was given, without the scores and the b field used above
addedModel=rmfield(addedModel,'rxnScores');
newModel=mergeModels({origModel;addedModel},'metNames',true);
newModel.id=origModel.id;
if isfield(origModel,'name')
    newModel.name=origModel.name;
end
addedRxns=setdiff(newModel.rxns,origModel.rxns);
end

function model=widenBounds(model)
%Multiply each bound that allows flux by 1000, up to 1000 or the largest bound
%of the model. Forced fluxes do not change
bounds=abs([model.lb;model.ub]);
widest=max([1000;bounds(isfinite(bounds))]);
canReverse=model.lb<0;
canForward=model.ub>0;
model.lb(canReverse)=max(model.lb(canReverse)*1000,-widest);
model.ub(canForward)=min(model.ub(canForward)*1000,widest);
end
